#!/usr/bin/env python3
"""Audit the all-content completion gate for Blue Book sections.

This is the only chapter-completion gate. A section passes only when a reviewer has decomposed the
entire frozen source leaf into normative atoms and every atom has implementation/test evidence or an
explicit non-executable rationale.
"""

from __future__ import annotations

import argparse
import json
from dataclasses import asdict, dataclass
from datetime import date
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[2]
LEDGER = ROOT / "coverage" / "all-content" / "en-iupac-blue-book-2013-v3.json"

IMPLEMENTED = "implemented"
NON_EXECUTABLE = "non-executable"
NOT_APPLICABLE = "not-applicable"
ALLOWED_ATOM_STATUS = {IMPLEMENTED, NON_EXECUTABLE, NOT_APPLICABLE}
GENERIC_TEXT_MARKERS = (
    "reviewer-generated positive case",
    "the cited test rejects",
    "the cited test exercises",
    "section-specific boundary",
    "Implement the reviewed",
    "as an explicit English parent-structure or substituent-prefix rule",
)


@dataclass
class AllContentAudit:
    section: str
    title: str
    status: str
    atom_count: int
    implemented_atoms: int
    non_executable_atoms: int
    findings: list[str]


def load_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def chapter_leaves(chapter: int) -> list[dict[str, Any]]:
    sections_data = load_json(ROOT / "coverage" / "blue-book-2013-v3-sections.json")
    sections = sections_data.get("sections", sections_data)
    return [
        section
        for section in sections
        if section.get("chapter") == chapter
        and section.get("leaf")
        and str(section.get("id", "")).startswith("P-")
    ]


def all_content_records() -> dict[str, dict[str, Any]]:
    if not LEDGER.exists():
        return {}
    data = load_json(LEDGER)
    records = data.get("records", data if isinstance(data, list) else [])
    return {record.get("section", record.get("id")): record for record in records}


def list_len(value: Any) -> int:
    return len(value) if isinstance(value, list) else 0


def has_generic_text(value: Any) -> bool:
    if isinstance(value, str):
        return any(marker in value for marker in GENERIC_TEXT_MARKERS)
    if isinstance(value, list):
        return any(has_generic_text(item) for item in value)
    if isinstance(value, dict):
        return any(has_generic_text(item) for item in value.values())
    return False


def audit_case(case: Any, section: str, kind: str) -> list[str]:
    findings: list[str] = []
    prefix = f"{kind} case: "
    if not isinstance(case, dict):
        return [prefix + "must be a structured object, not a string"]
    for field in ("test", "input", "assertion"):
        if not case.get(field):
            findings.append(prefix + f"missing {field}")
    if not case.get("expected") and not case.get("expectedError"):
        findings.append(prefix + "missing expected or expectedError")
    test = str(case.get("test", ""))
    if section.lower().replace("-", "_").replace(".", "_") not in test.lower() and section not in test:
        findings.append(prefix + "test must be visibly section-specific")
    if has_generic_text(case):
        findings.append(prefix + "contains generic/template text instead of a concrete assertion")
    return findings


def audit_atom(atom: dict[str, Any], section: str) -> list[str]:
    findings: list[str] = []
    atom_id = atom.get("id")
    prefix = f"atom {atom_id or '<missing-id>'}: "
    if not atom_id:
        findings.append(prefix + "missing stable atom id")
    if not str(atom_id or "").startswith(section.lower().replace(".", "_").replace("-", "_")):
        findings.append(prefix + "atom id is not section-prefixed")
    if not atom.get("summary"):
        findings.append(prefix + "missing independent summary")
    elif has_generic_text(atom.get("summary")):
        findings.append(prefix + "summary contains generic/template text")
    if list_len(atom.get("sourceRefs")) < 1:
        findings.append(prefix + "missing source page/paragraph reference")
    if list_len(atom.get("sourceAtomBasis")) < 1:
        findings.append(prefix + "missing sourceAtomBasis distilled from the reviewed section")
    status = atom.get("coverageStatus")
    if status not in ALLOWED_ATOM_STATUS:
        findings.append(prefix + f"invalid coverageStatus {status!r}")
    if status == IMPLEMENTED:
        implementation_symbols = atom.get("implementationSymbols")
        if list_len(implementation_symbols) < 1:
            findings.append(prefix + "implemented atom lacks implementationSymbols")
        elif any("*" in str(symbol) for symbol in implementation_symbols):
            findings.append(prefix + "implementationSymbols must cite concrete symbols, not wildcards")
        if list_len(atom.get("tests")) < 1:
            findings.append(prefix + "implemented atom lacks tests")
        cases = atom.get("cases", {})
        if not isinstance(cases, dict):
            findings.append(prefix + "cases must be an object")
        else:
            for key in ("positive", "negative", "boundary"):
                case_list = cases.get(key)
                if list_len(case_list) < 1:
                    findings.append(prefix + f"implemented atom lacks {key} case")
                else:
                    for case in case_list:
                        findings.extend(prefix + item for item in audit_case(case, section, key))
    elif status in {NON_EXECUTABLE, NOT_APPLICABLE}:
        if not atom.get("rationale"):
            findings.append(prefix + f"{status} atom lacks rationale")
    return findings


def audit_chapter(chapter: int, first: int | None = None) -> list[AllContentAudit]:
    records = all_content_records()
    audits: list[AllContentAudit] = []
    leaves = chapter_leaves(chapter)
    if first is not None:
        leaves = leaves[:first]
    for leaf in leaves:
        section = leaf["id"]
        record = records.get(section)
        findings: list[str] = []
        if not record:
            audits.append(
                AllContentAudit(
                    section=section,
                    title=leaf.get("title", ""),
                    status="all-content-missing",
                    atom_count=0,
                    implemented_atoms=0,
                    non_executable_atoms=0,
                    findings=["no all-content record for this leaf"],
                )
            )
            continue
        if record.get("sourceCoverage") != "complete-section":
            findings.append("sourceCoverage must be complete-section")
        if record.get("sourceReviewStatus") not in {"reviewed", "manually-reviewed"}:
            findings.append("sourceReviewStatus must be reviewed/manually-reviewed")
        source_audit = record.get("sourceAudit")
        if not isinstance(source_audit, dict):
            findings.append("sourceAudit must record reviewed source file and digest")
        else:
            for field in ("sourceFile", "sourceSha256", "reviewBasis"):
                if not source_audit.get(field):
                    findings.append(f"sourceAudit missing {field}")
        if has_generic_text(record.get("conflictNotes", [])):
            findings.append("conflictNotes contain generic/template text")
        atoms = record.get("normativeAtoms")
        if not isinstance(atoms, list) or not atoms:
            findings.append("normativeAtoms must be a non-empty complete list")
            atoms = []
        seen: set[str] = set()
        implemented = non_executable = 0
        for atom in atoms:
            if not isinstance(atom, dict):
                findings.append("normative atom must be an object")
                continue
            atom_id = atom.get("id")
            if atom_id in seen:
                findings.append(f"duplicate atom id {atom_id}")
            seen.add(atom_id)
            if atom.get("coverageStatus") == IMPLEMENTED:
                implemented += 1
            elif atom.get("coverageStatus") in {NON_EXECUTABLE, NOT_APPLICABLE}:
                non_executable += 1
            findings.extend(audit_atom(atom, section))
        status = "all-content-complete" if not findings else "all-content-needs-review"
        audits.append(
            AllContentAudit(
                section=section,
                title=leaf.get("title", ""),
                status=status,
                atom_count=len(atoms),
                implemented_atoms=implemented,
                non_executable_atoms=non_executable,
                findings=findings,
            )
        )
    return audits


def write_reports(chapter: int, audits: list[AllContentAudit], first: int | None = None) -> tuple[Path, Path]:
    out_dir = ROOT / "coverage" / "audits"
    out_dir.mkdir(parents=True, exist_ok=True)
    stamp = date.today().isoformat()
    scope = f"-first-{first}" if first is not None else ""
    json_path = out_dir / f"chapter-{chapter:02d}{scope}-all-content-audit-{stamp}.json"
    md_path = out_dir / f"chapter-{chapter:02d}{scope}-all-content-audit-{stamp}.md"
    ok = [audit for audit in audits if audit.status == "all-content-complete"]
    bad = [audit for audit in audits if audit.status != "all-content-complete"]
    payload = {
        "schema": "chemsema-nomenclature/all-content-audit/1",
        "chapter": chapter,
        "first": first,
        "generatedOn": stamp,
        "ledger": str(LEDGER.relative_to(ROOT)),
        "summary": {
            "totalLeaves": len(audits),
            "allContentComplete": len(ok),
            "needsReview": len(bad),
        },
        "records": [asdict(audit) for audit in audits],
    }
    json_path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    lines = [
        f"# Chapter P-{chapter}{f' first {first}' if first is not None else ''} all-content audit",
        "",
        f"- Generated: {stamp}",
        f"- Total leaves: {len(audits)}",
        f"- All-content complete: {len(ok)}",
        f"- Needs review: {len(bad)}",
        "",
    ]
    if bad:
        lines += ["## Findings", ""]
        for audit in bad:
            lines.append(f"- `{audit.section}` {audit.title}: {', '.join(audit.findings)}")
        lines.append("")
    lines += ["## Records", ""]
    for audit in audits:
        lines.append(
            f"- `{audit.section}` `{audit.status}` - atoms: {audit.atom_count}, "
            f"implemented: {audit.implemented_atoms}, non-executable: {audit.non_executable_atoms}"
        )
    md_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return json_path, md_path


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--chapter", type=int, required=True)
    parser.add_argument(
        "--first",
        type=int,
        help="Audit only the first N leaf sections in chapter order; use for bounded batch gates.",
    )
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--strict", action="store_true")
    args = parser.parse_args()

    audits = audit_chapter(args.chapter, args.first)
    bad = [audit for audit in audits if audit.status != "all-content-complete"]
    print(
        json.dumps(
            {
                "chapter": args.chapter,
                "first": args.first,
                "totalLeaves": len(audits),
                "allContentComplete": len(audits) - len(bad),
                "needsReview": len(bad),
            },
            ensure_ascii=False,
        )
    )
    if args.write:
        json_path, md_path = write_reports(args.chapter, audits, args.first)
        print(json_path.relative_to(ROOT))
        print(md_path.relative_to(ROOT))
    if args.strict and bad:
        for audit in bad[:20]:
            print(f"{audit.section}: {', '.join(audit.findings)}")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
