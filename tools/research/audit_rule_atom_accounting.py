#!/usr/bin/env python3
"""Audit rule-atom accounting.

This is the denominator gate the project was missing.  Section counts are only
containers; this gate treats source-derived rule atoms as the completion unit.

The script intentionally starts strict and red.  A section cannot claim
completion just because a section-level all-content record exists.  It needs a
rule-atom record that accounts for normative sentences, conditions, exceptions,
priority statements, output forms, cross references, and generic enumerations.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[2]
SECTIONS = ROOT / "coverage" / "blue-book-2013-v3-sections.json"
LEDGER = ROOT / "coverage" / "rule-atoms" / "en-iupac-blue-book-2013-v3.json"
RAW_ROOT = ROOT / "research" / "raw" / "en-bluebook-2013-v3"
RUST_ROOTS = [
    ROOT / "crates" / "chemsema-nomenclature" / "src",
    ROOT / "crates" / "chemsema-nomenclature" / "tests",
]

RULE_WORDS = re.compile(
    r"\b(are|is|must|shall|named|expressed|placed|denoted|derived|preferred|"
    r"PIN|not|nor|except|when|if|where|by|see)\b",
    re.IGNORECASE,
)
ENUMERATION_HINT = re.compile(r"\b(alkyl|aryl|organyl|halogen|prefix|suffix|locant|table|etc\.)\b", re.IGNORECASE)
EXAMPLE_NORMATIVE_HINT = re.compile(r"\b\(PIN\)|\bnot\b|\bnor\b|\bpreferred\b|\bretained\b", re.IGNORECASE)
PUBLIC_API_HINTS = ("structure_to_name", "name_to_structure", "name_smiles", "NomenclatureEngine")
REGISTRY_ONLY_SYMBOL_HINTS = (
    "rule_atom_policy",
    "rule_for_section",
    "registry",
    "lookup",
    "index",
)


@dataclass
class SourceUnit:
    id: str
    kind: str
    digest: str
    preview: str


@dataclass
class Finding:
    section: str
    severity: str
    message: str


@dataclass
class Report:
    schema: str = "chemsema-nomenclature/rule-atom-accounting-audit/1"
    checked_sections: int = 0
    estimated_source_units: int = 0
    accounted_atoms: int = 0
    findings: list[Finding] = field(default_factory=list)

    @property
    def ok(self) -> bool:
        return not self.findings


def load_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def leaf_sections(chapter: int | None = None, limit: int | None = None) -> list[dict[str, Any]]:
    data = load_json(SECTIONS)
    sections = data.get("sections", data)
    leaves = [
        section
        for section in sections
        if section.get("leaf") and str(section.get("id", "")).startswith("P-")
    ]
    if chapter is None:
        for appendix in ("A-1", "A-2", "A-3"):
            leaves.append({"id": appendix, "title": appendix, "chapter": "appendices", "leaf": True})
    if chapter is not None:
        leaves = [section for section in leaves if section.get("chapter") == chapter]
    leaves.sort(key=lambda item: item.get("order", item.get("id", "")))
    return leaves[:limit] if limit is not None else leaves


def source_path(section: dict[str, Any]) -> Path:
    section_id = section["id"]
    if section_id.startswith("A-"):
        return RAW_ROOT / "appendices" / f"{section_id}.source.md"
    chapter = int(section["chapter"])
    return RAW_ROOT / f"P-{chapter:02d}" / f"{section_id}.source.md"


def source_body(path: Path) -> str:
    if not path.exists():
        return ""
    text = path.read_text(encoding="utf-8", errors="replace")
    match = re.search(r"```text\s*(.*?)```", text, flags=re.DOTALL)
    return match.group(1).strip() if match else text


def source_sha256(path: Path) -> str | None:
    if not path.exists():
        return None
    text = path.read_text(encoding="utf-8", errors="replace")
    match = re.search(r"Source text SHA-256:\s*`([^`]+)`", text)
    return match.group(1) if match else None


def source_pages(path: Path) -> list[int]:
    if not path.exists():
        return []
    text = path.read_text(encoding="utf-8", errors="replace")
    match = re.search(r"PDF pages:\s*([0-9,\s]+)", text)
    if not match:
        return []
    return [int(part) for part in re.findall(r"\d+", match.group(1))]


def digest(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()[:16]


def split_sentences(text: str) -> list[str]:
    normalized = re.sub(r"\s+", " ", text).strip()
    if not normalized:
        return []
    # Keep the heuristic conservative: split on sentence punctuation before a
    # likely new sentence/section/example boundary.
    parts = re.split(r"(?<=[.;:?!])\s+(?=[A-Z0-9{(]|\[\[PDF_PAGE:|Examples?:)", normalized)
    return [part.strip() for part in parts if part.strip()]


def estimate_source_units(section_id: str, text: str) -> list[SourceUnit]:
    units: list[SourceUnit] = []
    for index, sentence in enumerate(split_sentences(text), start=1):
        if sentence.startswith("[[PDF_PAGE:"):
            continue
        if not RULE_WORDS.search(sentence) and len(sentence) < 80:
            continue
        kind = "rule-sentence"
        if "Examples:" in sentence or sentence.startswith("Examples:"):
            kind = "example-role" if EXAMPLE_NORMATIVE_HINT.search(sentence) else "example-case"
        elif "not " in sentence or " nor " in sentence:
            kind = "exception"
        elif "see P-" in sentence or "see " in sentence:
            kind = "cross-reference"
        units.append(
            SourceUnit(
                id=f"{section_id.lower().replace('-', '_').replace('.', '_')}_u{index:03d}",
                kind=kind,
                digest=digest(sentence),
                preview=sentence[:160],
            )
        )
        if ENUMERATION_HINT.search(sentence) and "," in sentence:
            units.append(
                SourceUnit(
                    id=f"{section_id.lower().replace('-', '_').replace('.', '_')}_u{index:03d}_enum",
                    kind="enumeration-family",
                    digest=digest("enumeration:" + sentence),
                    preview=sentence[:160],
                )
            )
    return units


def bootstrap_ledger(chapter: int | None, limit: int | None) -> dict[str, Any]:
    records: list[dict[str, Any]] = []
    for section in leaf_sections(chapter, limit):
        section_id = section["id"]
        path = source_path(section)
        text = source_body(path)
        units = estimate_source_units(section_id, text)
        pages = source_pages(path)
        atoms = []
        for unit in units:
            genericity = "enumeration-family" if unit.kind == "enumeration-family" else "singleton"
            if unit.kind in {"priority", "cross-reference"}:
                genericity = "algorithmic"
            generalization = None
            if genericity == "enumeration-family":
                generalization = (
                    "Machine-detected enumeration family; manual review must define the exact table/domain and generated coverage cases."
                )
            elif genericity == "algorithmic":
                generalization = (
                    "Machine-detected algorithmic/cross-reference rule; manual review must define the priority/dispatch dependency and generated coverage cases."
                )
            atoms.append(
                {
                    "id": unit.id,
                    "kind": unit.kind,
                    "sourceUnitDigests": [unit.digest],
                    "sourceRefs": [
                        {
                            "section": section_id,
                            "pages": pages,
                            "sourceFile": str(path.relative_to(ROOT)),
                        }
                    ],
                    "paraphrase": unit.preview,
                    "genericity": genericity,
                    "generalization": generalization,
                    "implementationStatus": "unimplemented",
                    "blocker": "Machine-bootstrap rule atom; requires manual review, implementation symbols, and public API positive/negative/boundary activation before completion.",
                }
            )
        records.append(
            {
                "section": section_id,
                "title": section.get("title", ""),
                "chapter": section.get("chapter"),
                "sourceFile": str(path.relative_to(ROOT)),
                "sourceSha256": source_sha256(path),
                "atomizationStatus": "machine-bootstrap",
                "ruleAtoms": atoms,
            }
        )
    return {
        "schema": "chemsema-nomenclature/rule-atom-ledger/1",
        "ruleSet": "en-iupac-blue-book-2013-v3",
        "policy": "Rule atoms, not section counts, are the completion denominator. Machine-bootstrap atoms only establish an initial denominator candidate and do not count as implemented completion.",
        "records": records,
    }


def load_ledger() -> dict[str, dict[str, Any]]:
    if not LEDGER.exists():
        return {}
    data = load_json(LEDGER)
    records = data.get("records", data if isinstance(data, list) else [])
    return {record.get("section"): record for record in records}


def increment(mapping: dict[str, int], key: Any, amount: int = 1) -> None:
    label = str(key if key not in (None, "") else "<missing>")
    mapping[label] = mapping.get(label, 0) + amount


def ledger_summary() -> dict[str, Any]:
    if not LEDGER.exists():
        return {
            "ok": False,
            "error": f"missing ledger: {LEDGER.relative_to(ROOT)}",
        }
    data = load_json(LEDGER)
    records = data.get("records", data if isinstance(data, list) else [])
    by_chapter: dict[str, int] = {}
    sections_by_chapter: dict[str, int] = {}
    by_kind: dict[str, int] = {}
    by_genericity: dict[str, int] = {}
    by_implementation_status: dict[str, int] = {}
    by_atomization_status: dict[str, int] = {}
    total_atoms = 0
    sections_with_atoms = 0
    sections_without_atoms = 0
    for record in records:
        chapter = record.get("chapter")
        increment(sections_by_chapter, chapter)
        atoms = record.get("ruleAtoms") or []
        atom_count = len(atoms)
        total_atoms += atom_count
        increment(by_chapter, chapter, atom_count)
        increment(by_atomization_status, record.get("atomizationStatus"))
        if atom_count:
            sections_with_atoms += 1
        else:
            sections_without_atoms += 1
        for atom in atoms:
            increment(by_kind, atom.get("kind"))
            increment(by_genericity, atom.get("genericity"))
            increment(by_implementation_status, atom.get("implementationStatus"))
    return {
        "ok": True,
        "schema": "chemsema-nomenclature/rule-atom-ledger-summary/1",
        "ledger": str(LEDGER.relative_to(ROOT)),
        "records": len(records),
        "sectionsWithAtoms": sections_with_atoms,
        "sectionsWithoutAtoms": sections_without_atoms,
        "ruleAtoms": total_atoms,
        "byChapter": dict(sorted(by_chapter.items())),
        "sectionsByChapter": dict(sorted(sections_by_chapter.items())),
        "byKind": dict(sorted(by_kind.items())),
        "byGenericity": dict(sorted(by_genericity.items())),
        "byImplementationStatus": dict(sorted(by_implementation_status.items())),
        "byAtomizationStatus": dict(sorted(by_atomization_status.items())),
        "warning": (
            "Machine-bootstrap atoms are denominator candidates only; "
            "manual review may split, merge, remove extraction noise, or reclassify atoms."
        ),
    }


def rust_text() -> str:
    parts: list[str] = []
    for root in RUST_ROOTS:
        for path in root.rglob("*.rs"):
            parts.append(path.read_text(encoding="utf-8", errors="replace"))
    return "\n".join(parts)


def audit_atom(atom: dict[str, Any], section: str, rust: str) -> list[Finding]:
    findings: list[Finding] = []
    atom_id = atom.get("id", "<missing>")
    prefix = f"{atom_id}: "
    for field_name in ("id", "kind", "sourceUnitDigests", "paraphrase", "genericity", "implementationStatus"):
        if not atom.get(field_name):
            findings.append(Finding(section, "fatal", prefix + f"missing {field_name}"))
    if atom.get("genericity") in {"enumeration-family", "table-family", "algorithmic"} and not atom.get("generalization"):
        findings.append(Finding(section, "fatal", prefix + "generic atom lacks generalization strategy"))
    status = atom.get("implementationStatus")
    if status == "implemented":
        local_review = atom.get("localReview") or {}
        if not local_review:
            findings.append(Finding(section, "fatal", prefix + "implemented atom lacks localReview proof"))
        else:
            for field_name in (
                "sourceChecked",
                "normativeClaim",
                "implementationClaim",
                "caseDesignRationale",
            ):
                if not local_review.get(field_name):
                    findings.append(Finding(section, "fatal", prefix + f"localReview lacks {field_name}"))
            if local_review.get("sourceChecked") is not True:
                findings.append(Finding(section, "fatal", prefix + "localReview.sourceChecked must be true"))
        if not atom.get("implementationSymbols"):
            findings.append(Finding(section, "fatal", prefix + "implemented atom lacks implementationSymbols"))
        symbols = [str(symbol) for symbol in atom.get("implementationSymbols") or []]
        if symbols and all(
            any(hint in symbol.lower() for hint in REGISTRY_ONLY_SYMBOL_HINTS) for symbol in symbols
        ):
            findings.append(
                Finding(
                    section,
                    "fatal",
                    prefix + "implemented atom is backed only by registry/index symbols, not executable rule semantics",
                )
            )
        for symbol in symbols:
            if str(symbol) not in rust:
                findings.append(Finding(section, "fatal", prefix + f"implementation symbol absent from Rust sources: {symbol}"))
        cases = atom.get("publicApiCases") or {}
        if not any(marker in json.dumps(cases, ensure_ascii=False) for marker in PUBLIC_API_HINTS):
            findings.append(Finding(section, "fatal", prefix + "implemented atom lacks public API activation"))
        for case_kind in ("positive", "negative", "boundary"):
            if not cases.get(case_kind):
                findings.append(Finding(section, "fatal", prefix + f"implemented atom lacks {case_kind} public API case"))
            elif atom_id not in json.dumps(cases.get(case_kind), ensure_ascii=False):
                findings.append(
                    Finding(
                        section,
                        "fatal",
                        prefix + f"{case_kind} public API case does not explicitly activate this atom id",
                    )
                )
    elif status in {"blocked", "unimplemented"}:
        if not atom.get("blocker"):
            findings.append(Finding(section, "fatal", prefix + f"{status} atom lacks blocker"))
    elif status in {"not-applicable", "non-executable"}:
        if not atom.get("rationale"):
            findings.append(Finding(section, "fatal", prefix + f"{status} atom lacks rationale"))
    else:
        findings.append(Finding(section, "fatal", prefix + f"invalid implementationStatus {status!r}"))
    return findings


def audit(chapter: int | None, limit: int | None) -> Report:
    report = Report()
    ledger = load_ledger()
    rust = rust_text()
    for section in leaf_sections(chapter, limit):
        section_id = section["id"]
        report.checked_sections += 1
        path = source_path(section)
        text = source_body(path)
        if not text:
            report.findings.append(Finding(section_id, "fatal", f"missing source transcription: {path.relative_to(ROOT)}"))
            continue
        units = estimate_source_units(section_id, text)
        report.estimated_source_units += len(units)
        record = ledger.get(section_id)
        if not record:
            report.findings.append(Finding(section_id, "fatal", f"missing rule-atom record; estimated source units: {len(units)}"))
            continue
        if record.get("sourceSha256") and record.get("sourceSha256") != source_sha256(path):
            # Existing source files store the digest in their header; this keeps
            # the ledger tied to the reviewed extraction without duplicating
            # source text.
            report.findings.append(Finding(section_id, "fatal", "sourceSha256 does not match source transcription header"))
        atoms = record.get("ruleAtoms") or []
        report.accounted_atoms += len(atoms)
        if len(atoms) < len(units):
            report.findings.append(
                Finding(
                    section_id,
                    "fatal",
                    f"rule atom count {len(atoms)} is below estimated source-unit count {len(units)}",
                )
            )
        accounted_digests = {
            digest_value
            for atom in atoms
            for digest_value in (atom.get("sourceUnitDigests") or [])
        }
        missing_units = [unit for unit in units if unit.digest not in accounted_digests]
        if missing_units:
            sample = ", ".join(f"{unit.kind}:{unit.digest}" for unit in missing_units[:5])
            report.findings.append(Finding(section_id, "fatal", f"unaccounted source units: {sample}"))
        seen: set[str] = set()
        for atom in atoms:
            atom_id = atom.get("id")
            if atom_id in seen:
                report.findings.append(Finding(section_id, "fatal", f"duplicate rule atom id: {atom_id}"))
            seen.add(atom_id)
            report.findings.extend(audit_atom(atom, section_id, rust))
    return report


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--chapter", type=int)
    parser.add_argument("--limit", type=int)
    parser.add_argument("--strict", action="store_true", help="Fail on any finding; default behavior already does this.")
    parser.add_argument("--write", type=Path)
    parser.add_argument(
        "--bootstrap-ledger",
        type=Path,
        help="Write a machine-bootstrap rule atom ledger for the selected section scope.",
    )
    parser.add_argument("--summary", action="store_true", help="Print rule-atom ledger counts and exit.")
    parser.add_argument("--max-findings", type=int, default=80)
    args = parser.parse_args()

    if args.summary:
        summary = ledger_summary()
        print(json.dumps(summary, ensure_ascii=False, indent=2))
        return 0 if summary.get("ok") else 1

    if args.bootstrap_ledger:
        ledger = bootstrap_ledger(args.chapter, args.limit)
        args.bootstrap_ledger.parent.mkdir(parents=True, exist_ok=True)
        args.bootstrap_ledger.write_text(
            json.dumps(ledger, ensure_ascii=False, indent=2) + "\n",
            encoding="utf-8",
        )

    report = audit(args.chapter, args.limit)
    payload = asdict(report)
    payload["ok"] = report.ok
    if args.write:
        args.write.parent.mkdir(parents=True, exist_ok=True)
        args.write.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(
        json.dumps(
            {
                "ok": report.ok,
                "checkedSections": report.checked_sections,
                "estimatedSourceUnits": report.estimated_source_units,
                "accountedAtoms": report.accounted_atoms,
                "findings": len(report.findings),
            },
            ensure_ascii=False,
        )
    )
    for finding in report.findings[: args.max_findings]:
        print(f"{finding.severity}\t{finding.section}\t{finding.message}")
    if len(report.findings) > args.max_findings:
        print(f"... {len(report.findings) - args.max_findings} more findings omitted")
    return 0 if report.ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
