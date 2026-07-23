#!/usr/bin/env python3
"""Strict integrity gate for claimed Blue Book completion.

This gate is intentionally harsher than the historical all-content audit.  The
older audit can check that a record has the right *shape*; this script checks
whether the record looks like a real complete-section implementation claim or a
compressed representative slice dressed up as completion.

It fails on:

* suspicious one-atom completion records for nontrivial source sections;
* generic/template positive, negative, or boundary cases;
* implemented atoms without concrete public API activation;
* missing source/test/symbol references;
* optional ChemRecords comparison reports with unsupported or ambiguous results.
"""

from __future__ import annotations

import argparse
import collections
import glob
import json
import re
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[2]
LEDGER = ROOT / "coverage" / "all-content" / "en-iupac-blue-book-2013-v3.json"
SECTIONS = ROOT / "coverage" / "blue-book-2013-v3-sections.json"
RUST_SRC = ROOT / "crates" / "chemsema-nomenclature" / "src"
RUST_TESTS = ROOT / "crates" / "chemsema-nomenclature" / "tests"

GENERIC_CASE_MARKERS = (
    "accepts the valid form or graph used by the test",
    "rejects the invalid or unsupported boundary in the test",
    "preserves the documented edge case, inverse parse, table limit, or graph/order invariant",
    "malformed or unsupported ",
    "reviewer-generated positive case",
    "section-specific boundary",
    "the cited test exercises",
    "the cited test rejects",
)

GENERIC_COMPLETION_MARKERS = (
    "source leaf is represented by this atom set",
    "no separate executable subdomain is intentionally excluded",
    "cross-chapter chemistry extensions are not inferred",
)

PUBLIC_API_MARKERS = (
    "NomenclatureEngine::name_graph",
    "structure_to_name",
    "name_smiles",
    "name_to_structure",
    "parse_name",
)


@dataclass
class IntegrityFinding:
    section: str
    severity: str
    message: str


@dataclass
class IntegritySummary:
    schema: str = "chemsema-nomenclature/completion-integrity-audit/1"
    records: int = 0
    findings: list[IntegrityFinding] = field(default_factory=list)
    chemrecords: dict[str, Any] | None = None

    @property
    def ok(self) -> bool:
        return not self.findings and not (
            self.chemrecords and not self.chemrecords.get("ok", False)
        )


def load_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def load_sections() -> dict[str, dict[str, Any]]:
    data = load_json(SECTIONS)
    sections = data.get("sections", data)
    return {section["id"]: section for section in sections if section.get("leaf")}


def load_ledger() -> list[dict[str, Any]]:
    data = load_json(LEDGER)
    return data.get("records", data if isinstance(data, list) else [])


def source_text_len(record: dict[str, Any]) -> int:
    source_audit = record.get("sourceAudit") or {}
    source_file = source_audit.get("sourceFile")
    if not source_file:
        return 0
    path = ROOT / source_file
    if not path.exists():
        return 0
    return len(path.read_text(encoding="utf-8", errors="replace"))


def contains_marker(value: Any, markers: tuple[str, ...]) -> bool:
    if isinstance(value, str):
        return any(marker in value for marker in markers)
    if isinstance(value, list):
        return any(contains_marker(item, markers) for item in value)
    if isinstance(value, dict):
        return any(contains_marker(item, markers) for item in value.values())
    return False


def all_rust_text() -> str:
    parts: list[str] = []
    for root in (RUST_SRC, RUST_TESTS):
        for path in root.rglob("*.rs"):
            parts.append(path.read_text(encoding="utf-8", errors="replace"))
    return "\n".join(parts)


def test_reference_exists(test_ref: str, rust_text: str) -> bool:
    if "::" not in test_ref:
        return False
    path_part, fn_part = test_ref.split("::", 1)
    path = ROOT / path_part.split(" [", 1)[0]
    if not path.exists():
        return False
    fn_name = fn_part.split(" ", 1)[0].split("[", 1)[0]
    return bool(re.search(rf"\bfn\s+{re.escape(fn_name)}\b", rust_text))


def audit_records(records: list[dict[str, Any]]) -> IntegritySummary:
    sections = load_sections()
    rust_text = all_rust_text()
    summary = IntegritySummary(records=len(records))
    atom_distribution = collections.Counter(len(record.get("normativeAtoms") or []) for record in records)
    single_atom_ratio = atom_distribution.get(1, 0) / max(1, len(records))
    if single_atom_ratio > 0.80:
        summary.findings.append(
            IntegrityFinding(
                section="*",
                severity="fatal",
                message=(
                    f"{atom_distribution.get(1, 0)}/{len(records)} all-content records have exactly "
                    "one normativeAtom; this is statistically incompatible with complete-section "
                    "decomposition and requires manual re-audit."
                ),
            )
        )

    seen: set[str] = set()
    for record in records:
        section = record.get("section") or record.get("id") or "<missing>"
        if section in seen:
            summary.findings.append(IntegrityFinding(section, "fatal", "duplicate all-content record"))
        seen.add(section)
        atoms = record.get("normativeAtoms")
        if record.get("sourceCoverage") == "complete-section" and not atoms:
            summary.findings.append(IntegrityFinding(section, "fatal", "complete-section record has no atoms"))
            continue
        if section not in sections and section.startswith("P-"):
            summary.findings.append(IntegrityFinding(section, "fatal", "section is not a leaf in the frozen catalog"))
        if contains_marker(record.get("conflictNotes", []), GENERIC_COMPLETION_MARKERS):
            summary.findings.append(IntegrityFinding(section, "error", "conflictNotes contain generic completion boilerplate"))
        source_len = source_text_len(record)
        if record.get("sourceCoverage") == "complete-section" and isinstance(atoms, list) and len(atoms) == 1 and source_len > 800:
            summary.findings.append(
                IntegrityFinding(
                    section,
                    "error",
                    f"single normativeAtom claims complete-section coverage for a nontrivial source slice ({source_len} chars)",
                )
            )
        source_audit = record.get("sourceAudit") or {}
        source_file = source_audit.get("sourceFile")
        if source_file and not (ROOT / source_file).exists():
            summary.findings.append(IntegrityFinding(section, "fatal", f"sourceAudit file does not exist: {source_file}"))

        for atom in atoms or []:
            atom_id = atom.get("id", "<missing-atom>")
            prefix = f"{atom_id}: "
            if contains_marker(atom.get("sourceAtomBasis", []), GENERIC_COMPLETION_MARKERS):
                summary.findings.append(IntegrityFinding(section, "error", prefix + "sourceAtomBasis contains generic completion claim"))
            if atom.get("coverageStatus") != "implemented":
                continue
            if not any(marker in json.dumps(atom, ensure_ascii=False) for marker in PUBLIC_API_MARKERS):
                summary.findings.append(IntegrityFinding(section, "error", prefix + "implemented atom lacks explicit public API activation marker"))
            for symbol in atom.get("implementationSymbols") or []:
                if symbol and symbol not in rust_text:
                    summary.findings.append(IntegrityFinding(section, "fatal", prefix + f"implementation symbol absent from Rust sources: {symbol}"))
            for test in atom.get("tests") or []:
                if not test_reference_exists(str(test), rust_text):
                    summary.findings.append(IntegrityFinding(section, "fatal", prefix + f"test reference does not resolve to a Rust test: {test}"))
            cases = atom.get("cases") or {}
            if contains_marker(cases, GENERIC_CASE_MARKERS):
                summary.findings.append(IntegrityFinding(section, "error", prefix + "cases contain generic/template assertions"))
            for case_kind in ("positive", "negative", "boundary"):
                for case in cases.get(case_kind) or []:
                    if isinstance(case, dict) and contains_marker(case.get("input"), GENERIC_CASE_MARKERS):
                        summary.findings.append(IntegrityFinding(section, "error", prefix + f"{case_kind} case input is generic/template text"))
    return summary


def chemrecords_summary(patterns: list[str], max_unsupported: int, max_ambiguous: int) -> dict[str, Any]:
    paths: list[Path] = []
    for pattern in patterns:
        paths.extend(Path(path) for path in glob.glob(pattern))
    counts = collections.Counter()
    total = 0
    bad_lines = 0
    for path in sorted(set(paths)):
        with path.open(encoding="utf-8") as handle:
            for line in handle:
                total += 1
                try:
                    record = json.loads(line)
                except json.JSONDecodeError:
                    bad_lines += 1
                    continue
                counts[record.get("classification") or record.get("status") or "unknown"] += 1
    unsupported = counts.get("unsupported", 0)
    ambiguous = counts.get("ambiguous", 0)
    ok = bad_lines == 0 and unsupported <= max_unsupported and ambiguous <= max_ambiguous
    return {
        "ok": ok,
        "files": len(set(paths)),
        "records": total,
        "badLines": bad_lines,
        "counts": dict(counts),
        "maxUnsupported": max_unsupported,
        "maxAmbiguous": max_ambiguous,
        "unsupportedRatio": unsupported / total if total else None,
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", type=Path, help="Write JSON audit report to this path")
    parser.add_argument(
        "--chemrecords-glob",
        action="append",
        default=[],
        help="Optional ChemRecords comparison JSONL glob. May be repeated.",
    )
    parser.add_argument("--max-unsupported", type=int, default=0)
    parser.add_argument("--max-ambiguous", type=int, default=0)
    parser.add_argument("--max-findings", type=int, default=80)
    args = parser.parse_args()

    summary = audit_records(load_ledger())
    if args.chemrecords_glob:
        summary.chemrecords = chemrecords_summary(
            args.chemrecords_glob,
            args.max_unsupported,
            args.max_ambiguous,
        )

    payload = asdict(summary)
    payload["ok"] = summary.ok
    if args.write:
        args.write.parent.mkdir(parents=True, exist_ok=True)
        args.write.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    print(
        json.dumps(
            {
                "ok": summary.ok,
                "records": summary.records,
                "findings": len(summary.findings),
                "chemrecords": summary.chemrecords,
            },
            ensure_ascii=False,
        )
    )
    for finding in summary.findings[: args.max_findings]:
        print(f"{finding.severity}\t{finding.section}\t{finding.message}")
    if len(summary.findings) > args.max_findings:
        print(f"... {len(summary.findings) - args.max_findings} more findings omitted")
    return 0 if summary.ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
