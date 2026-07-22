#!/usr/bin/env python3
"""Audit rule-document, rule-db, evidence-v2, and test-activation alignment.

This report is intentionally a gate, not a promotion tool.  It tells us which
Blue Book leaves have trusted source location, modeled rule-db records, strict
whole-leaf evidence, and public test activation.  It must not be used to turn a
partial API slice into evidence-v2 completion.
"""

from __future__ import annotations

import argparse
import json
import re
from collections import Counter, defaultdict
from datetime import date
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[2]
CATALOG = ROOT / "coverage" / "blue-book-2013-v3-sections.json"
EVIDENCE_LEDGER = ROOT / "coverage" / "blue-book-2013-v3-evidence-v2.json"
RULE_DB = ROOT / "coverage" / "rule-db" / "en-iupac-blue-book-2013-v3.json"
RULE_DB_OVERLAY = ROOT / "coverage" / "rule-db" / "source-review-overlay.json"
RULE_DOCS = ROOT / "rules" / "en" / "iupac-blue-book-2013-v3" / "rule-docs.jsonl"
CHAPTER_GAP_DIR = ROOT / "coverage" / "chapter-plans"
TEST_ROOT = ROOT / "crates" / "chemsema-nomenclature" / "tests"


TRUSTED_RULE_DOC_STATUSES = {
    "strict-verified",
    "strict-verified-existing-card",
    "draft-from-reviewed-source",
    "draft-from-raw",
}

TRUSTED_SOURCE_REVIEW_STATUSES = {
    "raw-auto",
    "auto-verified",
    "pdf-text-verified",
    "manual-verified",
}


def load_json(path: Path) -> Any:
    with path.open("r", encoding="utf-8") as handle:
        return json.load(handle)


def load_jsonl(path: Path) -> list[dict[str, Any]]:
    records: list[dict[str, Any]] = []
    with path.open("r", encoding="utf-8") as handle:
        for line_no, line in enumerate(handle, 1):
            line = line.strip()
            if not line:
                continue
            try:
                records.append(json.loads(line))
            except json.JSONDecodeError as exc:
                raise SystemExit(f"{path}:{line_no}: invalid JSONL: {exc}") from exc
    return records


def normalize_record_path(record_file: str) -> Path:
    if record_file.startswith("coverage/"):
        return ROOT / record_file
    return ROOT / "coverage" / record_file


def load_evidence_records() -> dict[str, dict[str, Any]]:
    ledger = load_json(EVIDENCE_LEDGER)
    evidence: dict[str, dict[str, Any]] = {}
    for inline in ledger.get("records", []):
        evidence[inline["id"]] = inline | {"recordFile": "coverage/blue-book-2013-v3-evidence-v2.json"}
    for record_file in ledger.get("recordFiles", []):
        path = normalize_record_path(record_file)
        batch = load_json(path)
        for record in batch.get("records", []):
            evidence[record["id"]] = record | {"recordFile": str(path.relative_to(ROOT)).replace("\\", "/")}
    return evidence


def load_test_index(rule_db: dict[str, Any]) -> dict[str, list[dict[str, Any]]]:
    output: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for activation in rule_db.get("testActivations", []):
        for section in activation.get("activates", []):
            output[section].append(activation)
    return output


def test_symbol_exists(test_id: str) -> bool:
    if "::" not in test_id:
        return False
    file_part, fn_name = test_id.split("::", 1)
    path = ROOT / file_part
    if not path.exists():
        return False
    text = path.read_text(encoding="utf-8")
    return re.search(rf"\bfn\s+{re.escape(fn_name)}\b", text) is not None


def chapter_label(section_id: str) -> str:
    if section_id.startswith("P-"):
        head = section_id.split(".", 1)[0]
        try:
            n = int(head.removeprefix("P-"))
        except ValueError:
            return "appendix"
        if n < 20:
            return "P-1"
        if n < 30:
            return "P-2"
        if n < 40:
            return "P-3"
        if n < 50:
            return "P-4"
        if n < 60:
            return "P-5"
        if n < 70:
            return "P-6"
        if n < 80:
            return "P-7"
        if n < 90:
            return "P-8"
        if n < 100:
            return "P-9"
        return "P-10"
    return "appendix"


def audit(args: argparse.Namespace) -> dict[str, Any]:
    catalog = load_json(CATALOG)
    rule_db = load_json(RULE_DB)
    overlay = load_json(RULE_DB_OVERLAY)
    rule_docs = load_jsonl(RULE_DOCS)
    evidence = load_evidence_records()
    rule_db_by_section = {record["section"]: record for record in rule_db.get("records", [])}
    overlay_by_section = {record["section"]: record for record in overlay.get("records", [])}
    docs_by_section: dict[str, dict[str, Any]] = {}
    for record in rule_docs:
        section_id = record.get("section") or record.get("sectionId") or record.get("id")
        if section_id:
            docs_by_section[section_id] = record
    test_index = load_test_index(rule_db)

    chapter_gap_records: dict[str, dict[str, Any]] = {}
    for path in CHAPTER_GAP_DIR.glob("*.json"):
        data = load_json(path)
        for record in data.get("records", []):
            chapter_gap_records[record["id"]] = record | {
                "chapterGapFile": str(path.relative_to(ROOT)).replace("\\", "/")
            }

    requested_chapter = args.chapter
    leaf_sections = [
        section
        for section in catalog["sections"]
        if section.get("leaf")
        and (requested_chapter is None or chapter_label(section["id"]) == requested_chapter)
    ]

    records: list[dict[str, Any]] = []
    counts = Counter()
    for section in leaf_sections:
        sid = section["id"]
        rule_doc = docs_by_section.get(sid)
        db_record = rule_db_by_section.get(sid)
        source_overlay = overlay_by_section.get(sid)
        evidence_record = evidence.get(sid)
        gap_record = chapter_gap_records.get(sid)

        db_tests = list(db_record.get("testActivations", []) if db_record else [])
        indexed_tests = [activation["testId"] for activation in test_index.get(sid, [])]
        evidence_tests = list(evidence_record.get("tests", []) if evidence_record else [])
        all_tests = sorted(set(db_tests + indexed_tests + evidence_tests))
        missing_test_symbols = [test for test in all_tests if not test_symbol_exists(test)]

        gates = {
            "catalogLeaf": True,
            "ruleDocPresent": rule_doc is not None,
            "ruleDocTrustedStatus": bool(
                rule_doc and rule_doc.get("status") in TRUSTED_RULE_DOC_STATUSES
            ),
            "ruleDbPresent": db_record is not None,
            "ruleDbHasImplementationSymbols": bool(db_record and db_record.get("implementationSymbols")),
            "ruleDbHasTestActivations": bool(db_record and db_record.get("testActivations")),
            "sourceOverlayPresent": source_overlay is not None,
            "sourceOverlayTrusted": bool(
                source_overlay
                and source_overlay.get("extractionReviewStatus") in TRUSTED_SOURCE_REVIEW_STATUSES
            ),
            "evidenceV2Present": evidence_record is not None,
            "evidenceWholeLeaf": bool(
                evidence_record
                and evidence_record.get("coverageScope") == "whole-leaf"
                and evidence_record.get("excludedSubdomains") == []
            ),
            "evidenceBothDirections": bool(
                evidence_record
                and any(
                    proposition.get("direction") == "both"
                    for proposition in evidence_record.get("propositions", [])
                )
            ),
            "testsResolvable": bool(all_tests) and not missing_test_symbols,
        }

        if gates["evidenceV2Present"] and gates["evidenceWholeLeaf"] and gates["testsResolvable"]:
            state = "strict-complete"
        elif gates["ruleDbPresent"] and gates["ruleDbHasTestActivations"]:
            state = "public-tested-partial-or-unpromoted"
        elif gates["ruleDbPresent"]:
            state = "rule-db-only"
        elif gates["ruleDocPresent"]:
            state = "rule-doc-only"
        else:
            state = "catalog-only"
        counts[state] += 1

        missing_gates = [name for name, ok in gates.items() if not ok]
        records.append(
            {
                "id": sid,
                "title": section.get("title"),
                "chapter": chapter_label(sid),
                "state": state,
                "gates": gates,
                "missingGates": missing_gates,
                "ruleDocStatus": rule_doc.get("status") if rule_doc else None,
                "ruleDbStatus": db_record.get("status") if db_record else None,
                "sourceReviewStatus": source_overlay.get("extractionReviewStatus") if source_overlay else None,
                "reviewedPdfPages": source_overlay.get("reviewedPdfPages") if source_overlay else None,
                "evidenceRecordFile": evidence_record.get("recordFile") if evidence_record else None,
                "tests": all_tests,
                "missingTestSymbols": missing_test_symbols,
                "knownBlockers": gap_record.get("blockers", []) if gap_record else [],
                "chapterGapFile": gap_record.get("chapterGapFile") if gap_record else None,
            }
        )

    by_chapter: dict[str, Counter] = defaultdict(Counter)
    for record in records:
        by_chapter[record["chapter"]][record["state"]] += 1

    return {
        "schema": "chemsema-nomenclature/rule-implementation-gap-audit/1",
        "generatedAt": date.today().isoformat(),
        "ruleSet": "en-iupac-blue-book-2013-v3",
        "scope": requested_chapter or "whole-book",
        "policy": (
            "This audit aligns catalog leaves, rule docs, rule-db records, source review, "
            "evidence-v2, and test activations. It is diagnostic only and never promotes a leaf."
        ),
        "denominator": len(records),
        "stateCounts": dict(sorted(counts.items())),
        "chapterStateCounts": {
            chapter: dict(sorted(counter.items())) for chapter, counter in sorted(by_chapter.items())
        },
        "records": records,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chapter", help="Optional chapter label such as P-6")
    parser.add_argument(
        "--output",
        type=Path,
        default=ROOT / "coverage" / "audits" / f"rule-implementation-gap-audit-{date.today().isoformat()}.json",
    )
    args = parser.parse_args()
    if not args.output.is_absolute():
        args.output = ROOT / args.output
    report = audit(args)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(
        f"wrote {args.output.relative_to(ROOT)}: "
        f"{report['denominator']} leaves, states={report['stateCounts']}"
    )


if __name__ == "__main__":
    main()
