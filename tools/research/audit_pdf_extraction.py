#!/usr/bin/env python3
"""Audit Blue Book PDF extraction provenance before rule implementation.

This script is intentionally read-only.  It does not decide chemistry; it
detects source-extraction situations that must be reviewed before a rule can be
promoted to strict evidence.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[2]
RAW_ROOT = ROOT / "research" / "raw" / "en-bluebook-2013-v3"
RULE_DOCS_JSONL = ROOT / "rules" / "en" / "iupac-blue-book-2013-v3" / "rule-docs.jsonl"
AUDIT_ROOT = ROOT / "coverage" / "audits"

SUSPICIOUS_BOUNDARY_MARKERS = (
    "selected-longest-of",
    "ambiguous-heading-candidates",
    "context-fallback",
)
VERIFIED_REVIEW_STATUSES = {
    "raw-verified",
    "rule-ready",
    "manual-verified",
    "auto-verified",
    "pdf-text-verified",
}


def load_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def load_jsonl(path: Path) -> list[dict[str, Any]]:
    if not path.exists():
        return []
    records = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.strip():
            records.append(json.loads(line))
    return records


def load_review_overrides() -> dict[str, dict[str, Any]]:
    overrides: dict[str, dict[str, Any]] = {}
    for path in sorted(AUDIT_ROOT.glob("pdf-extraction-review-*.json")):
        data = load_json(path)
        for item in data.get("records", []):
            section = item.get("section")
            status = item.get("reviewStatus")
            if section and status in VERIFIED_REVIEW_STATUSES:
                overrides[section] = {
                    "reviewStatus": status,
                    "reviewBatch": data.get("id", path.stem),
                    "reviewPath": str(path.relative_to(ROOT)).replace("\\", "/"),
                    "selectedPages": item.get("selectedPages", []),
                    "reviewReason": item.get("reviewReason"),
                }
    return overrides


def is_suspicious_boundary(boundary: str) -> bool:
    return (
        boundary.startswith("heading-id-fallback")
        or any(marker in boundary for marker in SUSPICIOUS_BOUNDARY_MARKERS)
    )


def main() -> None:
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--strict",
        action="store_true",
        help="exit non-zero if strict rule docs cite unreviewed suspicious extraction",
    )
    parser.add_argument(
        "--full",
        action="store_true",
        help="include complete suspicious lists instead of short examples",
    )
    parser.add_argument(
        "--output",
        type=Path,
        help="optional path to write the JSON report using UTF-8",
    )
    args = parser.parse_args()

    manifest_path = RAW_ROOT / "source-extraction-manifest.json"
    manifest = load_json(manifest_path) if manifest_path.exists() else {"records": [], "statusCounts": {}}
    review_overrides = load_review_overrides()
    manifest_records = manifest.get("records", [])
    suspicious_manifest = [
        record
        for record in manifest_records
        if record.get("status")
        in {
            "ambiguous-heading-candidates",
            "suspicious-page-region",
            "suspicious-heading-only",
            "implicit-parent-candidate",
        }
    ]
    manifest_unreviewed = [
        {
            "section": record.get("section"),
            "status": record.get("status"),
            "extractionReviewStatus": record.get("extractionReviewStatus"),
            "pdfPages": record.get("pdfPages", []),
            "candidateHeadingCount": len(record.get("candidateHeadings", [])),
        }
        for record in suspicious_manifest
        if record.get("section") not in review_overrides
    ]

    rule_records = load_jsonl(RULE_DOCS_JSONL)
    suspicious_rule_docs = []
    strict_unreviewed = []
    for record in rule_records:
        source = record.get("source", {})
        boundary = str(source.get("boundaryConfidence") or "")
        review = str(source.get("extractionReviewStatus") or "unknown")
        override = review_overrides.get(record.get("section"))
        effective_review = override.get("reviewStatus") if override else review
        if is_suspicious_boundary(boundary) and effective_review not in VERIFIED_REVIEW_STATUSES:
            item = {
                "section": record.get("section"),
                "status": record.get("status"),
                "boundaryConfidence": boundary,
                "extractionReviewStatus": effective_review,
                "pdfPages": source.get("pdfPages", []),
                "candidateHeadingCount": len(source.get("candidateHeadings", [])),
            }
            suspicious_rule_docs.append(item)
            if record.get("status") == "strict-verified-existing-card":
                strict_unreviewed.append(item)

    report = {
        "ok": not strict_unreviewed and not manifest_unreviewed and not suspicious_rule_docs,
        "manifestStatusCounts": manifest.get("statusCounts", {}),
        "manifestSuspiciousCount": len(suspicious_manifest),
        "manifestReviewedSuspiciousCount": len(suspicious_manifest) - len(manifest_unreviewed),
        "manifestUnreviewedCount": len(manifest_unreviewed),
        "ruleDocSuspiciousCount": len(suspicious_rule_docs),
        "strictUnreviewedCount": len(strict_unreviewed),
        "reviewOverrideCount": len(review_overrides),
        "manifestSuspicious": suspicious_manifest if args.full else suspicious_manifest[:20],
        "manifestUnreviewed": manifest_unreviewed if args.full else manifest_unreviewed[:50],
        "ruleDocSuspicious": suspicious_rule_docs if args.full else suspicious_rule_docs[:20],
        "strictUnreviewed": strict_unreviewed if args.full else strict_unreviewed[:50],
        "truncated": not args.full,
    }
    report_text = json.dumps(report, ensure_ascii=False, indent=2) + "\n"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(report_text, encoding="utf-8", newline="\n")
    else:
        print(report_text, end="")
    if args.strict and (strict_unreviewed or manifest_unreviewed or suspicious_rule_docs):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
