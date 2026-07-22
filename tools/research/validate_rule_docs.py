#!/usr/bin/env python3
"""Validate generated Blue Book rule-document cards."""

from __future__ import annotations

import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
SECTIONS_PATH = ROOT / "coverage" / "blue-book-2013-v3-sections.json"
OUT_ROOT = ROOT / "rules" / "en" / "iupac-blue-book-2013-v3"


def load_json(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def main() -> None:
    sections = load_json(SECTIONS_PATH)["sections"]
    leaves = [s for s in sections if s.get("leaf")]
    index = load_json(OUT_ROOT / "rule-doc-index.json")
    errors: list[str] = []

    if index.get("sectionCount") != len(leaves):
        errors.append(f"index sectionCount {index.get('sectionCount')} != leaf count {len(leaves)}")
    status_counts = index.get("statusCounts") or {}
    non_strict_counts = {
        status: count
        for status, count in status_counts.items()
        if status not in {"strict-verified", "strict-verified-existing-card", "strict-evidence-v2"}
    }
    if non_strict_counts:
        errors.append(f"rule-doc index still contains non-strict statuses: {non_strict_counts}")
    if int(index.get("fallbackBoundaryCount") or 0) != 0:
        errors.append(
            f"unresolved fallback boundary count is nonzero: {index.get('fallbackBoundaryCount')}"
        )

    jsonl_path = OUT_ROOT / "rule-docs.jsonl"
    records = []
    for line_no, line in enumerate(jsonl_path.read_text(encoding="utf-8").splitlines(), start=1):
        if not line.strip():
            continue
        try:
            records.append(json.loads(line))
        except Exception as exc:  # pragma: no cover - CLI guard
            errors.append(f"invalid JSONL at line {line_no}: {exc}")

    if len(records) != len(leaves):
        errors.append(f"jsonl record count {len(records)} != leaf count {len(leaves)}")

    record_sections = {r.get("section") for r in records}
    leaf_sections = {s["id"] for s in leaves}
    missing = sorted(leaf_sections - record_sections)
    extra = sorted(record_sections - leaf_sections)
    if missing:
        errors.append(f"missing records: {missing[:10]}")
    if extra:
        errors.append(f"extra records: {extra[:10]}")

    md_missing = []
    short_sources = []
    bad_source_status = []
    bad_extract_manifest = []
    bad_review_status = []
    bad_strict_source = []
    for card in index.get("cards", []):
        md = OUT_ROOT / card["markdown"]
        if not md.exists():
            md_missing.append(card["section"])
            continue
        text = md.read_text(encoding="utf-8")
        if "```text" in text:
            errors.append(f"raw text fence leaked into {md}")
        if "Status: local research source transcription cache" in text:
            errors.append(f"raw-cache status leaked into {md}")
    if md_missing:
        errors.append(f"missing markdown cards: {md_missing[:10]}")

    for record in records:
        source = record.get("source", {})
        source_chars = int(source.get("rawSourceTextChars") or 0)
        boundary = str(source.get("boundaryConfidence") or "")
        review_status = str(source.get("extractionReviewStatus") or "unknown")
        status = str(record.get("status") or "")
        if status not in {"strict-verified", "strict-verified-existing-card", "strict-evidence-v2"}:
            errors.append(f"rule-doc record is not strict: {record.get('section')} status={status}")
        heading_only_limit = len(f"{record.get('section', '')} {record.get('title', '')}") + 40
        if source_chars <= heading_only_limit:
            short_sources.append(
                f"{record.get('section')} chars={source_chars} limit={heading_only_limit}"
            )
        if record.get("status") in {"missing-raw-source", "draft-heading-only"}:
            bad_source_status.append(f"{record.get('section')} status={record.get('status')}")
        has_suspicious_boundary = (
            "selected-longest-of" in boundary
            or "ambiguous-heading-candidates" in boundary
            or "context-fallback" in boundary
            or boundary.startswith("heading-id-fallback")
        )
        if has_suspicious_boundary and status not in {
            "draft-needs-source-review",
            "draft-needs-boundary-review",
            "draft-from-reviewed-source",
            "draft-from-raw",
            "strict-verified-existing-card",
            "strict-verified",
        }:
            bad_review_status.append(
                f"{record.get('section')} status={status} boundary={boundary}"
            )
        if status == "strict-verified-existing-card" and has_suspicious_boundary and review_status not in {
            "raw-verified",
            "rule-ready",
            "manual-verified",
            "auto-verified",
            "pdf-text-verified",
        }:
            bad_strict_source.append(
                f"{record.get('section')} strict card uses unreviewed source boundary={boundary} review={review_status}"
            )
    if short_sources:
        errors.append(f"heading-only or empty source extracts: {short_sources[:20]}")
    if bad_source_status:
        errors.append(f"bad source statuses: {bad_source_status[:20]}")
    if bad_review_status:
        errors.append(f"suspicious PDF extraction not downgraded: {bad_review_status[:20]}")
    if bad_strict_source:
        errors.append(f"strict cards with unreviewed PDF extraction: {bad_strict_source[:20]}")

    raw_manifest = ROOT / "research" / "raw" / "en-bluebook-2013-v3" / "source-extraction-manifest.json"
    if raw_manifest.exists():
        manifest = load_json(raw_manifest)
        counts = manifest.get("statusCounts", {})
        if counts.get("missing", 0):
            bad_extract_manifest.append(f"missing={counts.get('missing')}")
        if counts.get("suspicious-heading-only", 0):
            bad_extract_manifest.append(
                f"suspicious-heading-only={counts.get('suspicious-heading-only')}"
            )
        if counts.get("suspicious-page-region", 0):
            bad_extract_manifest.append(
                f"suspicious-page-region={counts.get('suspicious-page-region')}"
            )
        if manifest.get("sectionCount") != len(leaves):
            bad_extract_manifest.append(
                f"manifest sectionCount {manifest.get('sectionCount')} != leaf count {len(leaves)}"
            )
    if bad_extract_manifest:
        errors.append(f"raw extraction manifest is incomplete: {bad_extract_manifest}")

    if errors:
        print(json.dumps({"ok": False, "errors": errors}, ensure_ascii=False, indent=2))
        raise SystemExit(1)

    print(json.dumps({
        "ok": True,
        "leafCount": len(leaves),
        "jsonlRecords": len(records),
        "markdownCards": len(index.get("cards", [])),
        "statusCounts": index.get("statusCounts"),
        "fallbackBoundaryCount": index.get("fallbackBoundaryCount"),
        "reviewedBoundaryExceptionCount": index.get("reviewedBoundaryExceptionCount"),
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
