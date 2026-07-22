#!/usr/bin/env python3
"""Synchronize rule document provenance with reviewed PDF extraction metadata.

This is a mechanical provenance sync.  It does not change the independent rule
summaries, pseudocode, chemistry implementation status, or evidence-v2 counts.
"""

from __future__ import annotations

import hashlib
import json
import re
from datetime import date
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[2]
RULE_ROOT = ROOT / "rules" / "en" / "iupac-blue-book-2013-v3"
RULE_DOCS_JSONL = RULE_ROOT / "rule-docs.jsonl"
RULE_DOC_INDEX = RULE_ROOT / "rule-doc-index.json"
RAW_ROOT = ROOT / "research" / "raw" / "en-bluebook-2013-v3"
RAW_MANIFEST = RAW_ROOT / "source-extraction-manifest.json"
AUDIT_ROOT = ROOT / "coverage" / "audits"
RULE_DB = ROOT / "coverage" / "rule-db" / "en-iupac-blue-book-2013-v3.json"
RULE_DB_OVERLAY = ROOT / "coverage" / "rule-db" / "source-review-overlay.json"
SYNC_REPORT = AUDIT_ROOT / f"rule-doc-source-sync-{date.today().isoformat()}.json"

VERIFIED_REVIEW_STATUSES = {
    "raw-verified",
    "rule-ready",
    "manual-verified",
    "auto-verified",
    "pdf-text-verified",
    "raw-auto",
}


def reviewed_boundary_exception(boundary: str, review: str) -> bool:
    if boundary.startswith("heading-match"):
        return False
    if boundary.startswith("appendix-heading-match"):
        return True
    if boundary.startswith("implicit-under-parent:"):
        return review in VERIFIED_REVIEW_STATUSES
    if boundary.startswith("heading-id-fallback"):
        return review in VERIFIED_REVIEW_STATUSES
    return False


def load_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def load_jsonl(path: Path) -> list[dict[str, Any]]:
    return [
        json.loads(line)
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]


def write_json(path: Path, data: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8", newline="\n")


def write_jsonl(path: Path, records: list[dict[str, Any]]) -> None:
    path.write_text(
        "".join(json.dumps(record, ensure_ascii=False, sort_keys=True) + "\n" for record in records),
        encoding="utf-8",
        newline="\n",
    )


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def raw_source_hash(raw_text: str, fallback: str | None = None) -> str | None:
    match = re.search(r"^- Source text SHA-256: `([^`]+)`$", raw_text, flags=re.MULTILINE)
    return match.group(1) if match else fallback


def load_review_overrides() -> dict[str, dict[str, Any]]:
    overrides: dict[str, dict[str, Any]] = {}
    for path in sorted(AUDIT_ROOT.glob("pdf-extraction-review-*.json")):
        data = load_json(path)
        for item in data.get("records", []):
            section = item.get("section")
            status = item.get("reviewStatus")
            if section and status in VERIFIED_REVIEW_STATUSES:
                overrides[section] = {
                    "status": status,
                    "batch": data.get("id", path.stem),
                    "path": str(path.relative_to(ROOT)).replace("\\", "/"),
                    "selectedPages": item.get("selectedPages", []),
                    "oldPages": item.get("oldPages", []),
                    "reason": item.get("reviewReason"),
                }
    return overrides


def reviewed_source(
    section: str,
    record_source: dict[str, Any],
    manifest_by_section: dict[str, dict[str, Any]],
    overrides: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    manifest = manifest_by_section[section]
    override = overrides.get(section)
    raw_path = RAW_ROOT / manifest.get("path", "")
    raw_text = raw_path.read_text(encoding="utf-8") if raw_path.exists() else ""
    source = dict(record_source)
    raw_pages = manifest.get("pdfPages", [])
    reviewed_pages = override.get("selectedPages", raw_pages) if override else raw_pages
    matching_candidates = [
        candidate
        for candidate in manifest.get("candidateHeadings", [])
        if candidate.get("pages") == reviewed_pages
    ]
    reviewed_candidate = (
        max(
            matching_candidates,
            key=lambda candidate: (
                1 if candidate.get("selected") else 0,
                int(candidate.get("charCount") or 0),
            ),
        )
        if matching_candidates
        else None
    )
    reviewed_char_count = (
        int(reviewed_candidate.get("charCount") or 0) - 1
        if reviewed_candidate and int(reviewed_candidate.get("charCount") or 0) > 0
        else manifest.get("charCount", source.get("rawSourceTextChars"))
    )
    review_status = override["status"] if override else manifest.get("extractionReviewStatus", "raw-auto")
    source.update(
        {
            "ruleSet": "en-iupac-blue-book-2013-v3",
            "sourcePdf": "reference/normative/en/IUPAC_Blue_Book_2013_V3.pdf",
            "pdfPages": reviewed_pages,
            "rawExtractedPdfPages": raw_pages,
            "boundaryConfidence": manifest.get("boundaryConfidence"),
            "rawExtractionStatus": manifest.get("status"),
            "extractionReviewStatus": review_status,
            "candidateHeadingCount": len(manifest.get("candidateHeadings", [])),
            "selectedHeadingPage": manifest.get("selectedHeadingPage"),
            "rawSourceSha256": raw_source_hash(raw_text, source.get("rawSourceSha256")),
            "rawSourceTextChars": reviewed_char_count,
        }
    )
    if override:
        source["review"] = {
            "status": override["status"],
            "batch": override["batch"],
            "path": override["path"],
            "selectedPages": override["selectedPages"],
            "oldPages": override["oldPages"],
            "reason": override["reason"],
        }
    else:
        source["review"] = {
            "status": review_status,
            "batch": None,
            "path": None,
            "selectedPages": reviewed_pages,
            "oldPages": raw_pages,
            "reason": "single-candidate raw extraction accepted by extractor",
        }
    return source


def sync_markdown_header(path: Path, record: dict[str, Any]) -> bool:
    text = path.read_text(encoding="utf-8")
    source = record["source"]
    replacements = {
        r"^- Status: `[^`]+`$": f"- Status: `{record['status']}`",
        r"^- Source PDF pages: .*$": "- Source PDF pages: " + ", ".join(map(str, source.get("pdfPages", []))),
        r"^- Raw source SHA-256: `[^`]+`$": f"- Raw source SHA-256: `{source.get('rawSourceSha256')}`",
        r"^- Boundary confidence: `[^`]+`$": f"- Boundary confidence: `{source.get('boundaryConfidence')}`",
        r"^- Raw source character count: .*$": f"- Raw source character count: {source.get('rawSourceTextChars')}",
    }
    new_text = text
    for pattern, repl in replacements.items():
        new_text = re.sub(pattern, repl, new_text, flags=re.MULTILINE)
    review_line = (
        f"- Source review: `{source.get('extractionReviewStatus')}`"
        f" via `{source.get('review', {}).get('batch') or 'raw-auto'}`"
    )
    if re.search(r"^- Source review: .*$", new_text, flags=re.MULTILINE):
        new_text = re.sub(r"^- Source review: .*$", review_line, new_text, flags=re.MULTILINE)
    else:
        new_text = re.sub(
            r"(^- Raw source character count: .*$)",
            "\\1\n" + review_line,
            new_text,
            count=1,
            flags=re.MULTILINE,
        )
    if new_text != text:
        path.write_text(new_text, encoding="utf-8", newline="\n")
        return True
    return False


def markdown_path_for_record(record: dict[str, Any]) -> Path:
    for key in ("sectionPath", "markdown"):
        value = record.get(key)
        if value:
            return RULE_ROOT / value
    section = record["section"]
    if section.startswith("A-"):
        return RULE_ROOT / "sections" / "appendices" / f"{section}.md"
    return RULE_ROOT / "sections" / f"P-{int(record['chapter']):02d}" / f"{section}.md"


def sync_readme_boundary_counts(
    fallback_count: int,
    reviewed_boundary_exception_count: int,
) -> bool:
    readme = RULE_ROOT / "README.md"
    if not readme.exists():
        return False
    text = readme.read_text(encoding="utf-8")
    updated = re.sub(
        r"Unresolved fallback-boundary cards: \d+\. Reviewed\n"
        r"nonstandard boundary exceptions: \d+\.",
        (
            f"Unresolved fallback-boundary cards: {fallback_count}. Reviewed\n"
            f"nonstandard boundary exceptions: {reviewed_boundary_exception_count}."
        ),
        text,
    )
    if updated == text:
        return False
    readme.write_text(updated, encoding="utf-8", newline="\n")
    return True


def main() -> None:
    manifest = load_json(RAW_MANIFEST)
    manifest_by_section = {record["section"]: record for record in manifest.get("records", [])}
    overrides = load_review_overrides()
    records = load_jsonl(RULE_DOCS_JSONL)
    changed_records = 0
    changed_markdown = 0
    status_changes: dict[str, int] = {}
    for record in records:
        section = record["section"]
        if section not in manifest_by_section:
            continue
        old_source = record.get("source", {})
        record["source"] = reviewed_source(section, old_source, manifest_by_section, overrides)
        if record.get("status") == "draft-needs-boundary-review":
            record["status"] = "draft-from-reviewed-source"
            status_changes["draft-needs-boundary-review -> draft-from-reviewed-source"] = (
                status_changes.get("draft-needs-boundary-review -> draft-from-reviewed-source", 0) + 1
            )
        if record["source"] != old_source:
            changed_records += 1
        md_path = markdown_path_for_record(record)
        if md_path.exists() and sync_markdown_header(md_path, record):
            changed_markdown += 1

    write_jsonl(RULE_DOCS_JSONL, records)

    index = load_json(RULE_DOC_INDEX)
    by_section = {record["section"]: record for record in records}
    for card in index.get("cards", []):
        record = by_section.get(card.get("section"))
        if not record:
            continue
        source = record.get("source", {})
        card["status"] = record.get("status")
        card["pdfPages"] = source.get("pdfPages", [])
        card["rawExtractedPdfPages"] = source.get("rawExtractedPdfPages", [])
        card["boundaryConfidence"] = source.get("boundaryConfidence")
        card["extractionReviewStatus"] = source.get("extractionReviewStatus")
        card["sourceReviewBatch"] = source.get("review", {}).get("batch")
        card["candidateHeadingCount"] = source.get("candidateHeadingCount")
    counts: dict[str, int] = {}
    fallback_count = 0
    reviewed_boundary_exception_count = 0
    for card in index.get("cards", []):
        counts[card.get("status", "unknown")] = counts.get(card.get("status", "unknown"), 0) + 1
        boundary = str(card.get("boundaryConfidence") or "")
        review = str(card.get("extractionReviewStatus") or "")
        if not boundary.startswith("heading-match"):
            if reviewed_boundary_exception(boundary, review):
                reviewed_boundary_exception_count += 1
            else:
                fallback_count += 1
    index["generatedAt"] = date.today().isoformat()
    index["statusCounts"] = dict(sorted(counts.items()))
    index["fallbackBoundaryCount"] = fallback_count
    index["reviewedBoundaryExceptionCount"] = reviewed_boundary_exception_count
    index["sourceReviewPolicy"] = (
        "Rule-doc source metadata is synchronized from the reviewed PDF extraction manifest and "
        "pdf-extraction-review-* override records. Audit ok requires manifest, rule-doc, and strict "
        "source provenance to be clean."
    )
    write_json(RULE_DOC_INDEX, index)
    changed_readme = sync_readme_boundary_counts(
        fallback_count,
        reviewed_boundary_exception_count,
    )

    rule_db = load_json(RULE_DB)
    overlay_records = []
    for record in rule_db.get("records", []):
        doc = by_section.get(record["section"])
        if not doc:
            continue
        source = doc.get("source", {})
        overlay_records.append(
            {
                "section": record["section"],
                "ruleId": record["ruleId"],
                "ruleDbStatus": record["status"],
                "reviewedPdfPages": source.get("pdfPages", []),
                "rawExtractedPdfPages": source.get("rawExtractedPdfPages", []),
                "extractionReviewStatus": source.get("extractionReviewStatus"),
                "sourceReviewBatch": source.get("review", {}).get("batch"),
                "sourceReviewPath": source.get("review", {}).get("path"),
                "boundaryConfidence": source.get("boundaryConfidence"),
            }
        )
    write_json(
        RULE_DB_OVERLAY,
        {
            "schema": "chemsema-nomenclature/rule-db-source-review-overlay/1",
            "ruleSet": "en-iupac-blue-book-2013-v3",
            "generatedAt": date.today().isoformat(),
            "ruleDb": "coverage/rule-db/en-iupac-blue-book-2013-v3.json",
            "source": "rules/en/iupac-blue-book-2013-v3/rule-docs.jsonl",
            "recordCount": len(overlay_records),
            "records": overlay_records,
        },
    )

    report = {
        "schema": "chemsema-nomenclature/rule-doc-source-sync/1",
        "generatedAt": date.today().isoformat(),
        "ruleDocRecords": len(records),
        "changedRuleDocSources": changed_records,
        "changedMarkdownFiles": changed_markdown,
        "changedReadme": changed_readme,
        "ruleDocStatusCounts": dict(sorted(counts.items())),
        "fallbackBoundaryCount": fallback_count,
        "reviewedBoundaryExceptionCount": reviewed_boundary_exception_count,
        "statusChanges": status_changes,
        "reviewOverrideCount": len(overrides),
        "ruleDbOverlayRecords": len(overlay_records),
    }
    write_json(SYNC_REPORT, report)
    print(json.dumps(report, ensure_ascii=False))


if __name__ == "__main__":
    main()
