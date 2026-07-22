#!/usr/bin/env python3
"""Review a batch of strict-unreviewed PDF extraction records.

The review is automatic and conservative.  It verifies source-boundary metadata
only when the current extractor selected a plausible body heading for the same
section and the selected span is not heading-only or appendix-like.  Other
records remain explicitly marked for manual page review.
"""

from __future__ import annotations

import argparse
import json
import re
from datetime import date
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[2]
RAW_MANIFEST = ROOT / "research" / "raw" / "en-bluebook-2013-v3" / "source-extraction-manifest.json"
AUDIT_REPORT = ROOT / "coverage" / "audits" / "pdf-extraction-audit-2026-07-22.json"
AUDIT_ROOT = ROOT / "coverage" / "audits"


def load_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8", newline="\n")


def title_words(text: str) -> list[str]:
    return [
        word
        for word in re.findall(r"[A-Za-z0-9]+", text.casefold())
        if word not in {"and", "or", "of", "the", "a", "an", "to", "for", "in"}
    ]


def selected_candidate(record: dict[str, Any]) -> dict[str, Any] | None:
    for candidate in record.get("candidateHeadings", []):
        if candidate.get("selected"):
            return candidate
    return None


def review_record(strict_item: dict[str, Any], manifest_by_section: dict[str, dict[str, Any]]) -> dict[str, Any]:
    section = strict_item["section"]
    manifest = manifest_by_section.get(section)
    if not manifest:
        return {
            "section": section,
            "reviewStatus": "needs-manual-page-review",
            "reviewReason": "section is absent from current extraction manifest",
            "oldPages": strict_item.get("pdfPages", []),
            "selectedPages": [],
        }
    candidate = selected_candidate(manifest)
    if not candidate:
        return {
            "section": section,
            "title": manifest.get("title"),
            "reviewStatus": "needs-manual-page-review",
            "reviewReason": "current manifest has no selected candidate heading",
            "oldPages": strict_item.get("pdfPages", []),
            "selectedPages": manifest.get("pdfPages", []),
            "candidateCount": len(manifest.get("candidateHeadings", [])),
        }
    line = str(candidate.get("line") or "")
    pages = candidate.get("pages", [])
    title = manifest.get("title") or ""
    words = title_words(title)
    matched_words = sum(1 for word in words[:5] if word in line.casefold())
    heading_only_limit = len(f"{section} {title}") + 40
    risk_flags = set(candidate.get("riskFlags", []))
    ok = (
        line.casefold().startswith(section.casefold())
        and bool(candidate.get("contextOk"))
        and int(candidate.get("titleScore") or 0) > 0
        and matched_words >= min(2, len(words)) if words else True
    )
    ok = (
        ok
        and int(candidate.get("charCount") or 0) > heading_only_limit
        and "appendix-or-prefix-table-region" not in risk_flags
        and pages
    )
    status = "auto-verified" if ok else "needs-manual-page-review"
    reason = (
        "selected candidate is a context-valid body heading with matching section/title and non-heading-only span"
        if ok
        else "selected candidate did not satisfy conservative body-heading checks"
    )
    return {
        "section": section,
        "title": title,
        "reviewStatus": status,
        "reviewReason": reason,
        "oldPages": strict_item.get("pdfPages", []),
        "selectedPages": pages,
        "candidateCount": len(manifest.get("candidateHeadings", [])),
        "selectedHeadingLine": line,
        "selectedCharCount": candidate.get("charCount"),
        "titleScore": candidate.get("titleScore"),
        "contextOk": candidate.get("contextOk"),
        "matchedTitleWords": matched_words,
        "riskFlags": sorted(risk_flags),
    }


def render_markdown(report: dict[str, Any]) -> str:
    rows = []
    for item in report["records"]:
        rows.append(
            "| {section} | {status} | {old} | {new} | {reason} |".format(
                section=item["section"],
                status=item["reviewStatus"],
                old=", ".join(map(str, item.get("oldPages", []))) or "-",
                new=", ".join(map(str, item.get("selectedPages", []))) or "-",
                reason=str(item.get("reviewReason", "")).replace("|", "\\|"),
            )
        )
    return """# PDF extraction review batch {batch}

- Date: {date}
- Requested count: {requested}
- Reviewed records: {count}
- Auto-verified: {auto}
- Needs manual page review: {manual}

| Section | Review status | Old pages | Selected pages | Reason |
|---|---|---|---|---|
{rows}
""".format(
        batch=report["id"],
        date=report["generatedAt"],
        requested=report["requestedCount"],
        count=len(report["records"]),
        auto=report["statusCounts"].get("auto-verified", 0),
        manual=report["statusCounts"].get("needs-manual-page-review", 0),
        rows="\n".join(rows),
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--start", type=int, default=0)
    parser.add_argument("--count", type=int, default=100)
    parser.add_argument("--id", default="pdf-extraction-review-2026-07-22-batch-001")
    args = parser.parse_args()

    audit = load_json(AUDIT_REPORT)
    manifest = load_json(RAW_MANIFEST)
    manifest_by_section = {record["section"]: record for record in manifest.get("records", [])}
    strict_items = audit["strictUnreviewed"][args.start : args.start + args.count]
    records = [review_record(item, manifest_by_section) for item in strict_items]
    status_counts: dict[str, int] = {}
    for record in records:
        status_counts[record["reviewStatus"]] = status_counts.get(record["reviewStatus"], 0) + 1
    report = {
        "schema": "chemsema-nomenclature/pdf-extraction-review-batch/1",
        "id": args.id,
        "generatedAt": date.today().isoformat(),
        "method": "automatic conservative body-heading review against current extractor candidateHeadings",
        "start": args.start,
        "requestedCount": args.count,
        "statusCounts": dict(sorted(status_counts.items())),
        "records": records,
    }
    json_path = AUDIT_ROOT / f"{args.id}.json"
    md_path = AUDIT_ROOT / f"{args.id}.md"
    write_text(json_path, json.dumps(report, ensure_ascii=False, indent=2) + "\n")
    write_text(md_path, render_markdown(report))
    print(json.dumps({"json": str(json_path.relative_to(ROOT)), "statusCounts": report["statusCounts"]}, ensure_ascii=False))


if __name__ == "__main__":
    main()
