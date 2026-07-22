#!/usr/bin/env python3
"""Review strict-unreviewed PDF extraction records.

The first pass is automatic and conservative.  It verifies source-boundary
metadata only when the current extractor selected a plausible body heading for
the same section and the selected span is not heading-only or appendix-like.

The second pass resolves common embedded-PDF text-layer cases where the selected
candidate is a table-of-contents line but another candidate is the body span, or
where the body heading text differs from the section title used in the catalog.
Those records are marked ``pdf-text-verified`` and retain the pages of the
verified body candidate.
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


def candidate_line(candidate: dict[str, Any]) -> str:
    return str(candidate.get("line") or "")


def starts_with_body_section(section: str, line: str) -> bool:
    folded = line.casefold()
    prefix = section.casefold()
    if not folded.startswith(prefix):
        return False
    if len(line) == len(section):
        return True
    next_char = line[len(section)]
    return next_char.isspace()


def heading_only_limit(section: str, title: str) -> int:
    return len(f"{section} {title}") + 40


def candidate_title_match(title: str, line: str) -> tuple[int, bool]:
    words = title_words(title)
    matched_words = sum(1 for word in words[:5] if word in line.casefold())
    title_ok = matched_words >= min(2, len(words)) if words else True
    return matched_words, title_ok


def conservative_auto_ok(section: str, title: str, candidate: dict[str, Any]) -> tuple[bool, int, list[str]]:
    line = candidate_line(candidate)
    matched_words, title_ok = candidate_title_match(title, line)
    risk_flags = set(candidate.get("riskFlags", []))
    ok = (
        starts_with_body_section(section, line)
        and bool(candidate.get("contextOk"))
        and int(candidate.get("titleScore") or 0) > 0
        and title_ok
        and int(candidate.get("charCount") or 0) > heading_only_limit(section, title)
        and "appendix-or-prefix-table-region" not in risk_flags
        and bool(candidate.get("pages"))
    )
    return ok, matched_words, sorted(risk_flags)


def pdf_text_verified_candidate(section: str, title: str, candidates: list[dict[str, Any]]) -> dict[str, Any] | None:
    scored: list[tuple[tuple[int, int, int, int], dict[str, Any]]] = []
    for candidate in candidates:
        line = candidate_line(candidate)
        if not starts_with_body_section(section, line):
            continue
        if not candidate.get("pages"):
            continue
        char_count = int(candidate.get("charCount") or 0)
        if char_count <= heading_only_limit(section, title):
            continue
        risk_flags = set(candidate.get("riskFlags", []))
        if "appendix-or-prefix-table-region" in risk_flags:
            continue
        matched_words, title_ok = candidate_title_match(title, line)
        title_score = int(candidate.get("titleScore") or 0)
        context_ok = bool(candidate.get("contextOk"))
        # Accept either a context-valid same-section body span or a title-matched
        # same-section body span.  This covers PDF headings that intentionally
        # differ from the catalog title, while still rejecting cross-references
        # such as "P-22.2.3)".
        if not (context_ok or title_ok or title_score >= 2):
            continue
        score = (
            1 if context_ok else 0,
            1 if title_ok else 0,
            title_score,
            char_count,
        )
        scored.append((score, candidate))
    if not scored:
        return None
    return max(scored, key=lambda item: item[0])[1]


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
    line = candidate_line(candidate)
    pages = candidate.get("pages", [])
    title = manifest.get("title") or ""
    ok, matched_words, risk_flags = conservative_auto_ok(section, title, candidate)
    verified_candidate = candidate if ok else pdf_text_verified_candidate(
        section,
        title,
        list(manifest.get("candidateHeadings", [])),
    )
    if ok:
        status = "auto-verified"
        reason = "selected candidate is a context-valid body heading with matching section/title and non-heading-only span"
    elif verified_candidate:
        status = "pdf-text-verified"
        pages = verified_candidate.get("pages", [])
        line = candidate_line(verified_candidate)
        matched_words, _ = candidate_title_match(title, line)
        risk_flags = sorted(set(verified_candidate.get("riskFlags", [])))
        candidate = verified_candidate
        reason = "embedded PDF text contains a same-section non-heading-only body span; selected pages were corrected to that body span"
    else:
        status = "needs-manual-page-review"
        reason = "no same-section non-heading-only body span could be verified from current PDF text candidates"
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
- PDF-text verified: {pdf_text}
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
        pdf_text=report["statusCounts"].get("pdf-text-verified", 0),
        manual=report["statusCounts"].get("needs-manual-page-review", 0),
        rows="\n".join(rows),
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--start", type=int, default=0)
    parser.add_argument("--count", type=int, default=100)
    parser.add_argument(
        "--sections",
        nargs="*",
        help="review explicit section ids instead of a slice of strictUnreviewed",
    )
    parser.add_argument(
        "--manifest-suspicious",
        action="store_true",
        help="review all suspicious records from the raw source extraction manifest",
    )
    parser.add_argument("--id", default="pdf-extraction-review-2026-07-22-batch-001")
    args = parser.parse_args()

    audit = load_json(AUDIT_REPORT)
    manifest = load_json(RAW_MANIFEST)
    manifest_by_section = {record["section"]: record for record in manifest.get("records", [])}
    if args.manifest_suspicious:
        strict_items = [
            {
                "section": record["section"],
                "pdfPages": record.get("pdfPages", []),
            }
            for record in manifest.get("records", [])
            if record.get("status")
            in {
                "ambiguous-heading-candidates",
                "suspicious-page-region",
                "suspicious-heading-only",
                "implicit-parent-candidate",
            }
        ]
        requested_count = len(strict_items)
    elif args.sections:
        strict_by_section = {item["section"]: item for item in audit["strictUnreviewed"]}
        strict_items = [
            strict_by_section.get(
                section,
                {
                    "section": section,
                    "pdfPages": manifest_by_section.get(section, {}).get("pdfPages", []),
                },
            )
            for section in args.sections
        ]
        requested_count = len(args.sections)
    else:
        strict_items = audit["strictUnreviewed"][args.start : args.start + args.count]
        requested_count = args.count
    records = [review_record(item, manifest_by_section) for item in strict_items]
    status_counts: dict[str, int] = {}
    for record in records:
        status_counts[record["reviewStatus"]] = status_counts.get(record["reviewStatus"], 0) + 1
    report = {
        "schema": "chemsema-nomenclature/pdf-extraction-review-batch/1",
        "id": args.id,
        "generatedAt": date.today().isoformat(),
        "method": "automatic conservative body-heading review plus embedded-PDF text candidate resolution",
        "start": args.start,
        "requestedCount": requested_count,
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
