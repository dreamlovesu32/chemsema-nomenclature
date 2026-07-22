#!/usr/bin/env python3
"""Extract complete section source caches from the local Blue Book PDF.

The frozen section catalog is table-of-contents based: a TOC leaf such as
``P-66.1.1.1`` may contain many deeper printed subrules that are not catalog
leaves.  This extractor therefore treats TOC leaves as archival containers:
the source span starts at the real body heading for the leaf and ends at the
next catalog heading that is not a descendant of that leaf.

The script writes ignored local research cache files under
``research/raw/en-bluebook-2013-v3``.  Committed rule cards may cite their
hashes and character counts, but should not redistribute the full PDF text.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from pypdf import PdfReader


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_PDF = ROOT / "reference" / "normative" / "en" / "IUPAC_Blue_Book_2013_V3.pdf"
SECTIONS_PATH = ROOT / "coverage" / "blue-book-2013-v3-sections.json"
RAW_ROOT = ROOT / "research" / "raw" / "en-bluebook-2013-v3"

SECTION_ID = re.compile(r"P-\d+(?:\.\d+)*")


@dataclass(frozen=True)
class Line:
    text: str
    page: int
    start: int
    end: int


@dataclass(frozen=True)
class Heading:
    section_id: str
    page: int
    start: int
    end: int
    line: str
    title_score: int
    context_ok: bool


@dataclass(frozen=True)
class SpanCandidate:
    heading: Heading
    start: int
    end: int
    length: int
    pages: tuple[int, ...]
    risk_flags: tuple[str, ...]


def load_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8", newline="\n")


def chapter_dir(section_id: str, chapter: int) -> str:
    if section_id.startswith("A-"):
        return "appendices"
    return f"P-{chapter:02d}"


def sort_key(section_id: str) -> tuple[int, ...]:
    if section_id.startswith("A-"):
        return (10_000, int(section_id.split("-", 1)[1]))
    return tuple(int(part) for part in section_id[2:].split("."))


def is_descendant(candidate: str, ancestor: str) -> bool:
    return candidate.startswith(ancestor + ".")


def ancestors(section_id: str) -> list[str]:
    if not section_id.startswith("P-"):
        return []
    parts = section_id[2:].split(".")
    return ["P-" + ".".join(parts[:index]) for index in range(len(parts) - 1, 0, -1)]


def read_pdf_lines(pdf: Path, first_body_page: int) -> tuple[str, list[Line]]:
    reader = PdfReader(str(pdf))
    parts: list[str] = []
    lines: list[Line] = []
    offset = 0
    for one_based_page in range(first_body_page, len(reader.pages) + 1):
        raw = reader.pages[one_based_page - 1].extract_text() or ""
        raw = raw.replace("\r\n", "\n").replace("\r", "\n")
        page_text = f"[[PDF_PAGE:{one_based_page}]]\n{raw.strip()}\n"
        page_start = offset
        parts.append(page_text)
        cursor = page_start
        for line in page_text.splitlines(keepends=True):
            line_start = cursor
            line_end = cursor + len(line)
            stripped = line.strip()
            if stripped:
                lines.append(Line(stripped, one_based_page, line_start, line_end))
            cursor = line_end
        offset += len(page_text)
    return "".join(parts), lines


def title_words(title: str) -> list[str]:
    words = re.findall(r"[A-Za-z0-9]+", title.casefold())
    return [word for word in words if word not in {"and", "or", "of", "the", "a", "an", "to"}]


def title_match_score(after: str, title: str) -> int:
    haystack = " ".join(re.findall(r"[A-Za-z0-9]+", after.casefold()))
    words = title_words(title)
    if not words:
        return 0
    score = 0
    cursor = 0
    for word in words[:5]:
        found = haystack.find(word, cursor)
        if found < 0:
            break
        score += 1
        cursor = found + len(word)
    return score


def title_starts_immediately(after: str, title: str) -> bool:
    words = title_words(title)
    if not words:
        return False
    stripped = after.lstrip().casefold()
    return stripped.startswith(words[0])


def looks_like_heading_context(full_text: str, start: int) -> bool:
    prefix = full_text[max(0, start - 80) : start]
    stripped = prefix.rstrip()
    if not stripped:
        return True
    if stripped.endswith("[[PDF_PAGE:"):
        return True
    previous = stripped[-1]
    if previous in ".:;)]}\n":
        return True
    words = re.findall(r"[A-Za-z]+", stripped)
    if words and words[-1].isupper() and len(words[-1]) > 1:
        return True
    return False


def collect_headings(full_text: str, lines: list[Line], catalog_titles: dict[str, str]) -> list[Heading]:
    catalog_ids = set(catalog_titles)
    page_by_offset = [(line.start, line.end, line.page) for line in lines]

    def page_for(offset: int) -> int:
        # The number of non-empty lines is small enough for a linear probe at extraction time.
        for start, end, page in page_by_offset:
            if start <= offset < end:
                return page
        return lines[-1].page if lines else 0

    headings: list[Heading] = []
    for match in SECTION_ID.finditer(full_text):
        sid = match.group(0)
        if sid not in catalog_ids:
            continue
        context_ok = looks_like_heading_context(full_text, match.start())
        # Avoid matching the parent id inside a deeper printed subsection, e.g. do not treat
        # P-66.1.1.1.1 as a P-66.1.1.1 heading.
        following = full_text[match.end() : match.end() + 1]
        if following and following[0] in ".0123456789":
            continue
        after = full_text[match.end() : match.end() + 260]
        score = title_match_score(after, catalog_titles[sid])
        if score > 0 and title_starts_immediately(after, catalog_titles[sid]):
            context_ok = True
        # Most true headings are followed by the title.  A few chapter outline entries also match,
        # but the longest-span selector below rejects those local-TOC candidates.
        page = page_for(match.start())
        line_end = full_text.find("\n", match.start(), match.start() + 500)
        if line_end < 0:
            line_end = min(len(full_text), match.start() + 240)
        headings.append(
            Heading(
                sid,
                page,
                match.start(),
                line_end,
                full_text[match.start() : line_end].strip()[:240],
                score,
                context_ok,
            )
        )
    headings.sort(key=lambda heading: heading.start)
    return headings


def next_boundary(headings: list[Heading], start_index: int, section_id: str, text_len: int) -> int:
    start = headings[start_index].start
    for heading in headings[start_index + 1 :]:
        if heading.start <= start:
            continue
        if heading.section_id == section_id or is_descendant(heading.section_id, section_id):
            continue
        if not heading.context_ok:
            continue
        return heading.start
    return text_len


def candidate_risk_flags(heading: Heading, pages: list[int], length: int) -> tuple[str, ...]:
    flags: list[str] = []
    if not heading.context_ok:
        flags.append("context-fallback")
    if heading.title_score <= 0:
        flags.append("heading-id-fallback")
    if pages and min(pages) >= 1070:
        flags.append("appendix-or-prefix-table-region")
    if length <= 0:
        flags.append("empty-span")
    return tuple(flags)


def section_span_candidates(
    section_id: str,
    headings: list[Heading],
    lines: list[Line],
    full_text_len: int,
) -> list[SpanCandidate]:
    all_candidates = [index for index, heading in enumerate(headings) if heading.section_id == section_id]
    candidates: list[SpanCandidate] = []
    for index in all_candidates:
        start = headings[index].start
        end = next_boundary(headings, index, section_id, full_text_len)
        length = max(0, end - start)
        pages = page_span(lines, start, end) if end > start else []
        candidates.append(
            SpanCandidate(
                heading=headings[index],
                start=start,
                end=end,
                length=length,
                pages=tuple(pages),
                risk_flags=candidate_risk_flags(headings[index], pages, length),
            )
        )
    return candidates


def choose_section_span(
    section_id: str,
    headings: list[Heading],
    lines: list[Line],
    full_text_len: int,
) -> tuple[Heading | None, int, int, str, list[SpanCandidate]]:
    candidates = section_span_candidates(section_id, headings, lines, full_text_len)
    if not candidates:
        return None, 0, 0, "missing-heading", []

    def score(candidate: SpanCandidate) -> tuple[int, int, int, int]:
        appendix_penalty = 1 if "appendix-or-prefix-table-region" in candidate.risk_flags else 0
        title_score = candidate.heading.title_score
        context_score = 1 if candidate.heading.context_ok else 0
        # This is only a machine recommendation.  Multiple candidates still become an
        # ambiguous extraction that must be reviewed before implementation.
        return (-appendix_penalty, context_score, title_score, candidate.length)

    selected = sorted(candidates, key=score, reverse=True)[0]
    heading = selected.heading
    start = selected.start
    end = selected.end
    length = selected.length
    index = headings.index(heading)
    confidence = "heading-match" if headings[index].title_score > 0 else "heading-id-fallback"
    if not headings[index].context_ok:
        confidence += ";context-fallback"
    if length <= 0:
        confidence = "empty-heading-span"
    if len(candidates) > 1:
        confidence += f";ambiguous-heading-candidates={len(candidates)}"
    return headings[index], start, end, confidence, candidates


def page_span(lines: list[Line], start: int, end: int) -> list[int]:
    pages = sorted({line.page for line in lines if line.end > start and line.start < end})
    return pages


def extract_fenced_text(source_md: str) -> str:
    if "```text" not in source_md:
        return ""
    body = source_md.split("```text", 1)[1]
    body = body.split("\n", 1)[1] if "\n" in body else body
    return body.rsplit("```", 1)[0].strip() if "```" in body else body.strip()


def appendix_spans(full_text: str) -> dict[str, tuple[int, int, str]]:
    patterns = {
        "A-1": re.compile(r"Appendix\s+1\b", re.IGNORECASE),
        "A-2": re.compile(r"Appendix\s+2\b", re.IGNORECASE),
        "A-3": re.compile(r"Appendix\s+3\.?\s+STRUCTURES", re.IGNORECASE),
    }
    starts: dict[str, int] = {}
    for sid, pattern in patterns.items():
        matches = list(pattern.finditer(full_text))
        # Appendix labels occur in the front matter as well; the real appendices are near the end.
        late = [m.start() for m in matches if m.start() > len(full_text) * 0.75]
        if late:
            starts[sid] = late[0]
    ordered = sorted(starts.items(), key=lambda item: item[1])
    spans: dict[str, tuple[int, int, str]] = {}
    for index, (sid, start) in enumerate(ordered):
        end = ordered[index + 1][1] if index + 1 < len(ordered) else len(full_text)
        spans[sid] = (start, end, "appendix-heading-match")
    return spans


def render_source(
    section: dict[str, Any],
    pages: list[int],
    body: str,
    confidence: str,
    review_status: str,
    candidates: list[dict[str, Any]],
) -> str:
    sid = section["id"]
    title = section["title"]
    digest = hashlib.sha256(body.encode("utf-8")).hexdigest()
    page_text = ", ".join(str(page) for page in pages) or "not recorded"
    return f"""# {sid} {title}

- Source: IUPAC Blue Book 2013 V3
- Local PDF: `reference/normative/en/IUPAC_Blue_Book_2013_V3.pdf`
- Recognition: embedded PDF text, not OCR
- Boundary confidence: {confidence}
- Extraction review status: {review_status}
- PDF pages: {page_text}
- Source text SHA-256: `{digest}`
- Source text characters: {len(body.strip())}
- Status: local research source transcription cache; not committed; requires review before normative implementation use.
- Candidate headings: `{json.dumps(candidates, ensure_ascii=False)}`

```text
{body.strip()}
```
"""


def build(args: argparse.Namespace) -> dict[str, Any]:
    sections_db = load_json(SECTIONS_PATH)
    leaves = [section for section in sections_db["sections"] if section.get("leaf")]
    catalog = [section for section in sections_db["sections"] if section["id"].startswith("P-")]
    catalog_titles = {section["id"]: section["title"] for section in catalog}

    full_text, lines = read_pdf_lines(args.pdf, args.first_body_page)
    headings = collect_headings(full_text, lines, catalog_titles)
    appendices = appendix_spans(full_text)

    records: list[dict[str, Any]] = []
    for section in sorted(leaves, key=lambda item: (int(item.get("chapter", 0)), sort_key(item["id"]))):
        sid = section["id"]
        chapter = int(section.get("chapter", 0))
        if sid.startswith("A-"):
            if sid in appendices:
                start, end, confidence = appendices[sid]
                heading = None
            else:
                start, end, confidence = 0, 0, "missing-appendix-heading"
                heading = None
        else:
            heading, start, end, confidence, span_candidates = choose_section_span(
                sid,
                headings,
                lines,
                len(full_text),
            )
            if heading is None:
                for parent_id in ancestors(sid):
                    if parent_id not in catalog_titles:
                        continue
                    (
                        parent_heading,
                        parent_start,
                        parent_end,
                        parent_confidence,
                        parent_candidates,
                    ) = choose_section_span(
                        parent_id,
                        headings,
                        lines,
                        len(full_text),
                    )
                    if parent_heading is not None and parent_end > parent_start:
                        heading = parent_heading
                        start = parent_start
                        end = parent_end
                        confidence = f"implicit-under-parent:{parent_id};{parent_confidence}"
                        span_candidates = parent_candidates
                        break
        if sid.startswith("A-"):
            span_candidates = []

        body = full_text[start:end].strip() if end > start else ""
        pages = page_span(lines, start, end) if body else []
        candidate_records = [
            {
                "page": candidate.heading.page,
                "pages": list(candidate.pages),
                "charCount": candidate.length,
                "titleScore": candidate.heading.title_score,
                "contextOk": candidate.heading.context_ok,
                "riskFlags": list(candidate.risk_flags),
                "line": candidate.heading.line,
                "selected": candidate.start == start and candidate.end == end,
            }
            for candidate in span_candidates
        ]
        rel = Path(chapter_dir(sid, chapter)) / f"{sid}.source.md"
        out_path = RAW_ROOT / rel

        heading_only_limit = len(f"{sid} {section['title']}") + 40
        status = "complete-candidate"
        if not body:
            status = "missing"
        elif confidence.startswith("implicit-under-parent:"):
            status = "implicit-parent-candidate"
        elif len(candidate_records) > 1:
            status = "ambiguous-heading-candidates"
        elif any("appendix-or-prefix-table-region" in c.get("riskFlags", []) for c in candidate_records):
            status = "suspicious-page-region"
        elif len(body) <= heading_only_limit:
            status = "suspicious-heading-only"
        review_status = {
            "complete-candidate": "raw-auto",
            "implicit-parent-candidate": "raw-suspicious",
            "ambiguous-heading-candidates": "raw-suspicious",
            "suspicious-page-region": "raw-suspicious",
            "suspicious-heading-only": "raw-suspicious",
            "missing": "missing",
        }[status]
        write_text(out_path, render_source(section, pages, body, confidence, review_status, candidate_records))
        records.append(
            {
                "section": sid,
                "title": section["title"],
                "chapter": chapter,
                "path": str(rel).replace("\\", "/"),
                "pdfPages": pages,
                "charCount": len(body),
                "boundaryConfidence": confidence,
                "extractionReviewStatus": review_status,
                "candidateHeadings": candidate_records,
                "status": status,
                "selectedHeadingPage": heading.page if heading else (pages[0] if pages else None),
            }
        )

    by_chapter: dict[str, dict[str, int]] = {}
    for record in records:
        chapter = "appendices" if record["section"].startswith("A-") else f"P-{record['chapter']:02d}"
        stats = by_chapter.setdefault(
            chapter,
            {
                "records": 0,
                "completeCandidate": 0,
                "implicitParentCandidate": 0,
                "ambiguousHeadingCandidates": 0,
                "suspiciousPageRegion": 0,
                "suspiciousHeadingOnly": 0,
                "missing": 0,
            },
        )
        stats["records"] += 1
        if record["status"] == "complete-candidate":
            stats["completeCandidate"] += 1
        elif record["status"] == "implicit-parent-candidate":
            stats["implicitParentCandidate"] += 1
        elif record["status"] == "ambiguous-heading-candidates":
            stats["ambiguousHeadingCandidates"] += 1
        elif record["status"] == "suspicious-page-region":
            stats["suspiciousPageRegion"] += 1
        elif record["status"] == "suspicious-heading-only":
            stats["suspiciousHeadingOnly"] += 1
        elif record["status"] == "missing":
            stats["missing"] += 1

    manifest = {
        "schema": "chemsema-nomenclature/blue-book-source-extract/1",
        "sourcePdf": str(args.pdf.relative_to(ROOT) if args.pdf.is_relative_to(ROOT) else args.pdf),
        "sourceSha256": hashlib.sha256(args.pdf.read_bytes()).hexdigest().upper(),
        "firstBodyPdfPage": args.first_body_page,
        "sectionCount": len(records),
        "statusCounts": {
            status: sum(1 for record in records if record["status"] == status)
            for status in [
                "complete-candidate",
                "implicit-parent-candidate",
                "ambiguous-heading-candidates",
                "suspicious-page-region",
                "suspicious-heading-only",
                "missing",
            ]
        },
        "chapterCounts": by_chapter,
        "records": records,
    }
    write_text(RAW_ROOT / "source-extraction-manifest.json", json.dumps(manifest, ensure_ascii=False, indent=2) + "\n")
    for chapter, stats in by_chapter.items():
        chapter_records = [
            record for record in records
            if ("appendices" if record["section"].startswith("A-") else f"P-{record['chapter']:02d}") == chapter
        ]
        write_text(
            RAW_ROOT / chapter / f"{chapter}.all-leaves.manifest.json",
            json.dumps({"chapter": chapter, **stats, "records": chapter_records}, ensure_ascii=False, indent=2) + "\n",
        )
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--pdf", type=Path, default=DEFAULT_PDF)
    parser.add_argument(
        "--first-body-page",
        type=int,
        default=37,
        help="one-based PDF page where body extraction starts; skips front-matter TOC pages",
    )
    args = parser.parse_args()
    manifest = build(args)
    print(json.dumps({
        "sectionCount": manifest["sectionCount"],
        "statusCounts": manifest["statusCounts"],
        "firstBodyPdfPage": manifest["firstBodyPdfPage"],
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
