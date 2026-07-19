"""Extract the frozen Blue Book table of contents into a reproducible section catalog.

This is a research-time adapter only. It is not a runtime dependency of the Rust engine.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
from pathlib import Path

from pypdf import PdfReader


SECTION = re.compile(r"P-\d+(?:\.\d+)*")


def chapter(section_id: str) -> int:
    major = int(section_id[2:].split(".", 1)[0])
    if major >= 100:
        return 10
    if major >= 10:
        return major // 10
    return major


def normalize_title(value: str) -> str:
    value = re.sub(r"\s+", " ", value).strip(" .")
    return value.split(" References Appendix 1", 1)[0]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("pdf", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()

    reader = PdfReader(args.pdf)
    titles: dict[str, str] = {}
    # PDF pages 2-36 contain the complete printed table of contents in this frozen V3 file.
    for pdf_page in range(2, 37):
        text = re.sub(r"\s+", " ", reader.pages[pdf_page - 1].extract_text() or "")
        matches = list(SECTION.finditer(text))
        for index, match in enumerate(matches):
            section_id = match.group(0)
            end = matches[index + 1].start() if index + 1 < len(matches) else len(text)
            title = normalize_title(text[match.end() : end])
            if title and section_id not in titles:
                titles[section_id] = title

    section_ids = set(titles)
    records = []
    for section_id in sorted(
        section_ids, key=lambda value: [int(part) for part in value[2:].split(".")]
    ):
        # P-1 through P-9 are chapter markers. P-10 is also the real Introduction section of
        # chapter P-1; the later chapter-P-10 heading reuses that printed token and is deduplicated.
        is_chapter_marker = section_id in {f"P-{number}" for number in range(1, 10)}
        leaf = not is_chapter_marker and not any(
            other.startswith(section_id + ".") for other in section_ids
        )
        records.append(
            {
                "id": section_id,
                "title": titles[section_id],
                "chapter": chapter(section_id),
                "leaf": leaf,
            }
        )

    records.extend(
        [
            {
                "id": "A-1",
                "title": "Seniority list of elements and a terms used in skeletal replacement nomenclature",
                "chapter": 0,
                "leaf": True,
            },
            {
                "id": "A-2",
                "title": "Detachable prefixes",
                "chapter": 0,
                "leaf": True,
            },
            {
                "id": "A-3",
                "title": "Structures for alkaloids, steroids, terpenoids, and related parent structures",
                "chapter": 0,
                "leaf": True,
            },
        ]
    )

    digest = hashlib.sha256(args.pdf.read_bytes()).hexdigest().upper()
    leaf_counts = {
        str(number): sum(
            record["leaf"] and record["chapter"] == number for record in records
        )
        for number in range(1, 11)
    }
    output = {
        "schema": "chemsema-nomenclature/normative-section-catalog/1",
        "source": "IUPAC Blue Book 2013 V3",
        "sourceSha256": digest,
        "tocPdfPages": [2, 36],
        "denominatorPolicy": "leaf table-of-contents sections; normative paragraphs are tracked as child rules",
        "sectionCount": len(records),
        "leafSectionCount": sum(record["leaf"] for record in records),
        "leafCountsByChapter": leaf_counts,
        "appendixLeafCount": 3,
        "sections": records,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(output, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
