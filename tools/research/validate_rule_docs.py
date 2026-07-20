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
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
