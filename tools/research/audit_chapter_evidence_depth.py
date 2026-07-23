#!/usr/bin/env python3
"""Audit per-leaf evidence depth for a Blue Book chapter.

This is stricter than the evidence-v2 denominator: it checks whether each
covered leaf's cited test body also asserts the rule database registration and
public graph/name invariants used by the later P-6/P-9 completion standard.
"""

from __future__ import annotations

import argparse
import json
import re
from dataclasses import dataclass, asdict
from datetime import date
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[2]


@dataclass
class LeafAudit:
    section: str
    title: str
    evidence_files: list[str]
    source_pdf_pages: list[int]
    implementations: list[str]
    public_entry_points: list[str]
    tests: list[str]
    positive_cases: int
    negative_cases: int
    boundary_cases: int
    asserts_rule_database: bool
    asserts_public_graph_invariants: bool
    missing_implementation_mentions: list[str]
    status: str
    findings: list[str]


def load_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def evidence_records() -> list[tuple[dict[str, Any], str]]:
    ledger = load_json(ROOT / "coverage" / "blue-book-2013-v3-evidence-v2.json")
    records: list[tuple[dict[str, Any], str]] = []
    for record in ledger.get("records", []):
        records.append((record, "<inline>"))
    for rel in ledger.get("recordFiles", []):
        data = load_json(ROOT / "coverage" / rel)
        batch_records = data.get("records", data) if isinstance(data, dict) else data
        for record in batch_records:
            records.append((record, rel))
    return records


def record_sections(record: dict[str, Any]) -> set[str]:
    sections: set[str] = set()
    record_id = record.get("id")
    if isinstance(record_id, str) and record_id.startswith("P-"):
        sections.add(record_id)
    for key in (
        "section",
        "sectionId",
        "sections",
        "sectionIds",
        "sourceSections",
        "implementedSections",
        "coveredSections",
    ):
        value = record.get(key)
        if isinstance(value, str) and value.startswith("P-"):
            sections.add(value)
        elif isinstance(value, list):
            sections.update(v for v in value if isinstance(v, str) and v.startswith("P-"))
    return sections


def record_implementations(record: dict[str, Any]) -> list[str]:
    impls: list[str] = []
    for key in ("implementationSymbols", "implementationRefs", "implementations", "implementation"):
        value = record.get(key)
        if isinstance(value, str):
            impls.append(value)
        elif isinstance(value, list):
            impls.extend(str(v) for v in value)
    for proposition in record.get("propositions", []):
        value = proposition.get("implementation") if isinstance(proposition, dict) else None
        if isinstance(value, str):
            impls.append(value)
        elif isinstance(value, list):
            impls.extend(str(v) for v in value)
    return sorted(set(impls))


def count_cases(record: dict[str, Any], key: str) -> int:
    value = record.get(key)
    if isinstance(value, list):
        return len(value)
    return 1 if value else 0


def function_bodies(path: Path) -> dict[str, str]:
    if not path.exists():
        return {}
    text = path.read_text(encoding="utf-8")
    bodies: dict[str, str] = {}
    for match in re.finditer(r"fn\s+([A-Za-z_][A-Za-z0-9_]*)\s*\([^)]*\)\s*\{", text):
        name = match.group(1)
        i = match.end() - 1
        depth = 0
        while i < len(text):
            if text[i] == "{":
                depth += 1
            elif text[i] == "}":
                depth -= 1
                if depth == 0:
                    bodies[name] = text[match.start() : i + 1]
                    break
            i += 1
    return bodies


def expand_called_helpers(body: str, helpers: dict[str, str], depth: int = 2) -> str:
    expanded = body
    seen: set[str] = set()
    frontier = {m.group(1) for m in re.finditer(r"\b([A-Za-z_][A-Za-z0-9_]*)\s*\(", body)}
    for _ in range(depth):
        next_frontier: set[str] = set()
        for name in sorted(frontier):
            if name in seen or name not in helpers:
                continue
            seen.add(name)
            helper = helpers[name]
            expanded += "\n" + helper
            next_frontier.update(
                m.group(1) for m in re.finditer(r"\b([A-Za-z_][A-Za-z0-9_]*)\s*\(", helper)
            )
        frontier = next_frontier
    return expanded


def test_body(test_ref: str) -> tuple[str, str]:
    if "::" not in test_ref:
        return "", ""
    file_part, fn_name = test_ref.split("::", 1)
    path = ROOT / file_part
    if not path.exists():
        return "", ""
    helpers = function_bodies(path)
    body = helpers.get(fn_name, "")
    return body, expand_called_helpers(body, helpers)


def is_type_or_trait_symbol(symbol: str) -> bool:
    return bool(symbol and symbol[0].isupper())


def audit_chapter(chapter: int) -> list[LeafAudit]:
    sections_data = load_json(ROOT / "coverage" / "blue-book-2013-v3-sections.json")
    sections = sections_data.get("sections", sections_data)
    leaves = [
        s
        for s in sections
        if s.get("chapter") == chapter and s.get("leaf") and str(s.get("id", "")).startswith("P-")
    ]
    records = evidence_records()
    by_section: dict[str, list[tuple[dict[str, Any], str]]] = {}
    for record, rel in records:
        for section in record_sections(record):
            by_section.setdefault(section, []).append((record, rel))

    audits: list[LeafAudit] = []
    for leaf in leaves:
        section = leaf["id"]
        matched = by_section.get(section, [])
        evidence_files: set[str] = set()
        pages: set[int] = set()
        impls: set[str] = set()
        public: set[str] = set()
        tests: set[str] = set()
        positive = negative = boundary = 0
        for record, rel in matched:
            evidence_files.add(rel)
            pages.update(int(p) for p in record.get("sourcePdfPages", []) if isinstance(p, int))
            impls.update(record_implementations(record))
            public.update(str(v) for v in record.get("publicEntryPoints", []) if isinstance(v, str))
            tests.update(str(v) for v in record.get("tests", []) if isinstance(v, str))
            positive += count_cases(record, "positiveCases")
            negative += count_cases(record, "negativeCases")
            boundary += count_cases(record, "boundaryCases")

        direct_bodies: list[str] = []
        expanded_bodies: list[str] = []
        for test in sorted(tests):
            direct, expanded = test_body(test)
            direct_bodies.append(direct)
            expanded_bodies.append(expanded)
        bodies = "\n".join(direct_bodies)
        expanded = "\n".join(expanded_bodies)
        section_roundtrip = re.search(
            rf"assert_public_roundtrip\s*\(\s*{re.escape(json.dumps(section))}",
            bodies,
        ) is not None
        section_bound_helper = re.search(
            rf"\b[A-Za-z_][A-Za-z0-9_]*\b\s*\(\s*{re.escape(json.dumps(section))}",
            bodies,
        ) is not None
        asserts_db = (
            f'assert_verified("{section}")' in expanded
            or f'verified("{section}"' in expanded
            or section_roundtrip
            or (
                section_bound_helper
                and (
                    "assert_verified(section)" in expanded
                    or "verified(section" in expanded
                    or "assert_eq!(record.source_section, section)" in expanded
                    or "find(|rule| rule.source_section == section)" in expanded
                )
            )
        )
        has_top_level_public_roundtrip = "structure_to_name(" in expanded and "name_to_structure(" in expanded
        has_typed_name_roundtrip = bool(
            re.search(r"\.(?:render|parse)\b|::(?:render|parse)\b|name_[A-Za-z0-9_]*\(", expanded)
        ) and bool(
            re.search(
                r"is_isomorphic_to|to_chemical_graph|hydrocarbon_graph|from_hydrocarbon_graph|spiro_fuse_graphs|ortho_fuse_graphs",
                expanded,
            )
        )
        asserts_public = section_roundtrip or "assert_public_graph_invariants()" in expanded or (
            has_top_level_public_roundtrip or has_typed_name_roundtrip
        )
        missing_mentions = [
            symbol
            for symbol in sorted(impls)
            if not is_type_or_trait_symbol(symbol) and symbol not in bodies
        ]

        findings: list[str] = []
        if not matched:
            findings.append("no evidence-v2 record")
        if not pages:
            findings.append("no source PDF page")
        if positive < 1:
            findings.append("no positive case")
        if negative < 1:
            findings.append("no negative case")
        if boundary < 1:
            findings.append("no boundary case")
        if not impls:
            findings.append("no implementation symbol")
        if not public:
            findings.append("no public entry point")
        if not tests:
            findings.append("no test reference")
        if tests and not asserts_db:
            findings.append("test does not assert rule database registration")
        if tests and not asserts_public:
            findings.append("test does not assert public graph/name invariants")
        if missing_mentions:
            findings.append("test body does not mention every cited non-type implementation symbol")

        status = "strict-depth-ok" if not findings else "needs-review"
        audits.append(
            LeafAudit(
                section=section,
                title=leaf.get("title", ""),
                evidence_files=sorted(evidence_files),
                source_pdf_pages=sorted(pages),
                implementations=sorted(impls),
                public_entry_points=sorted(public),
                tests=sorted(tests),
                positive_cases=positive,
                negative_cases=negative,
                boundary_cases=boundary,
                asserts_rule_database=asserts_db,
                asserts_public_graph_invariants=asserts_public,
                missing_implementation_mentions=missing_mentions,
                status=status,
                findings=findings,
            )
        )
    return audits


def write_reports(chapter: int, audits: list[LeafAudit]) -> tuple[Path, Path]:
    out_dir = ROOT / "coverage" / "audits"
    out_dir.mkdir(parents=True, exist_ok=True)
    stamp = date.today().isoformat()
    json_path = out_dir / f"chapter-{chapter:02d}-evidence-depth-audit-{stamp}.json"
    md_path = out_dir / f"chapter-{chapter:02d}-evidence-depth-audit-{stamp}.md"
    ok = [a for a in audits if a.status == "strict-depth-ok"]
    bad = [a for a in audits if a.status != "strict-depth-ok"]
    payload = {
        "schema": "chemsema-nomenclature/chapter-evidence-depth-audit/1",
        "chapter": chapter,
        "generatedOn": stamp,
        "summary": {
            "totalLeaves": len(audits),
            "strictDepthOk": len(ok),
            "needsReview": len(bad),
        },
        "records": [asdict(a) for a in audits],
    }
    json_path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    lines = [
        f"# Chapter P-{chapter} evidence-depth audit",
        "",
        f"- Generated: {stamp}",
        f"- Total leaves: {len(audits)}",
        f"- Strict-depth OK: {len(ok)}",
        f"- Needs review: {len(bad)}",
        "",
    ]
    if bad:
        lines += ["## Findings", ""]
        for audit in bad:
            lines.append(f"- `{audit.section}` {audit.title}: {', '.join(audit.findings)}")
        lines.append("")
    lines += ["## Strict-depth records", ""]
    for audit in audits:
        lines.append(
            f"- `{audit.section}` `{audit.status}` — tests: {', '.join(audit.tests) or 'none'}"
        )
    md_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return json_path, md_path


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--chapter", type=int, default=1)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--strict", action="store_true")
    args = parser.parse_args()

    audits = audit_chapter(args.chapter)
    bad = [a for a in audits if a.status != "strict-depth-ok"]
    print(
        json.dumps(
            {
                "chapter": args.chapter,
                "totalLeaves": len(audits),
                "strictDepthOk": len(audits) - len(bad),
                "needsReview": len(bad),
            },
            ensure_ascii=False,
        )
    )
    if args.write:
        json_path, md_path = write_reports(args.chapter, audits)
        print(json_path.relative_to(ROOT))
        print(md_path.relative_to(ROOT))
    if args.strict and bad:
        for audit in bad[:20]:
            print(f"{audit.section}: {', '.join(audit.findings)}")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
