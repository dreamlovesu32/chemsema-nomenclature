#!/usr/bin/env python3
"""Build commit-ready rule-card documents from local Blue Book raw caches.

The raw cache may contain extracted PDF text. This generator intentionally does
not copy that text into the rule docs. It emits independent implementation
cards with citations, hashes, audit status, pseudocode scaffolds, and structure
lookup statistics.
"""

from __future__ import annotations

import json
import re
import shutil
from dataclasses import dataclass
from datetime import date
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[2]
RAW_ROOT = ROOT / "research" / "raw" / "en-bluebook-2013-v3"
SECTIONS_PATH = ROOT / "coverage" / "blue-book-2013-v3-sections.json"
RULE_CARDS_PATH = ROOT / "coverage" / "rule-cards" / "en-iupac-blue-book-2013-v3.json"
OUT_ROOT = ROOT / "rules" / "en" / "iupac-blue-book-2013-v3"
STRUCTURE_SUMMARY_PATH = RAW_ROOT / "structure-cache" / "structure-resolution-summary.json"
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


def write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8", newline="\n")


def section_slug(section_id: str) -> str:
    return section_id.replace(".", "_").replace("-", "_").lower()


def md_escape(text: str) -> str:
    return text.replace("|", "\\|").strip()


def chapter_dir(section_id: str, chapter: int) -> str:
    if section_id.startswith("A-"):
        return "appendices"
    return f"P-{chapter:02d}"


def raw_paths(section_id: str, chapter: int) -> tuple[Path, Path]:
    cdir = RAW_ROOT / chapter_dir(section_id, chapter)
    return cdir / f"{section_id}.source.md", cdir / f"{section_id}.examples.json"


def extract_source_meta(source_path: Path) -> dict[str, Any]:
    if not source_path.exists():
        return {
            "rawSourceStatus": "missing",
            "extractionReviewStatus": "missing",
            "sourceTextSha256": None,
            "pdfPages": [],
            "boundaryConfidence": "missing",
            "sourceTextChars": 0,
            "candidateHeadings": [],
        }
    text = source_path.read_text(encoding="utf-8")
    meta: dict[str, Any] = {
        "rawSourceStatus": "present",
        "extractionReviewStatus": "unknown",
        "sourceTextSha256": None,
        "pdfPages": [],
        "boundaryConfidence": None,
        "sourceTextChars": 0,
        "candidateHeadings": [],
    }
    for line in text.splitlines():
        if line.startswith("- Source text SHA-256:"):
            meta["sourceTextSha256"] = line.split("`")[1] if "`" in line else line.split(":", 1)[1].strip()
        elif line.startswith("- Boundary confidence:"):
            meta["boundaryConfidence"] = line.split(":", 1)[1].strip()
        elif line.startswith("- Extraction review status:"):
            meta["extractionReviewStatus"] = line.split(":", 1)[1].strip()
        elif line.startswith("- Candidate headings:"):
            raw = line.split(":", 1)[1].strip().strip("`")
            try:
                meta["candidateHeadings"] = json.loads(raw)
            except json.JSONDecodeError:
                meta["candidateHeadings"] = []
        elif line.startswith("- PDF pages:"):
            raw_pages = line.split(":", 1)[1].strip()
            pages: list[int] = []
            for part in raw_pages.split(","):
                part = part.strip()
                if part.isdigit():
                    pages.append(int(part))
            meta["pdfPages"] = pages
    if "```text" in text:
        body = text.split("```text", 1)[1]
        if "\n" in body:
            body = body.split("\n", 1)[1]
        if "```" in body:
            body = body.rsplit("```", 1)[0]
        meta["sourceTextChars"] = len(body.strip())
    else:
        meta["sourceTextChars"] = len(text.strip())
    if not meta["boundaryConfidence"]:
        meta["boundaryConfidence"] = "unknown"
    if meta["extractionReviewStatus"] == "unknown":
        boundary = str(meta["boundaryConfidence"])
        if (
            "selected-longest-of" in boundary
            or "ambiguous-heading-candidates" in boundary
            or "context-fallback" in boundary
            or boundary.startswith("heading-id-fallback")
        ):
            meta["extractionReviewStatus"] = "raw-suspicious"
        else:
            meta["extractionReviewStatus"] = "raw-auto"
    return meta


def example_stats(examples_path: Path) -> dict[str, Any]:
    if not examples_path.exists():
        return {
            "exampleFileStatus": "missing",
            "sourceExampleBlocks": 0,
            "exampleCandidates": 0,
            "resolvedStructureCandidates": 0,
            "unresolvedStructureCandidates": 0,
            "candidateIds": [],
        }
    data = load_json(examples_path)
    examples = data.get("examples", [])
    resolved = sum(1 for ex in examples if ex.get("structureLookupStatus") == "resolved")
    unresolved = sum(1 for ex in examples if ex.get("structureLookupStatus") == "unresolved")
    return {
        "exampleFileStatus": "present",
        "sourceExampleBlocks": len(data.get("sourceExampleBlocks", [])),
        "exampleCandidates": len(examples),
        "resolvedStructureCandidates": resolved,
        "unresolvedStructureCandidates": unresolved,
        "candidateIds": [ex.get("id") for ex in examples if ex.get("id")],
    }


def classify_family(section_id: str, title: str, chapter: int) -> str:
    low = title.lower()
    if chapter == 1:
        return "general-principles"
    if chapter == 2:
        return "parent-hydrides"
    if chapter == 3:
        return "characteristic-groups"
    if chapter == 4:
        return "name-construction"
    if chapter == 5:
        return "pin-selection"
    if chapter == 6:
        if any(w in low for w in ["alcohol", "phenol", "ether", "peroxide", "amine", "imine", "acid"]):
            return "characteristic-group-nomenclature"
        return "specific-compound-classes"
    if chapter == 7:
        return "ions-radicals-isotopes-stereo"
    if chapter == 8:
        return "natural-products"
    if chapter == 9:
        return "biochemical-nomenclature"
    if chapter == 10:
        return "biochemical-nomenclature"
    if section_id.startswith("A-"):
        return "appendix-reference-data"
    return "unclassified"


def generic_summary(section_id: str, title: str, family: str) -> str:
    return (
        f"Section {section_id} defines or constrains the English IUPAC rule area "
        f"named `{title}`. Treat it as a section-scoped rule family in `{family}`; "
        "the executable implementation must be distilled from the cited source "
        "before this card can become strict evidence."
    )


def generic_summary_zh(section_id: str, title: str, family: str) -> str:
    return (
        f"{section_id} 涉及英文 IUPAC 规则域“{title}”。当前卡片把它登记为 "
        f"`{family}` 下的章节级规则骨架；升为严格完成前，必须从来源页独立提炼出可执行条件、"
        "优先级、正反例和双向结构约束。"
    )


def status_from_meta(card: dict[str, Any] | None, source_meta: dict[str, Any], examples: dict[str, Any]) -> str:
    if card and card.get("status") == "strict-verified":
        return "strict-verified-existing-card"
    if source_meta["rawSourceStatus"] == "missing":
        return "missing-raw-source"
    boundary = str(source_meta.get("boundaryConfidence") or "")
    review = str(source_meta.get("extractionReviewStatus") or "")
    if review in {"raw-suspicious", "missing"}:
        return "draft-needs-source-review"
    if (
        "selected-longest-of" in boundary
        or "ambiguous-heading-candidates" in boundary
        or "context-fallback" in boundary
    ):
        return "draft-needs-source-review"
    if not boundary.startswith("heading-match"):
        return "draft-needs-boundary-review"
    if source_meta.get("sourceTextChars", 0) < 120 and examples["exampleCandidates"] == 0:
        return "draft-heading-only"
    return "draft-from-raw"


def pseudocode(section_id: str, family: str, status: str) -> str:
    fn = f"apply_{section_slug(section_id)}"
    return f"""fn {fn}(ctx: &NamingContext) -> RuleOutcome {{
    // Authority: en-iupac-blue-book-2013-v3, section {section_id}
    require!(ctx.rule_set == RuleSet::EnglishIupacBlueBook2013V3);
    require_validated_chemical_graph_v1(ctx.graph)?;

    let domain = classify_rule_domain(ctx.graph, \"{family}\")?;
    if !domain.is_applicable {{
        return RuleOutcome::NotApplicable;
    }}

    // This card status is `{status}`. Do not silently emit a public preferred
    // name until the section-specific predicates, ordering, exceptions, and
    // inverse parser obligations are promoted to strict evidence.
    let candidates = generate_section_candidates(ctx, \"{section_id}\")?;
    let decision = apply_section_priority_profile(ctx, \"{section_id}\", candidates)?;
    trace_section_decision(ctx, \"{section_id}\", &decision)?;
    decision.into_rule_outcome()
}}"""


@dataclass
class BuiltCard:
    record: dict[str, Any]
    markdown_path: str


def build() -> dict[str, Any]:
    sections_db = load_json(SECTIONS_PATH)
    rule_cards_db = load_json(RULE_CARDS_PATH) if RULE_CARDS_PATH.exists() else {"cards": []}
    existing_cards = {c.get("section"): c for c in rule_cards_db.get("cards", [])}
    leaves = [s for s in sections_db["sections"] if s.get("leaf")]

    preserved_section_readmes: dict[Path, str] = {}
    sections_root = OUT_ROOT / "sections"
    if sections_root.exists():
        for readme in sections_root.rglob("README.md"):
            preserved_section_readmes[readme.relative_to(OUT_ROOT)] = readme.read_text(encoding="utf-8")

    if OUT_ROOT.exists():
        shutil.rmtree(OUT_ROOT)
    (OUT_ROOT / "sections").mkdir(parents=True, exist_ok=True)
    for rel_path, text in preserved_section_readmes.items():
        write_text(OUT_ROOT / rel_path, text)

    built: list[BuiltCard] = []
    today = date.today().isoformat()
    for section in leaves:
        sid = section["id"]
        title = section["title"]
        chapter = int(section.get("chapter", 0))
        family = classify_family(sid, title, chapter)
        source_path, examples_path = raw_paths(sid, chapter)
        source_meta = extract_source_meta(source_path)
        ex_stats = example_stats(examples_path)
        existing = existing_cards.get(sid)
        status = status_from_meta(existing, source_meta, ex_stats)
        summary_en = existing.get("summaryEn") if existing else generic_summary(sid, title, family)
        summary_zh = existing.get("summaryZh") if existing else generic_summary_zh(sid, title, family)
        directions = existing.get("directions") if existing else ["structure-to-name", "name-to-structure"]
        priority_notes = existing.get("priorityNotes") if existing else (
            "No section-specific priority profile has been promoted yet; use the repository default "
            "only as a non-public draft fallback."
        )
        conflict_notes = existing.get("conflictNotes") if existing else "No conflict recorded in this generated card."
        record = {
            "schema": "chemsema-nomenclature/rule-doc-card/1",
            "id": f"en.{sid.lower().replace('-', 'p').replace('.', '_')}",
            "section": sid,
            "title": title,
            "chapter": chapter,
            "family": family,
            "status": status,
            "directions": directions,
            "source": {
                "ruleSet": "en-iupac-blue-book-2013-v3",
                "sourcePdf": "reference/normative/en/IUPAC_Blue_Book_2013_V3.pdf",
                "pdfPages": source_meta["pdfPages"],
                "rawSourceSha256": source_meta["sourceTextSha256"],
                "boundaryConfidence": source_meta["boundaryConfidence"],
                "extractionReviewStatus": source_meta["extractionReviewStatus"],
                "candidateHeadings": source_meta["candidateHeadings"],
                "rawSourceTextChars": source_meta["sourceTextChars"],
            },
            "summaryEn": summary_en,
            "summaryZh": summary_zh,
            "priorityNotes": priority_notes,
            "conflictNotes": conflict_notes,
            "pseudocode": pseudocode(sid, family, status),
            "examples": {
                "sourceExampleBlocks": ex_stats["sourceExampleBlocks"],
                "candidateCount": ex_stats["exampleCandidates"],
                "resolvedStructureCandidateCount": ex_stats["resolvedStructureCandidates"],
                "unresolvedStructureCandidateCount": ex_stats["unresolvedStructureCandidates"],
                "candidateIds": ex_stats["candidateIds"],
                "candidateSource": "research/raw/en-bluebook-2013-v3 (ignored local research cache)",
            },
            "implementationObligations": [
                "Distill section-specific predicates without copying source prose.",
                "Record ordered priority chains when this section can choose between valid candidates.",
                "Generate at least one positive, negative, and boundary case where applicable.",
                "Exercise public structure-to-name and name-to-structure APIs through ChemicalGraphV1.",
                "Promote to strict evidence only after reviewer-generated tests pass.",
            ],
            "generatedAt": today,
        }

        rel_md = Path("sections") / chapter_dir(sid, chapter) / f"{sid}.md"
        md = render_markdown(record)
        write_text(OUT_ROOT / rel_md, md)
        built.append(BuiltCard(record=record, markdown_path=str(rel_md).replace("\\", "/")))

    index_records = []
    for item in built:
        r = item.record
        index_records.append(
            {
                "section": r["section"],
                "title": r["title"],
                "chapter": r["chapter"],
                "family": r["family"],
                "status": r["status"],
                "markdown": item.markdown_path,
                "pdfPages": r["source"]["pdfPages"],
                "boundaryConfidence": r["source"]["boundaryConfidence"],
                "extractionReviewStatus": r["source"]["extractionReviewStatus"],
                "candidateHeadingCount": len(r["source"].get("candidateHeadings", [])),
                "exampleCandidates": r["examples"]["candidateCount"],
                "resolvedStructureCandidates": r["examples"]["resolvedStructureCandidateCount"],
                "unresolvedStructureCandidates": r["examples"]["unresolvedStructureCandidateCount"],
            }
        )

    status_counts: dict[str, int] = {}
    family_counts: dict[str, int] = {}
    fallback_count = 0
    reviewed_boundary_exception_count = 0
    structure_totals = {
        "exampleFiles": 0,
        "candidateReferences": 0,
        "resolvedReferences": 0,
        "unresolvedReferences": 0,
        "uniqueQueried": 0,
        "uniqueResolved": 0,
        "uniqueUnresolved": 0,
        "providers": [],
        "cacheLocation": "research/raw/en-bluebook-2013-v3/structure-cache (ignored local research cache)",
    }
    if STRUCTURE_SUMMARY_PATH.exists():
        raw_structure = load_json(STRUCTURE_SUMMARY_PATH)
        structure_totals.update(
            {
                "exampleFiles": raw_structure.get("exampleFiles", 0),
                "candidateReferences": raw_structure.get("candidateReferences", 0),
                "resolvedReferences": raw_structure.get("resolvedReferences", 0),
                "unresolvedReferences": raw_structure.get("unresolvedReferences", 0),
                "uniqueQueried": raw_structure.get("uniqueQueried", 0),
                "uniqueResolved": raw_structure.get("uniqueResolved", 0),
                "uniqueUnresolved": raw_structure.get("uniqueUnresolved", 0),
                "providers": raw_structure.get("providers", []),
            }
        )
    for item in built:
        r = item.record
        status_counts[r["status"]] = status_counts.get(r["status"], 0) + 1
        family_counts[r["family"]] = family_counts.get(r["family"], 0) + 1
        boundary = str(r["source"]["boundaryConfidence"])
        review = str(r["source"].get("extractionReviewStatus") or "")
        if not boundary.startswith("heading-match"):
            if reviewed_boundary_exception(boundary, review):
                reviewed_boundary_exception_count += 1
            else:
                fallback_count += 1

    db = {
        "schema": "chemsema-nomenclature/rule-doc-db/1",
        "ruleSet": "en-iupac-blue-book-2013-v3",
        "generatedAt": today,
        "copyrightPolicy": (
            "This directory contains independent implementation cards, citations, hashes, "
            "and pseudocode. It intentionally excludes bulk extracted source text."
        ),
        "sectionCount": len(index_records),
        "statusCounts": dict(sorted(status_counts.items())),
        "familyCounts": dict(sorted(family_counts.items())),
        "fallbackBoundaryCount": fallback_count,
        "reviewedBoundaryExceptionCount": reviewed_boundary_exception_count,
        "structureTotals": structure_totals,
        "cards": index_records,
    }
    write_text(OUT_ROOT / "rule-doc-index.json", json.dumps(db, ensure_ascii=False, indent=2) + "\n")
    write_text(OUT_ROOT / "structure-resolution-summary.json", json.dumps({
        "schema": "chemsema-nomenclature/rule-doc-structure-summary/1",
        "ruleSet": "en-iupac-blue-book-2013-v3",
        "generatedAt": today,
        "copyrightPolicy": "Summary only; concrete source example names remain in the ignored research cache.",
        **structure_totals,
    }, ensure_ascii=False, indent=2) + "\n")
    write_text(
        OUT_ROOT / "rule-docs.jsonl",
        "\n".join(json.dumps(item.record, ensure_ascii=False, sort_keys=True) for item in built) + "\n",
    )
    write_text(OUT_ROOT / "README.md", render_readme(db))
    return db


def render_markdown(record: dict[str, Any]) -> str:
    src = record["source"]
    ex = record["examples"]
    pages = ", ".join(str(p) for p in src["pdfPages"]) or "not recorded"
    candidate_id_note = (
        f"{len(ex['candidateIds'])} local candidate ids are recorded in `rule-docs.jsonl`; "
        "names and raw example text stay in the ignored research cache."
    )
    return f"""# {record['section']} {record['title']}

- Rule set: `en-iupac-blue-book-2013-v3`
- Family: `{record['family']}`
- Status: `{record['status']}`
- Directions: {", ".join(f"`{d}`" for d in record["directions"])}
- Source PDF pages: {pages}
- Raw source SHA-256: `{src['rawSourceSha256'] or 'missing'}`
- Boundary confidence: `{src['boundaryConfidence']}`
- Extraction review status: `{src.get('extractionReviewStatus', 'unknown')}`
- Candidate heading count: {len(src.get('candidateHeadings', []))}
- Raw source character count: {src['rawSourceTextChars']}

## Independent rule summary

{record['summaryEn']}

Chinese developer note: {record['summaryZh']}

## Priority and conflict notes

- Priority: {record['priorityNotes']}
- Conflict: {record['conflictNotes']}

## Pseudocode scaffold

```rust
{record['pseudocode']}
```

## Example and structure audit

| Item | Count |
|---|---:|
| Source example blocks | {ex['sourceExampleBlocks']} |
| Auto-detected example candidates | {ex['candidateCount']} |
| Resolved structure candidates | {ex['resolvedStructureCandidateCount']} |
| Unresolved structure candidates | {ex['unresolvedStructureCandidateCount']} |

{candidate_id_note}

## Implementation obligations

{chr(10).join(f'- {item}' for item in record['implementationObligations'])}
"""


def render_readme(db: dict[str, Any]) -> str:
    statuses = "\n".join(f"- `{k}`: {v}" for k, v in db["statusCounts"].items())
    families = "\n".join(f"- `{k}`: {v}" for k, v in db["familyCounts"].items())
    st = db.get("structureTotals", {})
    return f"""# English IUPAC Blue Book 2013 V3 rule-document cards

This directory is generated from the local research cache and the frozen section
catalog. It is designed to be commit-ready: it contains independent rule
summaries, pseudocode scaffolds, citations, hashes, audit metadata, and structure
lookup counts, but not bulk copied source text.

Generated at: `{db['generatedAt']}`

## Scope

- Leaf rule cards: {db['sectionCount']}
- Rule set: `en-iupac-blue-book-2013-v3`
- Machine index: `rule-doc-index.json`
- Machine full records: `rule-docs.jsonl`
- Structure summary: `structure-resolution-summary.json`
- Human cards: `sections/<chapter>/<section>.md`

## Status counts

{statuses}

## Family counts

{families}

## Important interpretation

These cards are not claims that every rule is implemented. They are the audit
surface for implementation. A card becomes strict only after section-specific
predicates, priority, conflicts, generated tests, and bidirectional
`ChemicalGraphV1` behavior are reviewed and promoted to the evidence ledger.

Unresolved fallback-boundary cards: {db['fallbackBoundaryCount']}. Reviewed
nonstandard boundary exceptions: {db.get('reviewedBoundaryExceptionCount', 0)}.
Cards with unresolved fallback, ambiguous, or suspicious source extraction must
be audited before rule promotion because the PDF text boundary was not a
reviewed body-heading match.

## Structure lookup summary

- Candidate references: {st.get('candidateReferences', 0)}
- Resolved references: {st.get('resolvedReferences', 0)}
- Unresolved references: {st.get('unresolvedReferences', 0)}
- Unique queried names: {st.get('uniqueQueried', 0)}
- Unique resolved names: {st.get('uniqueResolved', 0)}
- Unique unresolved names: {st.get('uniqueUnresolved', 0)}
- Providers: {", ".join(st.get('providers', [])) or "not recorded"}

Concrete source example names and raw lookup payloads remain in the ignored local
research cache. The committed rule docs carry counts and stable section links.
"""


if __name__ == "__main__":
    result = build()
    print(json.dumps({
        "outRoot": str(OUT_ROOT.relative_to(ROOT)),
        "sectionCount": result["sectionCount"],
        "statusCounts": result["statusCounts"],
        "fallbackBoundaryCount": result["fallbackBoundaryCount"],
        "reviewedBoundaryExceptionCount": result.get("reviewedBoundaryExceptionCount", 0),
    }, ensure_ascii=False, indent=2))
