from __future__ import annotations

import json
import re
from pathlib import Path

from pypdf import PdfReader


ROOT = Path(__file__).resolve().parents[1]
PDF = ROOT / "reference/normative/en/IUPAC_Blue_Book_2013_V3.pdf"


def load_json(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def dump_json(path: Path, value):
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def existing_evidence_pages() -> dict[str, list[int]]:
    ledger = load_json(ROOT / "coverage/blue-book-2013-v3-evidence-v2.json")
    pages: dict[str, list[int]] = {}
    for record in ledger["records"]:
        pages[record["id"]] = record["sourcePdfPages"]
    for record_file in ledger["recordFiles"]:
        batch = load_json(ROOT / "coverage" / record_file)
        for record in batch["records"]:
            pages[record["id"]] = record["sourcePdfPages"]
    return pages


def normalize_text(text: str) -> str:
    return re.sub(r"\s+", " ", text)


def appendix_tokens(section_id: str) -> list[str]:
    appendix_no = section_id.split("-", 1)[1]
    return [
        f"Appendix {appendix_no}",
        f"Appendix {appendix_no}.",
        f"APPENDIX {appendix_no}",
    ]


def candidate_tokens(section_id: str) -> list[str]:
    tokens = [section_id]
    if section_id.startswith("A-"):
        tokens.extend(appendix_tokens(section_id))
    return tokens


def locate_missing_pages(missing_ids: list[str]) -> dict[str, list[int]]:
    reader = PdfReader(str(PDF))
    page_texts = []
    for index, page in enumerate(reader.pages):
        text = normalize_text(page.extract_text() or "")
        page_texts.append((index + 1, text))

    out: dict[str, list[int]] = {}
    for section_id in missing_ids:
        found = None
        for page_no, text in page_texts:
            if any(token in text for token in candidate_tokens(section_id)):
                found = page_no
                break
        if found is None:
            raise SystemExit(f"could not locate PDF page for {section_id}")
        out[section_id] = [found]
    return out


def topic_for(section_id: str, chapter: int, title: str) -> str:
    text = title.lower()
    if chapter == 0:
        return "appendix-reference"
    if chapter == 1:
        return "general-principles"
    if chapter == 2:
        return "parent-hydrides-and-skeletons"
    if chapter == 3:
        return "characteristic-groups"
    if chapter == 4:
        return "parent-structure-seniority"
    if chapter == 5:
        return "preferred-name-construction"
    if chapter == 6:
        return "functional-class-and-replacement"
    if chapter == 7:
        return "high-order-specialized-classes"
    if chapter == 8:
        return "isotopic-modification"
    if chapter == 9:
        return "stereochemical-specification"
    if chapter == 10:
        if "carbohydrate" in text or "cyclitol" in text:
            return "carbohydrates-and-cyclitols"
        if "amino acid" in text or "peptide" in text:
            return "amino-acids-and-peptides"
        if "nucleoside" in text or "nucleotide" in text:
            return "nucleosides-and-nucleotides"
        if "lipid" in text or "glyceride" in text:
            return "lipids"
        return "natural-products-and-biochemical-classes"
    return "unclassified"


def main():
    catalog = load_json(ROOT / "coverage/blue-book-2013-v3-sections.json")
    leaves = [section for section in catalog["sections"] if section["leaf"]]
    pages = existing_evidence_pages()
    missing_ids = [section["id"] for section in leaves if section["id"] not in pages]
    pages.update(locate_missing_pages(missing_ids))

    records = []
    for section in leaves:
        sid = section["id"]
        records.append(
            {
                "id": sid,
                "title": section["title"],
                "chapter": section["chapter"],
                "phaseLevel": "L1-source-located",
                "auditStatus": "phase1-complete",
                "sourcePdfPages": pages[sid],
                "topic": topic_for(sid, section["chapter"], section["title"]),
                "digestStatus": "pending-rule-digest",
                "implementationStatus": "not-claimed-by-phase1",
                "rereadRequiredForImplementation": True,
                "notes": (
                    "Phase 1 records locate and classify the leaf for future rule digestion. "
                    "They are not executable nomenclature implementation claims."
                ),
            }
        )

    audit = {
        "schema": "chemsema-nomenclature/blue-book-phase1-audit/1",
        "catalog": "blue-book-2013-v3-sections.json",
        "ruleSet": "en-iupac-blue-book-2013-v3",
        "sourcePolicy": (
            "Records cite local PDF body pages and independent section metadata only; they do not "
            "copy book prose, tables, examples, or translated text."
        ),
        "completionPolicy": (
            "Phase 1 complete means every frozen Blue Book leaf can be located, classified, and "
            "queued for rule digestion. It does not claim RuleStatus::Verified, algorithmic "
            "coverage, structure-to-name support, name-to-structure support, or roundtrip support."
        ),
        "levelDefinitions": {
            "L0-cataloged": "The leaf exists in the frozen section catalog.",
            "L1-source-located": "The leaf has title metadata, a topic bucket, and at least one source PDF page locator.",
            "L2-rule-digested": "The leaf has independent executable summaries, preconditions, decisions, exceptions, and priority notes.",
            "L3-case-designed": "The leaf has positive, negative, boundary, and generated test intent where applicable.",
            "L4-rule-modeled": "The rule has a structured executable model independent of source prose.",
            "L5-structure-to-name": "A public graph or SMILES adapter can produce the expected English name in the supported domain.",
            "L6-name-to-structure": "A public parser can recover the intended ChemicalGraph from legal names in the supported domain.",
            "L7-roundtrip-verified": "Both directions and graph/order invariants are verified through public APIs.",
        },
        "records": records,
    }
    dump_json(ROOT / "coverage/blue-book-2013-v3-phase1-audit.json", audit)

    remaining_batch = {
        "schema": "chemsema-nomenclature/normative-batch/1",
        "id": "en-008-phase1-remaining-326",
        "language": "en",
        "document": "IUPAC Blue Book 2013 V3",
        "baselineUnmappedDenominator": 326,
        "target": "Close Phase 1 audit coverage for every Blue Book leaf not already represented in evidence-v2.",
        "sections": [
            {
                "order": index,
                "id": section_id,
                "workstream": "phase1-audit",
                "title": next(section["title"] for section in leaves if section["id"] == section_id),
                "sourcePdfPage": pages[section_id][0],
                "researchPdfPage": pages[section_id][0],
                "evidenceStatus": "phase1-complete",
            }
            for index, section_id in enumerate(missing_ids, 1)
        ],
    }
    dump_json(ROOT / "coverage/batches/en-008-phase1-remaining-326.json", remaining_batch)
    print(f"phase1 audit records: {len(records)}/1098; remaining batch closed: {len(missing_ids)}")


if __name__ == "__main__":
    main()
