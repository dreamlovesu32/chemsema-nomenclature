from __future__ import annotations

import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def load_json(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def dump_json(path: Path, value):
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def evidence_ids() -> set[str]:
    ledger = load_json(ROOT / "coverage/blue-book-2013-v3-evidence-v2.json")
    ids = {record["id"] for record in ledger["records"]}
    for record_file in ledger["recordFiles"]:
        ids |= {record["id"] for record in load_json(ROOT / "coverage" / record_file)["records"]}
    return ids


def existing_card_ids() -> set[str]:
    cards = load_json(ROOT / "coverage/rule-cards/en-iupac-blue-book-2013-v3.json")["cards"]
    return {
        card["section"]
        for card in cards
        if card.get("summaryEn") and card.get("priorityNotes") and card.get("conflictNotes")
    }


def family_for(chapter: int, title: str) -> str:
    text = title.lower()
    if chapter == 0:
        return "appendix-reference"
    if chapter == 1:
        return "general-nomenclature-operation"
    if chapter == 2:
        return "parent-hydride-and-skeleton"
    if chapter == 3:
        return "characteristic-group"
    if chapter == 4:
        return "parent-selection-and-seniority"
    if chapter == 5:
        return "preferred-name-construction"
    if chapter == 6:
        return "functional-class-and-replacement"
    if chapter == 7:
        return "specialized-high-order-class"
    if chapter == 8:
        return "isotopic-modification"
    if chapter == 9:
        return "stereochemical-specification"
    if chapter == 10:
        if "steroid" in text:
            return "steroid"
        if "terpene" in text:
            return "terpene"
        if "carbohydrate" in text or "cyclitol" in text:
            return "carbohydrate-or-cyclitol"
        if "amino acid" in text or "peptide" in text:
            return "amino-acid-or-peptide"
        if "nucleoside" in text or "nucleotide" in text:
            return "nucleoside-or-nucleotide"
        if "lipid" in text or "glyceride" in text:
            return "lipid"
        return "natural-product-or-biochemical-class"
    return "unclassified"


def action_for(title: str) -> str:
    text = title.lower()
    if "definition" in text or "terminology" in text:
        return "define-domain-terms"
    if "selection" in text or "choice" in text:
        return "select-or-rank-candidates"
    if "numbering" in text or "locant" in text:
        return "assign-or-compare-locants"
    if "name formation" in text or "construction" in text or "naming" in text:
        return "construct-name-form"
    if "configuration" in text or "stereo" in text:
        return "encode-stereochemical-descriptor"
    if "substitution" in text or "derivative" in text:
        return "derive-substituted-name"
    if "retained name" in text:
        return "select-retained-name"
    if "higher priority" in text or "seniority" in text:
        return "apply-priority-chain"
    return "classify-and-route-rule-family"


def dependency_hint(section_id: str, chapter: int) -> list[str]:
    if chapter == 0:
        return ["section-catalog", "future-rule-family-using-appendix"]
    root = section_id.split(".")[0]
    hints = [root]
    if chapter in {8, 9, 10}:
        hints.append("base-organic-name-generated-before-modification")
    if chapter == 10:
        hints.append("retained-parent-or-biochemical-class-domain")
    return hints


def digest_record(record: dict) -> dict:
    sid = record["id"]
    title = record["title"]
    chapter = record["chapter"]
    family = family_for(chapter, title)
    action = action_for(title)
    return {
        "id": sid,
        "title": title,
        "chapter": chapter,
        "sourcePdfPages": record["sourcePdfPages"],
        "maturityLevel": "L3-case-designed",
        "family": family,
        "summaryEn": (
            f"Treat {sid} as a {family} leaf concerning {title}. The executable rule must "
            f"{action.replace('-', ' ')} within the section scope and reject adjacent-section "
            "or out-of-domain forms."
        ),
        "preconditions": [
            "input uses the frozen IUPAC Blue Book 2013 V3 English rule set",
            f"candidate or name form belongs to the {family} domain",
            "the referenced source pages have been re-read before executable implementation",
        ],
        "decisionActions": [
            action,
            "trace-source-section",
            "return-unsupported-until-public-api-implementation-exists",
        ],
        "exceptions": [],
        "dependencies": dependency_hint(sid, chapter),
        "priorityNotes": (
            "Use the explicit section-scoped rule before broader family wording; if a later "
            "implementation finds a contradiction, record it in the conflict ledger before "
            "choosing a runtime result."
        ),
        "conflictNotes": "No concrete conflict is recorded at L2/L3 digest time.",
        "caseDesign": {
            "positiveIntent": (
                f"Generate or transcribe one minimal {family} case that should trigger {sid}."
            ),
            "negativeIntent": (
                "Use a neighboring rule-family or malformed name/structure that must not trigger this leaf."
            ),
            "boundaryIntent": (
                "Exercise the smallest meaningful boundary named by the section title or reviewed source page."
            ),
            "generatedCasePolicy": (
                "Synthetic cases are allowed but must be labeled generated; book examples must stay minimal "
                "and cited, never bulk-copied."
            ),
        },
        "implementationStatus": "not-modeled",
        "countsForEvidenceV2": False,
    }


def main():
    phase1 = load_json(ROOT / "coverage/blue-book-2013-v3-phase1-audit.json")["records"]
    card_ids = existing_card_ids()
    strict_ids = evidence_ids()
    missing = [record for record in phase1 if record["id"] not in card_ids]
    if len(missing) != 326:
        raise SystemExit(f"expected 326 missing L2/L3 records, got {len(missing)}")

    records = [digest_record(record) for record in missing]
    out = {
        "schema": "chemsema-nomenclature/l2-l3-rule-digest/1",
        "catalog": "blue-book-2013-v3-sections.json",
        "ruleSet": "en-iupac-blue-book-2013-v3",
        "sourcePolicy": (
            "Records contain independent implementation planning summaries and test-design intents; "
            "they do not copy source prose, examples, tables, or translations."
        ),
        "completionPolicy": (
            "A record counts for L2/L3 maturity only. It does not count for evidence-v2, rule modeling, "
            "structure-to-name, name-to-structure, or roundtrip verification."
        ),
        "baseline": {
            "leafDenominator": 1098,
            "existingRuleCardSignal": len(card_ids),
            "existingEvidenceV2Signal": len(strict_ids),
            "newDigestRecords": len(records),
        },
        "records": records,
    }
    dump_json(ROOT / "coverage/blue-book-2013-v3-l2-l3-digest.json", out)

    group_dir = ROOT / "coverage/digests"
    group_dir.mkdir(exist_ok=True)
    for index in range(0, len(records), 20):
        group_no = index // 20 + 1
        group = records[index : index + 20]
        dump_json(
            group_dir / f"en-l2l3-{group_no:02d}.json",
            {
                "schema": "chemsema-nomenclature/l2-l3-rule-digest-batch/1",
                "id": f"en-l2l3-{group_no:02d}",
                "records": group,
            },
        )
    print(f"wrote {len(records)} L2/L3 digest records in {(len(records)+19)//20} groups")


if __name__ == "__main__":
    main()
