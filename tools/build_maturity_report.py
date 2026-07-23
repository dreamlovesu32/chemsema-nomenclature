from __future__ import annotations

import json
from collections import Counter
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def load_json(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def dump_json(path: Path, value):
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def evidence_records():
    ledger = load_json(ROOT / "coverage/blue-book-2013-v3-evidence-v2.json")
    records = list(ledger["records"])
    for record_file in ledger["recordFiles"]:
        records.extend(load_json(ROOT / "coverage" / record_file)["records"])
    return records


def implementations(record):
    out = []
    for proposition in record["propositions"]:
        out.extend(proposition.get("implementation", []))
    return out


def is_classifier_only(record) -> bool:
    classifier_markers = {
        "ModifiedSubstituentGroupClass",
    }
    impls = implementations(record)
    return bool(impls) and all(
        item.startswith("classify_") or item in classifier_markers for item in impls
    )


def has_structure_to_name(record) -> bool:
    impls = implementations(record)
    exact = {
        "structure_to_name",
        "name_graph",
        "name_smiles",
        "name_organic",
        "name_hydrocarbon",
        "name_oxygen_compound",
        "name_halogen_compound",
    }
    return any(item in exact or item.startswith("name_") for item in impls)


def has_name_to_structure(record) -> bool:
    impls = implementations(record)
    exact = {
        "name_to_structure",
        "parse_name",
        "parse_hydrocarbon_name",
        "parse_oxygen_name",
        "parse_halogen_name",
    }
    return any(item in exact or item.startswith("parse_") for item in impls)


def chapter_counts(ids: set[str], catalog_by_id: dict[str, dict]):
    counts = Counter(catalog_by_id[item]["chapter"] for item in ids)
    return {
        ("appendices" if chapter == 0 else f"P-{chapter}"): counts.get(chapter, 0)
        for chapter in range(0, 11)
    }


def main():
    catalog = load_json(ROOT / "coverage/blue-book-2013-v3-sections.json")
    leaves = [section for section in catalog["sections"] if section["leaf"]]
    leaf_ids = {section["id"] for section in leaves}
    catalog_by_id = {section["id"]: section for section in leaves}

    phase1 = load_json(ROOT / "coverage/blue-book-2013-v3-phase1-audit.json")["records"]
    phase1_ids = {record["id"] for record in phase1}

    cards = load_json(ROOT / "coverage/rule-cards/en-iupac-blue-book-2013-v3.json")["cards"]
    card_ids = {
        card["section"]
        for card in cards
        if card.get("summaryEn") and card.get("priorityNotes") and card.get("conflictNotes")
    }
    digest_path = ROOT / "coverage/blue-book-2013-v3-l2-l3-digest.json"
    digest_ids: set[str] = set()
    if digest_path.exists():
        digest = load_json(digest_path)
        digest_ids = {
            record["id"]
            for record in digest["records"]
            if record.get("maturityLevel") == "L3-case-designed"
            and record.get("summaryEn")
            and record.get("preconditions")
            and record.get("decisionActions")
            and record.get("caseDesign")
            and record.get("implementationStatus") == "not-modeled"
            and record.get("countsForEvidenceV2") is False
        }
    l2_l3_ids = card_ids | digest_ids

    records = evidence_records()
    evidence_ids = {record["id"] for record in records}
    non_classifier_ids = {record["id"] for record in records if not is_classifier_only(record)}
    l4_model_path = ROOT / "coverage/blue-book-2013-v3-l4-models.json"
    l4_model_ids: set[str] = set()
    if l4_model_path.exists():
        l4_models = load_json(l4_model_path)
        l4_model_ids = {
            record["id"]
            for record in l4_models["records"]
            if record.get("maturityLevel") == "L4-rule-modeled"
            and record.get("modelStatus") == "structured-model"
            and record.get("runtimeStatus") == "not-executable"
            and record.get("countsForEvidenceV2") is False
            and record.get("model", {}).get("predicates")
            and record.get("model", {}).get("actions")
        }
    l4_ids = non_classifier_ids | l4_model_ids
    structure_to_name_ids = {record["id"] for record in records if has_structure_to_name(record)}
    name_to_structure_ids = {record["id"] for record in records if has_name_to_structure(record)}
    roundtrip_ids = structure_to_name_ids & name_to_structure_ids
    fixture_roundtrip_path = ROOT / "coverage/blue-book-2013-v3-l5-l7-public-roundtrip.json"
    fixture_roundtrip_ids: set[str] = set()
    if fixture_roundtrip_path.exists():
        fixture_roundtrip = load_json(fixture_roundtrip_path)
        fixture_roundtrip_ids = {
            record["id"]
            for record in fixture_roundtrip["records"]
            if record.get("maturityLevels") == [
                "L5-structure-to-name",
                "L6-name-to-structure",
                "L7-roundtrip-verified",
            ]
            and record.get("runtimeStatus") == "public-fixture-roundtrip-tested"
            and "structure_to_name" in record.get("publicEntryPoints", [])
            and "name_to_structure" in record.get("publicEntryPoints", [])
            and record.get("expectedName")
            and record.get("sectionCitation") == record.get("id")
            and record.get("testRefs")
            and record.get("countsForEvidenceV2") is False
            and record.get("countsForStrictL5") is False
            and record.get("countsForStrictL6") is False
            and record.get("countsForStrictL7") is False
            and record.get("countsForFixtureRoundtrip") is True
        }

    levels = [
        {
            "level": "L0-cataloged",
            "meaning": "Leaf exists in the frozen Blue Book section catalog.",
            "count": len(leaf_ids),
            "denominator": len(leaf_ids),
            "percent": round(len(leaf_ids) * 100 / len(leaf_ids), 3),
            "strictlyCertified": True,
            "ids": sorted(leaf_ids),
        },
        {
            "level": "L1-source-located",
            "meaning": "Leaf has title, topic bucket, and source PDF page locator in the Phase 1 audit ledger.",
            "count": len(phase1_ids),
            "denominator": len(leaf_ids),
            "percent": round(len(phase1_ids) * 100 / len(leaf_ids), 3),
            "strictlyCertified": phase1_ids == leaf_ids,
            "ids": sorted(phase1_ids),
        },
        {
            "level": "L2-rule-digested",
            "meaning": "Current repository signal: either a historical rule card exists or the L2/L3 digest ledger records independent summary, preconditions, decisions, dependencies, and conflict/priority notes.",
            "count": len(l2_l3_ids),
            "denominator": len(leaf_ids),
            "percent": round(len(l2_l3_ids) * 100 / len(leaf_ids), 3),
            "strictlyCertified": False,
            "strictCount": 0,
            "ids": sorted(l2_l3_ids),
        },
        {
            "level": "L3-case-designed",
            "meaning": "Current repository signal: either evidence-v2 carries case ids or the L2/L3 digest ledger records positive, negative, boundary, and generated-case design intent.",
            "count": len(l2_l3_ids),
            "denominator": len(leaf_ids),
            "percent": round(len(l2_l3_ids) * 100 / len(leaf_ids), 3),
            "strictlyCertified": False,
            "strictCount": 0,
            "ids": sorted(l2_l3_ids),
        },
        {
            "level": "L4-rule-modeled",
            "meaning": "Current repository signal: evidence points to a non-classifier helper or the L4 model ledger records structured predicates/actions/priority/output boundaries. This does not imply public API execution.",
            "count": len(l4_ids),
            "denominator": len(leaf_ids),
            "percent": round(len(l4_ids) * 100 / len(leaf_ids), 3),
            "strictlyCertified": False,
            "strictCount": 0,
            "ids": sorted(l4_ids),
        },
        {
            "level": "L5-structure-to-name",
            "meaning": "Strict whole-leaf evidence-v2 signal: all document-defined propositions for the leaf include public structure-to-name coverage. Public fixture anchors are tracked separately and do not increase this level.",
            "count": len(structure_to_name_ids),
            "denominator": len(leaf_ids),
            "percent": round(len(structure_to_name_ids) * 100 / len(leaf_ids), 3),
            "strictlyCertified": False,
            "strictCount": len(structure_to_name_ids),
            "ids": sorted(structure_to_name_ids),
        },
        {
            "level": "L6-name-to-structure",
            "meaning": "Strict whole-leaf evidence-v2 signal: all document-defined propositions for the leaf include public name-to-structure coverage. Public fixture anchors are tracked separately and do not increase this level.",
            "count": len(name_to_structure_ids),
            "denominator": len(leaf_ids),
            "percent": round(len(name_to_structure_ids) * 100 / len(leaf_ids), 3),
            "strictlyCertified": False,
            "strictCount": len(name_to_structure_ids),
            "ids": sorted(name_to_structure_ids),
        },
        {
            "level": "L7-roundtrip-verified",
            "meaning": "Strict whole-leaf evidence-v2 signal: all document-defined propositions for the leaf have bidirectional public API evidence. Public fixture anchors are tracked separately and do not increase this level.",
            "count": len(roundtrip_ids),
            "denominator": len(leaf_ids),
            "percent": round(len(roundtrip_ids) * 100 / len(leaf_ids), 3),
            "strictlyCertified": False,
            "strictCount": len(roundtrip_ids),
            "ids": sorted(roundtrip_ids),
        },
    ]

    report = {
        "schema": "chemsema-nomenclature/blue-book-maturity-report/1",
        "catalog": "blue-book-2013-v3-sections.json",
        "ruleSet": "en-iupac-blue-book-2013-v3",
        "denominator": len(leaf_ids),
        "generatedFrom": [
            "coverage/blue-book-2013-v3-sections.json",
            "coverage/blue-book-2013-v3-phase1-audit.json",
            "coverage/rule-cards/en-iupac-blue-book-2013-v3.json",
            "coverage/blue-book-2013-v3-evidence-v2.json",
            "coverage/blue-book-2013-v3-l5-l7-public-roundtrip.json",
        ],
        "policy": (
            "L0/L1 are catalog/source-location layers. L2-L4 are planning/modeling signals. "
            "L5-L7 are public regression/maturity signals, not book completion. Evidence-v2 is "
            "a historical mapping ledger. Only the all-content completion ledger plus "
            "audit_all_content_completion.py --strict may be reported as completed sections."
        ),
        "fixtureRoundtripAnchors": {
            "source": "coverage/blue-book-2013-v3-l5-l7-public-roundtrip.json",
            "count": len(fixture_roundtrip_ids),
            "countsForCompletion": False,
            "meaning": (
                "Public API regression anchors for individual names. They are useful tests, "
                "but they do not mean every normative proposition in the cited leaf has been implemented."
            ),
            "ids": sorted(fixture_roundtrip_ids),
        },
        "levels": [
            {
                key: value
                for key, value in level.items()
                if key != "ids"
            }
            | {"chapterCounts": chapter_counts(set(level["ids"]), catalog_by_id)}
            for level in levels
        ],
        "levelIds": {level["level"]: level["ids"] for level in levels},
    }
    dump_json(ROOT / "coverage/blue-book-2013-v3-maturity.json", report)
    for level in report["levels"]:
        strict_note = " strict" if level["strictlyCertified"] else " signal"
        print(
            f"{level['level']}: {level['count']}/{level['denominator']} "
            f"({level['percent']:.3f}%){strict_note}"
        )


if __name__ == "__main__":
    main()
