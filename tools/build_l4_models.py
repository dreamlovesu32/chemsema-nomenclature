from __future__ import annotations

import json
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
    classifier_markers = {"ModifiedSubstituentGroupClass"}
    impls = implementations(record)
    return bool(impls) and all(
        item.startswith("classify_") or item in classifier_markers for item in impls
    )


def current_l4_ids() -> set[str]:
    ids = {record["id"] for record in evidence_records() if not is_classifier_only(record)}
    path = ROOT / "coverage/blue-book-2013-v3-l4-models.json"
    if path.exists():
        db = load_json(path)
        ids |= {
            record["id"]
            for record in db["records"]
            if record.get("maturityLevel") == "L4-rule-modeled"
            and record.get("runtimeStatus") == "not-executable"
        }
    return ids


def digest_by_id() -> dict[str, dict]:
    out = {}
    digest = load_json(ROOT / "coverage/blue-book-2013-v3-l2-l3-digest.json")
    for record in digest["records"]:
        out[record["id"]] = record
    cards = load_json(ROOT / "coverage/rule-cards/en-iupac-blue-book-2013-v3.json")
    phase1 = {
        record["id"]: record
        for record in load_json(ROOT / "coverage/blue-book-2013-v3-phase1-audit.json")["records"]
    }
    for card in cards["cards"]:
        section = phase1[card["section"]]
        out.setdefault(
            card["section"],
            {
                "id": card["section"],
                "title": section["title"],
                "chapter": section["chapter"],
                "sourcePdfPages": section["sourcePdfPages"],
                "family": section["topic"],
                "summaryEn": card["summaryEn"],
                "preconditions": [
                    "input uses the frozen IUPAC Blue Book 2013 V3 English rule set",
                    f"candidate or name form belongs to the {section['topic']} domain",
                    "source pages must be re-read before executable implementation",
                ],
                "decisionActions": ["classify-and-route-rule-family", "trace-source-section"],
                "dependencies": [card["section"].split(".")[0]],
                "priorityNotes": card["priorityNotes"],
                "conflictNotes": card["conflictNotes"],
            },
        )
    return out


def predicate_kind(title: str) -> str:
    text = title.lower()
    if "definition" in text or "terminology" in text:
        return "domain-definition"
    if "selection" in text or "choice" in text:
        return "candidate-selection"
    if "numbering" in text or "locant" in text:
        return "locant-assignment"
    if "configuration" in text or "stereo" in text:
        return "descriptor-assignment"
    if "name formation" in text or "construction" in text or "naming" in text:
        return "name-construction"
    if "retained" in text:
        return "retained-name-eligibility"
    if "substitution" in text or "derivative" in text:
        return "derivative-construction"
    return "rule-family-routing"


def model_record(record: dict, order: int) -> dict:
    sid = record["id"]
    title = record["title"]
    pred = predicate_kind(title)
    return {
        "id": sid,
        "order": order,
        "title": title,
        "chapter": record["chapter"],
        "sourcePdfPages": record["sourcePdfPages"],
        "maturityLevel": "L4-rule-modeled",
        "modelStatus": "structured-model",
        "runtimeStatus": "not-executable",
        "countsForEvidenceV2": False,
        "family": record["family"],
        "model": {
            "inputDomain": {
                "language": "en",
                "ruleSet": "en-iupac-blue-book-2013-v3",
                "family": record["family"],
                "sectionScoped": True,
            },
            "predicates": [
                {
                    "id": f"{sid.lower().replace('-', '_').replace('.', '_')}.domain",
                    "kind": pred,
                    "summary": record["summaryEn"],
                }
            ],
            "actions": [
                {
                    "kind": action,
                    "sourceSection": sid,
                    "traceRequired": True,
                }
                for action in record["decisionActions"]
            ],
            "priorityChain": [
                "same-authority-correction-snapshot",
                "explicit-section-exception",
                "specific-section-scope",
                "family-general-wording",
                "unsupported-if-unresolved",
            ],
            "outputs": [
                "structured-rule-decision",
                "unsupported-until-public-api-implementation-exists",
            ],
            "negativeBoundary": "reject adjacent-section, malformed, or out-of-domain forms",
        },
        "dependencies": record["dependencies"],
        "implementationHandoff": {
            "nextLevel": "L5-structure-to-name",
            "requiredBeforeExecution": [
                "re-read cited source pages",
                "bind model predicates to ChemicalGraph facts or name AST facts",
                "add public API positive, negative, boundary, and order-invariance tests",
            ],
        },
    }


def main():
    all_digest = digest_by_id()
    catalog = load_json(ROOT / "coverage/blue-book-2013-v3-sections.json")["sections"]
    leaves = [section for section in catalog if section["leaf"]]
    l4 = current_l4_ids()
    selected = [section["id"] for section in leaves if section["id"] not in l4][:100]
    if len(selected) != 100:
        raise SystemExit(f"expected 100 sections, got {len(selected)}")
    records = [model_record(all_digest[sid], index + 1) for index, sid in enumerate(selected)]

    existing_path = ROOT / "coverage/blue-book-2013-v3-l4-models.json"
    existing = []
    if existing_path.exists():
        existing = load_json(existing_path)["records"]
    existing_ids = {record["id"] for record in existing}
    combined = existing + [record for record in records if record["id"] not in existing_ids]
    dump_json(
        existing_path,
        {
            "schema": "chemsema-nomenclature/l4-rule-model-db/1",
            "catalog": "blue-book-2013-v3-sections.json",
            "ruleSet": "en-iupac-blue-book-2013-v3",
            "completionPolicy": (
                "L4 records are structured rule models only. They do not count for evidence-v2, "
                "structure-to-name, name-to-structure, or roundtrip coverage until public APIs execute them."
            ),
            "records": combined,
        },
    )

    batch_dir = ROOT / "coverage/models"
    batch_dir.mkdir(exist_ok=True)
    for index in range(0, len(records), 20):
        group_no = index // 20 + 1
        group = records[index : index + 20]
        dump_json(
            batch_dir / f"en-l4-{group_no:02d}.json",
            {
                "schema": "chemsema-nomenclature/l4-rule-model-batch/1",
                "id": f"en-l4-{group_no:02d}",
                "records": group,
            },
        )
    print(f"wrote {len(records)} L4 model records in 5 groups: {selected[0]}..{selected[-1]}")


if __name__ == "__main__":
    main()
