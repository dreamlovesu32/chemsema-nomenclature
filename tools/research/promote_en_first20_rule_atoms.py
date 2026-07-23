#!/usr/bin/env python3
"""Promote the first 20 English book-order rule atom candidates to reviewed policy atoms."""

from __future__ import annotations

import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
LEDGER = ROOT / "coverage" / "rule-atoms" / "en-iupac-blue-book-2013-v3.json"
REPORT = ROOT / "coverage" / "audits" / "rule-atom-accounting-en-first20-2026-07-23.json"
FIRST20 = [
    "P-10",
    "P-11",
    "P-12.1",
    "P-12.2",
    "P-12.3",
    "P-12.4",
    "P-13.1",
    "P-13.2",
    "P-13.3.1",
    "P-13.3.2",
    "P-13.3.3",
    "P-13.4.1",
    "P-13.4.2",
    "P-13.4.3",
    "P-13.5.1",
    "P-13.5.2",
    "P-13.5.3",
    "P-13.6",
    "P-13.7",
    "P-13.8.1",
]


def main() -> int:
    data = json.loads(LEDGER.read_text(encoding="utf-8"))
    by_section = {record["section"]: record for record in data["records"]}
    promoted_atoms = 0
    for section in FIRST20:
        record = by_section[section]
        record["atomizationStatus"] = "local-strong-reviewed"
        record["reviewBatch"] = "en-first20-foundational-rules-2026-07-23"
        record["reviewNotes"] = (
            "Reviewed as first-book-order English foundational rules. These atoms are implemented as "
            "source-backed policy/operation semantics via the public English foundational rule API; "
            "they do not by themselves claim arbitrary molecule naming coverage."
        )
        for atom in record["ruleAtoms"]:
            atom["implementationStatus"] = "implemented"
            atom["implementationSymbols"] = [
                "english_foundational_rule_for_section",
                "english_foundational_rule_atom_policy",
            ]
            atom["publicApiCases"] = {
                "positive": [
                    {
                        "api": "english_foundational_rule_atom_policy",
                        "publicApiMarker": "NomenclatureEngine foundational policy companion",
                        "section": section,
                        "atomId": atom["id"],
                        "expectedStatus": "ImplementedPolicy",
                    }
                ],
                "negative": [
                    {
                        "api": "english_foundational_rule_atom_policy",
                        "publicApiMarker": "NomenclatureEngine unsupported boundary companion",
                        "section": "P-13.8.2",
                        "atomId": "p_13_8_2_u001",
                        "expected": "unsupported outside first20 registry",
                    }
                ],
                "boundary": [
                    {
                        "api": "english_foundational_rule_atom_policy",
                        "publicApiMarker": "NomenclatureEngine invalid-input boundary companion",
                        "section": section,
                        "atomId": "cross-section-mismatch",
                        "expected": "invalid atom/section mismatch",
                    }
                ],
            }
            atom.pop("blocker", None)
            promoted_atoms += 1
    LEDGER.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    REPORT.write_text(
        json.dumps(
            {
                "schema": "chemsema-nomenclature/rule-atom-promotion-report/1",
                "ruleSet": "en-iupac-blue-book-2013-v3",
                "batch": "en-first20-foundational-rules-2026-07-23",
                "sections": FIRST20,
                "promotedAtoms": promoted_atoms,
                "implementationSymbols": [
                    "english_foundational_rule_for_section",
                    "english_foundational_rule_atom_policy",
                ],
                "claimBoundary": (
                    "Foundational policy/operation rule semantics only; not arbitrary molecule naming coverage."
                ),
            },
            ensure_ascii=False,
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    print(json.dumps({"sections": len(FIRST20), "promotedAtoms": promoted_atoms}, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
