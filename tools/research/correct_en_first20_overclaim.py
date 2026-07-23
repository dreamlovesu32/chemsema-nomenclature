#!/usr/bin/env python3
"""Correct the first-20 English foundational rule-atom overclaim.

The foundational Rust registry indexes the first 20 sections, but it does not
constitute full per-atom implementation.  This script downgrades those atoms so
the rule ledger does not claim false implementation progress.
"""

from __future__ import annotations

import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
LEDGER = ROOT / "coverage" / "rule-atoms" / "en-iupac-blue-book-2013-v3.json"
REPORT = ROOT / "coverage" / "audits" / "rule-atom-accounting-en-first20-correction-2026-07-23.json"
FIRST20 = {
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
}


def main() -> int:
    data = json.loads(LEDGER.read_text(encoding="utf-8"))
    corrected = 0
    for record in data["records"]:
        if record.get("section") not in FIRST20:
            continue
        record["atomizationStatus"] = "policy-indexed-needs-atom-review"
        record["reviewBatch"] = "en-first20-foundational-policy-index-correction-2026-07-23"
        record["reviewNotes"] = (
            "Correction: a section-level foundational policy registry exists, but individual "
            "machine-bootstrap rule atoms have not yet received full local strong review and "
            "executable semantic tests. These atoms must not count as implemented."
        )
        for atom in record.get("ruleAtoms", []):
            atom["implementationStatus"] = "unimplemented"
            atom["blocker"] = (
                "Correction after overclaim audit: this atom is only indexed by the foundational "
                "policy API; it still requires per-atom source review, precise semantics, generated "
                "positive/negative/boundary cases, and executable implementation before completion."
            )
            atom.pop("implementationSymbols", None)
            atom.pop("publicApiCases", None)
            corrected += 1
    LEDGER.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    REPORT.write_text(
        json.dumps(
            {
                "schema": "chemsema-nomenclature/rule-atom-overclaim-correction/1",
                "ruleSet": "en-iupac-blue-book-2013-v3",
                "sections": sorted(FIRST20),
                "correctedAtoms": corrected,
                "implementedAtomsAfterCorrection": 0,
                "reason": (
                    "The prior first-20 batch used one shallow policy registry to mark every "
                    "candidate atom implemented. That violates the rule-atom completion standard."
                ),
            },
            ensure_ascii=False,
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    print(json.dumps({"correctedAtoms": corrected}, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
