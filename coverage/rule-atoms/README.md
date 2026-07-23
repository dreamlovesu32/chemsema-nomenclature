# Rule atom ledger

Section completion is not the project denominator.  Each source-derived rule
atom is the denominator.

The English canonical ledger path is:

`coverage/rule-atoms/en-iupac-blue-book-2013-v3.json`

The Chinese CCS 2017 canonical ledger path is separate:

`coverage/rule-atoms/zh-ccs-organic-nomenclature-2017.json`

Every report must name its `ruleSet`.  Do not merge Chinese CCS atoms into the
English IUPAC Blue Book ledger, and do not infer Chinese completion from English
coverage.  Shared graph facts are allowed; normative naming rules, rule atoms,
implementation status, examples, and completion progress are independent.

Required record shape:

```json
{
  "section": "P-65.6.3.3.1",
  "sourceSha256": "source transcription digest from the reviewed source file",
  "atomizationStatus": "manual-reviewed",
  "ruleAtoms": [
    {
      "id": "p_65_6_3_3_1_monoester_components",
      "kind": "condition",
      "sourceUnitDigests": ["..."],
      "sourceRefs": [{"section": "P-65.6.3.3.1", "pages": [615, 616], "sentence": 1}],
      "paraphrase": "Monoesters in this rule are formed from a monobasic acid and a monohydroxylic component.",
      "genericity": "singleton",
      "implementationStatus": "implemented",
      "implementationSymbols": ["name_simple_monoester"],
      "publicApiCases": {
        "positive": [],
        "negative": [],
        "boundary": []
      }
    }
  ]
}
```

Use `python tools/research/audit_rule_atom_accounting.py --chapter <n> --strict`
before making any English completion claim.  Use
`python tools/research/audit_zh_rule_atom_accounting.py` before making any
Chinese CCS 2017 completion claim.
