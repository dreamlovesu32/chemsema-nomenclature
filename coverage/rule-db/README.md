# English rule activation database

This folder maps source-backed rule records to implementation symbols and executable tests.

It deliberately separates two kinds of coverage:

- `records` are rule-level activation records. If a record is `public-tested`, at least one test
  must activate that rule id and the listed implementation symbols must exist.
- A researched record may also carry a public unsupported-boundary activation. That kind of test
  proves the current public API rejects an unimplemented rule family instead of misparsing it; it is
  useful gap evidence, but it is not implementation and must not count for evidence-v2.
- `tableInventories` are reusable enumeration tables. They may cover many functional groups,
  elements, isotopes, prefixes, or suffix rows through one Rust table plus one representative public
  API test, but they do not by themselves promote every row to whole-section completion.

This avoids mechanical test explosions for long enumerations while keeping actual decision rules
auditable. Whole-leaf completion requires source-backed public behavior and complete acceptance under AGENTS; historical evidence-v2 records alone are not the current progress authority.

## Source review overlay

- `source-review-overlay.json` maps the current rule activation records to the reviewed PDF
  provenance synchronized from `rules/en/iupac-blue-book-2013-v3/rule-docs.jsonl`.
- The overlay is intentionally separate from the activation DB schema: it does not change executable
  status, evidence-v2 completion, or test activation counts.
- A rule may be source-reviewed without being implemented. Source review means the PDF pages and
  extraction boundary are auditable; implementation still requires rule predicates, priority,
  positive/negative/boundary cases, and public API tests.
