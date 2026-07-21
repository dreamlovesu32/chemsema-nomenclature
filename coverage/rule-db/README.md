# English rule activation database

This folder maps source-backed rule records to implementation symbols and executable tests.

It deliberately separates two kinds of coverage:

- `records` are rule-level activation records. If a record is `public-tested`, at least one test
  must activate that rule id and the listed implementation symbols must exist.
- `tableInventories` are reusable enumeration tables. They may cover many functional groups,
  elements, isotopes, prefixes, or suffix rows through one Rust table plus one representative public
  API test, but they do not by themselves promote every row to whole-section completion.

This avoids mechanical test explosions for long enumerations while keeping actual decision rules
auditable. Whole-leaf Blue Book completion still requires the stricter evidence-v2 standard.
