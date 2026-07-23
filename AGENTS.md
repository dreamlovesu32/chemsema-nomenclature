# Repository instructions

This repository researches and implements bilingual systematic chemical nomenclature for
ChemSema. Read `README.md`, `docs/PROJECT_BRIEF.zh-CN.md`, `docs/SOURCES.md`,
`docs/ARCHITECTURE.md`, `docs/INTEGRATION_CONTEXT.zh-CN.md`, `docs/RULE_ENGINE_SPEC.zh-CN.md`,
and `docs/ROADMAP.zh-CN.md` before changing code or research records.

## Current working discipline

- Do not treat any gate, audit script, coverage percentage, section count, generated ledger, or test
  count as the implementation goal.
- A rule is only implemented when it changes the real Rust naming kernel: graph-to-name,
  name-to-graph, rule selection, source-backed decision traces, priority handling, conflict
  resolution, or an exported rule API that is consumed by those paths.
- A generated rule fact table, checklist, audit record, fixture list, or documentation-only entry is
  not implementation.
- Tests may be written and run as sanity checks, but passing tests is not completion. Completion is
  the concrete source rule being represented in executable nomenclature behavior.
- Do not report "done" for a section, chapter, or book unless every normative statement that was
  read for that scope has been mapped either to executable code or to an explicit, source-backed
  unsupported limitation in the kernel.

## Reading source rules

- Read source sections directly. Do not use automated scripts to scan original rule text and count
  sentences as a substitute for human reading.
- Extraction tools may help locate files, pages, or code, but the rule text itself must be read and
  checked by the implementer before code is changed.
- If extracted source text looks suspicious, incomplete, table-of-contents-like, OCR-corrupted, or
  inconsistent with nearby headings, repair or re-extract that source before implementing from it.
- Record source section identifiers in code-facing decisions whenever a rule affects output.
- If two source statements conflict, preserve both citations and implement the higher-priority rule
  only after the conflict is made explicit in code or rule documentation.

## Source citations in code

- Every rule-bearing function, branch, condition, priority comparison, suffix/prefix construction,
  parser acceptance rule, parser rejection rule, graph mutation, graph validation, retained-name
  selection, and fallback/unsupported boundary should carry the relevant source section identifier
  near the code it controls.
- Use compact section comments such as `// P-13.1`, `// P-12.1`, or `// CCS 2017 1.2`; when several
  rules interact, list all relevant identifiers and explain the implemented priority in our own
  words.
- Do not paste long original prose into code comments. Quote only short official terms when needed,
  and otherwise paraphrase the implementation meaning.
- Code comments must describe why that code exists, what rule behavior it implements, and what
  source section was read. They must not claim completion, coverage, or gate status.
- If a function implements a family of rules, put a family-level comment on the function and
  narrower section comments on individual branches. A broad comment on the function does not excuse
  missing rule identifiers on branch-specific behavior.
- If the source text was suspicious or repaired before implementation, mention the reviewed source
  location in the associated rule documentation and keep the code comment limited to the final
  source section identifier and implementation meaning.
- Rule documentation must carry the same section identifiers used in code. The documentation and
  code should be mutually navigable: a reader seeing a code branch should know which rule section to
  inspect, and a reader seeing a rule record should know which engine path implements it.
- These citations are traceability aids, not gates. Do not turn comment presence into a completion
  metric or automated pass/fail target unless the user explicitly asks for that later.

## Rule implementation workflow

For each rule-sized unit:

1. Read the source section or paragraph.
2. State the chemical naming behavior in implementation terms.
3. Add or update the rule documentation with the source section identifier and our paraphrased
   implementation meaning.
4. Modify the existing Rust naming modules or engine path; do not build a disconnected shadow
   implementation.
5. Add section-number comments beside the concrete functions and branches that implement the rule.
6. If the rule affects output names, parsing, parent selection, suffix/prefix choice, locants,
   stereochemical descriptors, retained-name status, or priority, wire it into the public
   `ChemicalGraphV1` / `NameInput` path.
7. Add a small sanity check only when it helps protect the changed behavior.
8. Report the changed kernel behavior and cited source sections, not a gate result.

## Architecture commitments

- `ChemicalGraphV1` is the internal semantic medium. SMILES is an adapter/import/export format, not
  the canonical naming model.
- English IUPAC 2013 and Chinese CCS 2017 naming are separate rule systems. Do not mix their rule
  databases, priorities, spelling, punctuation, retained-name policies, or preferred-name semantics.
- English work must cite English source sections; Chinese work must cite Chinese source sections.
- Shared chemistry concepts may be reused at the graph level only when the rule systems agree.
- Prefer adding behavior to existing modules in `crates/chemsema-nomenclature/src/english/` or the
  public engine in `crates/chemsema-nomenclature/src/engine.rs`.

## Reporting discipline

- Be explicit about what code changed.
- Be explicit about what source section was read.
- Be explicit about what remains unsupported.
- Do not convert partial implementation into chapter/book completion language.
- Do not create a new audit or gate to prove progress unless the user explicitly asks for one.
