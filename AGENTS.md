# Repository instructions

This repository researches and implements bilingual systematic chemical nomenclature for
ChemSema. Read `README.md`, `docs/PROJECT_BRIEF.zh-CN.md`, `docs/SOURCES.md`,
`docs/ARCHITECTURE.md`, `docs/INTEGRATION_CONTEXT.zh-CN.md`, `docs/RULE_ENGINE_SPEC.zh-CN.md`,
and `docs/ROADMAP.zh-CN.md` before changing code or research records.

## Current working discipline

- Do not treat any gate, audit script, coverage percentage, section count, generated ledger, or test
  count as the implementation goal.
- Do not treat an existing commit, existing helper API, existing test name, or an earlier
  "section completed" message as evidence that a rule section was read or implemented. Only a
  source-reviewed rule record plus executable behavior can support a completion claim.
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
- When the user asks to complete a chapter, every leaf section in that chapter must have:
  1. a direct source review note for the selected PDF/cache boundary;
  2. paraphrased rule atoms for every normative instruction, exception, priority, note, and example
     that affects implementation;
  3. code linkage to the real Rust engine path or exported rule API;
  4. section identifiers beside the code branches that implement or reject that behavior; and
  5. at least one reviewer-created sanity example unless the section is purely definitional or
     explicitly not applicable, in which case the reason must be recorded.
- If any leaf section lacks the five items above, report the chapter as incomplete and list the
  missing sections. Do not average this away with a percentage or a nearby implemented section.
- "Read" means the implementer personally inspected the section body during the current completion
  pass or there is a dated rule document saying exactly that. A machine extraction count, raw cache
  existence, grep output, or inherited test file is not reading.

## Reading source rules

- Read source sections directly. Do not use automated scripts to scan original rule text and count
  sentences as a substitute for human reading.
- Extraction tools may help locate files, pages, or code, but the rule text itself must be read and
  checked by the implementer before code is changed.
- "Review" means returning to the source section itself, checking the selected extraction boundary,
  heading, body text, tables, notes, and examples against the actual PDF or repaired source cache,
  and deciding whether the cache is correct enough to implement. Reviewing an audit result,
  generated ledger, grep hit, or test name is not source review.
- If extracted source text looks suspicious, incomplete, table-of-contents-like, OCR-corrupted, or
  inconsistent with nearby headings, repair or re-extract that source before implementing from it.
- If source extraction is wrong, fix the extracted source cache or create a clearly documented
  repaired-source note first, then update the rule documentation, then implement or correct the
  Rust kernel behavior. Do not leave a known extraction error as a future TODO when the current
  rule implementation depends on it.
- Record source section identifiers in code-facing decisions whenever a rule affects output.
- If two source statements conflict, preserve both citations and implement the higher-priority rule
  only after the conflict is made explicit in code or rule documentation.
- For repaired or suspicious source sections, the rule documentation must say whether the cache was
  accepted, repaired, or only used as a non-normative pointer to the PDF. Never implement from a
  section marked suspicious without making the implementation basis explicit.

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

Cross-chapter rule dependencies are part of the same implementation unit. If a P-3 modifier acts on
a P-2 parent hydride, completion requires the P-2 parent construction/numbering, the P-3
modification, and the combined public graph-to-name and name-to-graph path. Do not waive a missing
join as belonging to the “owning chapter”, and do not count two disconnected helper APIs as the
combined rule. Keep any still-unsupported parent families explicit and narrower than the supported
join.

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

## Current English development plan (2026-10-23)

The user explicitly requested a complete English development guide, stepwise acceptance criteria,
and a persistent progress bar. For subsequent work under that plan, read
`D:\Projects\work\nomenclature-english-development\英文命名完整开发指南.md`, the adjacent
`AGENTS.md`, and `progress.json` before implementation. Chinese development is deferred for this
phase; the long-term bilingual architecture remains intact.

Use that plan's fixed 60-step acceptance denominator and report generator. This is execution
tracking, not a percentage of chemical correctness or chapter implementation. Do not inherit the
historical 772/1098 or 70.310% claims. Partial work receives no full-step acceptance credit; an
accepted step must be reopened if counterexamples invalidate it. Correcting false acceptance takes
precedence over older documentation that describes rule statuses as monotonically increasing.

Preserve all existing user changes. ChemRecords access is read-only. ChemDraw reference calls must use local hidden COM exclusively, in a hidden worker. ChemSema prepares
structures; PubChem is supplementary. If local COM is unavailable, an existing user session is present,
or a call would occupy the foreground, record reference unavailability and its cause, then continue
independent kernel work. Resume reference collection only when local background conditions are met.
Never attach to or close an existing user session or manipulate the foreground. Record provider identity.
Verify complete structure transfer, including isotope/charge/stereochemistry;
provider output alone cannot establish PIN. Independent target graphs, public-path
integration, source review and retirement of replaced paths remain mandatory.

The user authorizes evidence-backed horizontal development without premature step acceptance.
Quota checks belong only to the independent monitor subagent, every30 minutes.
At60% weekly remaining it alerts main to wrap safely. Main/other agents must not
check quota. The user explicitly permits a priority exception only for quota_monitor
(gpt-6-luna); that monitor has started. Other agents retain Standard-only policy.

Main-line implementation uses Sol in Standard mode. All conversations and
subagents must avoid Fast/priority/Ultrafast; reasoning effort is separate.
After substantial concrete progress, use occasional focused read-only Astra
Standard reviews for evidence, direction and technical adjustment; do not review
frequently or use review as chemical acceptance. Main verifies findings and keeps
the full scope and acceptance standard. Do not start an agent through a tool that
only offers priority or cannot establish Standard mode. Record that tool limitation
and continue independently verifiable Sol work; no unrelated parallel implementation
or automatic further delegation is authorized.


The user requests periodic Git commits and GitHub pushes during this goal.
Publish verified, coherent development checkpoints with explicit partial status
and known failures. Preserve the existing local main history and working tree.
That local history contains a reference-book PDF which must not be distributed;
use a clean publication branch based on the remote history, excluding normative
PDFs and local corpus/runtime artifacts. Do not force-push or rewrite history.
The work-folder publication script/record identifies the current branch and
snapshot; a push does not imply chapter or product acceptance.


## 2026-10-25 额度监控例外

用户明确允许仅独立 quota_monitor（gpt-6-luna）例外使用子代理工具的 priority 档位。仅该代理每30分钟检查周额度，剩余到60%时提醒主代理安全收尾；主代理和其他代理不得检查额度，不以监控例外改变开发或审核的普通模式要求。
