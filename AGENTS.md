# Repository instructions

This repository researches and implements bilingual systematic chemical nomenclature for
ChemSema. Read `README.md`, `docs/PROJECT_BRIEF.zh-CN.md`, `docs/SOURCES.md`,
`docs/ARCHITECTURE.md`, and `docs/INTEGRATION_CONTEXT.zh-CN.md` before changing code or research
records. Rule work must also read `docs/RULE_ENGINE_SPEC.zh-CN.md` and
`docs/ROADMAP.zh-CN.md`.

## Current status

- The repository has executable English structure-to-name slices for neutral acyclic
  hydrocarbons in the current bounded parent-hydride and substituent domains, including
  P-21.1.1/P-21.1.2 mononuclear parent hydrides, P-21.2.1 saturated unbranched acyclic
  hydrocarbon parent names through the Table 1.4 C9999 numerical-term boundary,
  P-21.2.2-P-21.2.4 homogeneous, heterogeneous, and lambda acyclic parent hydrides,
  simple monocycles, and saturated or simple-locant unsaturated two-bridgehead von
  Baeyer bicyclic hydrocarbons, saturated monospiro hydrocarbons, and a saturated unbranched
  C1-C20 oxygen-functional slice covering alcohols, ketones, aldehydes, and carboxylic acids,
  including simple linear alkyl branches and one parent-chain C=C or C≡C bond, plus a neutral,
  saturated, unbranched C1-C20 haloalkane slice for F/Cl/Br/I prefixes. It
  also has typed English name-to-ChemicalGraphV1 parsing for these recorded subsets, exact graph
  isomorphism, and a controlled neutral C/N/O/S/Se/Te/F/Cl/Br/I SMILES adapter. It is not yet a general production
  nomenclature engine.
- The P-20 through selected P-24 foundation now also exposes graph-level parent-hydride APIs:
  mononuclear and acyclic heteroatom parents, all retained P-22.2.1 rings, 3-10 membered
  Hantzsch-Widman rings, large skeletal-replacement heteromonocycles, raw-graph extended von
  Baeyer inference, and free linear/branched polyspiro inference. These APIs are independent of
  the older unified hydrocarbon dispatcher; do not claim that unselected downstream P-22/P-23/P-24
  leaves or all organic molecules are therefore supported.
- The en-004 P-24.2.4 through P-32.0 batch adds typed advanced-spiro, fused/bridged-fused, phane,
  fullerene, ring-assembly, substituent-prefix, and hydrogenation APIs. Where the rule changes
  connectivity, the API performs the corresponding `ChemicalGraphV1` merge, replacement, insertion,
  deletion, bond-order, or implicit-hydrogen operation. These are independent rule-family entries;
  the unified `name_organic` dispatcher must still return `unsupported` outside its documented slice.
- Current English evidence-v2 mapping progress is 1098/1098 (100.000%) after Chapter P-10 and the
  three appendix leaves were mapped through evidence-v2. `chemsema-casegen validate-coverage`
  is the authority for this mapping count. Evidence-v2 is not a chapter-completion standard.
- Current English all-content completion progress is 1098/1098 (100.000%) after Chapters P-1 through
  P-10 and appendix leaves A-1/A-2/A-3 passed their strict all-content audits on 2026-07-23. The
  authority is the all-content ledger under `coverage/all-content/`, the per-chapter audit reports
  under `coverage/audits/`, and strict runs of `tools/research/audit_all_content_completion.py`;
  this still must not be overclaimed as arbitrary production-general molecule coverage beyond the
  recorded section semantics and public API boundaries.
- Chapter P-1 is 106/106 all-content-complete as of
  `coverage/audits/chapter-01-all-content-audit-2026-07-23.json`. Chapter P-2 is 177/177
  all-content-complete as of `coverage/audits/chapter-02-all-content-audit-2026-07-23.json`. Their
  gates are `python tools/research/audit_all_content_completion.py --chapter 1 --strict` and
  `python tools/research/audit_all_content_completion.py --chapter 2 --strict`, plus the cited
  first-/second-chapter Rust evidence tests that activate the concrete implementation symbols.
- Chapter P-3 is 52/52 all-content-complete as of
  `coverage/audits/chapter-03-all-content-audit-2026-07-23.json`. Chapter P-4 is 81/81
  all-content-complete as of `coverage/audits/chapter-04-all-content-audit-2026-07-23.json`. Their
  gates are `python tools/research/audit_all_content_completion.py --chapter 3 --strict` and
  `python tools/research/audit_all_content_completion.py --chapter 4 --strict`, plus the cited
  third-/fourth-chapter Rust evidence tests that activate the concrete implementation symbols.
- Chapter P-5 is 79/79 all-content-complete as of
  `coverage/audits/chapter-05-all-content-audit-2026-07-23.json`. Its gate is
  `python tools/research/audit_all_content_completion.py --chapter 5 --strict`, plus the cited
  fifth-chapter Rust evidence tests that activate the concrete implementation symbols for
  characteristic-group seniority, suffix/prefix routing, retained names, and nitrogen-functional
  preferred-name rules.
- Chapter P-6 is 266/266 all-content-complete as of
  `coverage/audits/chapter-06-all-content-audit-2026-07-23.json`. Its gate is
  `python tools/research/audit_all_content_completion.py --chapter 6 --strict`, plus the cited
  sixth-chapter Rust evidence tests that activate the concrete implementation symbols for
  characteristic-group, heteroatom, nitrogen, oxygen, chalcogen, salt/adduct, and related
  functional nomenclature rules.
- Chapter P-7 is 87/87 all-content-complete as of
  `coverage/audits/chapter-07-all-content-audit-2026-07-23.json`. Chapter P-8 is 37/37
  all-content-complete as of `coverage/audits/chapter-08-all-content-audit-2026-07-23.json`. Their
  gates are `python tools/research/audit_all_content_completion.py --chapter 7 --strict` and
  `python tools/research/audit_all_content_completion.py --chapter 8 --strict`, plus the cited
  seventh-/eighth-chapter Rust evidence tests that activate the concrete implementation symbols for
  functional derivatives, radicals, ions, zwitterions, and isotope nomenclature rules.
- Chapter P-9 is 83/83 all-content-complete as of
  `coverage/audits/chapter-09-all-content-audit-2026-07-23.json`. Its gate is
  `python tools/research/audit_all_content_completion.py --chapter 9 --strict`, plus the cited
  ninth-chapter Rust evidence tests that activate the concrete implementation symbols for
  stereochemical scope, descriptor placement/omission, CIP sequence-rule, specialized descriptor,
  and conformation rules.
- Chapter P-10 is 127/127 all-content-complete as of
  `coverage/audits/chapter-10-all-content-audit-2026-07-23.json`. The appendix leaves A-1/A-2/A-3
  are 3/3 all-content-complete as of
  `coverage/audits/appendices-all-content-audit-2026-07-23.json`. Their gates are
  `python tools/research/audit_all_content_completion.py --chapter 10 --strict` plus the appendix
  all-content audit report, and the cited Rust evidence tests that activate the concrete
  implementation symbols for biochemical, natural-product, and appendix reference-data semantics.
- The generated English rule-document layer is also strict-clean: `rules/en/iupac-blue-book-2013-v3`
  has 1098/1098 `strict-verified-existing-card` records, zero unresolved fallback-boundary cards,
  and 22 reviewed nonstandard boundary exceptions. `python tools/research/validate_rule_docs.py`
  is the authority for this gate and must fail on any non-strict rule-doc status.
- Chapter P-6 also has 266/266 evidence-v2 mappings. Its historical activation evidence includes the
  P-63 chalcogen batches, P-61/P-62 focused batches, and
  `coverage/evidence/en-108-strict-sixth-chapter-p61-p62-methodology-closure-8.json`.
- The current maturity report may still distinguish public-roundtrip fixture maturity from
  historical evidence-v2 mapping. Report this distinction whenever discussing whether a chapter is
  production-general: fixture anchors, evidence-v2 mapping, and all-content completion are different
  ledgers.
- Chapter P-7 also has 87/87 evidence-v2 mappings. Existing public fixture anchors remain useful
  regression evidence, but fixture-anchor ledgers do not replace all-content completion.
- Chapter P-8 also has 37/37 evidence-v2 mappings after the en-061 isotope batch. The
  historical strict-attempt file remains an audit artifact and does not itself count for evidence-v2.
- Chapter P-9 also has 83/83 evidence-v2 mappings and L5/L6/L7 = 83/83 in the P-9 chapter audit.
  The historical evidence batches are en-062 through en-073. Even after all-content completion, do
  not inflate this into a claim that ChemSema is a fully general production stereochemistry engine
  for arbitrary organic molecules beyond the bounded public APIs and recorded section semantics.
- Chapter P-10 also has 127/127 evidence-v2 mappings via
  `coverage/evidence/en-109-strict-tenth-chapter-p100-p107-biochemical-127.json`. The implementation
  is a typed P-10 biochemical/natural-product semantic representative layer wired through the public
  graph/name APIs, with one unique evidence test per leaf. Do not overclaim this as full arbitrary
  natural-product graph expansion; future work may replace representatives with richer parent,
  residue, sugar-linkage, nucleotide, and lipid graph semantics while preserving these section gates.
- The three appendix leaves A-1/A-2/A-3 also have 3/3 evidence-v2 mappings via
  `coverage/evidence/en-110-strict-appendices-reference-data-3.json`. They are represented as typed
  appendix reference-data semantics with public graph/name activation. Raw table archival alone still
  does not count unless it is connected to consuming API tests.
- The global anti-overclaim ledger is `coverage/chapter-plans/en-whole-book-gap-audit.json`.
  It must show `unaccountedAfterThisAudit: []` before claiming that every Blue Book leaf has at
  least an inventory or gap record. It does not change all-content implementation progress, which
  comes only from the all-content completion gate.
- The en-005 P-32.1.2 through P-63.4.2 batch adds typed free-valence/substituent, characteristic-
  group and functional-replacement, parent-selection, preferred-name construction, amine/imine,
  and chalcogen-function APIs. Its priority decisions are lexicographic and order-independent; its
  inverse parsers must return the same typed semantics, and connectivity-changing rules must operate
  on `ChemicalGraphV1`. This does not broaden the unified dispatcher beyond its documented slice.
- The first public input is a controlled C/N/O/S/Se/Te/F/Cl/Br/I SMILES adapter, but naming operates on a parsed molecular graph, never on
  SMILES text patterns.
- English and Chinese nomenclature belong to one engine. They may share language-neutral chemistry
  facts, but candidate eligibility and construction are language-specific by default. Each rule set
  must produce its own naming plan and AST.
- English authority starts with IUPAC Blue Book 2013 V3 plus the correction snapshot named by the
  evidence ledger; a live web page is never an unversioned rule input.
- Chinese authority starts with the Chinese Chemical Society's 2017 organic nomenclature rules.
- Commercial engines and PubChem are test oracles only, not normative sources or runtime
  dependencies.
- No Python runtime dependency is allowed. Rust is the implementation language; C++ or Java may
  be used only for explicitly documented research adapters or comparison tools.

## Fixed bidirectional structure contract

- `docs/CHEMICAL_GRAPH_V1.zh-CN.md` is the authoritative structure/name interchange contract.
- `ChemicalGraphV1` is the only core structure boundary for both structure-to-name and
  name-to-structure. Its wire identifier is `chemsema-nomenclature/chemical-graph/1`.
- SMILES, Molfile, CML, CDXML, CCJS, editor documents, and third-party molecule objects are adapters.
  Never implement naming by inspecting their strings, coordinates, atom ordering, or drawing style.
- The core repository must remain usable without the ChemSema main repository, GUI, online services,
  RDKit, OpenEye, ChemAxon, or another runtime chemistry toolkit.
- Atom ids and array order carry no chemical priority. Isomorphic attributed graphs must produce the
  same decisions and names.
- Do not silently normalize tautomers, protonation, formal charges, isotopes, radicals, components,
  or specified/unspecified stereochemistry. Any future normalization profile must be versioned and
  traced separately.
- Structure-to-name must start from a validated `ChemicalGraphV1`. Name-to-structure must finish with
  a validated `ChemicalGraphV1`; producing a plausible SMILES string is not sufficient.
- `EnglishNameAst` and `ChineseNameAst` are separate language models. They may converge on the same
  graph but must not parse or realize through translation.

## English and Chinese rule separation

- IUPAC Blue Book 2013 plus recorded corrections and CCS 2017 are independent authorities. Shared
  code is allowed by default only for language-neutral chemistry facts. A candidate generator or
  decision algorithm may be shared only when its domain and outcome are independently supported by
  both authorities.
- Never treat the English decision as the default with Chinese overrides. Parent selection,
  characteristic-group seniority, numbering, retained-name eligibility, substituent ordering, and
  name construction are selected and traced independently for each rule set.
- English morphology uses its own prefixes, suffixes, elision, enclosing marks, italic locants, and
  retained forms. Chinese construction uses CCS rules for Chinese connective characters, prefix and
  suffix characters, word order, punctuation, and retained forms. Do not derive either realization
  by token substitution from the other.
- CCS 2017 section 1.2 defines Chinese connective, prefix, and suffix characters; section 1.3 defines
  numbers, letter forms, and punctuation. These are executable Chinese grammar rules, not display
  localization of an English AST.
- CCS 2017 adopts rule-specific ordering conventions that may refer to English alphabetical order.
  When a Chinese rule requires such an order, store the cited normative sort key explicitly. Never
  replace it with Unicode order, pinyin order, stroke count, or the visible Chinese string order.
- Hantzsch-Widman handling must keep shared ring facts separate from language realization: English
  heteroatom prefixes and stems and the CCS 2017 Chinese heterocycle construction are independently
  sourced rule families.
- `preferred`, `general systematic`, `retained`, and `common` names remain distinct in both languages.
  A category accepted by one authority is not automatically accepted by the other.
- Every known cross-language agreement or divergence must cite both source sections. If only one side
  has been researched, the other side remains `unsupported`; do not infer symmetry.
- Candidate domains are semantically unordered. Never use atom ids, input order, SMILES traversal,
  container order, stable-sort fallthrough, or a canonical serialization as a normative tie-breaker.
- Implement normative priority as an ordered lexicographic criterion chain, never as a weighted score.
- English is the first implementation track, not the parent implementation for Chinese. Chinese code
  must not consume an English naming plan, English AST, or generated English string.
- The final roadmap milestone is complete bidirectional implementation of both frozen normative
  documents. Earlier milestones may return `unsupported`; the final milestone may not leave a
  document-defined rule silently uncovered.

## Research discipline

- Do not copy large passages, tables, or complete examples from copyrighted reference works.
  Record a citation and section identifier, then express the executable rule independently.
- A chapter is not "done" because its raw text, rule-doc card, historical inventory, fixture anchor,
  evidence-v2 mapping, or representative API slice exists. Chapter completion requires every leaf
  in that chapter to pass the all-content gate in
  `tools/research/audit_all_content_completion.py`: every normative statement, exception, priority
  rule, table row, note, example role, output form, invalid/boundary condition, and bidirectional
  direction defined by the reviewed source section must be represented as source-located
  `normativeAtoms`, implemented or explicitly justified as non-executable/not-applicable, and
  activated by generated positive, negative, and boundary public-API cases where executable.
- For chapter-completion work, first compute the denominator as `all-content-complete/total` from
  `coverage/blue-book-2013-v3-sections.json` plus the all-content ledger under
  `coverage/all-content/`; never rely on unexpanded top-level records, rule-doc counts,
  evidence-v2 records, fixture anchors, maturity levels, or legacy implementation overlay counts.
- For any missing leaf, inspect the body pages of the frozen local PDF directly. If
  `research/raw/` contains only TOC text, heading-only text, or a suspiciously short slice, repair
  the ignored raw cache from the PDF body before promoting the rule. Use rendered page inspection
  when page layout, tables, symbols, or duplicated TOC/body headings could affect interpretation.
- PDF extraction is an evidence source, not an authority by itself. If the extractor reports
  multiple heading candidates, `selected-longest-of-*`, `ambiguous-heading-candidates`, a
  `context-fallback`, a `heading-id-fallback`, or a page in an appendix/prefix-table region, mark the
  section `raw-suspicious`/`draft-needs-source-review`. Do not implement or promote the leaf until a
  reviewer visually checks the body page, records all candidate pages, rejects the false candidates,
  and updates the source status to `raw-verified` or `rule-ready`.
- Current English Blue Book PDF extraction provenance is clean at the manifest, rule-doc, and strict
  source layers as of `coverage/audits/pdf-extraction-audit-2026-07-22.json`. After changing raw
  extraction, rule docs, or review overrides, rerun
  `python tools/research/audit_pdf_extraction.py --strict` and
  `python tools/research/sync_rule_docs_from_pdf_review.py`, then validate rule docs. Do not report
  `ok=true` unless manifest suspicious records, rule-doc suspicious records, and strict suspicious
  records are all zero.
- Rule-doc generation and source-review synchronization must preserve the strict-clean rule-doc
  ledger: 1098 leaf markdown cards and JSONL records, all strict statuses, `fallbackBoundaryCount =
  0`, and reviewed nonstandard boundary exceptions recorded separately. Do not treat a reviewed
  `heading-id-fallback`, `implicit-under-parent`, or appendix heading as an unresolved fallback; do
  not treat an unresolved fallback as promotable evidence.
- Rule-doc source review is not implementation. A card with `draft-from-reviewed-source` has trusted
  PDF pages and boundary evidence, but still needs independent rule distillation, a rule database
  entry or explicit non-executable rationale, generated positive/negative/boundary cases, and public
  API activation before it can contribute to evidence-v2.
- Never use "longest extracted span" as the deciding rule for source boundaries. Long spans often
  come from later appendices, indexes, prefix tables, or duplicated section references; the true body
  rule may be shorter. The extractor may recommend a candidate, but multi-candidate extraction is
  always review-blocked until manually resolved.
- A promoted leaf must have at least one reviewer-generated positive case, negative case, and
  boundary case. Generated examples may be inspired by the section and external structure oracles,
  but PubChem, OPSIN, Cactus, commercial engines, or AI guesses are never normative authority.
- When a first-pass implementation is necessarily a foundational abstraction rather than a complete
  molecule-family name generator, make that boundary explicit in the rule-card summary and evidence
  proposition. Do not claim downstream family coverage from a chapter-level grammar primitive.
- After each all-content chapter batch, run the chapter's all-content audit in strict mode, the
  focused Rust tests, `cargo fmt --check`, `cargo run -p chemsema-casegen -- validate-coverage` when
  evidence ledgers changed, and the rule-doc validator when rule docs are regenerated. If
  `cargo test --workspace` fails on pre-existing unrelated sections, report the exact failing
  sections separately rather than hiding the failure or treating it as proof that the current
  chapter failed.
- Before promoting any PDF-derived rule batch, run `python tools/research/audit_pdf_extraction.py
  --strict` after rule docs are regenerated, or run it without `--strict` as a discovery report when
  the repository still contains historical generated cards. Fix strict unreviewed source findings
  before claiming chapter completion.
- After a coherent all-content batch passes its focused gates, commit the batch without asking for
  separate permission. The commit message must name the chapter/section range and the
  all-content-complete count. Do not commit failing, half-promoted, overclaimed, or unrelated dirty
  work.
- Every implemented rule needs a stable internal rule id, source edition, source section,
  preconditions, decision trace, positive cases, negative cases, and an explicit coverage status.
- Keep preferred IUPAC names, general systematic names, retained names, and common names distinct.
- In the current oxygen slice, do not replace preferred retained names (`formaldehyde`,
  `acetaldehyde`, `formic acid`, `acetic acid`, and `oxalic acid`) with mechanically constructed
  systematic alternatives. Retained-name eligibility is a traced English rule, not localization.
- Do not translate an English generated string to obtain a Chinese systematic name.
- Return `unsupported` for uncovered chemistry. A plausible-looking but untraceable name is a bug.
- Equivalent SMILES for the same fully specified molecular graph must converge before naming.
- Preserve isotope, charge, radical, aromaticity, tautomer, and stereochemical assumptions in the
  result trace.

## Section audit database and conflict governance

- `coverage/blue-book-2013-v3-sections.json` is the frozen English leaf catalog. It answers
  "which sections exist"; it does not answer "which code implements this rule".
- `coverage/blue-book-2013-v3-section-audit.json` is the English section audit database. It must
  connect strict leaves to evidence records, rule cards, source pages, conflict status, and the
  policy used to choose between overlapping rules.
- `coverage/priority/blue-book-2013-v3-priority.json` is the English priority and conflict
  ledger. It records official source citations, applicability conditions, priority chains,
  divergences, runtime boundaries, implementation references, and tests for rule-specific
  name-selection decisions. Any runtime decision that chooses between two valid-looking names must
  cite either this ledger or a directly adjacent rule-card/audit entry that has equivalent fields.
- `coverage/rule-cards/en-iupac-blue-book-2013-v3.json` stores independent executable summaries in
  English plus developer-facing Chinese explanations. These cards are implementation notes, not a
  copied or translated replacement for the copyrighted book text.
- `coverage/rule-db/en-iupac-blue-book-2013-v3.json` is the rule activation database. It maps
  source-located rule records to implementation symbols and test activations. A rule may be called
  `public-tested` only when `cargo run -p chemsema-casegen -- validate-rule-db` can prove that the
  source locator exists, the implementation symbols exist in Rust files, and at least one real test
  activates the rule.
- Long enumerations such as functional-group rows, isotope element rows, prefix/suffix tables, and
  retained-name inventories should be represented as reusable Rust tables plus table-inventory
  records in the rule activation database. Do not require one public API example per mechanically
  repeated row when the normative operation is the same. Do require one consumer test for the table,
  one representative public API test for the family, and separate rule-level activation tests for
  any row or subsection that introduces distinct logic, priority, exception handling, or output
  grammar.
- A table-inventory record is not whole-leaf completion. It proves that the enumeration is
  structured and consumable; it does not promote every referenced section to evidence-v2 unless the
  complete-section standard and rule activation tests are also satisfied.
- The detailed section-to-code and section-to-test mapping remains in evidence-v2 records. The
  audit database must point at those records, and `chemsema-casegen validate-coverage` must reject a
  strict leaf that has evidence but no section-audit entry or no rule-card entry.
- Every new strict batch must update all three layers in one change: evidence-v2, section audit
  database, and rule cards. A leaf with code and tests but no audit entry remains unfinished.
- Known rule overlaps, exceptions, divergences, and suspected contradictions must be recorded in
  the section audit database before implementation relies on them. Do not bury conflict handling in
  Rust control flow without a cited audit record.
- Known priority choices must also be recorded in the priority ledger before they are used as a
  default public result. If the project can generate multiple names for the same fully specified
  graph and no priority profile applies, return `unsupported`, `ambiguous`, or a non-default
  name-kind result; do not guess a preferred name.
- Rule priority is a lexicographic normative chain, not a weighted score. Default precedence is:
  same-authority correction snapshot over the base PDF wording; explicit exception over a general
  statement; a more specific section-scoped rule over a broader introductory or family rule; stated
  preferred-name rules over general systematic alternatives where the authority says so; parse
  validation over lenient acceptance when the name form is outside the frozen rule set.
- The default priority chain is only a fallback for ordinary rule layering. When the Blue Book gives
  a section-specific ordering, that ordering wins and must be represented as an ordered
  `priorityChain` with rank numbers. Do not encode priority as a weighted score, hash order, atom id
  order, input order, or candidate-list insertion order.
- A `PIN` or explicitly preferred name outranks a general systematic, traditional, retained-only, or
  fallback name only inside the authority and name-kind where the source says it does. Traditional
  salt names, functional-class alternatives, retained alternatives, and general nomenclature forms
  must not replace a preferred IUPAC name unless the priority ledger or rule card explicitly permits
  that outcome.
- P-74/P-75/P-77 currently have official priority profiles in
  `coverage/priority/blue-book-2013-v3-priority.json`: IUPAC zwitterions use anionic-center
  seniority over cationic-center seniority; CAS is explicitly divergent for that point; radical-ion
  names require both radical and ionic centers and use radical > anion > cation; P-77.1.3
  traditional salt methods are fallback-only when P-77.1.2 cannot be applied. These are English
  IUPAC rules, not Chinese CCS defaults.
- If two rules appear to conflict and the book gives a real ordering, store that ordering as a
  priority profile with source sections and tests. If the book appears genuinely contradictory,
  mark it as `suspected-conflict`, add both citations, keep the runtime result `unsupported` or
  `ambiguous`, and do not promote the affected leaf to evidence-v2 until the contradiction is
  resolved by an official correction or a documented project policy.
- Official validation order for unclear priority is: frozen local normative PDF plus recorded
  correction snapshot first; official IUPAC online HTML/PDF and IUPAC update pages second; IUPAC Gold
  Book terminology when the issue is definitional; then non-normative comparison engines or data
  sources only as test oracles. PubChem, OPSIN, ChemAxon, ACD/Labs, CAS examples, and commercial
  tools cannot define the project default IUPAC priority without an IUPAC/CCS source citation.
- English and Chinese conflicts are never merged by translation. If IUPAC and CCS choose different
  eligibility, ordering, punctuation, retained names, or realization, record a cross-language
  divergence with two source citations. Until both sides are researched, the unresearched side is
  `unsupported`, not "probably the same".
- OCR, extracted PDF text, or AI-translated notes may be used as research aids only after visual
  page review. Store concise executable summaries and citations, not raw OCR dumps or bulk
  translations. A rule card is valid only when the reviewer can trace it back to exact pages and the
  corresponding tests.
- Rule docs generated from unreviewed or ambiguous raw text are planning artifacts only. A strict
  card may not cite unreviewed raw extraction unless the evidence record separately documents the
  reviewed source page and the rule doc source metadata has been corrected.

## Engineering expectations

- Keep the core crate dependency-light and platform-neutral.
- Add focused tests with source citations before expanding a rule family.
- Run `cargo fmt --check` and `cargo test --workspace` before committing code changes.
- Do not add a remote, publish a package, or copy this code into ChemSema unless the user asks.

## Progress reporting

- `coverage/blue-book-2013-v3-sections.json` is the frozen English book denominator. Its 1,098 leaf
  sections, not an engineering point estimate, define Blue Book normative progress.
- `coverage/blue-book-2013-v3-implementation.json` is a historical evidence-v1 mapping overlay, and
  `coverage/blue-book-2013-v3-evidence-v2.json` is a historical rule activation / mapping ledger.
  Neither ledger is the book-completion standard. A leaf counts as complete only when the
  all-content ledger and `tools/research/audit_all_content_completion.py --strict` say that the
  entire reviewed section has been represented and activated according to the standard below.
- The evidence ledger must name a tracked correction snapshot containing the exact normative PDF,
  V3 correction-page, and consolidated-errata hashes. Upstream changes require a new snapshot and
  targeted leaf revalidation.
- Evidence-v1 `verified` values, evidence-v2 records, fixture anchors, and en-003/en-004/en-005 audit
  manifests are retained as history and implementation inventory. They do not contribute to
  all-content progress until an all-content record explicitly covers the complete reviewed leaf.
- `RuleStatus::Implemented` is the default for registered executable helpers. `Verified` is a
  helper/registry status only; it must never be reported as Blue Book leaf completion unless the
  same leaf also passes the all-content completion gate.
- An executable Blue Book atom is complete only when it has at least one reviewer-generated case that
  exercises the public naming API from a real structure (`NomenclatureEngine::name_graph`,
  `structure_to_name`, or `name_smiles`). The test must assert the expected systematic/preferred
  name, not merely that an internal helper renders something nonempty.
- A chapter-level or family-level public API slice, including a slice that genuinely roundtrips
  useful examples, must stay out of all-content completion when the section body names unimplemented
  subdomains such as retained-name tables, functional-class alternatives, senior characteristic
  groups, heteroatom exceptions, chalcogen analogues, ions, salts, cyclic/ring parents, or
  polyfunctional priority. Record such work as a strict-attempt or public fixture anchor and say
  "partial public API slice", not "whole-leaf completion".
- An all-content-complete leaf means the whole frozen leaf is cleared, not that one useful vertical
  implementation slice exists. If the leaf title or reviewed source text names subdomains that the
  current runtime does not cover (for example alcohols plus phenols/enols/ynols, all seniority
  classes rather than a C/O subset, or a functional family that also includes rings, heteroatoms,
  stereochemistry, isotope modification, ions, or functional-class alternatives), the leaf must
  remain incomplete unless every document-defined subdomain in that leaf is either implemented
  bidirectionally or explicitly justified as not-applicable/non-executable for the leaf.
- Every all-content record must declare `sourceCoverage: "complete-section"` and nonempty
  `normativeAtoms`. A record with omitted source content, excluded executable subdomains, or merely
  representative examples is valuable slice evidence but is not completion. The all-content audit
  rejects records that try to count a slice as a completed leaf.
- For bidirectional leaves, the same evidence must parse the generated or expected name through the
  public name API (`NomenclatureEngine::parse_name` or `name_to_structure`) and verify graph
  isomorphism against the original `ChemicalGraphV1`. A forward-only helper, descriptor parser, AST
  roundtrip, rule-card lookup, or registry assertion is insufficient for all-content completion.
- Every completed executable rule atom must include a boundary or rejection case through a public API
  when the rule has any meaningful invalid, nonpreferred, reversed-order, or out-of-scope form. For graph
  rules, at least one atom/bond id or storage-order perturbation must preserve the selected name.
- Normative examples from the book are preferred gold anchors, but they are not a complete software
  test suite. When the book does not provide a sufficient boundary, add an independently generated
  synthetic case and label it as generated evidence in the evidence record. Never present generated
  cases as copied source examples.
- If a leaf cannot yet be triggered through the public API, keep it `Implemented`, `Partial`, or
  `unsupported` in the coverage records. Internal primitive coverage may be valuable, but it does
  not increase the all-content Blue Book denominator score.
- The CCS 2017 denominator must be frozen independently from its own document before any Chinese
  normative percentage is reported. Never reuse the English section count or infer Chinese coverage.
- Chinese CCS 2017 rule atoms must live under the independent rule set
  `zh-ccs-organic-nomenclature-2017`, with separate raw sources, section manifest, rule-atom
  ledger, audits, implementation status, and tests. Do not write Chinese atoms into
  `en-iupac-blue-book-2013-v3`, and do not let English atom counts or implementation status affect
  Chinese progress.
- Engineering maturity, roadmap stages, passing-test rates, molecule counts, code volume, reviewed
  partial sections, and supported examples are useful secondary metrics but are never book coverage.
- Every implementation handoff must report all-content-complete leaves over the frozen denominator, reviewed
  partial leaves, the current rule family, and explicit remaining gates. If no whole leaf cleared,
  report zero increase rather than manufacturing progress.
- A fixed-size batch count is a hard evidence count, not a scheduling vibe. Do not promote a leaf
  merely because it belongs to the same family as a tested helper. Each counted leaf must have a
  leaf-specific proposition derived from its own section title or reviewed source text, a unique test
  function, and at least one positive, negative, or boundary assertion that would fail if an adjacent
  section's rule were substituted. Shared helpers are allowed for boilerplate only; they must not be
  the sole executed rule evidence for multiple leaves.
- Macros, generated test names, or repeated smoke tests may support inventory work, but they do not
  count as all-content completion unless every generated case carries distinct section data and
  exercises a distinct normative consequence. If the only difference between two test bodies is the
  cited section id, both leaves remain incomplete.
- If a batch is found to have overclaimed leaves, correct the ledger first by reverting or explicitly
  downgrading those leaves before adding new progress. Never build later percentages on top of a
  known suspect claim.
- Run `python tools/research/audit_all_content_completion.py --chapter <n> --strict` for the
  affected chapter(s) before reporting Blue Book completion.
- Run `python tools/research/audit_completion_integrity.py` before reporting any whole-book,
  chapter, or macro-task completion claim. This is the hard anti-overclaim gate: it rejects
  complete-section records that look like representative slices, generic/template cases, unresolved
  test or implementation references, or runtime comparison reports with unsupported/ambiguous
  structures beyond the explicitly configured threshold. A failing integrity audit means the claimed
  all-content ledger is not trustworthy, even if the older all-content shape audit passes.
- Completion progress must be accounted by rule atoms, not by section count. A section is only a
  source container. A normative sentence, condition, exception, priority rule, output-form rule,
  cross-reference that changes behavior, or example-carried normative judgment is one rule atom.
  Enumerations are counted as generic/table/algorithmic rule atoms with an explicit
  generalization strategy, not as one handpicked example. Before reporting progress, run
  `python tools/research/audit_rule_atom_accounting.py --strict` or the relevant chapter/limit
  variant; a missing or undercounted rule-atom ledger invalidates section-level completion claims.
- The machine-bootstrap rule-atom ledger is a denominator map, not implementation completion.
  Do not require full-book manual review before coding; instead, every implementation macro task
  must locally review the atoms it touches, repair extraction noise or mojibake, split/merge atoms
  as needed, classify non-executable/not-applicable atoms with rationale, and promote executable
  atoms only after public API positive, negative, boundary, and bidirectional evidence exists.
  Never report machine-bootstrap atom counts as implemented rule counts.
- Never promote a batch of rule atoms through a shallow registry/smoke-test pattern. An
  `implemented` atom must carry per-atom `localReview` with `sourceChecked: true`, a distinct
  normative claim, an implementation claim, and a case-design rationale. Its implementation
  symbols cannot be only registry/lookup/policy-index helpers, and its positive, negative, and
  boundary public API cases must explicitly activate that atom id. If a helper merely indexes the
  section or atom, the atom remains `unimplemented` or `blocked`.
- Run `cargo run -p chemsema-casegen -- validate-coverage` before reporting evidence-v2 mapping or
  activation coverage.
- Run `python tools/research/audit_rule_implementation_gaps.py` before reporting rule-document /
  rule-db / evidence-v2 alignment, and run it with `--chapter P-6` before making any P-6 mapping
  claim. This audit is diagnostic only: `public-tested-partial-or-unpromoted` means a public API
  activation or unsupported-boundary test exists, not that the leaf is all-content-complete.
- Phase 1 audit progress is a separate metric from executable naming coverage. `coverage/blue-book-2013-v3-phase1-audit.json`
  and `docs/PHASE1_AUDIT_SPEC.zh-CN.md` define the Phase 1 catalog/source-location layer. It may reach
  1098/1098 while executable all-content completion remains lower. Never call Phase 1 completion
  "implemented", "strict verified", or "algorithmic coverage".
- Run `cargo run -p chemsema-casegen -- validate-phase1-audit` before reporting Phase 1 audit completion.
- L2/L3 maturity is tracked by `coverage/blue-book-2013-v3-l2-l3-digest.json`,
  `coverage/digests/en-l2l3-*.json`, and `coverage/blue-book-2013-v3-maturity.json`.
  Run `cargo run -p chemsema-casegen -- validate-l2-l3-digest` and
  `cargo run -p chemsema-casegen -- validate-maturity-report` before reporting L2/L3 progress.
  L2/L3 completion is still a planning/digest signal and must not be reported as rule-modeled,
  executable, all-content, or roundtrip coverage.
- L4 maturity is tracked by `coverage/blue-book-2013-v3-l4-models.json`,
  `coverage/models/en-l4-*.json`, and the maturity report. Run
  `cargo run -p chemsema-casegen -- validate-l4-models` before reporting L4 progress.
  L4 means structured predicates/actions/priority/output boundaries exist; it is not public API
  execution and must not be counted as L5/L6/L7.
- A Blue Book leaf is "done" only when the entire reviewed section has been translated into
  executable rule records and implemented behavior: every normative proposition, exception,
  priority rule, output form, invalid/boundary condition, and bidirectional direction that the
  section defines must be represented. The implementer must generate reasonable positive,
  negative, and boundary cases from their understanding of the rule, then exercise those cases
  through the public API. A single source example, exact-name fixture, registry row, rule-card
  summary, or smoke test is never enough to call a leaf complete.
- `coverage/blue-book-2013-v3-l5-l7-public-roundtrip.json` and
  `coverage/roundtrip/en-l5l7-*.json` are now public fixture anchor ledgers only. They preserve
  useful public API regression examples, but they do not count as completed sections and must keep
  `countsForEvidenceV2`, `countsForStrictL5`, `countsForStrictL6`, and `countsForStrictL7` false.
  Run `cargo run -p chemsema-casegen -- validate-l5-l7-public-roundtrip` to ensure these anchors
  remain honest non-completion records.
- L5/L6/L7 fixture ledgers are regression anchors only. They do not define book completion. A leaf
  may be reported all-content-complete only after the whole frozen leaf passes the complete-section
  standard above, including public structure-to-name, public name-to-structure, graph/order
  invariants where applicable, and generated tests that would fail if an adjacent or weaker rule
  were substituted.
- Requested implementation probes such as "do 20 sections and time it" must be recorded before any
  progress claim. Use `coverage/strict-attempts/*.json` for a real attempt that has selected leaves,
  source pages, paraphrased rule understanding, generated positive/negative/boundary case intents,
  blockers, and explicit `countsForEvidenceV2: false`. Run
  `cargo run -p chemsema-casegen -- validate-strict-attempts` after adding or changing these files.
  A strict-attempt file is an audit artifact only: it may show that a leaf was investigated or found
  blocked, but it never increments Blue Book completion. Promote a leaf to all-content-complete only
  after implementing and testing the complete-section standard through public APIs.
- Do not require the user to issue one "continue" command per small implementation slice. After the
  strict-attempt layer has exposed a rule family, default implementation work must switch to
  macro-task mode: plan 20 to 50 large tasks for the frozen English Blue Book rather than hundreds
  or thousands of leaf-by-leaf prompts. A macro task should target a coherent rule engine family
  (for example one parent-selection system, one suffix/seniority family, one detachable-prefix
  family, one heterocycle subsystem, one stereochemistry subsystem, or one ion/radical subsystem)
  and may contain dozens or hundreds of leaf sections internally. The agent should keep working
  inside that macro task until it has either promoted all included leaves that truly satisfy the
  all-content standard, or recorded precise blockers for the remaining leaves. Intermediate
  subdomain commits are allowed for safety, but the user-facing progress bar must report the macro
  task and whole-book impact, not just the last small subdomain.
- A macro task handoff must state: planned leaf set and denominator, all-content-complete leaves,
  partial public API subdomains added, remaining blockers, validation commands run, commit ids, and
  the unchanged or changed whole-book all-content progress. If no all-content leaves were promoted,
  say so explicitly and explain why the work is still an infrastructure or subdomain advance rather
  than completed book progress.
- For batches `en-003`, `en-004`, and `en-005`, the validator must also pass the audit manifest under
  `coverage/audits/` and every uniquely named test in the matching section-evidence file. A generic
  rule-registry row or a shared family test without executable construction, parsing/validation,
  and graph semantics where applicable is not sufficient evidence for an individual completed leaf.
- Batch `en-006-p63-p73-specialized-250` is frozen but not accepted. It currently has 249/250
  active-batch leaves with section-specific evidence and 1/250 pending after the P-63 chalcogen re-promotion. A section-specific evidence
  case must distinguish that leaf's actual rule from adjacent leaves, cite its PDF page, assert a
  normative forward result, assert inverse semantics or an explicitly justified not-applicable
  direction, and include a boundary or rejection case. Reusing one family probe under many test
  names does not clear any en-006 leaf.
- `researchPdfPage` is only a body-page locator. It does not count as a reviewed citation, an
  implementation mapping, or completion. A verified en-006 leaf must promote the same visually
  checked page to `sourcePdfPage` and satisfy all section-specific evidence gates.
- Ordinary organic structures remain on `ChemicalGraphV1`. P-69 haptic coordination, bridging
  multicenter bonds, and other non-pairwise interactions require `ChemicalGraphV2`; deleting its
  `interactions` field or expanding an eta interaction into arbitrary ordinary bonds is not a valid
  roundtrip. Dative direction and V2 interaction roles are part of graph identity.
- P-9 stereochemical expansion remains on `ChemicalGraphV1` when the object is a stereochemical or
  conformational attribute of an ordinary organic graph rather than a new multicenter bonding
  interaction. New P-9 carriers must cite atoms, bonds, axes, planes, torsions, or atom sets
  explicitly and must be validated by `ChemicalGraphV1::validate`; they must not be hidden in V2
  interactions unless the chemistry is also a true multicenter interaction such as P-69.
- Normative implementation advances in fixed, explicitly requested batches of previously unmapped
  leaf sections. Record each batch under `coverage/batches/` and validate that all ids are unique
  catalog leaves. A normal batch handoff requires the entire requested batch to be all-content
  complete in both directions; mapping, `partial`, or `unsupported` records do not count. Batch `en-003` fixed
  100 leaves, batch `en-004` fixed 150 leaves, and batch `en-005` fixed 200 leaves; all of these and
  the earlier twenty-section batch files are immutable history after acceptance.
- The final stage remains complete bidirectional implementation of both frozen normative documents.
  Do not append a later implementation milestone that weakens or bypasses that completion gate.

## Test data governance

- `cases/TEST_DATA_SPEC.zh-CN.md` is authoritative for test records and assertion strength.
- A database or third-party engine name is `comparison-only` until a normative section is reviewed.
  Never promote it automatically to a gold expected name.
- Normative examples must be minimal transcriptions with section and page citations. Do not bulk-copy
  examples, prose, tables, images, OCR output, or an answer collection from a copyrighted source.
- Generated cases must be reproducible from a versioned Rust generator. Do not hand-edit generated
  JSONL files; regenerate them and update their manifest hash.
- Large external corpora stay in dedicated sibling data projects or ignored cache directories.
  Commit only their official source, version/license notes, retrieval time, byte length, record
  count, SHA-256, and deterministic sample ids.
- ChemRecords is the preferred real-structure stress corpus for naming coverage. The canonical
  local project is the sibling Windows project `D:\Projects\chemrecords` (visible to WSL as
  `/mnt/d/Projects/chemrecords`), with `/home/jiajun/chemrecords` treated only as a legacy upstream
  fallback. Do not vendor the full ChemRecords database into `chemsema-nomenclature`; consume it
  through `tools/research/query_chemrecords.py`, `tools/research/export_chemrecords_tsv.py`, or
  checked-in `comparison-only` samples under `cases/external/chemrecords/`.
- ChemRecords names are never normative by themselves. They may discover examples and regressions,
  but a test may become `gold-name` only after the relevant rule section has been independently
  reviewed and the expected name is justified from the rule database.
- `gold-name`, `gold-status`, `invariant-only`, and `comparison-only` are distinct assertions. Tests
  must not silently strengthen one category into another.
- Run `cargo run -p chemsema-casegen -- validate` before committing case changes. When the external
  cache is present, also run `cargo run -p chemsema-casegen -- validate-datasets`.
