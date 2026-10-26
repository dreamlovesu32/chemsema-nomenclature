> Current execution and acceptance policy: [AGENTS](../AGENTS.md), [workflow](../docs/DEVELOPMENT_WORKFLOW.zh-CN.md). This catalog locates historical assets; its scripts are optional diagnostics, not a required per-package scoring ritual.

# Normative coverage catalogs

`blue-book-2013-v3-sections.json` is generated from PDF table-of-contents pages 2-36 by
`tools/research/extract_blue_book_toc.py`. Its 1,098 leaf sections (1,095 numbered sections plus
three appendices) are the fixed denominator for
chapter-level Blue Book coverage. A leaf can be marked complete only when every normative rule
within it is `verified` or has a reviewed `not-applicable` record in both supported directions.

Top-level engineering milestones, test counts, molecule counts, and partial examples never change
this denominator and are not normative coverage percentages. If implementation reaches only part of
a leaf section, that leaf remains incomplete.

`blue-book-2013-v3-implementation.json` is the evidence-v1 historical mapping overlay. Direction
statuses are `unsupported`, `partial`, `verified`, or `not-applicable`; previous `verified` values
are retained for history but no longer contribute to strict progress.

`blue-book-2013-v3-evidence-v2.json` is a historical evidence index, not the current completion authority. Its record format describes exact
propositions, pages, implementation symbols, public entry points, unique section-specific tests,
positive/negative/boundary cases, and four bidirectional/order invariants. Run:

The ledger may include reviewed record batches from `coverage/evidence/`. Included paths cannot be
absolute or traverse outside `coverage/`; batch ids, leaf ids, and test functions must remain unique.

`blue-book-2013-v3-corrections-2026-07-20.json` freezes the exact PDF and official correction-page
hashes used by evidence-v2. An upstream errata update requires a new snapshot plus targeted
revalidation; historical evidence is never silently interpreted against a moving web page.

`blue-book-2013-v3-section-audit.json` is the section audit database. It connects every strict
evidence-v2 leaf to reviewed pages, rule cards, conflict status, and a priority profile. It also
records the conflict policy used when official corrections, explicit exceptions, specific sections,
preferred/general name modes, or strict parsing boundaries overlap. A suspected real contradiction
must be recorded there and must block strict promotion until resolved.

`priority/blue-book-2013-v3-priority.json` is the machine-readable priority and conflict ledger for
English IUPAC Blue Book 2013. It records rule-specific priority chains, applicability boundaries,
known divergences from other authorities, official source locators, implementation references, and
tests. Runtime code must not choose between competing valid names by candidate order, atom id order,
or undocumented convention; if the ordering is rule-specific, it belongs in this ledger or in an
equivalent cited audit/rule-card entry. The initial profiles cover P-74 zwitterions, P-75 radical
ions, and P-77 salts, including the P-77.1.2 preferred substitutive method vs. P-77.1.3 traditional
fallback boundary.

`rule-cards/en-iupac-blue-book-2013-v3.json` stores concise executable summaries in English plus
developer-facing Chinese notes. These cards are not copied book text or a substitute Chinese
authority; they are the searchable research layer used to avoid reopening the PDF for every audit
question. The detailed code and test mapping remains in evidence-v2 records, and the section audit
database points to those records.

`chapter-plans/en-whole-book-gap-audit.json` is the global anti-overclaim ledger. It records, by
chapter, whether every frozen leaf has raw source text, examples, Phase 1 source location,
evidence-v2 completion, a non-completion strict-attempt record, or a non-completion public fixture
anchor. Its `unaccountedAfterThisAudit` list is a historical inventory check; its emptiness alone does not establish implementation or current progress. This file is not implementation evidence; only evidence-v2 changes
historical ledger classifications; current acceptance still requires real public behavior.

```text
cargo run -p chemsema-casegen -- validate-coverage
```

The command validates the source PDF hash, frozen counts, overlay ids and statuses, evidence-v2
records, section audit records, rule cards, conflict-policy metadata, and strict book percentage.

`audits/` contains evidence-v1 historical manifests for `en-003`, `en-004`, and `en-005`. They prove
that implementation artifacts exist but do not clear leaves. Those leaves must be promoted one by
one into evidence-v2; shared family smoke tests and renamed macro invocations receive no credit.

`batches/` contains fixed implementation batches drawn from the previously unmapped denominator.
The first two immutable historical batches contain twenty leaves each. Batch `en-003` contains 100
of its original 993 unmapped leaves. Batch `en-004-p24-p32-advanced-150` contains 150 of the 893
leaves unmapped at its start. Batch `en-005-p32-p63-preferred-200` contains 200 of the 743 leaves
unmapped at its start. These batch sizes are historical, not instructions for current handoffs. Current work follows shared-capability packages; partial and unsupported behavior must remain explicit.

Batch `en-006-p63-p73-specialized-250` freezes the next 250 catalog-difference leaves from P-63.5
through P-73.2.1. It is a historical batch, not an active development assignment. Its claims need
section-specific normative evidence rather than renamed shared smoke tests.

All 250 entries now carry a non-crediting `researchPdfPage` locator. It records where review starts;
it is not an accepted source citation and does not change coverage. Promotion to `verified` requires
the accepted `sourcePdfPage` to match the visually reviewed locator plus the section-specific
forward, inverse, and boundary evidence required by `AGENTS.md`.

The extractor is a research-time adapter. Python and `pypdf` are not runtime dependencies of the
Rust library.
