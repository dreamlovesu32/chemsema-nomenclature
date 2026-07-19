# Normative coverage catalogs

`blue-book-2013-v3-sections.json` is generated from PDF table-of-contents pages 2-36 by
`tools/research/extract_blue_book_toc.py`. Its 1,098 leaf sections (1,095 numbered sections plus
three appendices) are the fixed denominator for
chapter-level Blue Book coverage. A leaf can be marked complete only when every normative rule
within it is `verified` or has a reviewed `not-applicable` record in both supported directions.

Top-level engineering milestones, test counts, molecule counts, and partial examples never change
this denominator and are not normative coverage percentages. If implementation reaches only part of
a leaf section, that leaf remains incomplete.

`blue-book-2013-v3-implementation.json` is the audited overlay. Direction statuses are
`unsupported`, `partial`, `verified`, or `not-applicable`. Only a record whose two directions are
both `verified` or reviewed `not-applicable` contributes one completed leaf. Run:

```text
cargo run -p chemsema-casegen -- validate-coverage
```

The command validates the source PDF hash, frozen counts, overlay ids and statuses, and prints the
strict book percentage.

`audits/` contains the evidence manifests required by newer batches. For `en-003`, validation also
requires every one of the 100 leaves to occur in exactly one PDF/API group and to have its own
`en003_<section>` executable test. A registry row without those artifacts cannot clear the batch.

`batches/` contains fixed implementation batches drawn from the previously unmapped denominator.
The first two immutable historical batches contain twenty leaves each. Starting with
`en-003-p10-p24-foundation-100`, the active batch size is one hundred: all 100 of its original 993
unmapped leaves must be bidirectionally verified before handoff. Mapping, `partial`, and
`unsupported` do not count toward the one-hundred-section delivery.

The extractor is a research-time adapter. Python and `pypdf` are not runtime dependencies of the
Rust library.
