# PDF extraction audit - 2026-07-22

This audit was generated after rerunning the Blue Book source extractor with
multi-candidate detection enabled.

## Current result

- Leaf sections audited: 1098
- Clean single-candidate raw extracts: 331
- Suspicious manifest records: 767
  - Ambiguous heading candidates: 762
  - Implicit-parent candidates: 5
  - Missing: 0
- Rule-doc suspicious records from historical generated cards after review overrides: 694
- Strict rule-doc cards still suspicious/unreviewed after review overrides: 475
- Review overrides applied: 100

Machine-readable full report:

- `coverage/audits/pdf-extraction-audit-2026-07-22.json`

Review batch records:

- `coverage/audits/pdf-extraction-review-2026-07-22-batch-001.json`
- `coverage/audits/pdf-extraction-review-2026-07-22-batch-001.md`
- `coverage/audits/pdf-extraction-review-2026-07-22-batch-001-pdf-text-resolution.json`
- `coverage/audits/pdf-extraction-review-2026-07-22-batch-001-pdf-text-resolution.md`

## Batch 001 review result

- Requested records: 100
- Auto-verified: 94
- Needs manual page review after first automated pass: 6

## Batch 001 PDF-text resolution result

- Requested records: 6
- PDF-text verified: 6
- Needs manual page review after PDF-text resolution: 0

These six records were not sent to the user for review.  They were resolved by
checking the embedded PDF text candidates:

- `P-15.3.3`: corrected from the table-of-contents line on PDF page 95 to the
  body span on PDF pages 105-106.
- `P-16.9.5`: confirmed on PDF page 138; the body heading is phrased as
  “Primes also occur”.
- `P-21.2.3`: corrected from the table-of-contents line on PDF page 141 to the
  body span on PDF pages 142-143.
- `P-22.2.3`: corrected from the table-of-contents line on PDF page 145 to the
  body span on PDF pages 153-155.
- `P-22.2.7`: corrected from the table-of-contents line on PDF page 145 to the
  body span on PDF pages 157-158.
- `P-23.5.2`: confirmed on PDF page 167; the selected span is body text even
  though the context heuristic was conservative.

## Manifest suspicious records by chapter

| Chapter | Count |
|---|---:|
| P-01 | 68 |
| P-02 | 135 |
| P-03 | 37 |
| P-04 | 48 |
| P-05 | 43 |
| P-06 | 212 |
| P-07 | 58 |
| P-08 | 11 |
| P-09 | 69 |
| P-10 | 86 |

## Remaining strict-unreviewed hotspots by section prefix

| Prefix | Count |
|---|---:|
| P-65 | 46 |
| P-68 | 44 |
| P-66 | 40 |
| P-25 | 34 |
| P-44 | 28 |
| P-67 | 25 |
| P-24 | 24 |
| P-29 | 16 |
| P-31 | 16 |
| P-72 | 15 |
| P-73 | 15 |
| P-71 | 14 |
| P-27 | 12 |
| P-26 | 10 |
| P-45 | 10 |

## Interpretation

The previous extraction strategy often treated duplicated section identifiers as
valid heading candidates and historically selected the longest span. That is not
safe: the longest span can be a later appendix, prefix table, example reference,
or cross-reference rather than the body rule.

The new policy is:

- Multiple heading candidates are `raw-suspicious`.
- Suspicious raw extraction cannot support strict rule promotion.
- A strict card must be backed by reviewed source pages (`raw-verified`,
  `rule-ready`, `manual-verified`, `auto-verified`, or `pdf-text-verified`
  review override), or the strict source claim must be repaired before further
  implementation work.

## Next recommended remediation

Continue review batches over the remaining strict-unreviewed list in the JSON
report. Prioritize high-count prefixes such as P-65, P-68, and P-66, plus any
records whose old pages jump far from the selected body page.
