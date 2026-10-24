# English IUPAC Blue Book 2013 V3 rule-document cards

This directory is generated from the local research cache and the frozen section
catalog. It is designed to be commit-ready: it contains independent rule
summaries, pseudocode scaffolds, citations, hashes, audit metadata, and structure
lookup counts, but not bulk copied source text.

Generated at: `2026-07-23`

## Scope

EN-PLAN-1 implementation ownership is inherited from `development-ownership.json`.
Resolve a card's `owning_step` by the longest section-prefix match with a section
boundary, then the chapter default. Subparagraph rules and exceptions inherit
that owner unless their existing rule record documents a more specific dependency.
The shared obligations require graph semantics, candidate selection, typed plans,
independent parsing and final integration; no family is exempt because its main
owner is elsewhere. This compact profile avoids rewriting all historical cards.
It assigns work only: it does not mean the original text was read or implemented.
Historical status counts below are not current acceptance or progress.

- Leaf rule cards: 1098
- Rule set: `en-iupac-blue-book-2013-v3`
- Machine index: `rule-doc-index.json`
- Machine full records: `rule-docs.jsonl`
- Structure summary: `structure-resolution-summary.json`
- Human cards: `sections/<chapter>/<section>.md`

## Status counts

- `strict-verified-existing-card`: 1098

## Family counts

- `appendix-reference-data`: 3
- `biochemical-nomenclature`: 210
- `characteristic-group-nomenclature`: 78
- `characteristic-groups`: 52
- `general-principles`: 106
- `ions-radicals-isotopes-stereo`: 87
- `name-construction`: 81
- `natural-products`: 37
- `parent-hydrides`: 177
- `pin-selection`: 79
- `specific-compound-classes`: 188

## Important interpretation

These cards are not claims that every rule is implemented. They are the audit
surface for implementation. A card becomes strict only after section-specific
predicates, priority, conflicts, generated tests, and bidirectional
`ChemicalGraphV1` behavior are reviewed and promoted to the evidence ledger.

Unresolved fallback-boundary cards: 0. Reviewed
nonstandard boundary exceptions: 22.
Cards with unresolved fallback, ambiguous, or suspicious source extraction must
be audited before rule promotion because the PDF text boundary was not a
reviewed body-heading match.

## Structure lookup summary

- Candidate references: 3936
- Resolved references: 1807
- Unresolved references: 2129
- Unique queried names: 2207
- Unique resolved names: 1080
- Unique unresolved names: 1127
- Providers: PubChem PUG REST, OPSIN web service, NCI/Cactus CIR

Concrete source example names and raw lookup payloads remain in the ignored local
research cache. The committed rule docs carry counts and stable section links.
