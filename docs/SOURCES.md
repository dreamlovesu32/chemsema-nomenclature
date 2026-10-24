# Normative and comparison sources

This catalog contains links and intended uses. It does not copy the referenced publications.
Exact editions and section identifiers must be recorded beside every implemented rule.

Local verified research copies are described in [`../reference/README.md`](../reference/README.md).
The PDFs themselves are ignored by Git to avoid redistributing copyrighted reference books.

## English nomenclature — normative starting points

- IUPAC Blue Book, *Nomenclature of Organic Chemistry: IUPAC Recommendations and Preferred
  Names 2013* (HTML): <https://iupac.qmul.ac.uk/BlueBook/>
- Blue Book V3 PDF: <https://iupac.qmul.ac.uk/BlueBook/PDF/BlueBookV3.pdf>
- V3 web corrections (since December 2023): <https://iupac.qmul.ac.uk/BlueBook/changes2.html>
- Consolidated printed-book errata: <https://iupac.qmul.ac.uk/bibliog/BBerrors.html>
- IUPAC Brief Guides hub: <https://iupac.org/what-we-do/nomenclature/brief-guides/>
- Organic nomenclature Brief Guide v1.1 (June 2021):
  <https://iupac.org/wp-content/uploads/2021/06/Organic-Brief-Guide-brochure_v1.1_June2021.pdf>
- IUPAC Red Book, *Nomenclature of Inorganic Chemistry: IUPAC Recommendations 2005*:
  <https://iupac.org/wp-content/uploads/2016/07/Red_Book_2005.pdf>

The Blue Book is normative for this project's initial English research. The Brief Guide is an
orientation and coverage map, not a replacement for the full rules.
Where a Blue Book rule explicitly delegates an inorganic table or sequence, the cited Red Book is
used only for that delegated datum. For P-69.4, Red Book Table X supplies the element `a` terms;
the Blue Book still controls the metallacycle construction and its Groups 2-12 scope.
The exact PDF and correction-page hashes used for current evidence are frozen in
`coverage/blue-book-2013-v3-corrections-2026-07-20.json`; a changed upstream page triggers a new
snapshot and targeted revalidation rather than silently changing existing rule evidence.

### Revalidated local English baseline (2026-10-23, EN-PLAN-1 A01)

All three original byte hashes were recomputed and matched that frozen manifest:

- PDF: `reference/normative/en/IUPAC_Blue_Book_2013_V3.pdf`, 1149 PDF pages.
- V3 corrections: `tmp/bluebook-corrections-2026-07-20/changes2.html`.
- Consolidated errata: `tmp/bluebook-corrections-2026-07-20/BBerrors.html`.

The correction HTML caches are local ignored research material, not newly downloaded substitutes.
Live pages fetched on 2026-10-23 have different hashes and were retained separately under the work
run directory; they are **not adopted** into the frozen rule set. A rule implementation must read
applicable entries in the frozen correction caches, not silently consult only the newest page.
PDF page numbers in development evidence are one-based file pages; do not assume a universal offset
to printed page labels. The P-1 title, P-10 introduction and P-11 start are on PDF page 48; Table 1.1
and P-12.1 start are on page 49; P-12.2/.3/.4 are on page 53. The PDF table was visually checked.

Scope was personally reread on pages 48–53 (P-10/P-11/P-12). Natural-product parent nomenclature is
included, while a PIN must not be claimed where this edition has not defined one. A rule record or
source heading alone is not evidence of a complete molecule generator.

## Chinese nomenclature — normative starting point

- Chinese Chemical Society announcement for 《有机化合物命名原则2017》:
  <https://www.chemsoc.org.cn/news/internal/a2183.html>
- Chinese Chemical Society cloud library reading entry:
  <https://www.chemsoc.org.cn/library/copy/24.html>

The 2017 rules are the initial authority for Chinese output. Record differences from IUPAC 2013
explicitly; do not assume the two editions are a word-for-word bilingual pair.

## SMILES input semantics

- OpenSMILES specification: <https://opensmiles.org/opensmiles.html>
- Daylight SMILES theory: <https://www.daylight.com/dayhtml/doc/theory/theory.smiles.html>

SMILES defines how the input structure is represented. It does not define the systematic name.
Equivalent SMILES must be normalized to an equivalent semantic graph before naming.

### Aromatic hydrogen ingress correction (2026-10-24)

Daylight SMILES Theory 3.4.1--3.4.3 was read directly and cached with its hash in
the EN-PLAN-1 work run `20261024-local-reference-corpus`. Bare aromatic `n`
has no attached H; pyrrolic H requires `[nH]` or an actual H neighbour.
OpenSMILES 3.1.5/3.5.2 supplies the normal-valence/aromatic representation
boundary for neutral thiophene sulfur: two aromatic neighbours do not imply H.
`smiles::hydrogen_counts` now preserves these states instead of borrowing the
aliphatic/trivalent defaults. Explicit bracket H, charge and isotope handling
remain separate. This corrects the actual public SMILES-to-graph ingress, not
the nomenclature edition or a retained-name lookup.

Frozen Blue Book P-22.2.1 Table 2.2, PDF pages 146--147, was reread for the
independent pyridine/furan/thiophene and indicated-H parent checks. Literal
graphs in `tests/smiles_aromatic_hydrogen.rs` do not call a name parser to obtain
their targets. Full aromaticity validation, other aromatic-element defaults,
and the existing large-structure naming timeouts are still open.

The same source review exposed a separate representation join: retained P-22.2.1
parents were recognized only by their stored Kekule bond orders. The shared
`chemistry::same_mancude_monocycle_representation` now compares certified neutral
simple-ring aromatic/Kekule forms with unchanged H/isotope/charge/connectivity.
The certificate requires two ring neighbours, compatible pi-electron roles and
4n+2 electrons; saturated, antiaromatic, fused, charged and stereo-bearing
nonexact comparisons remain outside it. Both retained and PIN vocabulary
recognition consume this helper. No public input graph is mutated.

## Comparison tools — non-normative

These sources may be used to generate comparison reports and identify disagreements. A majority
vote among software packages is not a normative decision. RDKit currently provides no general
structure-to-IUPAC-name generator.

## Citation record required for every rule

Each executable rule should eventually have a machine-readable record containing:

```text
rule_id
language_scope
source_title
source_edition
source_section
source_url_or_bibliographic_id
preconditions
decision
exceptions
coverage_status
tests
```
