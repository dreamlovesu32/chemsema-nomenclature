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

The Blue Book is normative for this project's initial English research. The Brief Guide is an
orientation and coverage map, not a replacement for the full rules.
The exact PDF and correction-page hashes used for current evidence are frozen in
`coverage/blue-book-2013-v3-corrections-2026-07-20.json`; a changed upstream page triggers a new
snapshot and targeted revalidation rather than silently changing existing rule evidence.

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

## Comparison tools — non-normative

- PubChem PUG REST: <https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest>
- OpenEye `OECreateIUPACName`:
  <https://docs.eyesopen.com/toolkits/cpp/lexichemtk/OEIUPACFunctions/OECreateIUPACName.html>
- ChemAxon Structure to Name:
  <https://docs.chemaxon.com/latest/structure-to-name_user-guide.html>
- RDKit chemistry API: <https://www.rdkit.org/docs/source/rdkit.Chem.html>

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
