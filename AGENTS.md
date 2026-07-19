# Repository instructions

This repository researches and implements bilingual systematic chemical nomenclature for
ChemSema. Read `README.md`, `docs/PROJECT_BRIEF.zh-CN.md`, `docs/SOURCES.md`,
`docs/ARCHITECTURE.md`, and `docs/INTEGRATION_CONTEXT.zh-CN.md` before changing code or research
records.

## Current status

- The repository is a research scaffold; no production naming algorithm exists yet.
- The first public input is SMILES, but naming operates on a parsed molecular graph, never on
  SMILES text patterns.
- English and Chinese nomenclature belong to one engine with a shared semantic naming plan and
  separate language realizers.
- English authority starts with IUPAC Blue Book 2013 plus its current web corrections.
- Chinese authority starts with the Chinese Chemical Society's 2017 organic nomenclature rules.
- Commercial engines and PubChem are test oracles only, not normative sources or runtime
  dependencies.
- No Python runtime dependency is allowed. Rust is the implementation language; C++ or Java may
  be used only for explicitly documented research adapters or comparison tools.

## Research discipline

- Do not copy large passages, tables, or complete examples from copyrighted reference works.
  Record a citation and section identifier, then express the executable rule independently.
- Every implemented rule needs a stable internal rule id, source edition, source section,
  preconditions, decision trace, positive cases, negative cases, and an explicit coverage status.
- Keep preferred IUPAC names, general systematic names, retained names, and common names distinct.
- Do not translate an English generated string to obtain a Chinese systematic name.
- Return `unsupported` for uncovered chemistry. A plausible-looking but untraceable name is a bug.
- Equivalent SMILES for the same fully specified molecular graph must converge before naming.
- Preserve isotope, charge, radical, aromaticity, tautomer, and stereochemical assumptions in the
  result trace.

## Engineering expectations

- Keep the core crate dependency-light and platform-neutral.
- Add focused tests with source citations before expanding a rule family.
- Run `cargo fmt --check` and `cargo test --workspace` before committing code changes.
- Do not add a remote, publish a package, or copy this code into ChemSema unless the user asks.
