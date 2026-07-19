# Architecture draft

## Pipeline

```text
SMILES input
  -> syntax and dialect validation
  -> owned molecule graph
  -> chemistry perception and explicit assumptions
  -> shared nomenclature analysis
       parent candidates
       characteristic groups and seniority
       numbering candidates
       substituent tree
       stereochemical descriptors
       retained-name candidates
  -> language-neutral naming plan with rule trace
       -> English realizer (IUPAC rule set)
       -> Chinese realizer (CCS 2017 rule set)
  -> structured result + trace + coverage status
```

## Why the shared layer matters

Most of the computational difficulty is not vocabulary translation. It is selecting and ranking
chemical objects. English and Chinese should share graph traversal, candidate enumeration,
symmetry breaking, locant comparison, stereochemistry, and a language-neutral description of the
chosen name. A language rule may override a shared decision only with an explicit source citation.

## Proposed modules

- `input`: SMILES dialect contract and graph conversion boundary.
- `graph`: stable atom, bond, component, isotope, charge, radical, aromaticity, and stereo model.
- `perception`: rings, functional features, parent candidates, and stereochemical facts.
- `rules`: versioned rule records and decision predicates.
- `planner`: language-neutral candidate generation, ranking, and decision trace.
- `language::en`: English morphology, punctuation, elision, and retained forms.
- `language::zh`: Chinese morphology, ordering, punctuation, and retained forms.
- `trace`: source sections, assumptions, rejected candidates, and unsupported reasons.
- `oracle`: optional research-only adapters; never linked into the production core by default.

## API boundary

The public API should support both SMILES and a future ChemSema graph without making the naming
engine depend on RDKit types. The current Rust crate defines only the request/result vocabulary;
the graph and rule schemas must be researched before implementation.

## Determinism

For a fixed rule-set version and fully specified molecular graph, output and trace must be
deterministic. Input atom order and equivalent SMILES traversal order must not affect the result.

## Unsupported is a first-class result

Coverage is introduced rule family by rule family. If any required choice depends on an uncovered
rule, the engine returns `unsupported` with the blocking feature and rule area. It must not emit a
partial-looking final name unless the caller explicitly requests a diagnostic partial plan.

