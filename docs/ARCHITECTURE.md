# Architecture draft

The stable bidirectional structure boundary is specified in
[`CHEMICAL_GRAPH_V1.zh-CN.md`](CHEMICAL_GRAPH_V1.zh-CN.md). SMILES and editor documents are
adapters to that graph contract, not the internal naming model.

Structures with haptic coordination, bridging multicenter bonds, or other non-pairwise
interactions use the versioned extension in
[`CHEMICAL_GRAPH_V2.zh-CN.md`](CHEMICAL_GRAPH_V2.zh-CN.md). V1 remains the normal organic graph;
interaction-bearing V2 graphs cannot be silently downgraded.

Executable rule boundaries and the implementation sequence are specified in
[`RULE_ENGINE_SPEC.zh-CN.md`](RULE_ENGINE_SPEC.zh-CN.md) and
[`ROADMAP.zh-CN.md`](ROADMAP.zh-CN.md).

## Pipeline

```text
SMILES input
  -> syntax and dialect validation
  -> owned molecule graph
  -> chemistry perception and explicit assumptions
  -> language-neutral chemistry facts
       paths, rings, characteristic-group occurrences, symmetry and stereo facts
       -> English candidate construction, policy and ranking (IUPAC rule set)
            -> English naming plan and realizer
       -> Chinese candidate construction, policy and ranking (CCS 2017 rule set)
            -> Chinese naming plan and realizer
  -> structured result + trace + coverage status
```

## Why the shared layer matters

Most of the computational difficulty is not vocabulary translation. It is constructing, selecting,
and ranking chemical objects. English and Chinese share graph primitives, chemistry perception,
symmetry analysis, and language-neutral chemical facts. Candidate eligibility and construction are
language-specific by default, as are parent selection, characteristic-group seniority, numbering,
retained-name selection, and name construction. A shared candidate generator is permitted only when
both authorities independently support the same candidate domain. Candidate collections are
semantically unordered; traversal or container order never breaks a tie.

## Proposed modules

- `input`: SMILES dialect contract and graph conversion boundary.
- `graph`: stable atom, bond, component, isotope, charge, radical, aromaticity, and stereo model.
- `perception`: rings, functional features, parent candidates, and stereochemical facts.
- `rules`: versioned rule records and decision predicates.
- `planner`: unordered candidate-domain support and language-specific decision execution.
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
