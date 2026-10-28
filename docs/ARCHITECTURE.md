# Architecture

The stable bidirectional structure boundary is specified in
[`CHEMICAL_GRAPH_V1.zh-CN.md`](CHEMICAL_GRAPH_V1.zh-CN.md). SMILES and editor documents are
adapters to that graph contract, not the internal naming model.

Structures with haptic coordination, bridging multicenter bonds, or other non-pairwise
interactions use the versioned extension in
[`CHEMICAL_GRAPH_V2.zh-CN.md`](CHEMICAL_GRAPH_V2.zh-CN.md). V1 remains the normal organic graph;
interaction-bearing V2 graphs cannot be silently downgraded.

Executable rule boundaries and development workflow are specified in
[`RULE_ENGINE_SPEC.zh-CN.md`](RULE_ENGINE_SPEC.zh-CN.md) and
[`DEVELOPMENT_WORKFLOW.zh-CN.md`](DEVELOPMENT_WORKFLOW.zh-CN.md).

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
- `perception`: rings, functional occurrences, symmetry and stereochemical facts; parent eligibility belongs to language-specific candidate builders.
- `rules`: versioned rule records and decision predicates.
- `planner`: unordered candidate-domain support and language-specific decision execution.
- `language::en`: English morphology, punctuation, elision, and retained forms.
- `language::zh`: Chinese morphology, ordering, punctuation, and retained forms.
- `trace`: source sections, assumptions, rejected candidates, and unsupported reasons.
- `oracle`: optional research-only adapters; never linked into the production core by default.

## API boundary

`ChemicalGraphV1` is the stable public naming boundary. `NomenclatureEngine::name_graph` and
`NomenclatureEngine::parse_name` are the two authoritative directions; the free functions
`structure_to_name` and `name_to_structure` provide the same contract without requiring callers to
construct an engine. `name_smiles` is only an adapter that parses SMILES into the graph first.

The engine never depends on RDKit or editor-native types. A ChemSema document, SMILES, Molfile, or
another exchange format must be converted to the versioned graph contract before naming. Reverse
parsing returns a graph, not a format-specific serialization. English and Chinese select independent
rule sets through `NamingOptions`; unsupported languages or structures fail explicitly.

## Determinism

For a fixed rule-set version and fully specified molecular graph, output and trace must be
deterministic. Input atom order and equivalent SMILES traversal order must not affect the result.

## Unsupported is a first-class result

Coverage is introduced rule family by rule family. If any required choice depends on an uncovered
rule, the engine returns `unsupported` with the blocking feature and rule area. It must not emit a
partial-looking final name unless the caller explicitly requests a diagnostic partial plan.

Appendix and P-10 source-topic catalogs are reference metadata, not molecular
naming implementations. Their legacy `canonical_name` strings identify historical
representatives only. The graph constructors and name/graph conversion helpers
for those representatives return `unsupported`; a source-section tag cannot turn
an ordinary molecule into a chapter title. Real structural retained-name
inventories remain distinct from these nonchemical topic catalogs.


## Structured naming and direct parsing

Chemical facts record overlapping occurrences and their original atoms without assigning a principal group. Language-specific candidate builders select applicable parent families; ordered, source-backed criteria compare candidates. Equal keys permit an internal representative only when chemical equivalence is established. A potentially better unsupported candidate must not silently grant PIN status to a successful alternative.

A mapped plan retains parent atoms, atom-to-locant mappings, functional roles, recursive child plans, bond orders and attachment points. Lexical hints are not a substitute for those structures. A language-specific name AST preserves group boundaries, multiplicity, omitted locants and enclosing marks until final rendering. Do not reconstruct chemical decisions by splitting a previously rendered name.

Name interpretation constructs the graph from grammar and semantic actions. Qualification of the supplied spelling and optional canonical naming are separate analyses. A valid General spelling does not borrow PIN properties from its normalized output; failure to regenerate a PIN does not erase a uniquely interpreted graph.

## Operation context and migration boundaries

Internal naming operations may use explicit private contexts or reference views. Original input isotope, charge, stereo and atom identity remain intact; user-supplied tags cannot enable internal bypasses. Charge-neutral reference views do not redefine the actual charged molecular input.

Migrate one declared structural domain through shared facts, candidates, plan, generation and direct parsing, retiring the same-domain legacy route. Family-specific algorithms may differ, but they must consume compatible structured objects and preserve failure reasons. A fallback must distinguish not-applicable from applicable-but-unimplemented, ambiguity, unresolved selection, resource limits and internal errors.

## Decision ownership and operation boundaries

An applicable naming domain has one owner for candidate comparison and qualification. Family-specific candidate generators may differ; dispatch order cannot replace their comparison when the domains overlap. Reuse existing typed attempt outcomes when migrating legacy routes, preserving the distinction between not applicable, unresolved, unimplemented, invalid input, resource exhaustion and internal failure. A boolean eligibility helper must not hide a failure that can change preferred-name status.

P45.5 compares complete realized names only after applicable earlier criteria remain tied. Its mapped organic consumer certifies standard bonding and excludes isotope/configuration criteria outside that scope; realization failures propagate. Complete original-graph parent maps surviving all earlier criteria remain available for General source qualification even when another map wins at P45.5. These certificates bind actual principal suffix sites and numbered atoms, not saved names; source syntax and pending designation obligations remain separate.

Operation contexts distinguish whole-molecule selection from source-bound prefix interpretation and private reference views. A context binds its original graph, relevant atom domain and attachment roles; it is not a user-controlled exemption. Principal-group and retained-parent competition must account for every relevant original arm, including arms outside the selected carbon parent. A prefix-local qualification cannot certify the complete molecule as a PIN.

The organic parent constructor distinguishes `CompleteMolecule`, a certified `CrossNAcidComponent`, and a `FunctionalPrefix` scope. Prefix scopes bind exact restored acyl OH sites or primary-amide sites and reuse the same terminal topology, parent candidates and chemical comparison. Remaining COOH groups keep their complete original atoms as carboxy prefixes; they are not removed along with restored OH. Whole-molecule P41 selection remains separate. A direct cross-N carbon-acid certificate requires the N attachment root and its acid sites to share a carbon component; an acid reached through a second N/O port belongs to a composite operation.

Parsing, supplied-name designation and optional canonical naming are separate operations. Failure of the last operation must remain visible without discarding a uniquely constructed graph or transferring the canonical result's designation to the supplied name.

Refactoring follows one executable domain at a time: establish independent graph expectations, extract a real shared responsibility, migrate its consumers and retire the same-domain duplicate path. Splitting files or adding forwarding wrappers alone does not establish these boundaries. Immutable graph-context caches may reuse topology and subgraph facts; they must not store fixture answers or use incidental labels as chemical identity.

These are implementation constraints, not a declaration that all existing routes already conform. Current findings and proposed changes belong in the separate engineering-advice documents reached through the development workflow; progress remains in its own status documents.

## Documentation boundaries

This file defines architecture, not a support matrix or development log. Dated migration notes and test results are in [development records](DEVELOPMENT_LOG.zh-CN.md); current work and limitations are reached through [status](PROGRESS.zh-CN.md). Update architectural contracts in place when they change rather than appending a checkpoint broadcast.
