# ChemSema Nomenclature

**English** · [中文](README.zh-CN.md) · [ChemSema](https://github.com/dreamlovesu32/chemsema) · [Apache-2.0](LICENSE)

**Research library · partial English coverage.** This Rust library generates names from molecular graphs and parses supported names back into structures. It is designed to let a reader trace a naming decision from the input graph to a particular rule and test case.

English IUPAC nomenclature is the active implementation. Chinese CCS nomenclature is planned as an independent rule system. Chinese documentation is available now. Chinese naming is still pending.

## What can I try?

| Question | Starting point |
| --- | --- |
| Which graph represents methane? | The [alkane cases](cases/normative/en/blue-book-2013-alkanes.jsonl) pair explicit graph data with expected names and section references. |
| Does a valid name have preferred status? | The [acyl tests](crates/chemsema-nomenclature/tests/acyl_public_roles.rs) exercise `2-aminopropanoyl` with general naming supported and preference unresolved. |
| Which structures share the same naming rules? | The [development log](docs/DEVELOPMENT_LOG.zh-CN.md) records tested families, counterexamples and remaining gaps. |

Support varies by family and direction. Selected hydrocarbons, ring systems, functional groups and ester networks have executable cases. Asymmetric ester networks and competing parent choices still have gaps. Never infer a preferred IUPAC name (PIN) solely from a successful parse or round trip.

## Run two focused tests

Use Rust 1.97 or later with Cargo. From the repository root, run

```sh
cargo test --locked -p chemsema-nomenclature --test english_alkanes
cargo test --locked -p chemsema-nomenclature --test acyl_public_roles
```

The first suite reads graph fixtures. The second checks how attachment sites and chemical roles affect naming, including rejection cases. These tests cover a small subset of the library.

## Use the Rust API

Start with [the public functions](crates/chemsema-nomenclature/src/lib.rs). Pair `structure_to_name` with `name_to_structure` for [V1 graphs](docs/CHEMICAL_GRAPH_V1.zh-CN.md), or `structure_v2_to_name` with `name_to_structure_v2` for [V2 graphs](docs/CHEMICAL_GRAPH_V2.zh-CN.md). Preserve failure information and check the designation separately. When comparing results, inspect connectivity, charge and stereochemistry as well as spelling.

## Report a counterexample

Include a minimal graph or unambiguous structure, the requested direction and name kind, actual output, expected result and a section reference. Distinguish a wrong structure from a valid alternative name. See the [source register](docs/SOURCES.md), [coverage notes](docs/COVERAGE.zh-CN.md), [documentation index](docs/README.md) and [third-party notice](NOTICE).
