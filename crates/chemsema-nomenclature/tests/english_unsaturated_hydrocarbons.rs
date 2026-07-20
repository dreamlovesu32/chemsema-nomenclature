use chemsema_nomenclature::english::name_hydrocarbon;
use chemsema_nomenclature::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ComponentV1, RadicalState,
};
use chemsema_nomenclature::{ChemicalGraphV1, NamingFailure};
use serde_json::Value;
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};

fn workspace_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("workspace root")
}

fn read_cases(relative: &str) -> Vec<Value> {
    let path = workspace_root().join(relative);
    BufReader::new(File::open(path).expect("case corpus"))
        .lines()
        .filter_map(|line| {
            let line = line.expect("case line");
            (!line.trim().is_empty()).then(|| serde_json::from_str(&line).expect("case JSON"))
        })
        .collect()
}

fn hydrocarbon(carbons: usize, edges: &[(usize, usize, BondKind)]) -> ChemicalGraphV1 {
    let mut valence = vec![0usize; carbons];
    for &(left, right, kind) in edges {
        let order = match kind {
            BondKind::Single => 1,
            BondKind::Double => 2,
            BondKind::Triple => 3,
            _ => panic!("test hydrocarbon supports bond orders one through three"),
        };
        valence[left] += order;
        valence[right] += order;
    }
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: valence
            .into_iter()
            .enumerate()
            .map(|(index, valence)| AtomV1 {
                id: format!("a{}", index + 1),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: (4 - valence) as u8,
            })
            .collect(),
        bonds: edges
            .iter()
            .enumerate()
            .map(|(index, &(left, right, kind))| BondV1 {
                id: format!("b{}", index + 1),
                atoms: [format!("a{}", left + 1), format!("a{}", right + 1)],
                kind,
                dative_direction: None,
            })
            .collect(),
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: (1..=carbons).map(|index| format!("a{index}")).collect(),
            count: 1,
        }],
        assumptions: Vec::new(),
    }
}

fn chain(kinds: &[BondKind]) -> ChemicalGraphV1 {
    let edges: Vec<(usize, usize, BondKind)> = kinds
        .iter()
        .copied()
        .enumerate()
        .map(|(index, kind)| (index, index + 1, kind))
        .collect();
    hydrocarbon(kinds.len() + 1, &edges)
}

fn relabel_and_reverse(graph: &ChemicalGraphV1) -> ChemicalGraphV1 {
    let mut changed = graph.clone();
    let mapping: BTreeMap<String, String> = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| {
            (
                atom.id.clone(),
                format!("x{}", graph.atoms.len().saturating_sub(index)),
            )
        })
        .collect();
    changed.atoms.reverse();
    for atom in &mut changed.atoms {
        atom.id = mapping[&atom.id].clone();
    }
    changed.bonds.reverse();
    for (index, bond) in changed.bonds.iter_mut().enumerate() {
        bond.id = format!("y{}", index + 1);
        bond.atoms = [
            mapping[&bond.atoms[1]].clone(),
            mapping[&bond.atoms[0]].clone(),
        ];
    }
    for component in &mut changed.components {
        component.atoms.reverse();
        for atom in &mut component.atoms {
            *atom = mapping[atom].clone();
        }
    }
    changed
}

fn valid_linear_bond_sequences(length: usize) -> Vec<Vec<BondKind>> {
    fn extend(length: usize, current: &mut Vec<BondKind>, output: &mut Vec<Vec<BondKind>>) {
        if current.len() == length {
            if current.iter().any(|kind| *kind != BondKind::Single) {
                output.push(current.clone());
            }
            return;
        }
        for (kind, order) in [
            (BondKind::Single, 1usize),
            (BondKind::Double, 2),
            (BondKind::Triple, 3),
        ] {
            let previous_order = current.last().map_or(0, |previous| match previous {
                BondKind::Single => 1,
                BondKind::Double => 2,
                BondKind::Triple => 3,
                _ => unreachable!(),
            });
            if previous_order + order <= 4 {
                current.push(kind);
                extend(length, current, output);
                current.pop();
            }
        }
    }
    let mut output = Vec::new();
    extend(length, &mut Vec::new(), &mut output);
    output
}

fn assert_name(graph: ChemicalGraphV1, expected: &str) {
    let result = name_hydrocarbon(&graph).unwrap_or_else(|error| panic!("{expected}: {error:?}"));
    assert_eq!(result.name, expected);
    assert!(
        result
            .decisions
            .iter()
            .any(|decision| decision.rule_id.starts_with("en.iupac2013.p31"))
    );
}

#[test]
fn blue_book_unsaturated_gold_names_are_generated() {
    let cases = read_cases("cases/normative/en/blue-book-2013-unsaturated-hydrocarbons.jsonl");
    assert_eq!(cases.len(), 5);
    for case in cases {
        let graph: ChemicalGraphV1 =
            serde_json::from_value(case["structure"]["graph"].clone()).expect("graph");
        let expected = case["assertions"][0]["name"].as_str().expect("gold name");
        assert_name(graph, expected);
    }
}

#[test]
fn generated_c1_c10_alkanes_with_one_replaced_multiple_bond_are_named() {
    let cases = read_cases("cases/generated/alkanes-c01-c10.jsonl");
    let mut checked = 0usize;
    for case in cases {
        let base: ChemicalGraphV1 =
            serde_json::from_value(case["structure"]["graph"].clone()).expect("generated graph");
        for bond_index in 0..base.bonds.len() {
            for (kind, hydrogen_cost) in [(BondKind::Double, 1u8), (BondKind::Triple, 2u8)] {
                let mut graph = base.clone();
                let endpoints = graph.bonds[bond_index].atoms.clone();
                let left = graph
                    .atoms
                    .iter()
                    .position(|atom| atom.id == endpoints[0])
                    .expect("left endpoint");
                let right = graph
                    .atoms
                    .iter()
                    .position(|atom| atom.id == endpoints[1])
                    .expect("right endpoint");
                if graph.atoms[left].implicit_hydrogens < hydrogen_cost
                    || graph.atoms[right].implicit_hydrogens < hydrogen_cost
                {
                    continue;
                }
                graph.bonds[bond_index].kind = kind;
                graph.atoms[left].implicit_hydrogens -= hydrogen_cost;
                graph.atoms[right].implicit_hydrogens -= hydrogen_cost;
                let named = name_hydrocarbon(&graph).unwrap_or_else(|error| {
                    panic!("{} bond {bond_index} {kind:?}: {error:?}", case["id"])
                });
                let relabeled = name_hydrocarbon(&relabel_and_reverse(&graph))
                    .expect("relabeled generated unsaturated graph");
                assert_eq!(named.name, relabeled.name, "{}", case["id"]);
                checked += 1;
            }
        }
    }
    eprintln!("generated branched single-multiple-bond variants: {checked}");
    assert!(checked > 500);
}

#[test]
fn generated_branched_two_multiple_bond_variants_are_named() {
    let cases = read_cases("cases/generated/alkanes-c01-c10.jsonl");
    let mut checked = 0usize;
    for case in cases {
        let base: ChemicalGraphV1 =
            serde_json::from_value(case["structure"]["graph"].clone()).expect("generated graph");
        for left_bond in 0..base.bonds.len() {
            for right_bond in left_bond + 1..base.bonds.len() {
                for (left_kind, left_cost) in [(BondKind::Double, 1u8), (BondKind::Triple, 2u8)] {
                    for (right_kind, right_cost) in
                        [(BondKind::Double, 1u8), (BondKind::Triple, 2u8)]
                    {
                        let mut graph = base.clone();
                        let mut costs = BTreeMap::<String, u8>::new();
                        for (bond_index, kind, cost) in [
                            (left_bond, left_kind, left_cost),
                            (right_bond, right_kind, right_cost),
                        ] {
                            graph.bonds[bond_index].kind = kind;
                            for endpoint in graph.bonds[bond_index].atoms.clone() {
                                *costs.entry(endpoint).or_default() += cost;
                            }
                        }
                        if costs.iter().any(|(id, cost)| {
                            graph
                                .atoms
                                .iter()
                                .find(|atom| atom.id == *id)
                                .is_none_or(|atom| atom.implicit_hydrogens < *cost)
                        }) {
                            continue;
                        }
                        for atom in &mut graph.atoms {
                            atom.implicit_hydrogens -= costs.get(&atom.id).copied().unwrap_or(0);
                        }
                        let named = name_hydrocarbon(&graph).unwrap_or_else(|error| {
                            panic!(
                                "{} bonds {left_bond}/{right_bond} {left_kind:?}/{right_kind:?}: {error:?}",
                                case["id"]
                            )
                        });
                        let relabeled = name_hydrocarbon(&relabel_and_reverse(&graph))
                            .expect("relabeled two-multiple-bond graph");
                        assert_eq!(named.name, relabeled.name, "{}", case["id"]);
                        checked += 1;
                    }
                }
            }
        }
    }
    eprintln!("generated branched two-multiple-bond variants: {checked}");
    assert!(checked > 1_000);
}

#[test]
fn p31_normative_acyclic_examples_are_rendered() {
    use BondKind::{Double as D, Single as S, Triple as T};

    assert_name(chain(&[D, S, S]), "but-1-ene");
    assert_name(chain(&[T, S]), "propyne");
    assert_name(chain(&[T, S, D, S]), "pent-3-en-1-yne");
    assert_name(chain(&[D, S, S, T]), "pent-1-en-4-yne");
    assert_name(chain(&[D, S, D]), "buta-1,3-diene");
    assert_name(chain(&[D, S, D, S, D, S, D, S]), "nona-1,3,5,7-tetraene");
    assert_name(chain(&[S, D, S, S, S]), "hex-2-ene");
    assert_name(chain(&[S, T, S]), "but-2-yne");
    assert_name(chain(&[S, D, D, S, S]), "hexa-2,3-diene");
    assert_name(chain(&[D, S, D, S, T]), "hexa-1,3-dien-5-yne");
    assert_name(chain(&[T]), "acetylene");

    assert_name(
        hydrocarbon(5, &[(0, 1, D), (1, 2, S), (2, 3, D), (1, 4, S)]),
        "2-methylbuta-1,3-diene",
    );
}

#[test]
fn p31_numbering_uses_all_multiple_bonds_then_double_bonds() {
    use BondKind::{Double as D, Single as S, Triple as T};

    let result = name_hydrocarbon(&chain(&[D, S, S, T])).expect("enyne");
    assert_eq!(result.name, "pent-1-en-4-yne");
    assert!(result.decisions.iter().any(|decision| {
        decision.rule_id == "en.iupac2013.p31.1.1.1"
            && decision.summary.contains("[1, 4]")
            && decision.summary.contains("[1]")
    }));
}

#[test]
fn table_1_4_parent_stems_extend_unsaturated_hydrocarbon_boundary() {
    let c20 = chain(&[BondKind::Single; 19]);
    assert_eq!(name_hydrocarbon(&c20).expect("icosane").name, "icosane");

    let mut c21 = chain(&[BondKind::Single; 20]);
    c21.bonds[0].kind = BondKind::Double;
    c21.atoms[0].implicit_hydrogens -= 1;
    c21.atoms[1].implicit_hydrogens -= 1;
    assert_eq!(
        name_hydrocarbon(&c21).expect("henicos-1-ene").name,
        "henicos-1-ene"
    );

    let mut c10000 = chain(&[BondKind::Single; 9999]);
    c10000.bonds[0].kind = BondKind::Double;
    c10000.atoms[0].implicit_hydrogens -= 1;
    c10000.atoms[1].implicit_hydrogens -= 1;
    assert!(matches!(
        name_hydrocarbon(&c10000),
        Err(NamingFailure::Unsupported { rule_area, .. })
            if rule_area == "English hydrocarbon stem table beyond Table 1.4"
    ));
}

#[test]
fn every_c1_c20_alkane_stem_is_fixed() {
    let expected = [
        "methane",
        "ethane",
        "propane",
        "butane",
        "pentane",
        "hexane",
        "heptane",
        "octane",
        "nonane",
        "decane",
        "undecane",
        "dodecane",
        "tridecane",
        "tetradecane",
        "pentadecane",
        "hexadecane",
        "heptadecane",
        "octadecane",
        "nonadecane",
        "icosane",
    ];
    for (index, expected) in expected.into_iter().enumerate() {
        let carbons = index + 1;
        let graph = chain(&vec![BondKind::Single; carbons.saturating_sub(1)]);
        assert_eq!(
            name_hydrocarbon(&graph).expect("C1-C20 alkane").name,
            expected
        );
    }
}

#[test]
fn all_valid_linear_c2_c10_bond_patterns_are_order_invariant() {
    let mut checked = 0usize;
    for carbons in 2..=10 {
        for kinds in valid_linear_bond_sequences(carbons - 1) {
            let graph = chain(&kinds);
            let changed = relabel_and_reverse(&graph);
            let original = name_hydrocarbon(&graph).expect("valid linear unsaturated hydrocarbon");
            let relabeled =
                name_hydrocarbon(&changed).expect("relabeled linear unsaturated hydrocarbon");
            assert_eq!(original.name, relabeled.name, "bond pattern {kinds:?}");
            checked += 1;
        }
    }
    eprintln!("C2-C10 linear unsaturated bond-pattern coverage: {checked}");
    assert!(
        checked > 1_000,
        "expected a broad generated bond-pattern sweep"
    );
}

#[test]
fn p32_unsaturated_substituents_are_named_when_longer_parent_is_saturated() {
    use BondKind::{Double as D, Single as S};

    let mut ethenyl_edges: Vec<(usize, usize, BondKind)> =
        (0..9).map(|index| (index, index + 1, S)).collect();
    ethenyl_edges.extend([(4, 10, S), (10, 11, D)]);
    let ethenyl = hydrocarbon(12, &ethenyl_edges);
    let result = name_hydrocarbon(&ethenyl).expect("ethenyl substituent");
    assert_eq!(result.name, "5-ethenyldecane");
    assert!(
        result
            .decisions
            .iter()
            .any(|decision| decision.rule_id == "en.iupac2013.p32.1.1")
    );
    assert_eq!(
        result.name,
        name_hydrocarbon(&relabel_and_reverse(&ethenyl))
            .expect("relabeled ethenyl substituent")
            .name
    );

    let mut methylidene_edges: Vec<(usize, usize, BondKind)> =
        (0..9).map(|index| (index, index + 1, S)).collect();
    methylidene_edges.push((4, 10, D));
    let methylidene = hydrocarbon(11, &methylidene_edges);
    let result = name_hydrocarbon(&methylidene).expect("methylidene substituent");
    assert_eq!(result.name, "5-methylidenedecane");
    assert_eq!(
        result.name,
        name_hydrocarbon(&relabel_and_reverse(&methylidene))
            .expect("relabeled methylidene substituent")
            .name
    );
}

#[test]
fn p44_equal_length_parents_maximize_multiple_bonds_then_double_bonds() {
    use BondKind::{Double as D, Single as S, Triple as T};

    let more_multiple = hydrocarbon(5, &[(0, 1, S), (1, 2, S), (2, 3, S), (2, 4, D)]);
    assert_eq!(
        name_hydrocarbon(&more_multiple)
            .expect("parent with a multiple bond")
            .name,
        "2-methylbut-1-ene"
    );

    let double_over_triple = hydrocarbon(
        8,
        &[
            (0, 1, S),
            (1, 2, S),
            (2, 3, S),
            (3, 4, S),
            (4, 5, D),
            (3, 6, S),
            (6, 7, T),
        ],
    );
    assert_eq!(
        name_hydrocarbon(&double_over_triple)
            .expect("double-bond parent tie-break")
            .name,
        "3-ethynylhex-1-ene"
    );
}
