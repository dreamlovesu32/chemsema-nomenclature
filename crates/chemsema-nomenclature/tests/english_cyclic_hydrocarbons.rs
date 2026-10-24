use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use chemsema_nomenclature::english::name_hydrocarbon;
use chemsema_nomenclature::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ComponentV1, RadicalState,
};
use chemsema_nomenclature::{ChemicalGraphV1, NamingFailure};

fn hydrocarbon(carbons: usize, edges: &[(usize, usize, BondKind)]) -> ChemicalGraphV1 {
    let mut valence = vec![0usize; carbons];
    for &(left, right, kind) in edges {
        let order = match kind {
            BondKind::Single => 1,
            BondKind::Double => 2,
            BondKind::Triple => 3,
            _ => panic!("unsupported test bond"),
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

fn cycle(kinds: &[BondKind]) -> ChemicalGraphV1 {
    let edges = kinds
        .iter()
        .copied()
        .enumerate()
        .map(|(index, kind)| (index, (index + 1) % kinds.len(), kind))
        .collect::<Vec<_>>();
    hydrocarbon(kinds.len(), &edges)
}

fn bicyclo(a: usize, b: usize, c: usize) -> ChemicalGraphV1 {
    let mut edges = Vec::new();
    let mut next = 2;
    for internal in [a, b, c] {
        let mut previous = 0;
        for _ in 0..internal {
            edges.push((previous, next, BondKind::Single));
            previous = next;
            next += 1;
        }
        edges.push((previous, 1, BondKind::Single));
    }
    hydrocarbon(next, &edges)
}

fn spiro(a: usize, b: usize) -> ChemicalGraphV1 {
    let mut edges = Vec::new();
    let mut next = 1;
    for ring_atoms_excluding_spiro in [a, b] {
        let mut previous = 0;
        for _ in 0..ring_atoms_excluding_spiro {
            edges.push((previous, next, BondKind::Single));
            previous = next;
            next += 1;
        }
        edges.push((previous, 0, BondKind::Single));
    }
    hydrocarbon(next, &edges)
}

fn with_double_bonds(mut graph: ChemicalGraphV1, bond_indices: &[usize]) -> ChemicalGraphV1 {
    for &bond_index in bond_indices {
        graph.bonds[bond_index].kind = BondKind::Double;
        for atom_id in graph.bonds[bond_index].atoms.clone() {
            let atom = graph
                .atoms
                .iter_mut()
                .find(|atom| atom.id == atom_id)
                .expect("bond endpoint");
            atom.implicit_hydrogens -= 1;
        }
    }
    graph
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

fn assert_name(graph: &ChemicalGraphV1, expected: &str) {
    let result = name_hydrocarbon(graph).unwrap_or_else(|error| panic!("{expected}: {error:?}"));
    assert_eq!(result.name, expected);
    assert_eq!(
        name_hydrocarbon(&relabel_and_reverse(graph))
            .expect("renumbered graph")
            .name,
        expected
    );
}

#[test]
fn committed_blue_book_cyclic_gold_names_are_generated() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .join("cases/normative/en/blue-book-2013-cyclic-hydrocarbons.jsonl");
    let lines = BufReader::new(File::open(path).expect("cyclic gold corpus")).lines();
    let mut count = 0;
    for line in lines {
        let case: serde_json::Value =
            serde_json::from_str(&line.expect("case line")).expect("case");
        let graph: ChemicalGraphV1 =
            serde_json::from_value(case["structure"]["graph"].clone()).expect("graph");
        let expected = case["assertions"][0]["name"].as_str().expect("gold name");
        assert_name(&graph, expected);
        count += 1;
    }
    assert_eq!(count, 4);
}

#[test]
fn committed_unsaturated_von_baeyer_gold_names_are_generated() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .join("cases/normative/en/blue-book-2013-unsaturated-von-baeyer.jsonl");
    let lines =
        BufReader::new(File::open(path).expect("unsaturated von Baeyer gold corpus")).lines();
    let mut count = 0;
    for line in lines {
        let case: serde_json::Value =
            serde_json::from_str(&line.expect("case line")).expect("case");
        let graph: ChemicalGraphV1 =
            serde_json::from_value(case["structure"]["graph"].clone()).expect("graph");
        let expected = case["assertions"][0]["name"].as_str().expect("gold name");
        assert_name(&graph, expected);
        count += 1;
    }
    assert_eq!(count, 2);
}

#[test]
fn committed_spiro_gold_names_are_generated() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .join("cases/normative/en/blue-book-2013-spiro-hydrocarbons.jsonl");
    let lines = BufReader::new(File::open(path).expect("spiro gold corpus")).lines();
    let mut count = 0;
    for line in lines {
        let case: serde_json::Value =
            serde_json::from_str(&line.expect("case line")).expect("case");
        let graph: ChemicalGraphV1 =
            serde_json::from_value(case["structure"]["graph"].clone()).expect("graph");
        let expected = case["assertions"][0]["name"].as_str().expect("gold name");
        assert_name(&graph, expected);
        count += 1;
    }
    assert_eq!(count, 2);
}

#[test]
fn blue_book_p22_and_p31_monocycle_examples() {
    use BondKind::{Double as D, Single as S, Triple as T};
    assert_name(&cycle(&[S; 3]), "cyclopropane");
    assert_name(&cycle(&[S; 6]), "cyclohexane");
    assert_name(&cycle(&[S; 14]), "cyclotetradecane");
    assert_name(&cycle(&[D, S, D, S, D, S]), "benzene");
    assert_name(
        &cycle(&[D, S, D, S, D, S, D, S, D, S]),
        "cyclodeca-1,3,5,7,9-pentaene",
    );
    assert_name(&cycle(&[D, S, S, D, S, S]), "cyclohexa-1,4-diene");
    assert_name(&cycle(&[D, S, S, T, S, S, S]), "cyclohept-1-en-4-yne");
    // P-54.2, PDF pp. 455-456: ene/yne suffixes, rather than an
    // annulene parent name, generate the preferred monocyclic carbocycle
    // name.
    assert_name(
        &cycle(&[D, S, D, S, D, S, D, S]),
        "cycloocta-1,3,5,7-tetraene",
    );
}

#[test]
fn p44_ring_is_parent_for_the_blue_book_ethenylcyclohexane_example() {
    let mut edges = (0..6)
        .map(|index| (index, (index + 1) % 6, BondKind::Single))
        .collect::<Vec<_>>();
    edges.extend([(0, 6, BondKind::Single), (6, 7, BondKind::Double)]);
    assert_name(&hydrocarbon(8, &edges), "ethenylcyclohexane");
}

#[test]
fn p52_2_8_ring_is_parent_for_the_blue_book_heptylbenzene_example() {
    // P-52.2.8, PDF pp. 454-455: within the same heteroatom class and
    // principal-characteristic-group count, the ring is always the PIN
    // parent even when the competing chain has more skeletal atoms.
    let mut edges = (0..6)
        .map(|index| {
            (
                index,
                (index + 1) % 6,
                if index % 2 == 0 {
                    BondKind::Double
                } else {
                    BondKind::Single
                },
            )
        })
        .collect::<Vec<_>>();
    edges.push((0, 6, BondKind::Single));
    edges.extend((6..12).map(|index| (index, index + 1, BondKind::Single)));
    assert_name(&hydrocarbon(13, &edges), "heptylbenzene");
}

#[test]
fn p23_von_baeyer_gold_examples() {
    assert_name(&bicyclo(3, 2, 1), "bicyclo[3.2.1]octane");
    assert_name(&bicyclo(4, 4, 2), "bicyclo[4.4.2]dodecane");
}

#[test]
fn p24_2_1_monospiro_gold_examples() {
    assert_name(&spiro(4, 5), "spiro[4.5]decane");
    assert_name(&spiro(4, 4), "spiro[4.4]nonane");
}

#[test]
fn p24_2_1_numbers_a_substituted_monospiro_parent_and_parses_it_back() {
    // P-24.2.1, PDF p. 170: numbering starts beside the spiro atom in the
    // smaller ring. Attach methyl to that first position and require the
    // complete preferred-name route in both directions.
    let mut graph = spiro(4, 5);
    graph.atoms[1].implicit_hydrogens -= 1;
    graph.atoms.push(AtomV1 {
        id: "methyl".into(),
        atomic_number: 6,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 3,
    });
    graph.bonds.push(BondV1 {
        id: "methyl-bond".into(),
        atoms: ["a2".into(), "methyl".into()],
        kind: BondKind::Single,
        dative_direction: None,
    });
    graph.components[0].atoms.push("methyl".into());

    assert_name(&graph, "1-methylspiro[4.5]decane");
    let parsed =
        chemsema_nomenclature::english::parse_hydrocarbon_name("1-methylspiro[4.5]decane").unwrap();
    assert!(parsed.graph.is_isomorphic_to(&graph).unwrap());
}

#[test]
fn generated_c5_to_c20_monospiro_descriptors_are_invariant() {
    let roots = [
        "", "meth", "eth", "prop", "but", "pent", "hex", "hept", "oct", "non", "dec", "undec",
        "dodec", "tridec", "tetradec", "pentadec", "hexadec", "heptadec", "octadec", "nonadec",
        "icos",
    ];
    let mut count = 0;
    for a in 2..=9 {
        for b in a..=12 {
            let carbons = a + b + 1;
            if carbons > 20 {
                continue;
            }
            assert_name(
                &spiro(a, b),
                &format!("spiro[{a}.{b}]{}ane", roots[carbons]),
            );
            count += 1;
        }
    }
    assert!(
        count >= 50,
        "expected a broad monospiro matrix, got {count}"
    );
}

#[test]
fn p31_1_4_1_unsaturated_von_baeyer_gold_examples() {
    assert_name(
        &with_double_bonds(bicyclo(3, 2, 1), &[1]),
        "bicyclo[3.2.1]oct-2-ene",
    );
    assert_name(
        &with_double_bonds(bicyclo(2, 2, 2), &[1, 4]),
        "bicyclo[2.2.2]octa-2,5-diene",
    );
}

#[test]
fn generated_c3_to_c20_monocycles_are_invariant() {
    for carbons in 3..=20 {
        let graph = cycle(&vec![BondKind::Single; carbons]);
        let expected = format!(
            "cyclo{}ane",
            [
                "", "meth", "eth", "prop", "but", "pent", "hex", "hept", "oct", "non", "dec",
                "undec", "dodec", "tridec", "tetradec", "pentadec", "hexadec", "heptadec",
                "octadec", "nonadec", "icos"
            ][carbons]
        );
        assert_name(&graph, &expected);
    }
}

fn valid_cyclic_bond_sequences(length: usize) -> Vec<Vec<BondKind>> {
    fn order(kind: BondKind) -> usize {
        match kind {
            BondKind::Single => 1,
            BondKind::Double => 2,
            BondKind::Triple => 3,
            _ => unreachable!(),
        }
    }
    fn extend(length: usize, current: &mut Vec<BondKind>, output: &mut Vec<Vec<BondKind>>) {
        if current.len() == length {
            if current.iter().any(|kind| *kind != BondKind::Single)
                && order(current[0]) + order(current[length - 1]) <= 4
            {
                output.push(current.clone());
            }
            return;
        }
        for kind in [BondKind::Single, BondKind::Double, BondKind::Triple] {
            if current
                .last()
                .is_none_or(|previous| order(*previous) + order(kind) <= 4)
            {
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

#[test]
fn generated_c3_to_c9_unsaturated_monocycles_are_invariant() {
    let mut count = 0;
    for carbons in 3..=9 {
        for kinds in valid_cyclic_bond_sequences(carbons) {
            let graph = cycle(&kinds);
            let original = name_hydrocarbon(&graph)
                .unwrap_or_else(|error| panic!("failed cyclic pattern {kinds:?}: {error:?}"));
            let changed = name_hydrocarbon(&relabel_and_reverse(&graph))
                .expect("renumbered unsaturated monocycle");
            assert_eq!(original.name, changed.name, "cyclic pattern {kinds:?}");
            count += 1;
        }
    }
    assert!(
        count >= 1_000,
        "expected a broad cyclic matrix, got {count}"
    );
}

#[test]
fn substituted_ring_numbering_is_invariant() {
    let mut edges = (0..6)
        .map(|index| (index, (index + 1) % 6, BondKind::Single))
        .collect::<Vec<_>>();
    edges.extend([(0, 6, BondKind::Single), (2, 7, BondKind::Single)]);
    assert_name(&hydrocarbon(8, &edges), "1,3-dimethylcyclohexane");
}

#[test]
fn generated_von_baeyer_descriptors_are_invariant() {
    let roots = [
        "", "meth", "eth", "prop", "but", "pent", "hex", "hept", "oct", "non", "dec", "undec",
        "dodec", "tridec", "tetradec", "pentadec", "hexadec", "heptadec", "octadec", "nonadec",
        "icos",
    ];
    let mut count = 0;
    for a in 1..=8 {
        for b in 1..=a {
            for c in 0..=b {
                let carbons = a + b + c + 2;
                if carbons > 20 {
                    continue;
                }
                let graph = bicyclo(a, b, c);
                assert_name(
                    &graph,
                    &format!("bicyclo[{a}.{b}.{c}]{}ane", roots[carbons]),
                );
                count += 1;
            }
        }
    }
    assert!(
        count >= 140,
        "expected a broad descriptor matrix, got {count}"
    );
}

#[test]
fn generated_simple_locant_unsaturated_von_baeyer_probes_are_invariant() {
    let mut count = 0;
    for a in 2..=8 {
        for b in 1..=a {
            for c in 0..=b {
                if a + b + c + 2 > 20 {
                    continue;
                }
                let base = bicyclo(a, b, c);
                let mut degree = BTreeMap::<String, usize>::new();
                for bond in &base.bonds {
                    *degree.entry(bond.atoms[0].clone()).or_default() += 1;
                    *degree.entry(bond.atoms[1].clone()).or_default() += 1;
                }
                for (bond_index, bond) in base.bonds.iter().enumerate() {
                    if degree[&bond.atoms[0]] != 2 || degree[&bond.atoms[1]] != 2 {
                        continue;
                    }
                    let graph = with_double_bonds(base.clone(), &[bond_index]);
                    let original = name_hydrocarbon(&graph).expect("simple-locant bicycloalkene");
                    assert!(
                        original
                            .decisions
                            .iter()
                            .any(|decision| { decision.rule_id == "en.iupac2013.p31.1.4.1" })
                    );
                    assert_eq!(
                        name_hydrocarbon(&relabel_and_reverse(&graph))
                            .expect("renumbered simple-locant bicycloalkene")
                            .name,
                        original.name
                    );
                    count += 1;
                }
            }
        }
    }
    assert_eq!(count, 1_231, "unsaturated von Baeyer probe matrix");
}

#[test]
fn uncovered_ring_systems_fail_explicitly() {
    let spiro = hydrocarbon(
        5,
        &[
            (0, 1, BondKind::Single),
            (1, 2, BondKind::Single),
            (2, 0, BondKind::Single),
            (0, 3, BondKind::Single),
            (3, 4, BondKind::Single),
            (4, 0, BondKind::Single),
        ],
    );
    assert_name(&spiro, "spiro[2.2]pentane");

    let c21 = cycle(&[BondKind::Single; 21]);
    assert!(matches!(
        name_hydrocarbon(&c21),
        Err(NamingFailure::Unsupported { .. })
    ));

    let compound_locant_bicyclo = with_double_bonds(bicyclo(4, 2, 0), &[8]);
    assert_name(&compound_locant_bicyclo, "bicyclo[4.2.0]oct-1(6)-ene");
}
