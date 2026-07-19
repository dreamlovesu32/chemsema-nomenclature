use chemsema_nomenclature::english::{name_hydrocarbon, parse_hydrocarbon_name};
use chemsema_nomenclature::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ComponentV1, RadicalState,
};
use chemsema_nomenclature::rules::validate_decision_trace;
use chemsema_nomenclature::smiles::{parse_smiles, to_smiles};
use chemsema_nomenclature::{
    ChemicalGraphV1, EnglishIupac2013Engine, NameKind, NamingFailure, NamingLanguage,
    NomenclatureEngine, SmilesNamingRequest,
};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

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

fn chain(kinds: &[BondKind]) -> ChemicalGraphV1 {
    hydrocarbon(
        kinds.len() + 1,
        &kinds
            .iter()
            .copied()
            .enumerate()
            .map(|(index, kind)| (index, index + 1, kind))
            .collect::<Vec<_>>(),
    )
}

fn cycle(kinds: &[BondKind]) -> ChemicalGraphV1 {
    hydrocarbon(
        kinds.len(),
        &kinds
            .iter()
            .copied()
            .enumerate()
            .map(|(index, kind)| (index, (index + 1) % kinds.len(), kind))
            .collect::<Vec<_>>(),
    )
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
    for ring_atoms in [a, b] {
        let mut previous = 0;
        for _ in 0..ring_atoms {
            edges.push((previous, next, BondKind::Single));
            previous = next;
            next += 1;
        }
        edges.push((previous, 0, BondKind::Single));
    }
    hydrocarbon(next, &edges)
}

fn assert_roundtrip(graph: &ChemicalGraphV1) {
    let named = name_hydrocarbon(graph).expect("structure-to-name");
    validate_decision_trace(&named.decisions).expect("registered structure-to-name trace");
    let parsed = parse_hydrocarbon_name(&named.name)
        .unwrap_or_else(|error| panic!("failed to parse {}: {error:?}", named.name));
    assert_eq!(parsed.canonical_name, named.name);
    validate_decision_trace(&parsed.decisions).expect("registered name-to-structure trace");
    assert!(
        graph
            .is_isomorphic_to(&parsed.graph)
            .expect("isomorphism comparison"),
        "{} did not reconstruct an isomorphic graph",
        named.name
    );
    let smiles = to_smiles(graph).expect("graph-to-SMILES adapter");
    let reparsed = parse_smiles(&smiles).expect("SMILES-to-graph adapter");
    assert!(
        graph
            .is_isomorphic_to(&reparsed)
            .expect("SMILES isomorphism comparison"),
        "SMILES {smiles} did not preserve {}",
        named.name
    );
}

fn valid_bond_sequences(length: usize, cyclic: bool) -> Vec<Vec<BondKind>> {
    fn order(kind: BondKind) -> usize {
        match kind {
            BondKind::Single => 1,
            BondKind::Double => 2,
            BondKind::Triple => 3,
            _ => unreachable!(),
        }
    }
    fn extend(
        length: usize,
        cyclic: bool,
        current: &mut Vec<BondKind>,
        output: &mut Vec<Vec<BondKind>>,
    ) {
        if current.len() == length {
            if !cyclic || order(current[0]) + order(current[length - 1]) <= 4 {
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
                extend(length, cyclic, current, output);
                current.pop();
            }
        }
    }
    let mut output = Vec::new();
    extend(length, cyclic, &mut Vec::new(), &mut output);
    output
}

#[test]
fn every_unbranched_c1_to_c20_parent_name_roundtrips() {
    for carbons in 1..=20 {
        assert_roundtrip(&chain(&vec![BondKind::Single; carbons - 1]));
    }
    for carbons in 2..=10 {
        for kinds in valid_bond_sequences(carbons - 1, false) {
            assert_roundtrip(&chain(&kinds));
        }
    }
}

#[test]
fn simple_branched_alkane_names_roundtrip() {
    assert_roundtrip(&hydrocarbon(
        4,
        &[
            (0, 1, BondKind::Single),
            (1, 2, BondKind::Single),
            (1, 3, BondKind::Single),
        ],
    ));
    assert_roundtrip(&hydrocarbon(
        5,
        &[
            (0, 1, BondKind::Single),
            (0, 2, BondKind::Single),
            (0, 3, BondKind::Single),
            (0, 4, BondKind::Single),
        ],
    ));
    assert_roundtrip(&hydrocarbon(
        8,
        &[
            (0, 1, BondKind::Single),
            (1, 2, BondKind::Single),
            (2, 3, BondKind::Single),
            (3, 4, BondKind::Single),
            (1, 5, BondKind::Single),
            (2, 6, BondKind::Single),
            (6, 7, BondKind::Single),
        ],
    ));
}

#[test]
fn all_generated_c1_to_c10_alkane_names_roundtrip() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .join("cases/generated/alkanes-c01-c10.jsonl");
    let mut supported = 0;
    for line in BufReader::new(File::open(path).expect("generated alkane corpus")).lines() {
        let case: serde_json::Value =
            serde_json::from_str(&line.expect("case line")).expect("case JSON");
        let graph: ChemicalGraphV1 =
            serde_json::from_value(case["structure"]["graph"].clone()).expect("graph");
        let name = name_hydrocarbon(&graph)
            .expect("generated alkane name")
            .name;
        match parse_hydrocarbon_name(&name) {
            Ok(parsed) => {
                assert!(graph.is_isomorphic_to(&parsed.graph).expect("isomorphism"));
                supported += 1;
            }
            Err(NamingFailure::Unsupported { .. }) => {}
            Err(error) => panic!("{name}: unexpected parse failure {error:?}"),
        }
    }
    assert_eq!(supported, 150, "generated alkane parser coverage");
}

#[test]
fn monocyclic_names_roundtrip_to_isomorphic_graphs() {
    for carbons in 3..=9 {
        for kinds in valid_bond_sequences(carbons, true) {
            assert_roundtrip(&cycle(&kinds));
        }
    }
}

#[test]
fn simple_substituted_monocycle_names_roundtrip() {
    let mut ethyl_edges = (0..6)
        .map(|index| (index, (index + 1) % 6, BondKind::Single))
        .collect::<Vec<_>>();
    ethyl_edges.extend([(0, 6, BondKind::Single), (6, 7, BondKind::Single)]);
    assert_roundtrip(&hydrocarbon(8, &ethyl_edges));

    let mut dimethyl_edges = (0..6)
        .map(|index| (index, (index + 1) % 6, BondKind::Single))
        .collect::<Vec<_>>();
    dimethyl_edges.extend([(0, 6, BondKind::Single), (2, 7, BondKind::Single)]);
    assert_roundtrip(&hydrocarbon(8, &dimethyl_edges));
}

#[test]
fn von_baeyer_and_spiro_names_roundtrip() {
    for a in 1..=8 {
        for b in 1..=a {
            for c in 0..=b {
                if a + b + c + 2 <= 20 {
                    assert_roundtrip(&bicyclo(a, b, c));
                }
            }
        }
    }
    for a in 2..=9 {
        for b in a..=12 {
            if a + b < 20 {
                assert_roundtrip(&spiro(a, b));
            }
        }
    }
}

#[test]
fn parser_distinguishes_invalid_and_unsupported_names() {
    assert!(matches!(
        parse_hydrocarbon_name("bicyclo[1.2.3]octane"),
        Err(NamingFailure::InvalidInput { .. })
    ));
    assert!(matches!(
        parse_hydrocarbon_name("4-(butan-2-yl)heptane"),
        Err(NamingFailure::Unsupported { .. })
    ));
}

#[test]
fn equivalent_smiles_converge_before_naming() {
    for representations in [
        ["CC(C)C", "C(C)(C)C"],
        ["C1CC1", "C1(C(C1))"],
        ["C=CCC", "CCC=C"],
    ] {
        let first = parse_smiles(representations[0]).expect("first SMILES");
        let second = parse_smiles(representations[1]).expect("second SMILES");
        assert!(first.is_isomorphic_to(&second).expect("isomorphism"));
        assert_eq!(
            name_hydrocarbon(&first).expect("first name").name,
            name_hydrocarbon(&second).expect("second name").name
        );
    }
}

#[test]
fn public_engine_names_supported_smiles_through_the_graph_boundary() {
    let result = EnglishIupac2013Engine
        .name_smiles(&SmilesNamingRequest {
            smiles: "C1CCCCC1".into(),
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        })
        .expect("public SMILES naming request");
    assert_eq!(result.name, "cyclohexane");
}
