use std::collections::BTreeMap;

use chemsema_nomenclature::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ComponentV1, RadicalState,
};
use chemsema_nomenclature::smiles::parse_smiles;
use chemsema_nomenclature::{
    ChemicalGraphV1, NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure,
    structure_to_name,
};

fn options() -> NamingOptions {
    NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    }
}

fn hydrocarbon(carbons: usize, edges: &[(usize, usize, BondKind)]) -> ChemicalGraphV1 {
    let mut valence = vec![0usize; carbons];
    for &(left, right, kind) in edges {
        let order = match kind {
            BondKind::Single => 1,
            BondKind::Double => 2,
            BondKind::Triple => 3,
            _ => panic!("unsupported evidence bond"),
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

fn assert_public_roundtrip_cites(section: &str, graph: ChemicalGraphV1, expected: &str) {
    let named = structure_to_name(&graph, &options()).unwrap();
    assert_eq!(named.name, expected);
    assert_eq!(named.kind, NameKind::Preferred);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section),
        "{section} missing from structure_to_name trace: {:?}",
        named.decisions
    );

    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(parsed.canonical_name, expected);
    assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == section),
        "{section} missing from name_to_structure trace: {:?}",
        parsed.decisions
    );

    let relabeled = relabel_and_reverse(&graph);
    assert_eq!(
        structure_to_name(&relabeled, &options()).unwrap().name,
        expected
    );
}

fn dimethylpentane() -> ChemicalGraphV1 {
    parse_smiles("CC(C)C(C)CC").unwrap()
}

fn chlorinated_hexane() -> ChemicalGraphV1 {
    parse_smiles("CCCCC(Cl)C").unwrap()
}

fn ethyl_methyl_pentane() -> ChemicalGraphV1 {
    hydrocarbon(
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
    )
}

fn ethenyl_decane() -> ChemicalGraphV1 {
    let mut edges: Vec<(usize, usize, BondKind)> = (0..9)
        .map(|index| (index, index + 1, BondKind::Single))
        .collect();
    edges.extend([(4, 10, BondKind::Single), (10, 11, BondKind::Double)]);
    hydrocarbon(12, &edges)
}

fn double_bond_tiebreak() -> ChemicalGraphV1 {
    hydrocarbon(
        8,
        &[
            (0, 1, BondKind::Single),
            (1, 2, BondKind::Single),
            (2, 3, BondKind::Single),
            (3, 4, BondKind::Single),
            (4, 5, BondKind::Double),
            (3, 6, BondKind::Single),
            (6, 7, BondKind::Triple),
        ],
    )
}

#[test]
fn public_roundtrip_cites_p_16_0_lower_case_initial() {
    assert_public_roundtrip_cites("P-16.0", parse_smiles("CCCCCC").unwrap(), "hexane");
}

#[test]
fn public_roundtrip_cites_p_16_1_spelling() {
    assert_public_roundtrip_cites("P-16.1", parse_smiles("CCCCCC").unwrap(), "hexane");
}

#[test]
fn public_roundtrip_cites_p_16_2_1_commas() {
    assert_public_roundtrip_cites("P-16.2.1", dimethylpentane(), "2,3-dimethylpentane");
}

#[test]
fn public_roundtrip_cites_p_16_2_4_hyphens() {
    assert_public_roundtrip_cites("P-16.2.4", chlorinated_hexane(), "2-chlorohexane");
}

#[test]
fn public_roundtrip_cites_p_16_2_5_spaces() {
    assert_public_roundtrip_cites(
        "P-16.2.5",
        parse_smiles("CCCC(=O)O").unwrap(),
        "butanoic acid",
    );
}

#[test]
fn public_roundtrip_cites_p_16_3_1_multiplicative_prefixes() {
    assert_public_roundtrip_cites("P-16.3.1", dimethylpentane(), "2,3-dimethylpentane");
}

#[test]
fn public_roundtrip_cites_p_16_3_2_basic_methodology() {
    assert_public_roundtrip_cites("P-16.3.2", dimethylpentane(), "2,3-dimethylpentane");
}

#[test]
fn public_roundtrip_cites_p_16_3_3_basic_di_prefix() {
    assert_public_roundtrip_cites("P-16.3.3", dimethylpentane(), "2,3-dimethylpentane");
}

#[test]
fn public_roundtrip_cites_p_16_4_2_mono_omission() {
    assert_public_roundtrip_cites("P-16.4.2", chlorinated_hexane(), "2-chlorohexane");
}

#[test]
fn public_roundtrip_cites_p_16_7_1_vowel_elision() {
    assert_public_roundtrip_cites("P-16.7.1", parse_smiles("CCCO").unwrap(), "propan-1-ol");
}

#[test]
fn public_roundtrip_cites_p_16_7_2_no_elision() {
    assert_public_roundtrip_cites(
        "P-16.7.2",
        parse_smiles("OCCC(O)C").unwrap(),
        "butane-1,3-diol",
    );
}

#[test]
fn public_roundtrip_cites_p_16_8_2_euphonic_a() {
    assert_public_roundtrip_cites(
        "P-16.8.2",
        hydrocarbon(
            4,
            &[
                (0, 1, BondKind::Double),
                (1, 2, BondKind::Single),
                (2, 3, BondKind::Double),
            ],
        ),
        "buta-1,3-diene",
    );
}

#[test]
fn public_roundtrip_cites_p_14_2_1_basic_multiplicative_prefixes() {
    assert_public_roundtrip_cites("P-14.2.1", dimethylpentane(), "2,3-dimethylpentane");
}

#[test]
fn public_roundtrip_cites_p_14_3_1_locant_types() {
    assert_public_roundtrip_cites("P-14.3.1", chlorinated_hexane(), "2-chlorohexane");
}

#[test]
fn public_roundtrip_cites_p_14_4_numbering() {
    assert_public_roundtrip_cites("P-14.4", chlorinated_hexane(), "2-chlorohexane");
}

#[test]
fn public_roundtrip_cites_p_14_5_1_simple_prefixes() {
    assert_public_roundtrip_cites("P-14.5.1", chlorinated_hexane(), "2-chlorohexane");
}

#[test]
fn public_roundtrip_cites_p_14_5_3_alphanumerical_prefix_order() {
    assert_public_roundtrip_cites(
        "P-14.5.3",
        ethyl_methyl_pentane(),
        "3-ethyl-2-methylpentane",
    );
}

#[test]
fn public_roundtrip_cites_p_14_5_4_identical_prefix_grouping() {
    assert_public_roundtrip_cites("P-14.5.4", dimethylpentane(), "2,3-dimethylpentane");
}

#[test]
fn public_roundtrip_cites_p_32_1_1_unsaturated_substituent_prefix() {
    assert_public_roundtrip_cites("P-32.1.1", ethenyl_decane(), "5-ethenyldecane");
}

#[test]
fn public_roundtrip_cites_p_44_4_1_2_greater_number_of_double_bonds() {
    assert_public_roundtrip_cites("P-44.4.1.2", double_bond_tiebreak(), "3-ethynylhex-1-ene");
}
