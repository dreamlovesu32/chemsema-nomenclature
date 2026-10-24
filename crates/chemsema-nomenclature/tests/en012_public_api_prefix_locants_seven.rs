use std::collections::BTreeMap;

use chemsema_nomenclature::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ComponentV1, RadicalState,
};
use chemsema_nomenclature::rules::{ENGLISH_HYDROCARBON_RULES, RuleDirection, RuleStatus};
use chemsema_nomenclature::smiles::parse_smiles;
use chemsema_nomenclature::{
    ChemicalGraphV1, NameInput, NameKind, NamingFailure, NamingLanguage, NamingOptions,
    name_to_structure, structure_to_name,
};

fn options(kind: NameKind) -> NamingOptions {
    NamingOptions {
        language: NamingLanguage::English,
        kind,
    }
}

fn single_bond_graph(atomic_numbers: &[u8], edges: &[(usize, usize)]) -> ChemicalGraphV1 {
    let mut valence = vec![0usize; atomic_numbers.len()];
    for &(left, right) in edges {
        valence[left] += 1;
        valence[right] += 1;
    }
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: atomic_numbers
            .iter()
            .copied()
            .enumerate()
            .map(|(index, atomic_number)| {
                let expected = match atomic_number {
                    6 => 4,
                    9 | 17 | 35 | 53 => 1,
                    _ => panic!("unsupported evidence atom"),
                };
                AtomV1 {
                    id: format!("a{}", index + 1),
                    atomic_number,
                    isotope: None,
                    formal_charge: 0,
                    radical: RadicalState::None,
                    implicit_hydrogens: (expected - valence[index]) as u8,
                }
            })
            .collect(),
        bonds: edges
            .iter()
            .enumerate()
            .map(|(index, &(left, right))| BondV1 {
                id: format!("b{}", index + 1),
                atoms: [format!("a{}", left + 1), format!("a{}", right + 1)],
                kind: BondKind::Single,
                dative_direction: None,
            })
            .collect(),
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: (1..=atomic_numbers.len())
                .map(|index| format!("a{index}"))
                .collect(),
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

fn assert_public_roundtrip(section: &str, graph: ChemicalGraphV1, expected: &str) {
    assert_public_roundtrip_with_status(section, graph, expected, RuleStatus::Verified);
}

fn assert_public_roundtrip_with_status(
    section: &str,
    graph: ChemicalGraphV1,
    expected: &str,
    status: RuleStatus,
) {
    assert!(ENGLISH_HYDROCARBON_RULES.iter().any(|rule| {
        rule.source_section == section && rule.direction == RuleDirection::Both && rule.status == status
    }));
    let named = structure_to_name(&graph, &options(NameKind::Preferred)).unwrap();
    assert_eq!(named.name, expected);
    assert_eq!(named.kind, NameKind::Preferred);
    let cites_section = named
        .decisions
        .iter()
        .any(|decision| decision.source_section == section);
    if status == RuleStatus::Verified {
        assert!(
            cites_section,
            "{section} missing from decisions: {:?}",
            named.decisions
        );
    } else {
        assert!(
            !cites_section,
            "partial P-14.3.5 evidence must not claim unified decision provenance"
        );
    }

    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(parsed.canonical_name, expected);
    assert_eq!(parsed.kind, NameKind::Preferred);
    assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());

    let perturbed = relabel_and_reverse(&graph);
    let renamed = structure_to_name(&perturbed, &options(NameKind::Preferred)).unwrap();
    assert_eq!(renamed.name, expected);
}

fn assert_public_name_rejected(name: &str) {
    let error = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap_err();
    assert!(matches!(
        error,
        NamingFailure::InvalidInput { .. } | NamingFailure::Unsupported { .. }
    ));
}

#[test]
fn evidence_v2_p_45_2_1() {
    let _public_forward = structure_to_name;
    let _public_inverse = name_to_structure;
    assert_public_roundtrip(
        "P-45.2.1",
        single_bond_graph(
            &[6, 6, 6, 6, 6, 6, 6, 6],
            &[(0, 1), (1, 2), (2, 3), (3, 4), (1, 5), (2, 6), (6, 7)],
        ),
        "3-ethyl-2-methylpentane",
    );
    assert_public_name_rejected("2-ethyl-3-methylpentane");
}

#[test]
fn evidence_v2_p_45_2_2() {
    let _public_forward = structure_to_name;
    let _public_inverse = name_to_structure;
    assert_public_roundtrip(
        "P-45.2.2",
        single_bond_graph(
            &[6, 6, 6, 6, 6, 6, 6],
            &[(0, 1), (1, 2), (2, 3), (3, 4), (1, 5), (2, 6)],
        ),
        "2,3-dimethylpentane",
    );
    assert_public_name_rejected("3,4-dimethylpentane");
}

#[test]
fn evidence_v2_p_45_2_3() {
    let _public_forward = structure_to_name;
    let _public_inverse = name_to_structure;
    assert_public_roundtrip(
        "P-45.2.3",
        single_bond_graph(
            &[6, 6, 6, 6, 6, 6, 6, 6, 6],
            &[
                (0, 1),
                (1, 2),
                (2, 3),
                (3, 4),
                (4, 5),
                (2, 6),
                (6, 7),
                (3, 8),
            ],
        ),
        "3-ethyl-4-methylhexane",
    );
    assert_public_name_rejected("4-ethyl-3-methylhexane");
}

#[test]
fn evidence_v2_p_14_3_5() {
    let _public_forward = structure_to_name;
    let _public_inverse = name_to_structure;
    assert_public_roundtrip_with_status(
        "P-14.3.5",
        parse_smiles("CCCCC(Cl)C").unwrap(),
        "2-chlorohexane",
        RuleStatus::PartiallyImplemented,
    );
    assert_public_name_rejected("5-chlorohexane");
}

#[test]
fn evidence_v2_p_61_3_1() {
    let _public_forward = structure_to_name;
    let _public_inverse = name_to_structure;
    assert_public_roundtrip(
        "P-61.3.1",
        parse_smiles("BrCCBr").unwrap(),
        "1,2-dibromoethane",
    );
    assert_public_name_rejected("2,3-dibromoethane");
}

#[test]
fn evidence_v2_p_61_11_1() {
    let _public_forward = structure_to_name;
    let _public_inverse = name_to_structure;
    assert_public_roundtrip(
        "P-61.11.1",
        parse_smiles("ClCCC(Cl)C").unwrap(),
        "1,3-dichlorobutane",
    );
    assert_public_name_rejected("2,4-dichlorobutane");
}

#[test]
fn evidence_v2_p_61_11_2() {
    let _public_forward = structure_to_name;
    let _public_inverse = name_to_structure;
    assert_public_roundtrip(
        "P-61.11.2",
        parse_smiles("BrCCCl").unwrap(),
        "1-bromo-2-chloroethane",
    );
    assert_public_name_rejected("1-chloro-2-bromoethane");
}
