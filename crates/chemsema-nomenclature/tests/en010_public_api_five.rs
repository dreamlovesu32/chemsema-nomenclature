use std::collections::BTreeMap;

use chemsema_nomenclature::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ComponentV1, RadicalState,
};
use chemsema_nomenclature::rules::{ENGLISH_HYDROCARBON_RULES, RuleDirection, RuleStatus};
use chemsema_nomenclature::{
    ChemicalGraphV1, NameInput, NameKind, NamingFailure, NamingLanguage, NamingOptions,
    name_to_structure, structure_to_name,
};

fn assert_rule_status(section: &str, expected: RuleStatus) {
    assert!(ENGLISH_HYDROCARBON_RULES.iter().any(|rule| {
        rule.source_section == section
            && rule.direction == RuleDirection::Both
            && rule.status == expected
    }));
}

fn options(kind: NameKind) -> NamingOptions {
    NamingOptions {
        language: NamingLanguage::English,
        kind,
    }
}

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

fn assert_public_roundtrip(
    section: &str,
    status: RuleStatus,
    graph: ChemicalGraphV1,
    expected: &str,
    kind: NameKind,
) {
    assert_rule_status(section, status);
    let named = structure_to_name(&graph, &options(kind)).unwrap();
    assert_eq!(named.name, expected);
    assert_eq!(named.kind, kind);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );

    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(kind),
    })
    .unwrap();
    assert_eq!(parsed.canonical_name, expected);
    assert_eq!(parsed.kind, kind);
    assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());

    let perturbed = relabel_and_reverse(&graph);
    let renamed = structure_to_name(&perturbed, &options(kind)).unwrap();
    assert_eq!(renamed.name, expected);
}

fn assert_public_name_rejected(name: &str, kind: NameKind) {
    let error = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(kind),
    })
    .unwrap_err();
    assert!(matches!(
        error,
        NamingFailure::InvalidInput { .. } | NamingFailure::Unsupported { .. }
    ));
}

#[test]
fn evidence_v2_p_22_1_1() {
    let _public_forward = structure_to_name;
    let _public_inverse = name_to_structure;
    assert_public_roundtrip(
        "P-22.1.1",
        RuleStatus::Verified,
        cycle(&[BondKind::Single; 3]),
        "cyclopropane",
        NameKind::Preferred,
    );
    assert_public_roundtrip(
        "P-22.1.1",
        RuleStatus::Verified,
        cycle(&[BondKind::Single; 6]),
        "cyclohexane",
        NameKind::Preferred,
    );
    assert_public_roundtrip(
        "P-22.1.1",
        RuleStatus::Verified,
        cycle(&[BondKind::Single; 14]),
        "cyclotetradecane",
        NameKind::Preferred,
    );
    assert_public_name_rejected("cycloethane", NameKind::Preferred);
}

#[test]
fn evidence_v2_p_22_1_2() {
    let _public_forward = structure_to_name;
    let _public_inverse = name_to_structure;
    assert_public_roundtrip(
        "P-22.1.2",
        RuleStatus::Verified,
        cycle(&[
            BondKind::Double,
            BondKind::Single,
            BondKind::Double,
            BondKind::Single,
            BondKind::Double,
            BondKind::Single,
        ]),
        "benzene",
        NameKind::Retained,
    );
    assert_public_name_rejected("[6]annulene", NameKind::Retained);
}

#[test]
fn evidence_v2_p_23_2_2() {
    let _public_forward = structure_to_name;
    let _public_inverse = name_to_structure;
    assert_public_roundtrip(
        "P-23.2.2",
        RuleStatus::Verified,
        bicyclo(3, 2, 1),
        "bicyclo[3.2.1]octane",
        NameKind::Preferred,
    );
    assert_public_name_rejected("bicyclo[1.2.3]octane", NameKind::Preferred);
}

#[test]
fn evidence_v2_p_23_2_3() {
    let _public_forward = structure_to_name;
    let _public_inverse = name_to_structure;
    assert_public_roundtrip(
        "P-23.2.3",
        RuleStatus::Verified,
        bicyclo(4, 2, 1),
        "bicyclo[4.2.1]nonane",
        NameKind::Preferred,
    );
    assert_public_name_rejected("bicyclo[1.2.4]nonane", NameKind::Preferred);
}

#[test]
fn evidence_v2_p_24_2_1() {
    let _public_forward = structure_to_name;
    let _public_inverse = name_to_structure;
    assert_public_roundtrip(
        "P-24.2.1",
        RuleStatus::Verified,
        spiro(4, 5),
        "spiro[4.5]decane",
        NameKind::Preferred,
    );
    assert_public_name_rejected("spiro[5.4]decane", NameKind::Preferred);
}
