use std::collections::BTreeMap;

use chemsema_nomenclature::english::{name_alkane, parse_hydrocarbon_name};
use chemsema_nomenclature::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ComponentV1, RadicalState,
};
use chemsema_nomenclature::rules::{ENGLISH_HYDROCARBON_RULES, RuleDirection, RuleStatus};
use chemsema_nomenclature::{
    ChemicalGraphV1, NameInput, NameKind, NamingFailure, NamingLanguage, NamingOptions,
    name_to_structure, structure_to_name,
};

fn options() -> NamingOptions {
    NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    }
}

fn assert_verified(section: &str) {
    assert!(ENGLISH_HYDROCARBON_RULES.iter().any(|rule| {
        rule.source_section == section
            && rule.direction == RuleDirection::Both
            && rule.status == RuleStatus::Verified
    }));
}

fn linear_alkane(carbons: usize) -> ChemicalGraphV1 {
    let bonds: Vec<BondV1> = (1..carbons)
        .map(|index| BondV1 {
            id: format!("b{index}"),
            atoms: [format!("a{index}"), format!("a{}", index + 1)],
            kind: BondKind::Single,
            dative_direction: None,
        })
        .collect();
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: (1..=carbons)
            .map(|index| AtomV1 {
                id: format!("a{index}"),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: if index == 1 || index == carbons { 3 } else { 2 },
            })
            .collect(),
        bonds,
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

fn assert_public_roundtrip(carbons: usize, expected: &str) {
    let graph = linear_alkane(carbons);
    let named = structure_to_name(&graph, &options()).unwrap();
    assert_eq!(named.name, expected);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-21.2.1")
    );

    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(parsed.canonical_name, expected);
    assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());

    let permuted = relabel_and_reverse(&graph);
    assert_eq!(
        structure_to_name(&permuted, &options()).unwrap().name,
        expected
    );
}

#[test]
fn evidence_v2_p_21_2_1() {
    let _structure_to_name = structure_to_name;
    let _name_to_structure = name_to_structure;
    let _name_alkane = name_alkane;
    let _parse_hydrocarbon_name = parse_hydrocarbon_name;
    assert_verified("P-21.2.1");

    assert_public_roundtrip(2, "ethane");
    assert_public_roundtrip(3, "propane");
    assert_public_roundtrip(4, "butane");
    assert_public_roundtrip(21, "henicosane");
    assert_public_roundtrip(23, "tricosane");
    assert_public_roundtrip(70, "heptacontane");

    let largest = structure_to_name(&linear_alkane(9999), &options()).unwrap();
    assert_eq!(largest.name, "nonanonacontanonactanonaliane");

    let too_large = structure_to_name(&linear_alkane(10000), &options()).unwrap_err();
    assert!(matches!(
        too_large,
        NamingFailure::Unsupported { rule_area, .. }
            if rule_area == "English alkane stem table beyond Table 1.4"
    ));

}

#[test]
fn page_141_heptane_and_icosane_public_paths() {
    assert_public_roundtrip(7, "heptane");
    assert_public_roundtrip(20, "icosane");
    assert!(matches!(
        name_to_structure(&NameInput {
            name: "eicosane".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        }),
        Err(NamingFailure::Unsupported { .. })
    ));
}

#[test]
fn page_142_tricosane_and_heptacontane_public_paths() {
    assert_public_roundtrip(23, "tricosane");
    assert_public_roundtrip(70, "heptacontane");
}
