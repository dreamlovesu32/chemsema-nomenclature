use std::collections::BTreeMap;

use chemsema_nomenclature::graph::{
    ChemicalGraphV1, ConformationDescriptorV1, DoubleBondRelationV1, ExtendedStereoClassV1,
    StereoCarrierV1, StereoElementV1, StereoReferenceV1, TetrahedralParityV1,
};
use chemsema_nomenclature::rules::validate_decision_trace;
use chemsema_nomenclature::{
    NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure, structure_to_name,
};

fn options() -> NamingOptions {
    NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    }
}

fn remap_reference(reference: &mut StereoReferenceV1, atom_mapping: &BTreeMap<String, String>) {
    if let StereoReferenceV1::Atom(atom) = reference {
        *atom = atom_mapping[atom].clone();
    }
}

fn remap_carrier(carrier: &mut StereoCarrierV1, atom_mapping: &BTreeMap<String, String>) {
    match carrier {
        StereoCarrierV1::Atom(atom) => *atom = atom_mapping[atom].clone(),
        StereoCarrierV1::Bond(_) => {}
        StereoCarrierV1::AtomSet(atoms) | StereoCarrierV1::Plane(atoms) => {
            for atom in atoms {
                *atom = atom_mapping[atom].clone();
            }
        }
        StereoCarrierV1::Axis(atoms) => {
            atoms[0] = atom_mapping[&atoms[0]].clone();
            atoms[1] = atom_mapping[&atoms[1]].clone();
        }
        StereoCarrierV1::Torsion(atoms) => {
            for atom in atoms {
                *atom = atom_mapping[atom].clone();
            }
        }
    }
}

fn relabel_and_reverse(graph: &ChemicalGraphV1) -> ChemicalGraphV1 {
    let mut changed = graph.clone();
    let atom_mapping: BTreeMap<String, String> = graph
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
    let bond_mapping: BTreeMap<String, String> = graph
        .bonds
        .iter()
        .rev()
        .enumerate()
        .map(|(index, bond)| (bond.id.clone(), format!("y{}", index + 1)))
        .collect();

    changed.atoms.reverse();
    for atom in &mut changed.atoms {
        atom.id = atom_mapping[&atom.id].clone();
    }
    changed.bonds.reverse();
    for bond in &mut changed.bonds {
        bond.id = bond_mapping[&bond.id].clone();
        bond.atoms = [
            atom_mapping[&bond.atoms[1]].clone(),
            atom_mapping[&bond.atoms[0]].clone(),
        ];
    }
    changed.components.reverse();
    for component in &mut changed.components {
        component.atoms.reverse();
        for atom in &mut component.atoms {
            *atom = atom_mapping[atom].clone();
        }
    }
    for stereo in &mut changed.stereo {
        match stereo {
            StereoElementV1::Tetrahedral {
                center, references, ..
            } => {
                *center = atom_mapping[center].clone();
                for reference in references {
                    remap_reference(reference, &atom_mapping);
                }
            }
            StereoElementV1::DoubleBond {
                bond,
                left_reference,
                right_reference,
                ..
            } => {
                *bond = bond_mapping[bond].clone();
                *left_reference = atom_mapping[left_reference].clone();
                *right_reference = atom_mapping[right_reference].clone();
            }
            StereoElementV1::EnhancedGroup { .. } => {}
            StereoElementV1::Extended { carriers, .. }
            | StereoElementV1::Conformation { carriers, .. } => {
                for carrier in carriers {
                    remap_carrier(carrier, &atom_mapping);
                }
            }
        }
    }
    changed
}

fn assert_stereo_roundtrip(expected: &str) -> ChemicalGraphV1 {
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(parsed.canonical_name, expected);
    assert_eq!(parsed.kind, NameKind::Preferred);
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-91.3"),
        "P-91.3 missing from parse trace for {expected}: {:?}",
        parsed.decisions
    );
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-92.1.6"),
        "P-92.1.6 missing from parse trace for {expected}: {:?}",
        parsed.decisions
    );
    validate_decision_trace(&parsed.decisions).unwrap();

    let named = structure_to_name(&parsed.graph, &options()).unwrap();
    assert_eq!(named.name, expected);
    assert_eq!(named.kind, NameKind::Preferred);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-91.3"),
        "P-91.3 missing from naming trace for {expected}: {:?}",
        named.decisions
    );
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-92.1.6"),
        "P-92.1.6 missing from naming trace for {expected}: {:?}",
        named.decisions
    );
    validate_decision_trace(&named.decisions).unwrap();

    let relabeled = relabel_and_reverse(&parsed.graph);
    assert_eq!(
        structure_to_name(&relabeled, &options()).unwrap().name,
        expected
    );
    parsed.graph
}

#[test]
fn p91_3_tetrahedral_descriptor_is_graph_semantic_not_a_fixture() {
    let graph = assert_stereo_roundtrip("(2R)-pentan-2-ol");
    assert!(graph.stereo.iter().any(|stereo| matches!(
        stereo,
        StereoElementV1::Tetrahedral {
            parity: TetrahedralParityV1::Clockwise,
            ..
        }
    )));
    assert!(
        graph
            .assumptions
            .iter()
            .all(|assumption| !assumption.code.contains("fixture"))
    );
}

#[test]
fn p92_1_6_tetrahedral_cip_ranking_is_reference_order_independent() {
    let mut graph = name_to_structure(&NameInput {
        name: "(2R)-pentan-2-ol".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap()
    .graph;
    let StereoElementV1::Tetrahedral {
        references, parity, ..
    } = &mut graph.stereo[0]
    else {
        panic!("expected tetrahedral stereo element");
    };
    references.swap(0, 1);
    *parity = TetrahedralParityV1::Anticlockwise;
    assert_eq!(
        structure_to_name(&graph, &options()).unwrap().name,
        "(2R)-pentan-2-ol"
    );
}

#[test]
fn p91_3_double_bond_descriptor_is_graph_semantic_not_a_fixture() {
    let graph = assert_stereo_roundtrip("(E)-pent-2-ene");
    assert!(graph.stereo.iter().any(|stereo| matches!(
        stereo,
        StereoElementV1::DoubleBond {
            relation: DoubleBondRelationV1::Opposite,
            ..
        }
    )));
    assert!(
        graph
            .assumptions
            .iter()
            .all(|assumption| !assumption.code.contains("fixture"))
    );
}

#[test]
fn p91_3_unambiguous_double_bond_descriptor_is_canonicalized_without_extra_locant() {
    let parsed = name_to_structure(&NameInput {
        name: "(2E)-pent-2-ene".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(parsed.canonical_name, "(E)-pent-2-ene");
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "(E)-pent-2-ene"
    );
}

#[test]
fn p91_3_multiple_double_bond_descriptors_keep_disambiguating_locants() {
    let graph = assert_stereo_roundtrip("(2Z,4E)-hexa-2,4-diene");
    let double_bond_stereo_count = graph
        .stereo
        .iter()
        .filter(|stereo| matches!(stereo, StereoElementV1::DoubleBond { .. }))
        .count();
    assert_eq!(double_bond_stereo_count, 2);

    let nonpreferred_direction = name_to_structure(&NameInput {
        name: "(2E,4Z)-hexa-2,4-diene".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        nonpreferred_direction.canonical_name,
        "(2Z,4E)-hexa-2,4-diene"
    );
}

#[test]
fn p93_1_3_racemate_prefix_roundtrips_as_graph_semantics() {
    let expected = "rac-(2R)-pentan-2-ol";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(parsed.canonical_name, expected);
    assert!(parsed.graph.assumptions.iter().any(|assumption| {
        assumption.code == "iupac-p9-racemate" && assumption.detail.as_deref() == Some("rac")
    }));
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-93.1.3"),
        "P-93.1.3 missing from parse trace: {:?}",
        parsed.decisions
    );

    let named = structure_to_name(&parsed.graph, &options()).unwrap();
    assert_eq!(named.name, expected);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-93.1.3"),
        "P-93.1.3 missing from naming trace: {:?}",
        named.decisions
    );

    let relabeled = relabel_and_reverse(&parsed.graph);
    assert_eq!(
        structure_to_name(&relabeled, &options()).unwrap().name,
        expected
    );
}

#[test]
fn p91_3_rejects_descriptor_that_does_not_match_the_host_graph() {
    assert!(
        name_to_structure(&NameInput {
            name: "(2R)-pent-2-ene".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err()
    );
    assert!(
        name_to_structure(&NameInput {
            name: "(2E)-pentan-2-ol".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err()
    );
}

#[test]
fn p93_extended_axial_descriptor_roundtrips_as_graph_semantics() {
    let expected = "(axM)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(parsed.canonical_name, expected);
    assert!(parsed.graph.stereo.iter().any(|stereo| matches!(
        stereo,
        StereoElementV1::Extended {
            class: ExtendedStereoClassV1::Axial,
            descriptor,
            ..
        } if descriptor == "axM"
    )));
    assert!(
        parsed
            .graph
            .assumptions
            .iter()
            .all(|assumption| !assumption.code.contains("fixture"))
    );
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn p94_conformation_descriptor_roundtrips_as_graph_semantics() {
    let expected = "(ap)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(parsed.canonical_name, expected);
    assert!(parsed.graph.stereo.iter().any(|stereo| matches!(
        stereo,
        StereoElementV1::Conformation {
            descriptor: ConformationDescriptorV1::Antiperiplanar,
            ..
        }
    )));
    assert!(
        parsed
            .graph
            .assumptions
            .iter()
            .all(|assumption| !assumption.code.contains("fixture"))
    );
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn p94_ring_conformation_descriptor_uses_atom_set_carrier() {
    let expected = "(chair)-cyclohexane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(parsed.canonical_name, expected);
    assert!(parsed.graph.stereo.iter().any(|stereo| matches!(
        stereo,
        StereoElementV1::Conformation {
            descriptor: ConformationDescriptorV1::Chair,
            ..
        }
    )));
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}
