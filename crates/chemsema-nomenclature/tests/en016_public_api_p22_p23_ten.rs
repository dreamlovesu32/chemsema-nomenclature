use std::collections::BTreeMap;

use chemsema_nomenclature::english::fundamentals::Element;
use chemsema_nomenclature::english::large_heterocycles::{
    name_large_heteromonocycle, parse_large_heteromonocycle,
};
use chemsema_nomenclature::english::parent_graph::{ParentHydrideAtom, ParentHydrideSkeleton};
use chemsema_nomenclature::english::parent_hydrides::standard_mononuclear_hydride;
use chemsema_nomenclature::english::polycycles::{
    AlternatingVonBaeyerFamily, Bridge, RetainedVonBaeyerParent, VonBaeyerDescriptor,
    alternating_family_name, bridgehead_element_descriptor, name_von_baeyer_parent,
    parse_von_baeyer_parent_name, retained_von_baeyer_name,
};
use chemsema_nomenclature::graph::{BondKind, ChemicalGraphV1};
use chemsema_nomenclature::rules::{ENGLISH_HYDROCARBON_RULES, RuleDirection, RuleStatus};
use chemsema_nomenclature::{
    NameInput, NameKind, NamingFailure, NamingLanguage, NamingOptions, name_to_structure,
    structure_to_name,
};

fn options(kind: NameKind) -> NamingOptions {
    NamingOptions {
        language: NamingLanguage::English,
        kind,
    }
}

fn assert_verified(section: &str) {
    assert!(ENGLISH_HYDROCARBON_RULES.iter().any(|rule| {
        rule.source_section == section
            && rule.direction == RuleDirection::Both
            && rule.status == RuleStatus::Verified
    }));
}

fn standard_atom(element: Element) -> ParentHydrideAtom {
    let hydride = standard_mononuclear_hydride(element);
    ParentHydrideAtom {
        element,
        bonding_number: hydride.hydrogen_count,
    }
}

fn atom(element: Element, bonding_number: u8) -> ParentHydrideAtom {
    ParentHydrideAtom {
        element,
        bonding_number,
    }
}

fn cycle_graph(atoms: &[ParentHydrideAtom]) -> ChemicalGraphV1 {
    ParentHydrideSkeleton::cycle(atoms, &vec![BondKind::Single; atoms.len()])
        .unwrap()
        .to_chemical_graph()
        .unwrap()
}

fn von_graph(descriptor: &VonBaeyerDescriptor, atoms: &[ParentHydrideAtom]) -> ChemicalGraphV1 {
    ParentHydrideSkeleton::from_von_baeyer(
        descriptor,
        &atoms.iter().map(|atom| atom.element).collect::<Vec<_>>(),
        &atoms
            .iter()
            .map(|atom| Some(atom.bonding_number))
            .collect::<Vec<_>>(),
    )
    .unwrap()
    .to_chemical_graph()
    .unwrap()
}

fn alternating_von_atoms(
    descriptor: &VonBaeyerDescriptor,
    left: Element,
    right: Element,
) -> Vec<ParentHydrideAtom> {
    let carbon = ParentHydrideSkeleton::from_von_baeyer(
        descriptor,
        &vec![Element::C; descriptor.total_atoms],
        &[],
    )
    .unwrap();
    let mut colors = vec![None; carbon.atoms.len()];
    colors[0] = Some(false);
    let mut pending = vec![0usize];
    while let Some(node) = pending.pop() {
        let color = colors[node].unwrap();
        for bond in &carbon.bonds {
            let neighbor = if bond.atoms[0] == node {
                Some(bond.atoms[1])
            } else if bond.atoms[1] == node {
                Some(bond.atoms[0])
            } else {
                None
            };
            let Some(neighbor) = neighbor else {
                continue;
            };
            if colors[neighbor].is_none() {
                colors[neighbor] = Some(!color);
                pending.push(neighbor);
            }
        }
    }
    colors
        .into_iter()
        .map(|color| standard_atom(if color == Some(false) { left } else { right }))
        .collect()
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

fn assert_public_roundtrip(section: &str, graph: ChemicalGraphV1, expected: &str, kind: NameKind) {
    assert_verified(section);
    let named = structure_to_name(&graph, &options(kind)).unwrap();
    assert_eq!(named.name, expected);
    assert_eq!(named.kind, kind);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section),
        "{expected} did not cite {section}: {:?}",
        named.decisions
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
    assert_eq!(
        structure_to_name(&perturbed, &options(kind)).unwrap().name,
        expected
    );
}

fn assert_name_rejected(name: &str, kind: NameKind) {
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

fn tricyclo_descriptor() -> VonBaeyerDescriptor {
    VonBaeyerDescriptor {
        ring_count: 3,
        main_bridges: [5, 1, 1],
        secondary_bridges: vec![Bridge {
            atom_count: 1,
            attachments: (3, 5),
            independent: true,
        }],
        total_atoms: 10,
    }
}

#[test]
fn evidence_v2_p_22_2_5() {
    let _structure_to_name = structure_to_name;
    let _name_to_structure = name_to_structure;
    let _name_large_heteromonocycle = name_large_heteromonocycle;
    let _parse_large_heteromonocycle = parse_large_heteromonocycle;
    assert_public_roundtrip(
        "P-22.2.5",
        cycle_graph(&[standard_atom(Element::Si); 12]),
        "cyclododecasilane",
        NameKind::Systematic,
    );
    assert_name_rejected("cyclodisilane", NameKind::Systematic);
}

#[test]
fn evidence_v2_p_22_2_6() {
    let _structure_to_name = structure_to_name;
    let _name_to_structure = name_to_structure;
    let _name_large_heteromonocycle = name_large_heteromonocycle;
    let _parse_large_heteromonocycle = parse_large_heteromonocycle;
    let alternating = (0..14)
        .map(|index| {
            if index % 2 == 0 {
                standard_atom(Element::Si)
            } else {
                standard_atom(Element::O)
            }
        })
        .collect::<Vec<_>>();
    assert_public_roundtrip(
        "P-22.2.6",
        cycle_graph(&alternating),
        "cycloheptasiloxane",
        NameKind::Systematic,
    );
    assert_name_rejected("cyclomonosiloxane", NameKind::Systematic);
}

#[test]
fn evidence_v2_p_23_0() {
    let _structure_to_name = structure_to_name;
    let _name_to_structure = name_to_structure;
    let _name_von_baeyer_parent = name_von_baeyer_parent;
    let _parse_von_baeyer_parent_name = parse_von_baeyer_parent_name;
    let graph = tricyclo_descriptor().hydrocarbon_graph().unwrap();
    let expected = name_von_baeyer_parent(&graph).unwrap().preferred_name;
    assert_public_roundtrip("P-23.0", graph, &expected, NameKind::Preferred);
    assert_name_rejected("tricyclodecane", NameKind::Preferred);
}

#[test]
fn evidence_v2_p_23_3_1() {
    let _structure_to_name = structure_to_name;
    let _name_to_structure = name_to_structure;
    let _name_von_baeyer_parent = name_von_baeyer_parent;
    let _parse_von_baeyer_parent_name = parse_von_baeyer_parent_name;
    let descriptor = VonBaeyerDescriptor {
        ring_count: 2,
        main_bridges: [3, 2, 1],
        secondary_bridges: vec![],
        total_atoms: 8,
    };
    let graph = descriptor
        .heterogeneous_graph(&[(3, Element::O, None)])
        .unwrap();
    let expected = name_von_baeyer_parent(&graph).unwrap().preferred_name;
    assert_public_roundtrip("P-23.3.1", graph, &expected, NameKind::Preferred);
    assert_name_rejected("oxabicyclo[3.2.1]octane", NameKind::Preferred);
}

#[test]
fn evidence_v2_p_23_3_2() {
    let _structure_to_name = structure_to_name;
    let _name_to_structure = name_to_structure;
    let _name_von_baeyer_parent = name_von_baeyer_parent;
    let _parse_von_baeyer_parent_name = parse_von_baeyer_parent_name;
    let descriptor = VonBaeyerDescriptor {
        ring_count: 2,
        main_bridges: [3, 2, 1],
        secondary_bridges: vec![],
        total_atoms: 8,
    };
    let graph = descriptor
        .heterogeneous_graph(&[(2, Element::N, None), (3, Element::O, None)])
        .unwrap();
    let expected = name_von_baeyer_parent(&graph).unwrap().preferred_name;
    assert_public_roundtrip("P-23.3.2", graph, &expected, NameKind::Preferred);
    assert_name_rejected("2-aza-3-oxabicyclo[3.2.1]octane", NameKind::Preferred);
}

#[test]
fn evidence_v2_p_23_4() {
    let _structure_to_name = structure_to_name;
    let _name_to_structure = name_to_structure;
    let _name_von_baeyer_parent = name_von_baeyer_parent;
    let _parse_von_baeyer_parent_name = parse_von_baeyer_parent_name;
    let graph = von_graph(&tricyclo_descriptor(), &[standard_atom(Element::Si); 10]);
    let expected = name_von_baeyer_parent(&graph)
        .unwrap()
        .alternative_name
        .unwrap();
    assert_public_roundtrip("P-23.4", graph, &expected, NameKind::Systematic);
    assert_name_rejected("tricyclodecasilane", NameKind::Systematic);
}

#[test]
fn evidence_v2_p_23_5_1() {
    let _structure_to_name = structure_to_name;
    let _name_to_structure = name_to_structure;
    let _name_von_baeyer_parent = name_von_baeyer_parent;
    let _parse_von_baeyer_parent_name = parse_von_baeyer_parent_name;
    let _alternating_family_name = alternating_family_name;
    let descriptor = VonBaeyerDescriptor {
        ring_count: 2,
        main_bridges: [3, 3, 1],
        secondary_bridges: vec![],
        total_atoms: 9,
    };
    let atoms = [
        Element::Si,
        Element::O,
        Element::Si,
        Element::O,
        Element::Si,
        Element::O,
        Element::Si,
        Element::O,
        Element::O,
    ]
    .map(standard_atom);
    assert_eq!(
        alternating_family_name(AlternatingVonBaeyerFamily::Siloxane, 4).unwrap(),
        "tetrasiloxane"
    );
    assert_public_roundtrip(
        "P-23.5.1",
        von_graph(&descriptor, &atoms),
        "bicyclo[3.3.1]tetrasiloxane",
        // P-52.1.6.2 promotes the P-23.5.1 alternating-family construction to the
        // preselected name for an all-hetero graph.
        NameKind::Preferred,
    );
    assert_name_rejected("bicyclo[3.3.1]siloxane", NameKind::Preferred);
}

#[test]
fn evidence_v2_p_23_5_2() {
    let _structure_to_name = structure_to_name;
    let _name_to_structure = name_to_structure;
    let _name_von_baeyer_parent = name_von_baeyer_parent;
    let _parse_von_baeyer_parent_name = parse_von_baeyer_parent_name;
    let _bridgehead_element_descriptor = bridgehead_element_descriptor;
    let descriptor = VonBaeyerDescriptor {
        ring_count: 2,
        main_bridges: [2, 2, 2],
        secondary_bridges: vec![],
        total_atoms: 8,
    };
    let atoms = alternating_von_atoms(&descriptor, Element::Si, Element::N);
    assert_eq!(bridgehead_element_descriptor(Element::Si).unwrap(), "1Si");
    let graph = von_graph(&descriptor, &atoms);
    let expected = name_von_baeyer_parent(&graph)
        .unwrap()
        .alternative_name
        .unwrap();
    assert!(expected.starts_with("1Si-") || expected.starts_with("1N-"));
    // P-52.1.6.2 supplies the cross-chapter name status: the bridgehead-qualified
    // alternating-family form is preselected, not merely a general alternative.
    assert_public_roundtrip("P-23.5.2", graph, &expected, NameKind::Preferred);
    assert_name_rejected(
        expected
            .strip_prefix("1Si-")
            .or_else(|| expected.strip_prefix("1N-"))
            .unwrap_or(&expected),
        NameKind::Preferred,
    );
}

#[test]
fn evidence_v2_p_23_6_1() {
    let _structure_to_name = structure_to_name;
    let _name_to_structure = name_to_structure;
    let _name_von_baeyer_parent = name_von_baeyer_parent;
    let _parse_von_baeyer_parent_name = parse_von_baeyer_parent_name;
    let descriptor = VonBaeyerDescriptor {
        ring_count: 2,
        main_bridges: [3, 2, 1],
        secondary_bridges: vec![],
        total_atoms: 8,
    };
    let mut atoms = vec![standard_atom(Element::C); 8];
    atoms[2] = atom(Element::S, 4);
    let graph = von_graph(&descriptor, &atoms);
    let expected = name_von_baeyer_parent(&graph).unwrap().preferred_name;
    assert!(expected.contains("3λ4-"));
    assert_public_roundtrip("P-23.6.1", graph, &expected, NameKind::Preferred);
    assert_name_rejected("3λ2-thiabicyclo[3.2.1]octane", NameKind::Preferred);
}

#[test]
fn evidence_v2_p_23_7() {
    let _structure_to_name = structure_to_name;
    let _name_to_structure = name_to_structure;
    let _retained_von_baeyer_name = retained_von_baeyer_name;
    let _retained_von_baeyer_parse = RetainedVonBaeyerParent::parse;
    for (parent, kind) in [
        (RetainedVonBaeyerParent::Adamantane, NameKind::Preferred),
        (RetainedVonBaeyerParent::Cubane, NameKind::Preferred),
        (RetainedVonBaeyerParent::Quinuclidine, NameKind::Retained),
    ] {
        assert_public_roundtrip("P-23.7", parent.graph().unwrap(), parent.name(), kind);
    }
    assert_name_rejected("quinuclidine", NameKind::Preferred);
}
