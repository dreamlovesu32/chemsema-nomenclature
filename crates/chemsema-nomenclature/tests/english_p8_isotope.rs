use std::collections::BTreeMap;

use chemsema_nomenclature::graph::ChemicalGraphV1;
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
    changed.components.reverse();
    for component in &mut changed.components {
        component.atoms.reverse();
        for atom in &mut component.atoms {
            *atom = mapping[atom].clone();
        }
    }
    changed
}

fn assert_isotope_roundtrip(expected: &str, section: &str) -> ChemicalGraphV1 {
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(parsed.canonical_name, expected);
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == section),
        "{section} missing from parse trace: {:?}",
        parsed.decisions
    );
    validate_decision_trace(&parsed.decisions).unwrap();

    let named = structure_to_name(&parsed.graph, &options()).unwrap();
    assert_eq!(named.name, expected);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section),
        "{section} missing from naming trace: {:?}",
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
fn p82_2_1_heavy_atom_isotope_descriptor_is_graph_semantic() {
    let graph = assert_isotope_roundtrip("(2-13C)propan-1-ol", "P-82.2.1");
    assert!(graph.atoms.iter().any(|atom| atom.isotope == Some(13)));
    assert!(
        graph
            .assumptions
            .iter()
            .all(|assumption| !assumption.code.contains("fixture"))
    );
}

#[test]
fn p82_2_3_deuterium_descriptor_preserves_implicit_hydrogen_label() {
    let graph = assert_isotope_roundtrip("(2-2H1)propan-1-ol", "P-82.2.3");
    assert!(graph.assumptions.iter().any(|assumption| {
        assumption.code == "iupac-p8-isotope-hydrogen"
            && assumption.detail.as_deref() == Some("2-2H1")
    }));
}

#[test]
fn p83_1_2_square_bracket_labeling_stays_distinct_from_substitution() {
    let graph = assert_isotope_roundtrip("[1-13C]propan-1-ol", "P-83.1.2");
    assert!(graph.atoms.iter().all(|atom| atom.isotope.is_none()));
    assert!(graph.assumptions.iter().any(|assumption| {
        assumption.code == "iupac-p8-isotope-label" && assumption.detail.as_deref() == Some("1-13C")
    }));
}
