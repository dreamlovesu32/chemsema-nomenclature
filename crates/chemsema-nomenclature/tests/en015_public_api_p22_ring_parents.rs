use std::collections::BTreeMap;

use chemsema_nomenclature::english::fundamentals::Element;
use chemsema_nomenclature::english::hantzsch_widman::{
    name_hantzsch_widman_graph, parse_hantzsch_widman_name,
};
use chemsema_nomenclature::english::heteromonocycles::{
    parse_retained_heteromonocycle, retained_heteromonocycle_name,
};
use chemsema_nomenclature::english::large_heterocycles::{
    name_large_heteromonocycle, parse_large_heteromonocycle,
};
use chemsema_nomenclature::english::parent_graph::{ParentHydrideAtom, ParentHydrideSkeleton};
use chemsema_nomenclature::english::parent_hydrides::standard_mononuclear_hydride;
use chemsema_nomenclature::english::{RetainedHydrocarbonParent, retained_hydrocarbon_name};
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

fn cycle_graph(atoms: &[ParentHydrideAtom], double_locants: &[usize]) -> ChemicalGraphV1 {
    let mut bonds = vec![BondKind::Single; atoms.len()];
    for locant in double_locants {
        bonds[*locant - 1] = BondKind::Double;
    }
    ParentHydrideSkeleton::cycle(atoms, &bonds)
        .unwrap()
        .to_chemical_graph()
        .unwrap()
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

#[test]
fn evidence_v2_p_22_1_3() {
    let _structure_to_name = structure_to_name;
    let _name_to_structure = name_to_structure;
    let _retained_hydrocarbon_name = retained_hydrocarbon_name;
    let _retained_hydrocarbon_parse = RetainedHydrocarbonParent::parse;
    assert_verified("P-22.1.3");

    for (parent, kind) in [
        (RetainedHydrocarbonParent::Toluene, NameKind::Preferred),
        (RetainedHydrocarbonParent::OrthoXylene, NameKind::Preferred),
        (RetainedHydrocarbonParent::MetaXylene, NameKind::Preferred),
        (RetainedHydrocarbonParent::ParaXylene, NameKind::Preferred),
        (RetainedHydrocarbonParent::Mesitylene, NameKind::Retained),
    ] {
        assert_public_roundtrip("P-22.1.3", parent.graph().unwrap(), parent.name(), kind);
    }
    assert_name_rejected("mesitylene", NameKind::Preferred);
}

#[test]
fn evidence_v2_p_22_2_1() {
    let _structure_to_name = structure_to_name;
    let _name_to_structure = name_to_structure;
    let _parse_retained_heteromonocycle = parse_retained_heteromonocycle;
    let _retained_heteromonocycle_name = retained_heteromonocycle_name;
    assert_verified("P-22.2.1");

    for name in [
        "furan",
        "thiophene",
        "selenophene",
        "tellurophene",
        "1H-pyrrole",
        "imidazole",
        "1H-pyrazole",
        "oxazole",
        "isoxazole",
        "thiazole",
        "isothiazole",
        "selenazole",
        "isoselenazole",
        "tellurazole",
        "isotellurazole",
        "2H-pyran",
        "2H-thiopyran",
        "2H-selenopyran",
        "2H-telluropyran",
        "pyridine",
        "pyridazine",
        "pyrimidine",
        "pyrazine",
        "1,3-oxazolidine",
        "1,3-thiazolidine",
        "1,3-selenazolidine",
        "1,3-tellurazolidine",
        "1,2-oxazolidine",
        "1,2-thiazolidine",
        "1,2-selenazolidine",
        "1,2-tellurazolidine",
        "pyrrolidine",
        "pyrazolidine",
        "imidazolidine",
        "morpholine",
        "thiomorpholine",
        "selenomorpholine",
        "telluromorpholine",
        "piperidine",
        "piperazine",
    ] {
        let graph = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Retained),
        })
        .unwrap()
        .graph;
        assert_public_roundtrip("P-22.2.1", graph, name, NameKind::Retained);
    }
    assert_name_rejected("pyridinane", NameKind::Retained);
}

#[test]
fn evidence_v2_p_22_2_2() {
    let _structure_to_name = structure_to_name;
    let _name_to_structure = name_to_structure;
    let _name_hantzsch_widman_graph = name_hantzsch_widman_graph;
    let _parse_hantzsch_widman_name = parse_hantzsch_widman_name;
    assert_verified("P-22.2.2");

    for name in [
        "oxirene",
        "oxazirene",
        "oxetane",
        "azetidine",
        "1H-azirine",
        "2H-1,3-dioxole",
    ] {
        let graph = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        })
        .unwrap()
        .graph;
        assert_public_roundtrip("P-22.2.2", graph, name, NameKind::Systematic);
    }
    assert_name_rejected("11-oxacycloundecane", NameKind::Systematic);
}

#[test]
fn evidence_v2_p_22_2_3() {
    let _structure_to_name = structure_to_name;
    let _name_to_structure = name_to_structure;
    let _name_large_heteromonocycle = name_large_heteromonocycle;
    let _parse_large_heteromonocycle = parse_large_heteromonocycle;
    assert_verified("P-22.2.3");

    let mut saturated = vec![standard_atom(Element::C); 12];
    saturated[0] = standard_atom(Element::S);
    assert_public_roundtrip(
        "P-22.2.3",
        cycle_graph(&saturated, &[]),
        "thiacyclododecane",
        NameKind::Preferred,
    );

    let mut mancude = vec![standard_atom(Element::C); 14];
    mancude[0] = standard_atom(Element::O);
    mancude[1] = standard_atom(Element::N);
    assert_public_roundtrip(
        "P-22.2.3",
        cycle_graph(&mancude, &[3, 5, 7, 9, 11, 13]),
        "2H-1-oxa-2-azacyclotetradeca-3,5,7,9,11,13-hexaene",
        NameKind::Preferred,
    );
    assert_name_rejected("thiacyclodecane", NameKind::Preferred);
}

#[test]
fn evidence_v2_p_22_2_4() {
    let _structure_to_name = structure_to_name;
    let _name_to_structure = name_to_structure;
    let _name_large_heteromonocycle = name_large_heteromonocycle;
    let _parse_large_heteromonocycle = parse_large_heteromonocycle;
    assert_verified("P-22.2.4");

    let mut atoms = vec![standard_atom(Element::C); 14];
    atoms[0] = standard_atom(Element::O);
    atoms[1] = standard_atom(Element::N);
    assert_public_roundtrip(
        "P-22.2.4",
        cycle_graph(&atoms, &[3, 5, 7, 9, 11, 13]),
        "2H-1,2-oxaazacyclotetradecine",
        NameKind::Systematic,
    );

    let mut source_component_atoms = vec![standard_atom(Element::C); 14];
    source_component_atoms[0] = standard_atom(Element::O);
    for locant in [4usize, 8, 11] {
        source_component_atoms[locant - 1] = standard_atom(Element::N);
    }
    assert_public_roundtrip(
        "P-22.2.4",
        cycle_graph(&source_component_atoms, &[3, 5, 7, 9, 11, 13]),
        "2H-1,4,8,11-oxatriazacyclotetradecine",
        NameKind::Systematic,
    );
    assert_name_rejected("1,2-oxaazacyclotetradecine", NameKind::Systematic);
}
