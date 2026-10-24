use std::collections::BTreeMap;

use chemsema_nomenclature::english::fundamentals::Element;
use chemsema_nomenclature::english::hantzsch_widman::{
    name_hantzsch_widman_graph, parse_hantzsch_widman_name,
};
use chemsema_nomenclature::english::heteromonocycles::{
    parse_retained_heteromonocycle, parse_retained_heteromonocycle_pin,
    retained_heteromonocycle_name, retained_heteromonocycle_pin,
};
use chemsema_nomenclature::english::large_heterocycles::{
    name_large_heteromonocycle, parse_large_heteromonocycle,
};
use chemsema_nomenclature::english::parent_graph::{ParentHydrideAtom, ParentHydrideSkeleton};
use chemsema_nomenclature::english::parent_hydrides::standard_mononuclear_hydride;
use chemsema_nomenclature::english::{
    RetainedHydrocarbonParent, annulene_name, parse_annulene_name, retained_hydrocarbon_name,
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

fn assert_partial(section: &str) {
    assert!(ENGLISH_HYDROCARBON_RULES.iter().any(|rule| {
        rule.source_section == section
            && rule.direction == RuleDirection::Both
            && rule.status == RuleStatus::PartiallyImplemented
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

fn assert_public_roundtrip(
    section: &str,
    status: RuleStatus,
    graph: ChemicalGraphV1,
    expected: &str,
    kind: NameKind,
) {
    match status {
        RuleStatus::Verified => assert_verified(section),
        RuleStatus::PartiallyImplemented => assert_partial(section),
        _ => panic!("unsupported evidence status for {section}"),
    }
    let named = structure_to_name(&graph, &options(kind)).unwrap();
    assert_eq!(named.name, expected, "requested {kind:?}: {named:?}");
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
fn evidence_v2_p_22_1_2_annulene_rule_is_explicit() {
    assert_verified("P-22.1.2");

    assert_eq!(annulene_name(10).unwrap(), "[10]annulene");
    assert_eq!(annulene_name(13).unwrap(), "1H-[13]annulene");
    assert_eq!(parse_annulene_name("[12]annulene").unwrap(), 12);
    assert_eq!(parse_annulene_name("1H-[7]annulene").unwrap(), 7);
    assert!(parse_annulene_name("[6]annulene").is_err());
    assert!(parse_annulene_name("[7]annulene").is_err());
    assert!(parse_annulene_name("1H-[10]annulene").is_err());

    for (size, double_locants, general_name, pin) in [
        (7, vec![2, 4, 6], "1H-[7]annulene", "cyclohepta-1,3,5-triene"),
        (10, vec![1, 3, 5, 7, 9], "[10]annulene", "cyclodeca-1,3,5,7,9-pentaene"),
        (12, vec![1, 3, 5, 7, 9, 11], "[12]annulene", "cyclododeca-1,3,5,7,9,11-hexaene"),
        (13, vec![2, 4, 6, 8, 10, 12], "1H-[13]annulene", "cyclotrideca-1,3,5,7,9,11-hexaene"),
    ] {
        let graph = cycle_graph(&vec![standard_atom(Element::C); size], &double_locants);
        assert_public_roundtrip(
            "P-22.1.2",
            RuleStatus::Verified,
            graph.clone(),
            general_name,
            NameKind::Systematic,
        );

        let preferred = structure_to_name(&graph, &options(NameKind::Preferred)).unwrap();
        assert_eq!(preferred.name, pin);
        assert_eq!(preferred.kind, NameKind::Preferred);
        let parsed = name_to_structure(&NameInput {
            name: pin.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        assert_eq!(parsed.canonical_name, pin);
        assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
    }
}

#[test]
fn evidence_v2_p_22_1_2_annulene_graph_rule_generalizes_to_unprinted_size() {
    let graph = cycle_graph(&vec![standard_atom(Element::C); 9], &[2, 4, 6, 8]);
    assert_public_roundtrip(
        "P-22.1.2",
        RuleStatus::Verified,
        graph,
        "1H-[9]annulene",
        NameKind::Systematic,
    );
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
        assert_public_roundtrip(
            "P-22.1.3",
            RuleStatus::Verified,
            parent.graph().unwrap(),
            parent.name(),
            kind,
        );
    }
    assert_name_rejected("mesitylene", NameKind::Preferred);
}

#[test]
fn evidence_v2_p_22_1_3_general_xylene_aliases_and_mesitylene_pin() {
    for (alias, canonical) in [
        ("o-xylene", "1,2-xylene"),
        ("m-xylene", "1,3-xylene"),
        ("p-xylene", "1,4-xylene"),
    ] {
        let parsed = name_to_structure(&NameInput {
            name: alias.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        assert_eq!(parsed.canonical_name, canonical);
    }

    let graph = RetainedHydrocarbonParent::Mesitylene.graph().unwrap();
    let preferred = structure_to_name(&graph, &options(NameKind::Preferred)).unwrap();
    assert_eq!(preferred.name, "1,3,5-trimethylbenzene");
    let parsed = name_to_structure(&NameInput {
        name: preferred.name,
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());

    for rejected in ["cumene", "cymene"] {
        assert_name_rejected(rejected, NameKind::Retained);
    }
}

#[test]
fn evidence_v2_p_22_2_1() {
    let _structure_to_name = structure_to_name;
    let _name_to_structure = name_to_structure;
    let _parse_retained_heteromonocycle = parse_retained_heteromonocycle;
    let _parse_retained_heteromonocycle_pin = parse_retained_heteromonocycle_pin;
    let _retained_heteromonocycle_name = retained_heteromonocycle_name;
    let _retained_heteromonocycle_pin = retained_heteromonocycle_pin;
    assert_verified("P-22.2.1");

    // These rows represent every semantic shape in Tables 2.2 and 2.3: an
    // unchanged PIN, indicated-H PIN, locanted mancude PIN, locanted saturated
    // PIN, and an iso retained alias. The module-level catalogue test checks
    // every row without duplicating the table here.
    for (retained, pin) in [
        ("furan", "furan"),
        ("imidazole", "1H-imidazole"),
        ("pyran", "2H-pyran"),
        ("oxazole", "1,3-oxazole"),
        ("isoxazole", "1,2-oxazole"),
        ("oxazolidine", "1,3-oxazolidine"),
        ("piperidine", "piperidine"),
    ] {
        let graph = parse_retained_heteromonocycle(retained).unwrap();
        let pin_graph = parse_retained_heteromonocycle_pin(pin).unwrap();
        assert!(graph.is_isomorphic_to(&pin_graph).unwrap());
        assert_public_roundtrip(
            "P-22.2.1",
            RuleStatus::Verified,
            graph.clone(),
            retained,
            NameKind::Retained,
        );
        assert_public_roundtrip(
            "P-22.2.1",
            RuleStatus::Verified,
            graph,
            pin,
            NameKind::Preferred,
        );
    }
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
        "thiepine",
        "oxocane",
        "1,5-diazocine",
        "1H-azepine",
        "1H-phosphole",
        "1,2-oxaphospholane",
        "1,2,3-oxathiazolidine",
        "1,4-dioxine",
        "1,3-thiaselenane",
        "1,3,5-triazine",
        "1,3-oxazinane",
        "1,3,5-triphosphinine",
        "1,3-oxarsinane",
        "hexasilinane",
        "1,3-dioxolane",
        "1,2-oxathiolane",
        "1,2,6-oxadithiepane",
        "1,6,2-dioxazepane",
        "1,2,5-oxazaphosphole",
        "1,3,5,2,4,6-triphosphatriborinine",
        "1,3,5,2,4,6-triphosphatriborinane",
        "1H-tetrazole",
    ] {
        let graph = parse_hantzsch_widman_name(name).unwrap().graph;
        assert_public_roundtrip(
            "P-22.2.2",
            RuleStatus::Verified,
            graph,
            name,
            NameKind::Preferred,
        );
    }
    assert_public_roundtrip(
        "P-22.2.1",
        RuleStatus::Verified,
        parse_hantzsch_widman_name("1,3-thiazole").unwrap().graph,
        "1,3-thiazole",
        NameKind::Preferred,
    );
    for rejected in [
        "1,3,7-oxadithiepane",
        "1,3,4-dioxazepane",
        "1,3,7-dioxazepane",
        "1,6,5-dioxazepane",
        "1,5,2-oxazaphosphole",
        "1-thiepine",
        "1H-1,2,3,4-tetrazole",
    ] {
        assert_name_rejected(rejected, NameKind::Preferred);
    }
    assert_name_rejected("11-oxacycloundecane", NameKind::Preferred);
}

#[test]
fn evidence_v2_p_22_2_3() {
    let _structure_to_name = structure_to_name;
    let _name_to_structure = name_to_structure;
    let _name_large_heteromonocycle = name_large_heteromonocycle;
    let _parse_large_heteromonocycle = parse_large_heteromonocycle;
    assert_partial("P-22.2.3");

    let mut saturated = vec![standard_atom(Element::C); 12];
    saturated[0] = standard_atom(Element::S);
    assert_public_roundtrip(
        "P-22.2.3",
        RuleStatus::PartiallyImplemented,
        cycle_graph(&saturated, &[]),
        "thiacyclododecane",
        NameKind::Preferred,
    );

    let mut mancude = vec![standard_atom(Element::C); 14];
    mancude[0] = standard_atom(Element::O);
    mancude[1] = standard_atom(Element::N);
    assert_public_roundtrip(
        "P-22.2.3",
        RuleStatus::PartiallyImplemented,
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
        RuleStatus::Verified,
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
        RuleStatus::Verified,
        cycle_graph(&source_component_atoms, &[3, 5, 7, 9, 11, 13]),
        "2H-1,4,8,11-oxatriazacyclotetradecine",
        NameKind::Systematic,
    );
    assert_name_rejected("1,2-oxaazacyclotetradecine", NameKind::Systematic);
}
