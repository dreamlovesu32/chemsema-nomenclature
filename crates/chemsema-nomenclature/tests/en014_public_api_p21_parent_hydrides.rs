use std::collections::BTreeMap;

use chemsema_nomenclature::english::fundamentals::Element;
use chemsema_nomenclature::english::parent_graph::{ParentHydrideAtom, ParentHydrideSkeleton};
use chemsema_nomenclature::english::parent_hydrides::standard_mononuclear_hydride;
use chemsema_nomenclature::english::{
    name_acyclic_parent_hydride, parse_acyclic_parent_hydride, retained_acyclic_parent_name,
};
use chemsema_nomenclature::graph::ChemicalGraphV1;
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

fn atom(element: Element, bonding_number: u8) -> ParentHydrideAtom {
    ParentHydrideAtom {
        element,
        bonding_number,
    }
}

fn standard_atom(element: Element) -> ParentHydrideAtom {
    let hydride = standard_mononuclear_hydride(element);
    atom(hydride.element, hydride.hydrogen_count)
}

fn mononuclear(element: Element, bonding_number: u8) -> ChemicalGraphV1 {
    ParentHydrideSkeleton::mononuclear(element, bonding_number)
        .unwrap()
        .to_chemical_graph()
        .unwrap()
}

fn chain(atoms: &[ParentHydrideAtom]) -> ChemicalGraphV1 {
    ParentHydrideSkeleton::chain(atoms)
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
    let named = structure_to_name(&graph, &options(kind)).unwrap();
    assert_eq!(named.name, expected);
    assert_eq!(named.kind, kind);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section),
        "structure_to_name({expected}) did not cite {section}: {:?}",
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

    let reparsed_name = structure_to_name(&parsed.graph, &options(kind)).unwrap();
    assert_eq!(reparsed_name.name, expected);

    let permuted = relabel_and_reverse(&graph);
    assert_eq!(
        structure_to_name(&permuted, &options(kind)).unwrap().name,
        expected
    );
}

fn assert_public_roundtrip_without_section_trace(
    graph: ChemicalGraphV1,
    expected: &str,
    kind: NameKind,
) {
    let named = structure_to_name(&graph, &options(kind)).unwrap();
    assert_eq!(named.name, expected);
    assert_eq!(named.kind, kind);

    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(kind),
    })
    .unwrap();
    assert_eq!(parsed.canonical_name, expected);
    assert_eq!(parsed.kind, kind);
    assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
}

#[test]
fn evidence_v2_p_21_1_1() {
    let _structure_to_name = structure_to_name;
    let _name_to_structure = name_to_structure;
    let _standard_mononuclear_hydride = standard_mononuclear_hydride;
    let _parse_acyclic_parent_hydride = parse_acyclic_parent_hydride;
    let _name_acyclic_parent_hydride = name_acyclic_parent_hydride;
    let _retained_acyclic_parent_name = retained_acyclic_parent_name;
    assert_verified("P-21.1.1");

    for (element, bonding_number, expected, kind) in [
        (Element::B, 3, "borane", NameKind::Systematic),
        (Element::Al, 3, "alumane", NameKind::Systematic),
        (Element::Ga, 3, "gallane", NameKind::Systematic),
        (Element::In, 3, "indigane", NameKind::Systematic),
        (Element::Tl, 3, "thallane", NameKind::Systematic),
        (Element::C, 4, "methane", NameKind::Preferred),
        (Element::Si, 4, "silane", NameKind::Systematic),
        (Element::Ge, 4, "germane", NameKind::Systematic),
        (Element::Sn, 4, "stannane", NameKind::Systematic),
        (Element::Pb, 4, "plumbane", NameKind::Systematic),
        (Element::N, 3, "azane", NameKind::Systematic),
        (Element::P, 3, "phosphane", NameKind::Systematic),
        (Element::As, 3, "arsane", NameKind::Systematic),
        (Element::Sb, 3, "stibane", NameKind::Systematic),
        (Element::Bi, 3, "bismuthane", NameKind::Systematic),
        (Element::O, 2, "oxidane", NameKind::Systematic),
        (Element::S, 2, "sulfane", NameKind::Systematic),
        (Element::Se, 2, "selane", NameKind::Systematic),
        (Element::Te, 2, "tellane", NameKind::Systematic),
        (Element::Po, 2, "polane", NameKind::Systematic),
        (Element::F, 1, "fluorane", NameKind::Systematic),
        (Element::Cl, 1, "chlorane", NameKind::Systematic),
        (Element::Br, 1, "bromane", NameKind::Systematic),
        (Element::I, 1, "iodane", NameKind::Systematic),
        (Element::At, 1, "astatane", NameKind::Systematic),
    ] {
        if element == Element::C {
            assert_public_roundtrip_without_section_trace(
                mononuclear(element, bonding_number),
                expected,
                kind,
            );
        } else {
            assert_public_roundtrip(
                "P-21.1.1",
                mononuclear(element, bonding_number),
                expected,
                kind,
            );
        }
    }

    for (element, bonding_number, expected) in [
        (Element::O, 2, "water"),
        (Element::N, 3, "ammonia"),
        (Element::Cl, 1, "hydrogen chloride"),
        (Element::S, 2, "hydrogen sulfide"),
        (Element::P, 3, "phosphine"),
        (Element::As, 3, "arsine"),
        (Element::Sb, 3, "stibine"),
        (Element::Bi, 3, "bismuthine"),
    ] {
        assert_public_roundtrip(
            "P-21.1.1",
            mononuclear(element, bonding_number),
            expected,
            NameKind::Retained,
        );
    }

    let alane = name_to_structure(&NameInput {
        name: "alane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Systematic),
    })
    .unwrap_err();
    assert!(matches!(alane, NamingFailure::Unsupported { .. }));
}

#[test]
fn evidence_v2_p_21_1_2() {
    let _structure_to_name = structure_to_name;
    let _name_to_structure = name_to_structure;
    let _parse_acyclic_parent_hydride = parse_acyclic_parent_hydride;
    let _name_acyclic_parent_hydride = name_acyclic_parent_hydride;
    let _retained_acyclic_parent_name = retained_acyclic_parent_name;
    assert_verified("P-21.1.2");

    for (element, bonding_number, expected) in [
        (Element::I, 3, "λ3-iodane"),
        (Element::S, 4, "λ4-sulfane"),
        (Element::Sn, 2, "λ2-stannane"),
        (Element::P, 5, "λ5-phosphane"),
    ] {
        assert_public_roundtrip(
            "P-21.1.2",
            mononuclear(element, bonding_number),
            expected,
            NameKind::Systematic,
        );
    }

    for (element, expected) in [
        (Element::P, "phosphorane"),
        (Element::As, "arsorane"),
        (Element::Sb, "stiborane"),
    ] {
        assert_public_roundtrip(
            "P-21.1.2",
            mononuclear(element, 5),
            expected,
            NameKind::Retained,
        );
    }

    let standard_lambda = name_to_structure(&NameInput {
        name: "λ3-phosphane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Systematic),
    })
    .unwrap_err();
    assert!(matches!(standard_lambda, NamingFailure::Unsupported { .. }));
}

#[test]
fn evidence_v2_p_21_2_2() {
    let _structure_to_name = structure_to_name;
    let _name_to_structure = name_to_structure;
    let _parse_acyclic_parent_hydride = parse_acyclic_parent_hydride;
    let _name_acyclic_parent_hydride = name_acyclic_parent_hydride;
    assert_verified("P-21.2.2");

    assert_public_roundtrip(
        "P-21.2.2",
        chain(&[standard_atom(Element::N), standard_atom(Element::N)]),
        "diazane",
        NameKind::Systematic,
    );
    assert_public_roundtrip(
        "P-21.2.2",
        chain(&[standard_atom(Element::N); 9]),
        "nonaazane",
        NameKind::Systematic,
    );
    assert_public_roundtrip(
        "P-21.2.2",
        chain(&[standard_atom(Element::Si); 5]),
        "pentasilane",
        NameKind::Systematic,
    );
    assert_public_roundtrip(
        "P-21.2.2",
        chain(&[standard_atom(Element::S); 4]),
        "tetrasulfane",
        NameKind::Systematic,
    );

    let malformed = name_to_structure(&NameInput {
        name: "disulfanedithiol".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Systematic),
    })
    .unwrap_err();
    assert!(matches!(malformed, NamingFailure::Unsupported { .. }));
}

#[test]
fn evidence_v2_p_21_2_3() {
    let _structure_to_name = structure_to_name;
    let _name_to_structure = name_to_structure;
    let _parse_acyclic_parent_hydride = parse_acyclic_parent_hydride;
    let _name_acyclic_parent_hydride = name_acyclic_parent_hydride;
    assert_verified("P-21.2.3");

    assert_public_roundtrip(
        "P-21.2.3",
        chain(&[
            standard_atom(Element::Si),
            standard_atom(Element::S),
            standard_atom(Element::Si),
        ]),
        "disilathiane",
        NameKind::Systematic,
    );
    assert_public_roundtrip(
        "P-21.2.3",
        chain(&[
            standard_atom(Element::S),
            standard_atom(Element::O),
            standard_atom(Element::S),
        ]),
        "dithioxane",
        NameKind::Systematic,
    );
    assert_public_roundtrip(
        "P-21.2.3",
        chain(&[
            standard_atom(Element::C),
            standard_atom(Element::O),
            standard_atom(Element::C),
            standard_atom(Element::O),
            standard_atom(Element::C),
            standard_atom(Element::C),
            standard_atom(Element::O),
            standard_atom(Element::C),
            standard_atom(Element::C),
            standard_atom(Element::O),
            standard_atom(Element::C),
        ]),
        "2,4,7,10-tetraoxaundecane",
        NameKind::Preferred,
    );
    assert_public_roundtrip(
        "P-21.2.3",
        chain(&[
            standard_atom(Element::C),
            standard_atom(Element::S),
            standard_atom(Element::C),
            standard_atom(Element::Si),
            standard_atom(Element::C),
            standard_atom(Element::C),
            standard_atom(Element::O),
            standard_atom(Element::C),
            standard_atom(Element::C),
            standard_atom(Element::O),
            standard_atom(Element::C),
        ]),
        "7,10-dioxa-2-thia-4-silaundecane",
        NameKind::Preferred,
    );

    let nitrogen_alternating = name_to_structure(&NameInput {
        name: "disilazane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Systematic),
    })
    .unwrap_err();
    assert!(matches!(
        nitrogen_alternating,
        NamingFailure::Unsupported { .. }
    ));
}

#[test]
fn evidence_v2_p_21_2_4() {
    let _structure_to_name = structure_to_name;
    let _name_to_structure = name_to_structure;
    let _parse_acyclic_parent_hydride = parse_acyclic_parent_hydride;
    let _name_acyclic_parent_hydride = name_acyclic_parent_hydride;
    assert_verified("P-21.2.4");

    assert_public_roundtrip(
        "P-21.2.4",
        chain(&[
            atom(Element::S, 2),
            atom(Element::S, 6),
            atom(Element::S, 2),
            atom(Element::S, 2),
            atom(Element::S, 4),
            atom(Element::S, 2),
        ]),
        "2λ6,5λ4-hexasulfane",
        NameKind::Systematic,
    );
    assert_public_roundtrip(
        "P-21.2.4",
        chain(&[
            standard_atom(Element::C),
            standard_atom(Element::S),
            standard_atom(Element::C),
            standard_atom(Element::C),
            atom(Element::S, 6),
            standard_atom(Element::C),
            standard_atom(Element::C),
            atom(Element::S, 4),
            standard_atom(Element::C),
            standard_atom(Element::C),
            standard_atom(Element::S),
            standard_atom(Element::C),
        ]),
        "2,5λ6,8λ4,11-tetrathiadodecane",
        NameKind::Preferred,
    );

    let prefixed_lambda = name_to_structure(&NameInput {
        name: "tri-λ5-phosphane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Systematic),
    })
    .unwrap_err();
    assert!(matches!(prefixed_lambda, NamingFailure::Unsupported { .. }));
}
