use std::collections::BTreeMap;

use chemsema_nomenclature::graph::ChemicalGraphV1;
use chemsema_nomenclature::rules::{
    ENGLISH_HYDROCARBON_RULES, RuleDirection, RuleStatus, validate_decision_trace,
};
use chemsema_nomenclature::{
    NameInput, NameKind, NamingLanguage, NamingOptions, RuleDecision, name_to_structure,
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

fn assert_no_internal_parse_rule_ids(decisions: &[RuleDecision]) {
    assert!(
        decisions
            .iter()
            .all(|decision| !decision.rule_id.contains(".parse.")),
        "public trace must cite auditable section rules, not internal parse tags: {decisions:?}"
    );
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

fn assert_public_roundtrip_cites(section: &str, expected: &str) {
    assert_verified(section);
    assert_public_roundtrip_with_status(section, expected, RuleStatus::Verified);
}

fn assert_public_roundtrip_with_status(section: &str, expected: &str, status: RuleStatus) {
    assert!(
        ENGLISH_HYDROCARBON_RULES
            .iter()
            .any(|r| r.source_section == section
                && r.direction == RuleDirection::Both
                && r.status == status)
    );

    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(parsed.canonical_name, expected);
    assert_eq!(parsed.kind, NameKind::Preferred);
    validate_decision_trace(&parsed.decisions).unwrap();
    assert_no_internal_parse_rule_ids(&parsed.decisions);
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == section),
        "{section} missing from name_to_structure trace for {expected}: {:?}",
        parsed.decisions
    );

    let named = structure_to_name(&parsed.graph, &options(NameKind::Preferred)).unwrap();
    assert_eq!(named.name, expected);
    assert_eq!(named.kind, NameKind::Preferred);
    validate_decision_trace(&named.decisions).unwrap();
    assert_no_internal_parse_rule_ids(&named.decisions);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section),
        "{section} missing from structure_to_name trace for {expected}: {:?}",
        named.decisions
    );

    let relabeled = relabel_and_reverse(&parsed.graph);
    assert_eq!(
        structure_to_name(&relabeled, &options(NameKind::Preferred))
            .unwrap()
            .name,
        expected
    );
}

#[test]
fn en053_p_74_0_zwitterion_entry_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-74.0", "ethan-2-ylium-1-ide");
}

#[test]
fn en053_p_74_1_1_same_parent_zwitterion_suffixes_are_public_roundtrip() {
    assert_public_roundtrip_cites("P-74.1.1", "ethan-2-ylium-1-ide");
}

#[test]
fn en053_p_74_1_2_is_not_claimed_without_a_characteristic_group() {
    // Frozen PDF829: P74.1.2 needs a characteristic-group ionic center.
    // This independently tested two-carbon parent has none; old fixture
    // traces incorrectly attached the section to every zwitterionic name.
    assert_public_roundtrip_cites("P-74.1.1", "ethan-2-ylium-1-ide");
    let parsed = name_to_structure(&NameInput {
        name: "ethan-2-ylium-1-ide".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(
        structure_to_name(&parsed.graph, &options(NameKind::Preferred))
            .unwrap()
            .decisions
            .iter()
            .all(|d| d.source_section != "P-74.1.2")
    );
}

#[test]
fn en053_p_74_1_3_is_not_claimed_for_one_parent_structure() {
    // Frozen PDF829–830: different parent structures are a separate rule.
    assert_public_roundtrip_cites("P-74.1.1", "ethan-2-ylium-1-ide");
    let parsed = name_to_structure(&NameInput {
        name: "ethan-2-ylium-1-ide".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(
        structure_to_name(&parsed.graph, &options(NameKind::Preferred))
            .unwrap()
            .decisions
            .iter()
            .all(|d| d.source_section != "P-74.1.3")
    );
}

#[test]
fn en053_p_75_1_is_not_claimed_for_hydrogen_subtraction() {
    // Frozen PDF837–838: this is the explicit P75.2.1 H-subtraction
    // example, not P75.1 electron addition/removal with elide/elium.
    assert_public_roundtrip_cites("P-75.2.1", "ethan-2-id-1-yl");
    assert_not_cited("ethan-2-id-1-yl", "P-75.1");
}

#[test]
fn en053_p_75_2_1_radical_anion_example_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-75.2.1", "ethan-2-id-1-yl");
}

#[test]
fn en053_p_75_2_2_radical_cation_example_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-75.2.2", "methyliumyl");
}

#[test]
fn en053_p_75_2_3_zwitterionic_radical_ion_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-75.2.3", "ethan-2-ylium-1-id-1-yl");
}

#[test]
fn en053_p_75_2_4_added_indicated_h_radical_ion_fixture_is_public_roundtrip() {
    // Original PDF839–840 is reviewed, but this real fused-parent join
    // still fails. Retain the complete chemical assertion as an open failure;
    // do not call the whole rule Verified merely because metadata exists.
    assert_public_roundtrip_with_status(
        "P-75.2.4",
        "9,10-dihydroanthracen-10-id-9-yl",
        RuleStatus::PartiallyImplemented,
    );
}

#[test]
fn en053_p_75_3_1_is_not_claimed_for_the_acetylazanidyl_example() {
    // Frozen PDF840–841 places this real structure in P75.3.2.
    assert_public_roundtrip_cites("P-75.3.2", "acetylazanidyl");
    assert_not_cited("acetylazanidyl", "P-75.3.1");
}

#[test]
fn en053_p_75_3_2_uses_its_actual_characteristic_group_example() {
    assert_public_roundtrip_cites("P-75.3.2", "acetylazanidyl");
    assert_not_cited("methyliumyl", "P-75.3.2");
}

#[test]
fn en053_p_75_4_is_not_claimed_for_a_single_ethane_parent() {
    // P75.4 requires centers that cannot be included in one parent.
    assert_public_roundtrip_cites("P-75.2.3", "ethan-2-ylium-1-id-1-yl");
    assert_not_cited("ethan-2-ylium-1-id-1-yl", "P-75.4");
}

#[test]
fn en053_p_76_delocalization_is_not_fabricated_from_a_fixed_radical_graph() {
    use chemsema_nomenclature::{graph::*, *};
    // Independent actual terminal localized C5H7 radical, no tested parser.
    let graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: (0..5)
            .map(|i| AtomV1 {
                id: format!("c{i}"),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                implicit_hydrogens: if i == 0 || i == 4 { 2 } else { 1 },
                radical: if i == 0 {
                    RadicalState::Doublet
                } else {
                    RadicalState::None
                },
            })
            .collect(),
        bonds: (0..4)
            .map(|i| BondV1 {
                id: format!("e{i}"),
                atoms: [format!("c{i}"), format!("c{}", i + 1)],
                kind: if i % 2 == 0 {
                    BondKind::Single
                } else {
                    BondKind::Double
                },
                dative_direction: None,
            })
            .collect(),
        components: vec![ComponentV1 {
            id: "molecule".into(),
            atoms: (0..5).map(|i| format!("c{i}")).collect(),
            count: 1,
        }],
        stereo: vec![],
        assumptions: vec![],
    };
    graph.validate().unwrap();
    for g in [&graph, &relabel_and_reverse(&graph)] {
        let named = structure_to_name_with_context(
            g,
            &options(NameKind::Preferred),
            NameInterpretationContext::Molecular,
        )
        .unwrap();
        assert_eq!(named.name, "penta-2,4-dien-1-yl");
        assert!(
            !named
                .decisions
                .iter()
                .any(|d| d.source_section.starts_with("P-76"))
        );
    }
    let localized = name_to_structure_with_context(
        &NameInput {
            name: "penta-2,4-dien-1-yl".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        },
        NameInterpretationContext::Molecular,
    )
    .unwrap();
    assert!(localized.graph.is_isomorphic_to(&graph).unwrap());
    validate_decision_trace(&localized.decisions).unwrap();
    for name in [
        "pentadienyl",
        "heptatrienyl",
        "cyclopentadienide",
        "cyclopentadienylium",
    ] {
        for kind in [None, Some(NameKind::Systematic), Some(NameKind::Preferred)] {
            assert!(
                matches!(name_to_structure(&NameInput {name:name.into(),language:NamingLanguage::English,kind}),
                Err(NamingFailure::Unsupported {rule_area,..}) if rule_area=="P-76 delocalized radicals and ions")
            );
        }
    }
    assert!(
        ENGLISH_HYDROCARBON_RULES
            .iter()
            .any(|r| r.rule_id == "en.iupac2013.p-76.1"
                && r.status == RuleStatus::PartiallyImplemented
                && r.source_section == "P-76")
    );
}

#[test]
fn en053_p_77_1_1_binary_salt_of_organic_base_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-77.1.1", "anilinium chloride");
}

#[test]
fn en053_p_77_1_2_monosalt_of_diamine_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-77.1.2", "2-aminoethan-1-aminium chloride");
}

#[test]
fn en053_p_77_1_3_traditional_hydrohalide_preserves_structure_without_claiming_pin() {
    use chemsema_nomenclature::{graph::*, *};
    // Original PDF842/P-77.1.2/.3 prints this as a General alternative,
    // not PIN. Literal C-C, C-NH3(+), C-NH2, Cl(-), never parser-built.
    let atoms = [(6, 0, 2), (6, 0, 2), (7, 1, 3), (7, 0, 2), (17, -1, 0)]
        .into_iter()
        .enumerate()
        .map(|(i, (z, q, h))| AtomV1 {
            id: format!("a{i}"),
            atomic_number: z,
            isotope: None,
            formal_charge: q,
            implicit_hydrogens: h,
            radical: RadicalState::None,
        })
        .collect::<Vec<_>>();
    let target = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds: [(0, 1), (0, 2), (1, 3)]
            .into_iter()
            .enumerate()
            .map(|(i, (a, b))| BondV1 {
                id: format!("b{i}"),
                atoms: [format!("a{a}"), format!("a{b}")],
                kind: BondKind::Single,
                dative_direction: None,
            })
            .collect(),
        components: vec![
            ComponentV1 {
                id: "base".into(),
                atoms: (0..4).map(|i| format!("a{i}")).collect(),
                count: 1,
            },
            ComponentV1 {
                id: "anion".into(),
                atoms: vec!["a4".into()],
                count: 1,
            },
        ],
        stereo: vec![],
        assumptions: vec![],
    };
    let mut input = NameInput {
        name: "ethane-1,2-diamine monohydrochloride".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Systematic),
    };
    let analyzed = analyze_name(
        &input,
        &NameAnalysisOptions {
            context: NameInterpretationContext::Molecular,
            output_request: Some(NameKind::Preferred),
        },
    )
    .unwrap();
    assert!(analyzed.parsed.graph.is_isomorphic_to(&target).unwrap());
    assert!(analyzed.input_requirement.is_ok());
    assert_eq!(
        analyzed.supplied.designation,
        Some(english::general::NameDesignation::GeneralSystematic)
    );
    assert_eq!(
        analyzed.requested_output.unwrap().unwrap().name,
        "2-aminoethan-1-aminium chloride"
    );
    validate_decision_trace(&analyzed.parsed.decisions).unwrap();
    assert!(
        analyzed
            .parsed
            .decisions
            .iter()
            .any(|d| d.source_section == "P-77.1.3")
    );
    input.kind = Some(NameKind::Preferred);
    assert!(name_to_structure(&input).is_err());
    for graph in [&target, &relabel_and_reverse(&target)] {
        assert_eq!(
            structure_to_name(graph, &options(NameKind::Preferred))
                .unwrap()
                .name,
            "2-aminoethan-1-aminium chloride"
        );
    }
}

#[test]
fn en053_p_77_2_1_alcohol_derived_binary_salt_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-77.2.1", "sodium methoxide");
}

#[test]
fn en053_p_77_2_2_polyhydroxy_monosalt_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-77.2.2", "potassium 2-hydroxyethan-1-olate");
}

#[test]
fn en053_p_77_3_1_organic_acid_binary_salt_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-77.3.1", "sodium acetate");
}

#[test]
fn en053_p_77_3_2_polybasic_acid_salt_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-77.3.2", "potassium 3-carboxypropanoate");
}

fn assert_not_cited(name: &str, section: &str) {
    let parsed = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(parsed.decisions.iter().all(|d| d.source_section != section));
    let named = structure_to_name(&parsed.graph, &options(NameKind::Preferred)).unwrap();
    assert!(named.decisions.iter().all(|d| d.source_section != section));
}
