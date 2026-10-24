use std::collections::BTreeMap;

use chemsema_nomenclature::english::{
    P8IsotopeSectionRule, p8_isotope_rule_analysis, p8_isotope_rule_for_section,
    parse_isotopic_name,
};
use chemsema_nomenclature::graph::ChemicalGraphV1;
use chemsema_nomenclature::rules::validate_decision_trace;
use chemsema_nomenclature::{
    NameInput, NameKind, NamingFailure, NamingLanguage, NamingOptions, name_to_structure,
    structure_to_name,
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

fn assert_public_structure_to_name_and_name_to_structure_roundtrip(
    expected: &str,
    section: &str,
) -> ChemicalGraphV1 {
    assert_isotope_roundtrip(expected, section)
}

fn assert_p8_rule_boundary(expected: &str, section: &str, wrong_section: &str) {
    let analysis = p8_isotope_rule_analysis(section, expected).unwrap();
    assert_eq!(analysis.section, section);
    assert!(analysis.requires_public_roundtrip);
    assert!(p8_isotope_rule_analysis(wrong_section, expected).is_err());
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
fn p82_2_3_deuterium_descriptor_preserves_implicit_hydrogen_label_requires_typed_graph_semantics() {
    // ChemicalGraphV1 sections 3.1/3.5: these former roundtrips retained
    // isotope semantics only in assumptions, so they are not implemented.
    assert!(matches!(
        name_to_structure(&NameInput {
            name: "(2-2H1)propan-1-ol".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        }),
        Err(NamingFailure::Unsupported { .. })
    ));
}

#[test]
fn p83_1_2_square_bracket_labeling_stays_distinct_from_substitution_requires_typed_graph_semantics()
{
    // ChemicalGraphV1 sections 3.1/3.5: these former roundtrips retained
    // isotope semantics only in assumptions, so they are not implemented.
    assert!(matches!(
        name_to_structure(&NameInput {
            name: "[1-13C]propan-1-ol".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        }),
        Err(NamingFailure::Unsupported { .. })
    ));
}

#[test]
fn evidence_v2_p_82_2_1_isotopically_substituted_compound_roundtrips() {
    assert_eq!(
        p8_isotope_rule_for_section("P-82.2.1").unwrap(),
        P8IsotopeSectionRule::IsotopicallySubstitutedCompound
    );
    assert_p8_rule_boundary("(2-13C)propan-1-ol", "P-82.2.1", "P-83.1.2");
    let graph = assert_public_structure_to_name_and_name_to_structure_roundtrip(
        "(2-13C)propan-1-ol",
        "P-82.2.1",
    );
    assert!(graph.atoms.iter().any(|atom| atom.isotope == Some(13)));
}

#[test]
fn p_82_2_2_isotopically_modified_compound_requires_typed_graph_semantics() {
    // ChemicalGraphV1 sections 3.1/3.5: these former roundtrips retained
    // isotope semantics only in assumptions, so they are not implemented.
    assert!(matches!(
        name_to_structure(&NameInput {
            name: "(1-13C,2-2H1)ethan-1-ol".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        }),
        Err(NamingFailure::Unsupported { .. })
    ));
}

#[test]
fn p_82_2_3_hydrogen_hydro_prefix_requires_typed_graph_semantics() {
    // ChemicalGraphV1 sections 3.1/3.5: these former roundtrips retained
    // isotope semantics only in assumptions, so they are not implemented.
    assert!(matches!(
        name_to_structure(&NameInput {
            name: "(2-2H1)propan-1-ol".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        }),
        Err(NamingFailure::Unsupported { .. })
    ));
}

#[test]
fn evidence_v2_p_82_2_4_descriptor_precedes_multiword_name() {
    assert_eq!(
        p8_isotope_rule_for_section("P-82.2.4").unwrap(),
        P8IsotopeSectionRule::DescriptorInMultiwordName
    );
    assert_p8_rule_boundary("(1-13C)ethanoic acid", "P-82.2.4", "P-82.2.5");
    assert_public_structure_to_name_and_name_to_structure_roundtrip(
        "(1-13C)ethanoic acid",
        "P-82.2.4",
    );
}

#[test]
fn evidence_v2_p_82_2_5_descriptor_precedes_one_word_name() {
    assert_eq!(
        p8_isotope_rule_for_section("P-82.2.5").unwrap(),
        P8IsotopeSectionRule::DescriptorInOneWordName
    );
    assert_p8_rule_boundary("(1-13C)ethane", "P-82.2.5", "P-82.2.4");
    assert_public_structure_to_name_and_name_to_structure_roundtrip("(1-13C)ethane", "P-82.2.5");
}

#[test]
fn evidence_v2_p_82_3_1_orders_nuclides_of_different_elements() {
    assert_eq!(
        p8_isotope_rule_for_section("P-82.3.1").unwrap(),
        P8IsotopeSectionRule::DifferentElementNuclideOrder
    );
    assert_p8_rule_boundary("(13C,18O)methanol", "P-82.3.1", "P-82.3.2");
    assert_public_structure_to_name_and_name_to_structure_roundtrip(
        "(13C,18O)methanol",
        "P-82.3.1",
    );
}

#[test]
fn evidence_v2_p_82_3_2_orders_nuclides_of_the_same_element() {
    assert_eq!(
        p8_isotope_rule_for_section("P-82.3.2").unwrap(),
        P8IsotopeSectionRule::SameElementNuclideOrder
    );
    assert_p8_rule_boundary("(13C,14C)ethane", "P-82.3.2", "P-82.3.1");
    assert_public_structure_to_name_and_name_to_structure_roundtrip("(13C,14C)ethane", "P-82.3.2");
}

#[test]
fn p_82_4_1_isotopic_substitution_can_create_stereoisomerism() {
    // ChemicalGraphV1 sections 3.1/3.5: these former roundtrips retained
    // isotope semantics only in assumptions, so they are not implemented.
    assert!(matches!(
        name_to_structure(&NameInput {
            name: "(R)-(1-2H1)ethan-1-ol".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        }),
        Err(NamingFailure::Unsupported { .. })
    ));
}

#[test]
fn evidence_v2_p_82_4_2_isotopically_substituted_stereoisomer_roundtrips() {
    assert_eq!(
        p8_isotope_rule_for_section("P-82.4.2").unwrap(),
        P8IsotopeSectionRule::IsotopicallySubstitutedStereoisomer
    );
    assert_p8_rule_boundary("(1R)-(1-13C)ethan-1-ol", "P-82.4.2", "P-82.3.2");
    assert_public_structure_to_name_and_name_to_structure_roundtrip(
        "(1R)-(1-13C)ethan-1-ol",
        "P-82.4.2",
    );
}

#[test]
fn evidence_v2_p_82_5_1_numbering_follows_unmodified_compound() {
    assert_eq!(
        p8_isotope_rule_for_section("P-82.5.1").unwrap(),
        P8IsotopeSectionRule::NumberingAgainstUnmodifiedCompound
    );
    assert_p8_rule_boundary("(3-13C)pentane", "P-82.5.1", "P-82.5.2");
    assert_public_structure_to_name_and_name_to_structure_roundtrip("(3-13C)pentane", "P-82.5.1");
}

#[test]
fn evidence_v2_p_82_5_2_isotopic_atoms_affect_numbering_priority() {
    assert_eq!(
        p8_isotope_rule_for_section("P-82.5.2").unwrap(),
        P8IsotopeSectionRule::IsotopicPriorityForNumbering
    );
    assert_p8_rule_boundary("(1-13C)butane", "P-82.5.2", "P-82.5.1");
    let _graph = assert_public_structure_to_name_and_name_to_structure_roundtrip(
        "(1-13C)butane",
        "P-82.5.2",
    );
    let semantic = parse_isotopic_name("(1-13C)butane").unwrap();
    let named = structure_to_name(&semantic.graph, &options()).unwrap();
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-44.4.1.11"),
        "the P-8 host must preserve isotope data through the real P-44 parent-selection path: {:?}",
        named.decisions
    );
}

#[test]
fn evidence_v2_p_82_6_1_omits_locants_when_unambiguous() {
    assert_eq!(
        p8_isotope_rule_for_section("P-82.6.1").unwrap(),
        P8IsotopeSectionRule::OmittedLocants
    );
    assert_p8_rule_boundary("(13C)methane", "P-82.6.1", "P-82.6.2");
    assert_public_structure_to_name_and_name_to_structure_roundtrip("(13C)methane", "P-82.6.1");
}

#[test]
fn evidence_v2_p_82_6_2_accepts_letter_or_numeral_locants() {
    assert_eq!(
        p8_isotope_rule_for_section("P-82.6.2").unwrap(),
        P8IsotopeSectionRule::LetterOrNumeralLocants
    );
    assert_p8_rule_boundary("(N-15N)azanium", "P-82.6.2", "P-82.6.1");
    assert_public_structure_to_name_and_name_to_structure_roundtrip("(N-15N)azanium", "P-82.6.2");
}

#[test]
fn evidence_v2_p_82_6_3_locates_nuclides_on_nonstandard_positions() {
    assert_eq!(
        p8_isotope_rule_for_section("P-82.6.3").unwrap(),
        P8IsotopeSectionRule::NonstandardLocantPosition
    );
    assert_p8_rule_boundary("(O-18O)ethanol", "P-82.6.3", "P-82.6.2");
    assert_public_structure_to_name_and_name_to_structure_roundtrip("(O-18O)ethanol", "P-82.6.3");
}

#[test]
fn evidence_v2_p_82_6_4_disambiguates_same_element_nuclides_with_italic_symbols() {
    assert_eq!(
        p8_isotope_rule_for_section("P-82.6.4").unwrap(),
        P8IsotopeSectionRule::ItalicNuclideDisambiguation
    );
    assert_p8_rule_boundary("(A-13C,B-14C)ethane", "P-82.6.4", "P-82.6.3");
    assert_public_structure_to_name_and_name_to_structure_roundtrip(
        "(A-13C,B-14C)ethane",
        "P-82.6.4",
    );
}

#[test]
fn p_83_1_1_specific_label_structure_requires_typed_graph_semantics() {
    // ChemicalGraphV1 sections 3.1/3.5: these former roundtrips retained
    // isotope semantics only in assumptions, so they are not implemented.
    assert!(matches!(
        name_to_structure(&NameInput {
            name: "[1-13C]ethanol".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        }),
        Err(NamingFailure::Unsupported { .. })
    ));
}

#[test]
fn p_83_1_2_specific_label_name_requires_typed_graph_semantics() {
    // ChemicalGraphV1 sections 3.1/3.5: these former roundtrips retained
    // isotope semantics only in assumptions, so they are not implemented.
    assert!(matches!(
        name_to_structure(&NameInput {
            name: "[1-13C]ethan-1-ol".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        }),
        Err(NamingFailure::Unsupported { .. })
    ));
}

#[test]
fn p_83_2_1_selectively_labeled_structure_requires_typed_graph_semantics() {
    // ChemicalGraphV1 sections 3.1/3.5: these former roundtrips retained
    // isotope semantics only in assumptions, so they are not implemented.
    assert!(matches!(
        name_to_structure(&NameInput {
            name: "[13C]methane".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        }),
        Err(NamingFailure::Unsupported { .. })
    ));
}

#[test]
fn p_83_2_2_selectively_labeled_name_requires_typed_graph_semantics() {
    // ChemicalGraphV1 sections 3.1/3.5: these former roundtrips retained
    // isotope semantics only in assumptions, so they are not implemented.
    assert!(matches!(
        name_to_structure(&NameInput {
            name: "[13C]benzene".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        }),
        Err(NamingFailure::Unsupported { .. })
    ));
}

#[test]
fn p_83_3_1_nonselectively_labeled_compound_requires_typed_graph_semantics() {
    // ChemicalGraphV1 sections 3.1/3.5: these former roundtrips retained
    // isotope semantics only in assumptions, so they are not implemented.
    assert!(matches!(
        name_to_structure(&NameInput {
            name: "[2H]water".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        }),
        Err(NamingFailure::Unsupported { .. })
    ));
}

#[test]
fn p_83_3_2_nonselectively_labeled_structure_requires_typed_graph_semantics() {
    // ChemicalGraphV1 sections 3.1/3.5: these former roundtrips retained
    // isotope semantics only in assumptions, so they are not implemented.
    assert!(matches!(
        name_to_structure(&NameInput {
            name: "[2H]chloroform".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        }),
        Err(NamingFailure::Unsupported { .. })
    ));
}

#[test]
fn p_83_3_3_nonselectively_labeled_name_requires_typed_graph_semantics() {
    // ChemicalGraphV1 sections 3.1/3.5: these former roundtrips retained
    // isotope semantics only in assumptions, so they are not implemented.
    assert!(matches!(
        name_to_structure(&NameInput {
            name: "[2H]methanol".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        }),
        Err(NamingFailure::Unsupported { .. })
    ));
}

#[test]
fn p_83_4_1_isotopically_deficient_compound_requires_typed_graph_semantics() {
    // ChemicalGraphV1 sections 3.1/3.5: these former roundtrips retained
    // isotope semantics only in assumptions, so they are not implemented.
    assert!(matches!(
        name_to_structure(&NameInput {
            name: "[10B-deficient]diborane".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        }),
        Err(NamingFailure::Unsupported { .. })
    ));
}

#[test]
fn p_83_4_2_isotopically_deficient_structure_requires_typed_graph_semantics() {
    // ChemicalGraphV1 sections 3.1/3.5: these former roundtrips retained
    // isotope semantics only in assumptions, so they are not implemented.
    assert!(matches!(
        name_to_structure(&NameInput {
            name: "[13C-deficient]methane".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        }),
        Err(NamingFailure::Unsupported { .. })
    ));
}

#[test]
fn p_83_4_3_isotopically_deficient_name_requires_typed_graph_semantics() {
    // ChemicalGraphV1 sections 3.1/3.5: these former roundtrips retained
    // isotope semantics only in assumptions, so they are not implemented.
    assert!(matches!(
        name_to_structure(&NameInput {
            name: "[2H-deficient]water".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        }),
        Err(NamingFailure::Unsupported { .. })
    ));
}

#[test]
fn p_83_5_1_general_all_position_label_requires_typed_graph_semantics() {
    // ChemicalGraphV1 sections 3.1/3.5: these former roundtrips retained
    // isotope semantics only in assumptions, so they are not implemented.
    assert!(matches!(
        name_to_structure(&NameInput {
            name: "[G-13C]glucose".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        }),
        Err(NamingFailure::Unsupported { .. })
    ));
}

#[test]
fn p_83_5_2_uniform_all_position_label_requires_typed_graph_semantics() {
    // ChemicalGraphV1 sections 3.1/3.5: these former roundtrips retained
    // isotope semantics only in assumptions, so they are not implemented.
    assert!(matches!(
        name_to_structure(&NameInput {
            name: "[U-13C]glucose".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        }),
        Err(NamingFailure::Unsupported { .. })
    ));
}

#[test]
fn p_83_5_3_uniform_specified_position_label_requires_typed_graph_semantics() {
    // ChemicalGraphV1 sections 3.1/3.5: these former roundtrips retained
    // isotope semantics only in assumptions, so they are not implemented.
    assert!(matches!(
        name_to_structure(&NameInput {
            name: "[1,6-13C2]glucose".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        }),
        Err(NamingFailure::Unsupported { .. })
    ));
}

#[test]
fn p_84_comparative_formula_and_name_requires_typed_graph_semantics() {
    // ChemicalGraphV1 sections 3.1/3.5: these former roundtrips retained
    // isotope semantics only in assumptions, so they are not implemented.
    assert!(matches!(
        name_to_structure(&NameInput {
            name: "[1-13C,2,2,2-2H3]ethanol".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        }),
        Err(NamingFailure::Unsupported { .. })
    ));
}
