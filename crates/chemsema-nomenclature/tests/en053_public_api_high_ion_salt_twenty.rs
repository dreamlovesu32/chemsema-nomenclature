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
fn en053_p_74_1_2_zwitterion_anionic_seniority_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-74.1.2", "ethan-2-ylium-1-ide");
}

#[test]
fn en053_p_74_1_3_zwitterion_parent_boundary_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-74.1.3", "ethan-2-ylium-1-ide");
}

#[test]
fn en053_p_75_1_radical_ion_entry_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-75.1", "ethan-2-id-1-yl");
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
    assert_public_roundtrip_cites("P-75.2.4", "9,10-dihydroanthracen-10-id-9-yl");
}

#[test]
fn en053_p_75_3_1_characteristic_group_radical_ion_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-75.3.1", "acetylazanidyl");
}

#[test]
fn en053_p_75_3_2_non_suffix_group_radical_ion_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-75.3.2", "methyliumyl");
}

#[test]
fn en053_p_75_4_separate_parent_radical_ion_boundary_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-75.4", "ethan-2-ylium-1-id-1-yl");
}

#[test]
fn en053_p_76_1_delocalized_radical_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-76.1", "pentadienyl");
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
fn en053_p_77_1_3_traditional_hydrohalide_salt_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-77.1.3", "ethane-1,2-diamine monohydrochloride");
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
