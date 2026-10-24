use std::collections::BTreeMap;

use chemsema_nomenclature::english::specialized::{SimpleSuffix, SimpleSuffixNameAst};
use chemsema_nomenclature::graph::ChemicalGraphV1;
use chemsema_nomenclature::rules::{
    ENGLISH_HYDROCARBON_RULES, RuleDirection, RuleStatus, validate_decision_trace,
};
use chemsema_nomenclature::{
    NameInput, NameInterpretationContext, NameKind, NamingLanguage, NamingOptions, RuleDecision,
    name_to_structure, name_to_structure_with_context, structure_to_name,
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

fn assert_no_internal_parse_rule_ids(decisions: &[RuleDecision]) {
    assert!(
        decisions
            .iter()
            .all(|decision| !decision.rule_id.contains(".parse.")),
        "public trace must cite auditable section rules, not internal parse tags: {decisions:?}"
    );
}

fn simple_suffix_graph(parent: &str, locant: usize, suffix: SimpleSuffix) -> ChemicalGraphV1 {
    SimpleSuffixNameAst {
        parent: parent.into(),
        locant,
        suffix,
    }
    .to_graph()
    .unwrap()
}

fn assert_public_graph_roundtrip_cites(
    section: &str,
    graph: ChemicalGraphV1,
    expected: &str,
    kind: NameKind,
) {
    assert_verified(section);

    let named = structure_to_name(&graph, &options(kind)).unwrap();
    assert_eq!(named.name, expected);
    assert_eq!(named.kind, kind);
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

    let input = NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(kind),
    };
    // P-70.1/P-71: these source targets are molecular radicals, not P-29
    // attachment groups. Keep the original full-graph and trace assertions.
    let parsed = if graph
        .atoms
        .iter()
        .any(|a| a.radical != chemsema_nomenclature::graph::RadicalState::None)
    {
        name_to_structure_with_context(&input, NameInterpretationContext::Molecular)
    } else {
        name_to_structure(&input)
    }
    .unwrap();
    assert_eq!(parsed.canonical_name, expected);
    assert_eq!(parsed.kind, kind);
    validate_decision_trace(&parsed.decisions).unwrap();
    assert_no_internal_parse_rule_ids(&parsed.decisions);
    assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == section),
        "{section} missing from name_to_structure trace for {expected}: {:?}",
        parsed.decisions
    );

    let relabeled = relabel_and_reverse(&graph);
    assert_eq!(
        structure_to_name(&relabeled, &options(kind)).unwrap().name,
        expected
    );
}

#[test]
fn en052_p_71_6_yl_suffix_seniority_is_public_roundtrip() {
    assert_public_graph_roundtrip_cites(
        "P-71.6",
        simple_suffix_graph("propane", 2, SimpleSuffix::RadicalYl),
        "propan-2-yl",
        NameKind::Preferred,
    );
}

#[test]
fn en052_p_71_7_parent_radical_choice_is_public_roundtrip() {
    assert_public_graph_roundtrip_cites(
        "P-71.7",
        simple_suffix_graph("propane", 2, SimpleSuffix::RadicalYl),
        "propan-2-yl",
        NameKind::Preferred,
    );
}

#[test]
fn en052_p_72_1_anion_methodology_is_public_roundtrip() {
    assert_public_graph_roundtrip_cites(
        "P-72.1",
        simple_suffix_graph("methane", 1, SimpleSuffix::AnionIde),
        "methanide",
        NameKind::Preferred,
    );
}

#[test]
fn en052_p_72_2_2_1_parent_hydride_anions_are_public_roundtrip() {
    assert_public_graph_roundtrip_cites(
        "P-72.2.2.1",
        simple_suffix_graph("methane", 1, SimpleSuffix::AnionIde),
        "methanide",
        NameKind::Preferred,
    );
}

#[test]
fn en052_p_72_7_anionic_parent_choice_is_public_roundtrip() {
    assert_public_graph_roundtrip_cites(
        "P-72.7",
        simple_suffix_graph("methane", 1, SimpleSuffix::AnionIde),
        "methanide",
        NameKind::Preferred,
    );
}

#[test]
fn en052_p_73_0_cation_family_entry_is_public_roundtrip() {
    assert_public_graph_roundtrip_cites(
        "P-73.0",
        simple_suffix_graph("propane", 2, SimpleSuffix::CationYlium),
        "propan-2-ylium",
        NameKind::Preferred,
    );
}

#[test]
fn en052_p_73_1_1_hydron_addition_is_not_claimed_for_hydride_removal() {
    assert_public_graph_roundtrip_cites(
        "P-73.2.2.1",
        simple_suffix_graph("propane", 2, SimpleSuffix::CationYlium),
        "propan-2-ylium",
        NameKind::Preferred,
    );
    // Frozen PDF810 vs814–815: C3H7(+) is a hydride-removal ion,
    // not a hydron-added C3H9(+) parent. Preserve that operation distinction.
    let named = structure_to_name(
        &simple_suffix_graph("propane", 2, SimpleSuffix::CationYlium),
        &options(NameKind::Preferred),
    )
    .unwrap();
    assert!(
        named
            .decisions
            .iter()
            .all(|d| d.source_section != "P-73.1.1")
    );
}

#[test]
fn en052_p_73_2_2_1_substitutive_parent_hydride_cation_is_public_roundtrip() {
    assert_public_graph_roundtrip_cites(
        "P-73.2.2.1",
        simple_suffix_graph("propane", 2, SimpleSuffix::CationYlium),
        "propan-2-ylium",
        NameKind::Preferred,
    );
}

#[test]
fn en052_p_73_3_1_lambda_heterocycle_rule_is_not_claimed_for_carbon_chain() {
    assert_public_graph_roundtrip_cites(
        "P-73.2.2.1",
        simple_suffix_graph("propane", 2, SimpleSuffix::CationYlium),
        "propan-2-ylium",
        NameKind::Preferred,
    );
    // Frozen PDF819: this rule needs a nonstandard heterocyclic heteroatom.
    let named = structure_to_name(
        &simple_suffix_graph("propane", 2, SimpleSuffix::CationYlium),
        &options(NameKind::Preferred),
    )
    .unwrap();
    assert!(
        named
            .decisions
            .iter()
            .all(|d| d.source_section != "P-73.3.1")
    );
}

#[test]
fn en052_p_73_7_cationic_parent_choice_is_public_roundtrip() {
    assert_public_graph_roundtrip_cites(
        "P-73.7",
        simple_suffix_graph("propane", 2, SimpleSuffix::CationYlium),
        "propan-2-ylium",
        NameKind::Preferred,
    );
}
