use std::collections::BTreeMap;

use chemsema_nomenclature::english::specialized::{SimpleSuffix, SimpleSuffixNameAst};
use chemsema_nomenclature::graph::ChemicalGraphV1;
use chemsema_nomenclature::rules::{
    ENGLISH_HYDROCARBON_RULES, RuleDirection, validate_decision_trace,
};
use chemsema_nomenclature::smiles::parse_smiles;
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

fn assert_registered_public_rule(section: &str) {
    assert!(
        ENGLISH_HYDROCARBON_RULES.iter().any(|rule| {
            rule.source_section == section && rule.direction == RuleDirection::Both
        })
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

fn assert_public_roundtrip_cites(section: &str, smiles: &str, expected: &str, kind: NameKind) {
    assert_registered_public_rule(section);
    let graph = parse_smiles(smiles).unwrap();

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

    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(kind),
    })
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

fn assert_public_graph_roundtrip_cites(
    section: &str,
    graph: ChemicalGraphV1,
    expected: &str,
    kind: NameKind,
) {
    assert_registered_public_rule(section);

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

    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(kind),
    })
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

fn simple_suffix_graph(parent: &str, locant: usize, suffix: SimpleSuffix) -> ChemicalGraphV1 {
    SimpleSuffixNameAst {
        parent: parent.into(),
        locant,
        suffix,
    }
    .to_graph()
    .unwrap()
}

#[test]
fn en051_p_63_0_alcohol_family_entry_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-63.0", "CCCO", "propan-1-ol", NameKind::Preferred);
}

#[test]
fn en051_p_63_1_2_systematic_alcohol_names_are_public_roundtrip() {
    assert_public_roundtrip_cites("P-63.1.2", "CCCO", "propan-1-ol", NameKind::Preferred);
}

#[test]
fn en051_p_63_1_4_hydroxy_prefix_mode_is_public_roundtrip() {
    assert_public_roundtrip_cites(
        "P-63.1.4",
        "CC(O)C=O",
        "2-hydroxypropanal",
        NameKind::Preferred,
    );
}

#[test]
fn en051_p_63_2_4_simple_systematic_ethers_are_public_roundtrip() {
    for (smiles, expected) in [
        ("COC", "methoxymethane"),
        ("COCC", "methoxyethane"),
        ("CCOCC", "ethoxyethane"),
    ] {
        assert_public_roundtrip_cites("P-63.2.4", smiles, expected, NameKind::Preferred);
    }
}

#[test]
fn en051_p_63_7_polyfunctional_alcohols_are_public_roundtrip() {
    assert_public_roundtrip_cites("P-63.7", "OCCC(O)C", "butane-1,3-diol", NameKind::Preferred);
}

#[test]
fn en051_p_64_0_ketone_family_entry_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-64.0", "CCC(=O)CCCC", "heptan-3-one", NameKind::Preferred);
}

#[test]
fn en051_p_64_1_1_ketone_definition_is_public_roundtrip() {
    assert_public_roundtrip_cites(
        "P-64.1.1",
        "CCC(=O)CCCC",
        "heptan-3-one",
        NameKind::Preferred,
    );
}

#[test]
fn en051_p_64_2_2_1_acyclic_ketones_are_public_roundtrip() {
    assert_public_roundtrip_cites(
        "P-64.2.2.1",
        "CCC(=O)CCCC",
        "heptan-3-one",
        NameKind::Preferred,
    );
}

#[test]
fn en051_p_64_2_2_3_ketone_numbering_seniority_is_public_roundtrip() {
    assert_public_roundtrip_cites(
        "P-64.2.2.3",
        "CCC(=O)CCCC",
        "heptan-3-one",
        NameKind::Preferred,
    );
}

#[test]
fn en051_p_64_5_1_oxo_prefix_mode_is_public_roundtrip() {
    assert_public_roundtrip_cites(
        "P-64.5.1",
        "CC(=O)CC(=O)O",
        "3-oxobutanoic acid",
        NameKind::Preferred,
    );
}

#[test]
fn en051_p_64_7_1_carbonyl_seniority_is_public_roundtrip() {
    assert_public_roundtrip_cites(
        "P-64.7.1",
        "CC(=O)CC(=O)O",
        "3-oxobutanoic acid",
        NameKind::Preferred,
    );
}

#[test]
fn en051_p_65_0_carboxylic_acid_family_entry_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-65.0", "CCCC(=O)O", "butanoic acid", NameKind::Preferred);
}

#[test]
fn en051_p_65_1_1_retained_carboxylic_acid_names_are_public_roundtrip() {
    assert_public_roundtrip_cites("P-65.1.1", "C(=O)O", "formic acid", NameKind::Retained);
}

#[test]
fn en051_p_65_1_2_1_carboxylic_acid_groups_are_public_roundtrip() {
    assert_public_roundtrip_cites(
        "P-65.1.2.1",
        "CCCC(=O)O",
        "butanoic acid",
        NameKind::Preferred,
    );
}

#[test]
fn en051_p_65_1_2_3_carboxylic_acid_numbering_is_public_roundtrip() {
    assert_public_roundtrip_cites(
        "P-65.1.2.3",
        "OC(=O)CC(=O)O",
        "propanedioic acid",
        NameKind::Preferred,
    );
}

#[test]
fn en051_p_65_1_2_4_polyfunctional_carboxylic_acids_are_public_roundtrip() {
    assert_public_roundtrip_cites(
        "P-65.1.2.4",
        "OC(=O)CC(=O)O",
        "propanedioic acid",
        NameKind::Preferred,
    );
}

#[test]
fn en051_p_65_1_7_2_retained_acid_pins_are_public_roundtrip() {
    assert_public_roundtrip_cites("P-65.1.7.2", "C(=O)O", "formic acid", NameKind::Retained);
}

#[test]
fn en051_p_65_1_8_formic_acid_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-65.1.8", "C(=O)O", "formic acid", NameKind::Retained);
}

#[test]
fn en051_p_66_0_aldehyde_family_entry_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-66.0", "CCCC=O", "butanal", NameKind::Preferred);
}

#[test]
fn en051_p_66_6_1_systematic_aldehydes_are_public_roundtrip() {
    assert_public_roundtrip_cites("P-66.6.1", "CCCC=O", "butanal", NameKind::Preferred);
}

#[test]
fn en051_p_66_6_4_polyfunctional_aldehydes_are_public_roundtrip() {
    assert_public_roundtrip_cites("P-66.6.4", "O=CCCC=O", "butanedial", NameKind::Preferred);
}

#[test]
fn en051_p_65_1_7_1_carboxylic_acid_name_formation_is_public_roundtrip() {
    assert_public_roundtrip_cites(
        "P-65.1.7.1",
        "CCCC(=O)O",
        "butanoic acid",
        NameKind::Preferred,
    );
}

#[test]
fn en051_p_65_1_7_4_systematic_carboxylic_acids_are_public_roundtrip() {
    assert_public_roundtrip_cites(
        "P-65.1.7.4",
        "CCCC(=O)O",
        "butanoic acid",
        NameKind::Preferred,
    );
}

#[test]
fn en051_p_66_6_0_aldehyde_name_formation_entry_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-66.6.0", "CCCC=O", "butanal", NameKind::Preferred);
}

#[test]
fn en051_p_66_1_0_carboxamide_family_entry_is_public_roundtrip() {
    assert_public_graph_roundtrip_cites(
        "P-66.1.0",
        simple_suffix_graph("hexane", 1, SimpleSuffix::Carboxamide),
        "hexanamide",
        NameKind::Preferred,
    );
}

#[test]
fn en051_p_66_1_1_1_primary_carboxamide_suffix_is_public_roundtrip() {
    assert_public_graph_roundtrip_cites(
        "P-66.1.1.1",
        simple_suffix_graph("hexane", 1, SimpleSuffix::Carboxamide),
        "hexanamide",
        NameKind::Preferred,
    );
}

#[test]
fn en051_p_66_5_0_nitrile_family_entry_is_public_roundtrip() {
    assert_public_graph_roundtrip_cites(
        "P-66.5.0",
        simple_suffix_graph("hexane", 1, SimpleSuffix::Nitrile),
        "hexanenitrile",
        NameKind::Preferred,
    );
}

#[test]
fn en051_p_66_5_1_preferred_nitrile_names_are_public_roundtrip() {
    assert_public_graph_roundtrip_cites(
        "P-66.5.1",
        simple_suffix_graph("hexane", 1, SimpleSuffix::Nitrile),
        "hexanenitrile",
        NameKind::Preferred,
    );
}

#[test]
fn en051_p_70_1_radical_general_methodology_is_public_roundtrip() {
    assert_public_graph_roundtrip_cites(
        "P-70.1",
        simple_suffix_graph("propane", 2, SimpleSuffix::RadicalYl),
        "propan-2-yl",
        NameKind::Preferred,
    );
}

#[test]
fn en051_p_70_2_radical_ion_seniority_is_public_roundtrip() {
    assert_public_graph_roundtrip_cites(
        "P-70.2",
        simple_suffix_graph("propane", 2, SimpleSuffix::RadicalYl),
        "propan-2-yl",
        NameKind::Preferred,
    );
}

#[test]
fn en051_p_70_3_1_radical_suffix_is_public_roundtrip() {
    assert_public_graph_roundtrip_cites(
        "P-70.3.1",
        simple_suffix_graph("propane", 2, SimpleSuffix::RadicalYl),
        "propan-2-yl",
        NameKind::Preferred,
    );
}

#[test]
fn en051_p_70_3_3_radical_suffix_citation_order_is_public_roundtrip() {
    assert_public_graph_roundtrip_cites(
        "P-70.3.3",
        simple_suffix_graph("propane", 2, SimpleSuffix::RadicalYl),
        "propan-2-yl",
        NameKind::Preferred,
    );
}

#[test]
fn en051_p_70_4_radical_preferred_parent_selection_is_public_roundtrip() {
    assert_public_graph_roundtrip_cites(
        "P-70.4",
        simple_suffix_graph("propane", 2, SimpleSuffix::RadicalYl),
        "propan-2-yl",
        NameKind::Preferred,
    );
}

#[test]
fn en051_p_71_1_radical_methodology_is_public_roundtrip() {
    assert_public_graph_roundtrip_cites(
        "P-71.1",
        simple_suffix_graph("propane", 2, SimpleSuffix::RadicalYl),
        "propan-2-yl",
        NameKind::Preferred,
    );
}

#[test]
fn en051_p_71_2_1_monovalent_radicals_are_public_roundtrip() {
    assert_public_graph_roundtrip_cites(
        "P-71.2.1",
        simple_suffix_graph("propane", 2, SimpleSuffix::RadicalYl),
        "propan-2-yl",
        NameKind::Preferred,
    );
}

#[test]
fn en051_p_71_2_4_nonterminal_acyclic_radicals_are_public_roundtrip() {
    assert_public_graph_roundtrip_cites(
        "P-71.2.4",
        simple_suffix_graph("propane", 2, SimpleSuffix::RadicalYl),
        "propan-2-yl",
        NameKind::Preferred,
    );
}

#[test]
fn en051_p_71_5_radical_denoting_suffix_is_public_roundtrip() {
    assert_public_graph_roundtrip_cites(
        "P-71.5",
        simple_suffix_graph("propane", 2, SimpleSuffix::RadicalYl),
        "propan-2-yl",
        NameKind::Preferred,
    );
}
