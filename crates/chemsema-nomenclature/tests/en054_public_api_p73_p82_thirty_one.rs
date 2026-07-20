use std::collections::BTreeMap;

use chemsema_nomenclature::graph::ChemicalGraphV1;
use chemsema_nomenclature::rules::{
    ENGLISH_HYDROCARBON_RULES, RuleDirection, RuleStatus, validate_decision_trace,
};
use chemsema_nomenclature::{
    NameInput, NameKind, NamingLanguage, NamingOptions, RuleDecision, name_to_structure,
    structure_to_name,
};

fn options() -> NamingOptions {
    NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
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

    let named = structure_to_name(&parsed.graph, &options()).unwrap();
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
        structure_to_name(&relabeled, &options()).unwrap().name,
        expected
    );
}

#[test]
fn en054_p_73_1_2_1_cationic_suffix_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-73.1.2.1", "N,N,N-trimethylmethanaminium");
}

#[test]
fn en054_p_73_1_2_2_uronium_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-73.1.2.2", "N,N′-dimethyl-O-phenyluronium");
}

#[test]
fn en054_p_73_2_1_functional_class_cation_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-73.2.1", "methylium");
}

#[test]
fn en054_p_73_2_2_2_added_h_cation_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-73.2.2.2", "3,5-dimethylpyridin-1(4H)-ylium");
}

#[test]
fn en054_p_73_2_2_3_diazonium_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-73.2.2.3", "methanediazonium");
}

#[test]
fn en054_p_73_2_3_characteristic_group_ylium_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-73.2.3", "acetylium");
}

#[test]
fn en054_p_73_3_2_retained_ylium_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-73.3.2", "pyrylium");
}

#[test]
fn en054_p_73_4_skeletal_replacement_cation_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites(
        "P-73.4",
        "1-methyl-1-azabicyclo[2.2.1]heptan-1-ium chloride",
    );
}

#[test]
fn en054_p_73_5_1_parent_cation_assembly_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-73.5.1", "(1,4-phenylene)bis(phosphanium)");
}

#[test]
fn en054_p_73_5_2_ium_ylium_same_parent_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-73.5.2", "1-methyl-5H-cyclohepta[b]pyridin-1-ium-5-ylium");
}

#[test]
fn en054_p_73_5_3_cationic_group_on_parent_cation_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-73.5.3", "N,N,N,1-tetramethylquinolin-1-ium-3-aminium");
}

#[test]
fn en054_p_73_6_cationic_prefix_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-73.6", "pyridin-1-ium-1-yl");
}

#[test]
fn en054_p_73_8_1_ylium_over_ium_lambda_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-73.8.1", "azanylium");
}

#[test]
fn en054_p_73_8_2_ium_over_ylium_lambda_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-73.8.2", "phosphanium");
}

#[test]
fn en054_p_74_2_1_1_ylide_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-74.2.1.1", "methylideneazaniumylide");
}

#[test]
fn en054_p_74_2_1_2_amine_oxide_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-74.2.1.2", "trimethylazaniumyl oxide");
}

#[test]
fn en054_p_74_2_1_3_amine_imide_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-74.2.1.3", "trimethylazaniumyl imide");
}

#[test]
fn en054_p_74_2_1_4_phosphine_oxide_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-74.2.1.4", "oxidotriphenylphosphanium");
}

#[test]
fn en054_p_74_2_1_5_phosphine_imide_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-74.2.1.5", "iminotriphenylphosphanium");
}

#[test]
fn en054_p_74_2_2_1_allyl_dipole_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-74.2.2.1", "prop-2-en-1-ide-1-ylium");
}

#[test]
fn en054_p_74_2_2_2_propargyl_dipole_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-74.2.2.2", "prop-2-yn-1-ide-1-ylium");
}

#[test]
fn en054_p_74_2_2_3_carbene_dipole_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-74.2.2.3", "(N-methylethanimidoyl)azanylidene");
}

#[test]
fn en054_p_74_2_3_dipolar_substituent_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites(
        "P-74.2.3",
        "2-{4-[oxidodi(phenyl)phosphaniumyl]phenyl}propane-1,3-diyl",
    );
}

#[test]
fn en054_p_80_isotopic_family_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-80", "(14C)methane");
}

#[test]
fn en054_p_81_1_singly_isotopic_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-81.1", "(2H1)methane");
}

#[test]
fn en054_p_81_2_multiply_isotopic_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-81.2", "(2H2)dichloromethane");
}

#[test]
fn en054_p_81_3_mixed_isotopic_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-81.3", "methan(2H,18O)ol");
}

#[test]
fn en054_p_81_4_isotopic_stereoisomer_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-81.4", "(1R)-(1-2H1)ethan-1-ol");
}

#[test]
fn en054_p_81_5_isotope_numbering_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-81.5", "(2-14C)butane");
}

#[test]
fn en054_p_82_0_isotopic_construction_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-82.0", "(2-2H1)ethan-1-ol");
}

#[test]
fn en054_p_82_1_isotopically_substituted_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-82.1", "(2-13C)ethan-1-ol");
}
