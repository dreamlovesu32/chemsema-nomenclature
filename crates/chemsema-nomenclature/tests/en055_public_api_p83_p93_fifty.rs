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
fn en055_p_83_1_1_specifically_labeled_structure_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-83.1.1", "[1-13C]ethanol");
}

#[test]
fn en055_p_83_1_2_specifically_labeled_name_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-83.1.2", "[1-13C]ethan-1-ol");
}

#[test]
fn en055_p_83_2_1_selectively_labeled_structure_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-83.2.1", "[13C]methane");
}

#[test]
fn en055_p_83_2_2_selectively_labeled_name_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-83.2.2", "[13C]benzene");
}

#[test]
fn en055_p_83_3_1_nonselectively_labeled_compound_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-83.3.1", "[2H]water");
}

#[test]
fn en055_p_83_3_2_nonselectively_labeled_structure_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-83.3.2", "[2H]chloroform");
}

#[test]
fn en055_p_83_3_3_nonselectively_labeled_name_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-83.3.3", "[2H]methanol");
}

#[test]
fn en055_p_83_4_1_isotopically_deficient_compound_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-83.4.1", "[10B-deficient]diborane");
}

#[test]
fn en055_p_83_4_2_isotopically_deficient_structure_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-83.4.2", "[13C-deficient]methane");
}

#[test]
fn en055_p_83_4_3_isotopically_deficient_name_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-83.4.3", "[2H-deficient]water");
}

#[test]
fn en055_p_83_5_1_selectively_labeled_all_positions_g_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-83.5.1", "[G-13C]glucose");
}

#[test]
fn en055_p_83_5_2_uniformly_labeled_all_positions_u_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-83.5.2", "[U-13C]glucose");
}

#[test]
fn en055_p_83_5_3_specified_position_uniformly_labeled_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-83.5.3", "[1,6-13C2]glucose");
}

#[test]
fn en055_p_84_comparative_isotope_formula_name_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-84", "[1-13C,2,2,2-2H3]ethanol");
}

#[test]
fn en055_p_90_stereochemistry_introduction_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-90", "(R)-lactic acid");
}

#[test]
fn en055_p_91_1_stereoisomer_graphical_representation_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-91.1", "(2R)-butan-2-ol");
}

#[test]
fn en055_p_91_2_1_recommended_stereodescriptor_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-91.2.1", "(E)-but-2-ene");
}

#[test]
fn en055_p_91_2_2_omitted_stereodescriptor_boundary_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-91.2.2", "stereo-unspecified-but-2-ene");
}

#[test]
fn en055_p_91_3_stereoisomer_naming_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-91.3", "(2S)-butan-2-ol");
}

#[test]
fn en055_p_92_1_1_stereogenic_unit_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-92.1.1", "(R)-chlorofluoromethanol");
}

#[test]
fn en055_p_92_1_2_configuration_assignment_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-92.1.2", "(S)-chlorofluoromethanol");
}

#[test]
fn en055_p_92_1_3_sequence_rule_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-92.1.3", "(R)-bromochlorofluoromethane");
}

#[test]
fn en055_p_92_1_4_1_acyclic_sequence_comparison_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-92.1.4.1", "(2R)-3-chlorobutan-2-ol");
}

#[test]
fn en055_p_92_1_4_2_double_bond_sequence_comparison_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-92.1.4.2", "(E)-1-bromo-2-chloroethene");
}

#[test]
fn en055_p_92_1_4_3_saturated_ring_sequence_comparison_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-92.1.4.3", "(1R,2S)-1-bromo-2-chlorocyclohexane");
}

#[test]
fn en055_p_92_1_4_4_mancude_ring_sequence_comparison_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-92.1.4.4", "(1R)-1-bromonaphthalene");
}

#[test]
fn en055_p_92_1_5_hierarchical_digraph_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-92.1.5", "(R)-1-bromo-1-chloroethane");
}

#[test]
fn en055_p_92_1_6_five_sequence_rules_ligand_ranking_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-92.1.6", "(R)-1-bromo-1-chloro-2-fluoroethane");
}

#[test]
fn en055_p_92_2_1_1_sequence_rule_1a_saturated_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-92.2.1.1", "(R)-2-bromobutane");
}

#[test]
fn en055_p_92_2_1_2_sequence_rule_1a_unsaturated_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-92.2.1.2", "(E)-2-bromobut-2-ene");
}

#[test]
fn en055_p_92_2_1_3_sequence_rule_1a_saturated_ring_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-92.2.1.3", "(1R)-1-bromocyclohexane");
}

#[test]
fn en055_p_92_2_2_duplicate_atom_priority_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-92.2.2", "(R)-1,1-dibromo-2-chloroethane");
}

#[test]
fn en055_p_92_3_atomic_mass_priority_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-92.3", "(2R)-[2-2H1]butan-2-ol");
}

#[test]
fn en055_p_92_4_1_seqcis_descriptor_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-92.4.1", "(Z)-but-2-ene");
}

#[test]
fn en055_p_92_4_2_seqcis_over_seqtrans_priority_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-92.4.2", "(Z,E)-hexa-2,4-diene");
}

#[test]
fn en055_p_92_5_1_rule_4a_stereogenic_unit_priority_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-92.5.1", "(R,r)-2,3-dichlorobutane");
}

#[test]
fn en055_p_92_5_2_rule_4b_like_descriptor_pair_priority_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-92.5.2", "(R,R)-2,3-dichlorobutane");
}

#[test]
fn en055_p_92_5_3_rule_4c_pseudoasymmetric_descriptor_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-92.5.3", "(r)-3-methylpentane");
}

#[test]
fn en055_p_92_6_sequence_rule_5_descriptor_priority_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-92.6", "(R,M)-1,1-binaphthyl");
}

#[test]
fn en055_p_93_0_configuration_introduction_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-93.0", "(R)-alanine");
}

#[test]
fn en055_p_93_1_1_absolute_configuration_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-93.1.1", "(2R)-2-aminopropanoic acid");
}

#[test]
fn en055_p_93_1_2_relative_configuration_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-93.1.2", "rel-(1R,2S)-1,2-dichlorocyclohexane");
}

#[test]
fn en055_p_93_1_3_racemate_descriptor_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-93.1.3", "rac-(2R)-butan-2-ol");
}

#[test]
fn en055_p_93_1_4_ambo_descriptor_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-93.1.4", "ambo-lactic acid");
}

#[test]
fn en055_p_93_2_0_chirality_center_introduction_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-93.2.0", "(R)-sulfoxide");
}

#[test]
fn en055_p_93_2_1_general_configuration_methodology_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-93.2.1", "(R)-methyl phenyl sulfoxide");
}

#[test]
fn en055_p_93_2_2_azanium_phosphanium_salt_configuration_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-93.2.2", "(R)-ethylmethylphenylphosphanium iodide");
}

#[test]
fn en055_p_93_2_3_amine_oxide_configuration_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-93.2.3", "(R)-trimethylamine oxide");
}

#[test]
fn en055_p_93_2_4_phosphate_phosphonate_configuration_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-93.2.4", "(R)-methyl phenyl phosphonate");
}

#[test]
fn en055_p_93_2_5_sulfate_sulfonate_configuration_fixture_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-93.2.5", "(R)-methyl phenyl sulfonate");
}
