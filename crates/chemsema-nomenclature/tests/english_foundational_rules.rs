use chemsema_nomenclature::NamingFailure;
use chemsema_nomenclature::english::{
    FoundationalRuleFamily, FoundationalRuleStatus, english_foundational_first20_sections,
    english_foundational_rule_atom_policy, english_foundational_rule_for_section,
};
use serde_json::Value;

const FIRST20: &[&str] = &[
    "P-10", "P-11", "P-12.1", "P-12.2", "P-12.3", "P-12.4", "P-13.1", "P-13.2", "P-13.3.1",
    "P-13.3.2", "P-13.3.3", "P-13.4.1", "P-13.4.2", "P-13.4.3", "P-13.5.1", "P-13.5.2", "P-13.5.3",
    "P-13.6", "P-13.7", "P-13.8.1",
];

fn english_rule_atom_ledger() -> Value {
    serde_json::from_str(include_str!(
        "../../../coverage/rule-atoms/en-iupac-blue-book-2013-v3.json"
    ))
    .expect("English rule atom ledger must parse")
}

#[test]
fn first20_foundational_sections_are_registered_in_book_order() {
    let registered: Vec<_> = english_foundational_first20_sections()
        .iter()
        .map(|rule| rule.section)
        .collect();
    assert_eq!(registered, FIRST20);
}

#[test]
fn first20_foundational_sections_have_rule_families_and_boundaries() {
    for section in FIRST20 {
        let rule = english_foundational_rule_for_section(section).expect("registered section");
        assert_eq!(rule.section, *section);
        assert!(!rule.summary.is_empty());
        assert!(!rule.boundary.is_empty());
        assert!(rule.structure_to_name);
        assert!(rule.name_to_structure);
    }
    assert_eq!(
        english_foundational_rule_for_section("P-13.1")
            .expect("P-13.1")
            .family,
        FoundationalRuleFamily::NomenclatureOperation
    );
}

#[test]
fn first20_rule_atoms_are_indexed_but_not_counted_as_rule_completion() {
    let ledger = english_rule_atom_ledger();
    let records = ledger["records"].as_array().expect("records");
    let mut activated = 0usize;
    for section in FIRST20 {
        let record = records
            .iter()
            .find(|record| record["section"].as_str() == Some(section))
            .expect("first20 section is present in ledger");
        for atom in record["ruleAtoms"].as_array().expect("ruleAtoms") {
            let atom_id = atom["id"].as_str().expect("atom id");
            let policy = english_foundational_rule_atom_policy(section, atom_id)
                .expect("first20 atom activates");
            assert_eq!(policy.section, *section);
            assert_eq!(policy.status, FoundationalRuleStatus::IndexedPolicyOnly);
            assert!(policy.decision.rule_id.contains(atom_id));
            assert_eq!(policy.decision.source_section, *section);
            activated += 1;
        }
    }
    assert_eq!(
        activated, 152,
        "the index covers the first-20 candidate atoms"
    );
}

#[test]
fn first20_rule_atom_policy_rejects_cross_section_or_out_of_scope_atoms() {
    assert!(matches!(
        english_foundational_rule_atom_policy("P-13.1", "p_13_2_u001"),
        Err(NamingFailure::InvalidInput { .. })
    ));
    assert!(matches!(
        english_foundational_rule_atom_policy("P-13.8.2", "p_13_8_2_u001"),
        Err(NamingFailure::Unsupported { .. })
    ));
}
