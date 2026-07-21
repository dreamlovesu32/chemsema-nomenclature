use std::collections::BTreeSet;

use chemsema_nomenclature::english::rule_tables::{
    FUNCTIONAL_GROUP_RULE_TABLE, ISOTOPE_RULE_TABLE,
};
use chemsema_nomenclature::rules::validate_decision_trace;
use chemsema_nomenclature::smiles::parse_smiles;
use chemsema_nomenclature::{
    NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure, structure_to_name,
};

fn options() -> NamingOptions {
    NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    }
}

#[test]
fn functional_group_rule_table_is_complete_and_consumable() {
    assert!(FUNCTIONAL_GROUP_RULE_TABLE.len() >= 13);
    let mut group_keys = BTreeSet::new();
    for entry in FUNCTIONAL_GROUP_RULE_TABLE {
        assert!(
            entry.rule_id.starts_with("en.iupac2013.p-"),
            "stable English rule id required: {entry:?}"
        );
        assert!(
            group_keys.insert(entry.group_key),
            "duplicate functional group key: {}",
            entry.group_key
        );
        assert!(!entry.suffix.is_empty());
        assert!(!entry.prefix.is_empty());
        assert!(entry.central_atomic_number > 0);
        assert!(!entry.representative_name.is_empty());
    }
    assert!(group_keys.contains("carboxylic-acid"));
    assert!(group_keys.contains("ketone"));
    assert!(group_keys.contains("alcohol"));
    assert!(group_keys.contains("amine"));
}

#[test]
fn isotope_rule_table_is_complete_and_consumable() {
    assert!(ISOTOPE_RULE_TABLE.len() >= 7);
    let mut element_keys = BTreeSet::new();
    for entry in ISOTOPE_RULE_TABLE {
        assert!(
            entry.rule_id.starts_with("en.iupac2013.p-"),
            "stable English rule id required: {entry:?}"
        );
        assert!(
            element_keys.insert((entry.atomic_number, entry.symbol)),
            "duplicate isotope element key: {}",
            entry.symbol
        );
        assert!(!entry.mass_numbers.is_empty());
        assert!(
            entry
                .mass_numbers
                .windows(2)
                .all(|window| window[0] < window[1]),
            "mass numbers must be sorted and unique for {}",
            entry.symbol
        );
        assert!(!entry.descriptor_example.is_empty());
    }
    assert!(element_keys.contains(&(1, "H")));
    assert!(element_keys.contains(&(6, "C")));
    assert!(element_keys.contains(&(17, "Cl")));
    assert!(element_keys.contains(&(35, "Br")));
}

#[test]
fn functional_group_inventory_uses_one_public_api_representative() {
    let graph = parse_smiles("CC(=O)CC").unwrap();
    let named = structure_to_name(&graph, &options()).unwrap();
    assert_eq!(named.name, "butan-2-one");
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-64.1.1"
                || decision.source_section == "P-64.2.2.1"),
        "ketone representative must cite a ketone source rule: {:?}",
        named.decisions
    );
    validate_decision_trace(&named.decisions).unwrap();

    let parsed = name_to_structure(&NameInput {
        name: named.name.clone(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
}

#[test]
fn isotope_inventory_uses_one_public_api_representative() {
    let parsed = name_to_structure(&NameInput {
        name: "(2-13C)propan-1-ol".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-82.2.1"),
        "isotope representative must cite P-82.2.1: {:?}",
        parsed.decisions
    );
    validate_decision_trace(&parsed.decisions).unwrap();

    let named = structure_to_name(&parsed.graph, &options()).unwrap();
    assert_eq!(named.name, "(2-13C)propan-1-ol");
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| { decision.source_section == "P-82.2.1" })
    );
}
