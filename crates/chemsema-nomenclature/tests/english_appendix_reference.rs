use chemsema_nomenclature::english::*;
use chemsema_nomenclature::graph::GraphAssumptionV1;
use chemsema_nomenclature::{
    NameInput, NameKind, NamingFailure, NamingLanguage, NamingOptions, name_to_structure,
    structure_to_name,
};

#[test]
fn appendix_tables_remain_reference_metadata_without_molecular_placeholders() {
    for section in ["A-1", "A-2", "A-3"] {
        let rule = appendix_reference_rule_for_section(section).unwrap();
        assert_eq!(rule.section, section);
        assert_eq!(appendix_reference_decision(section).unwrap().0, rule.kind);
        assert!(matches!(
            appendix_reference_graph(section),
            Err(NamingFailure::Unsupported { .. })
        ));
        assert!(matches!(
            parse_appendix_reference_name(rule.canonical_name),
            Err(NamingFailure::Unsupported { .. })
        ));
        assert!(
            name_to_structure(&NameInput {
                name: rule.canonical_name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .is_err()
        );
    }
}

#[test]
fn appendix_metadata_does_not_rename_a_real_molecule() {
    let mut methanol = chemsema_nomenclature::smiles::parse_smiles("CO").unwrap();
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    let expected = structure_to_name(&methanol, &options).unwrap().name;
    methanol.assumptions.extend([
        GraphAssumptionV1 {
            code: "appendix.section".into(),
            detail: Some("A-2".into()),
        },
        GraphAssumptionV1 {
            code: "appendix.canonicalName".into(),
            detail: Some("a-2 detachable prefix appendix representative".into()),
        },
    ]);
    assert!(matches!(
        name_appendix_reference_graph(&methanol),
        Err(NamingFailure::Unsupported { .. })
    ));
    assert_eq!(
        structure_to_name(&methanol, &options).unwrap().name,
        expected
    );
}
