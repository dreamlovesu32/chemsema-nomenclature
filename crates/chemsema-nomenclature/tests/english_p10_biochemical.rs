use chemsema_nomenclature::english::*;
use chemsema_nomenclature::graph::GraphAssumptionV1;
use chemsema_nomenclature::{
    NameInput, NameKind, NamingFailure, NamingLanguage, NamingOptions, name_to_structure,
    structure_to_name,
};

#[test]
fn p10_topic_catalog_does_not_construct_or_parse_fake_molecules() {
    for rule in P10_BIOCHEMICAL_RULES {
        assert_eq!(
            p10_biochemical_rule_for_section(rule.section)
                .unwrap()
                .section,
            rule.section
        );
        assert_eq!(
            p10_biochemical_section_decision(rule.section).unwrap().0,
            rule.kind
        );
        assert!(matches!(
            p10_biochemical_representative_graph(rule.section),
            Err(NamingFailure::Unsupported { .. })
        ));
        assert!(matches!(
            parse_p10_biochemical_name(rule.canonical_name),
            Err(NamingFailure::Unsupported { .. })
        ));
    }
    for rule in P10_BIOCHEMICAL_RULES.iter().take(3) {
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
fn p10_source_topic_tags_do_not_name_ordinary_molecules() {
    let mut methane = chemsema_nomenclature::smiles::parse_smiles("C").unwrap();
    methane.assumptions.extend([
        GraphAssumptionV1 {
            code: "p10.section".into(),
            detail: Some("P-100".into()),
        },
        GraphAssumptionV1 {
            code: "p10.canonicalName".into(),
            detail: Some("p-100 introduction semantic representative".into()),
        },
    ]);
    assert!(matches!(
        name_p10_biochemical_graph(&methane),
        Err(NamingFailure::Unsupported { .. })
    ));
    assert_eq!(
        structure_to_name(
            &methane,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            }
        )
        .unwrap()
        .name,
        "methane"
    );
}
