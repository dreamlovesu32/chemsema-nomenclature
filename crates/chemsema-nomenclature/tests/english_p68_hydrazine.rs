use chemsema_nomenclature::english::p68_3_1_2_source_names;
use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

#[test]
fn p683121_generates_every_methyl_substitution_pattern_on_hydrazine() {
    // P-68.3.1.2.1, PDF pp. 749-750 requires numerical 1/2 locants.
    // These unprinted patterns ensure the rule is not just the 1,1 example.
    for name in [
        "methylhydrazine",
        "1,2-dimethylhydrazine",
        "1,1,2-trimethylhydrazine",
        "1,1,2,2-tetramethylhydrazine",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"));
        assert_eq!(named.name, name);
        assert!(named
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-68.3.1.2.1"));
    }
}

#[test]
fn every_entered_p68312_source_name_uses_the_public_bidirectional_graph_path() {
    for kind in [NameKind::Preferred, NameKind::Systematic] {
        for name in p68_3_1_2_source_names(kind) {
            let parsed = EnglishIupac2013Engine
                .parse_name(&NameInput {
                    name: name.into(),
                    language: NamingLanguage::English,
                    kind: Some(kind),
                })
                .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
            assert!(
                parsed.decisions[0].source_section.starts_with("P-68.3.1.2"),
                "{name}: {:?}",
                parsed.decisions
            );
            let named = EnglishIupac2013Engine
                .name_graph(
                    &parsed.graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind,
                    },
                )
                .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"));
            assert_eq!(named.name, parsed.canonical_name, "{name}");
        }
    }
}

#[test]
fn p68312_preserves_pin_and_general_name_categories() {
    for (name, kind) in [
        ("hydrazine", NameKind::Preferred),
        ("diazane", NameKind::Systematic),
        ("propylidenehydrazine", NameKind::Preferred),
        ("propanal hydrazone", NameKind::Systematic),
        ("hydrazinecarboxamide", NameKind::Preferred),
        ("semicarbazide", NameKind::Systematic),
        ("hydrazinecarbohydrazide", NameKind::Preferred),
        ("carbonic dihydrazide", NameKind::Systematic),
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(kind),
            })
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(parsed.kind, kind, "{name}");
    }
}

#[test]
fn p68312_rejects_the_source_deprecated_or_lower_locant_forms() {
    for name in [
        "hydrazino",
        "hydrazono",
        "azino",
        "hydrazo",
        "carbazic acid",
        "3,3′-hydrazodipropanamide",
        "carbonohydrazide",
        "carbohydrazide",
        "carbazide",
        "N′-benzylidene-N′′′-ethylidene-N′′-methylcarbonic dihydrazide",
    ] {
        let error = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: None,
            })
            .expect_err(name);
        assert!(
            matches!(
                error,
                chemsema_nomenclature::NamingFailure::InvalidInput { .. }
            ),
            "{name}: {error:?}"
        );
    }
}
