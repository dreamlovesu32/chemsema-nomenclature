use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

#[test]
fn p6551_generated_linear_acyl_halides_are_publicly_bidirectional() {
    for name in [
        "pentanoyl iodide",
        "decanoyl bromide",
        "propanedioyl difluoride",
        "pentanedioyl bromide iodide",
        "hexanedioyl chloride fluoride",
    ] {
        let graph = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("{name}: {error:?}"))
            .graph;
        let named = EnglishIupac2013Engine
            .name_graph(
                &graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| { decision.source_section.contains("P-65.5.1") })
        );
    }
}

#[test]
fn p6551_displayed_linear_examples_use_the_same_generated_rule() {
    for name in [
        "acetyl chloride",
        "formyl bromide",
        "hexanoyl fluoride",
        "propanedioyl dichloride",
        "oxalyl dichloride",
        "butanedioyl bromide chloride",
    ] {
        let graph = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("{name}: {error:?}"))
            .graph;
        let named = EnglishIupac2013Engine
            .name_graph(
                &graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(named.name, name);
    }
}
