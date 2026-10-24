use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

#[test]
fn p6552_generated_linear_pseudohalides_are_publicly_bidirectional() {
    for name in [
        "pentanoyl azide",
        "hexanoyl cyanide",
        "heptanoyl isocyanide",
        "octanoyl isocyanate",
        "nonanoyl isothiocyanate",
        "decanoyl isoselenocyanate",
        "undecanoyl isotellurocyanate",
        "propanedioyl diazide",
        "pentanedioyl isocyanate isocyanide",
        "hexanedioyl isoselenocyanate isothiocyanate",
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
                .any(|decision| { decision.source_section.contains("P-65.5.2") }),
            "{name}: {:?}", named.decisions
        );
    }
}
