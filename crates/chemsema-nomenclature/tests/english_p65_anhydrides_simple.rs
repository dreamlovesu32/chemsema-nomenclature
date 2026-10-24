use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

fn parse(name: &str, kind: NameKind) -> chemsema_nomenclature::ChemicalGraphV1 {
    EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(kind),
        })
        .unwrap_or_else(|error| panic!("{name}: {error:?}"))
        .graph
}

#[test]
fn p65701_p65702_all_preferred_source_names_are_publicly_bidirectional() {
    for name in [
        "acetic anhydride",
        "pentanoic anhydride",
        "butanoic heptanoic anhydride",
        "acetic pentanoic anhydride",
        "benzenecarbothioic anhydride",
        "hexanoic anhydride",
        "propanethioic anhydride",
        "cyclohexanecarboxylic anhydride",
        "benzenesulfonic anhydride",
        "chloroacetic anhydride",
        "2-chloroethane-1-sulfinic anhydride",
        "acetic propanoic anhydride",
        "benzenesulfinic ethanesulfonic anhydride",
        "benzoic ethanethioic anhydride",
        "acetic chloroacetic anhydride",
        "chloroacetic 4-nitrobenzene-1-sulfonic anhydride",
        "acetic cyanic anhydride",
        "benzoic phosphinous anhydride",
        "acetic boric monoanhydride",
    ] {
        let graph = parse(name, NameKind::Preferred);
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
                .any(|decision| decision.source_section.starts_with("P-65.7"))
        );
    }
}

#[test]
fn p65701_p65702_retained_components_share_the_pin_graph() {
    for (preferred, general) in [
        ("benzenecarbothioic anhydride", "thiobenzoic anhydride"),
        (
            "benzoic ethanethioic anhydride",
            "benzoic thioacetic anhydride",
        ),
    ] {
        assert!(
            parse(preferred, NameKind::Preferred)
                .is_isomorphic_to(&parse(general, NameKind::Systematic))
                .unwrap()
        );
    }
}
