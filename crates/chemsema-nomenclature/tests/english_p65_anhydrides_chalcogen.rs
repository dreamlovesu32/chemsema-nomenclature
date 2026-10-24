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
fn p6573_p6575_all_preferred_source_names_are_publicly_bidirectional() {
    for name in [
        "pentanoic thioanhydride",
        "butanoic hexanoic selenoanhydride",
        "acetic heptanoic telluroanhydride",
        "pentanoic peroxyanhydride",
        "butanoic thioperoxyanhydride",
        "hexanoic dithioperoxyanhydride",
        "benzoic thioanhydride",
        "benzenecarbothioic ethanesulfonic thioanhydride",
        "4-chlorocyclohexane-1-carbothioic thioanhydride",
        "acetic selenoanhydride",
        "acetic propanethioic anhydride",
        "acetic propanoic thioanhydride",
        "ethanethioic propanoic anhydride",
        "ethanethioic propanethioic anhydride",
        "ethanethioic propanethioic thioanhydride",
        "acetic propanethioic selenoanhydride",
        "ethanethioic propanoic thioanhydride",
        "acetic peroxyanhydride",
        "acetic thioperoxyanhydride",
        "S-acetic O-propanoic thioperoxyanhydride",
        "acetic dithioperoxyanhydride",
        "1,1′-trioxidanediyldi(ethan-1-one)",
        "1-(acetyltetrasulfanyl)propan-1-one",
        "1,1′-dithioxanediyldi(ethan-1-one)",
        "1-[(acetylperoxy)sulfanyl]ethan-1-one",
        "3-oxa-6-thia-5-selena-4-telluraoctane-2,7-dione",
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
fn p6573_retained_acid_alternatives_share_the_preferred_graph() {
    for (preferred, general) in [
        (
            "benzenecarbothioic ethanesulfonic thioanhydride",
            "ethanesulfonic thiobenzoic thioanhydride",
        ),
        (
            "acetic propanethioic anhydride",
            "acetic thiopropionic anhydride",
        ),
        (
            "acetic propanoic thioanhydride",
            "acetic propionic thioanhydride",
        ),
        (
            "ethanethioic propanoic anhydride",
            "propionic thioacetic anhydride",
        ),
        (
            "ethanethioic propanethioic anhydride",
            "thioacetic thiopropionic anhydride",
        ),
        (
            "ethanethioic propanethioic thioanhydride",
            "thioacetic thiopropionic thioanhydride",
        ),
        (
            "acetic propanethioic selenoanhydride",
            "acetic thiopropionic selenoanhydride",
        ),
        (
            "ethanethioic propanoic thioanhydride",
            "propionic thioacetic thioanhydride",
        ),
    ] {
        assert!(
            parse(preferred, NameKind::Preferred)
                .is_isomorphic_to(&parse(general, NameKind::Systematic))
                .unwrap()
        );
    }
}

#[test]
fn p65751_rejects_the_lower_priority_substituent_choice() {
    assert!(
        EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: "1-[(acetylsulfanyl)peroxy]ethan-1-one".into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .is_err()
    );
}
