use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

#[test]
fn p656336_source_pairs_are_publicly_graph_equivalent_and_preferred() {
    for (preferred, general) in [
        ("4-(acetyloxy)benzoic acid", "4-hydroxybenzoic acid acetate"),
        (
            "5α-cholestane-3β,6α-diyl diacetate",
            "5α-cholestane-3β,6α-diol diacetate",
        ),
    ] {
        let preferred_graph = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: preferred.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("{preferred}: {error:?}"))
            .graph;
        let general_graph = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: general.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Systematic),
            })
            .unwrap_or_else(|error| panic!("{general}: {error:?}"))
            .graph;
        assert!(
            preferred_graph.is_isomorphic_to(&general_graph).unwrap(),
            "{preferred} != {general}"
        );
        let named = EnglishIupac2013Engine
            .name_graph(
                &preferred_graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap();
        assert_eq!(named.name, preferred);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section.starts_with("P-65.6.3.3.6"))
        );
    }
}

#[test]
fn p656336_generated_acyloxybenzoic_acids_are_publicly_bidirectional() {
    for (preferred, general) in [
        (
            "2-(propanoyloxy)benzoic acid",
            "2-hydroxybenzoic acid propanoate",
        ),
        (
            "3-(butanoyloxy)benzoic acid",
            "3-hydroxybenzoic acid butanoate",
        ),
        (
            "4-(hexanoyloxy)benzoic acid",
            "4-hydroxybenzoic acid hexanoate",
        ),
    ] {
        let preferred_graph = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: preferred.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("{preferred}: {error:?}"))
            .graph;
        let general_graph = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: general.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Systematic),
            })
            .unwrap_or_else(|error| panic!("{general}: {error:?}"))
            .graph;
        assert!(preferred_graph.is_isomorphic_to(&general_graph).unwrap());

        let named = EnglishIupac2013Engine
            .name_graph(
                &preferred_graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("{preferred}: {error:?}"));
        assert_eq!(named.name, preferred);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| { decision.source_section.contains("P-65.6.3.3.6") })
        );
    }
}
