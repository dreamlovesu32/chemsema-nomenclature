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
fn p65634_all_preferred_source_names_are_publicly_bidirectional() {
    for name in [
        "trimethylsilyl acetate",
        "trimethylsilyl propanoate",
        "trimethylgermyl butanoate",
        "trimethylstannyl pentanoate",
        "trimethylplumbyl hexanoate",
        "S-(trimethylgermyl) ethanesulfonothioate",
        "borinan-1-yl acetate",
        "phosphinan-1-yl benzoate",
        "triacetic boric trianhydride",
        "acetic phosphinous anhydride",
        "1-[(dimethylamino)oxy]ethan-1-one",
        "acetic dimethylphosphinous anhydride",
        "[1-(methylperoxy)sulfanyl]butan-1-one",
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
                .any(|decision| decision.source_section.starts_with("P-65.6.3.4"))
        );
    }
}

#[test]
fn p656341_hydroxylamine_general_name_shares_the_preferred_graph() {
    let preferred = parse("1-[(dimethylamino)oxy]ethan-1-one", NameKind::Preferred);
    let general = parse("O-acetyl-N,N-dimethylhydroxylamine", NameKind::Systematic);
    assert!(preferred.is_isomorphic_to(&general).unwrap());
}

#[test]
fn p656342_group16_ester_like_name_is_rejected() {
    assert!(
        EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: "S-methylperoxyl butanethioate".into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .is_err()
    );
}
