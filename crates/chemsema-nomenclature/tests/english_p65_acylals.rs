use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

#[test]
fn p65636_source_pin_and_traditional_name_share_an_acylal_graph() {
    let preferred = EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: "ethane-1,1-diyl dibutanoate".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap()
        .graph;
    let traditional = EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: "ethylidene dibutanoate".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Retained),
        })
        .unwrap()
        .graph;
    assert!(preferred.is_isomorphic_to(&traditional).unwrap());
    let named = EnglishIupac2013Engine
        .name_graph(
            &preferred,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap();
    assert_eq!(named.name, "ethane-1,1-diyl dibutanoate");
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section.starts_with("P-65.6.3.6"))
    );
}

#[test]
fn p65636_linear_acylal_family_is_publicly_bidirectional() {
    for name in [
        "propane-1,1-diyl dipropanoate",
        "butane-1,1-diyl diacetate",
        "pentane-1,1-diyl dibutanoate",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(named.name, name);
    }
}
