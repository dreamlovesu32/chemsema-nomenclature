use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

#[test]
fn p6522_acids_and_attachment_specific_prefixes_use_the_public_graph_path() {
    for name in [
        "cyanic acid",
        "thiocyanic acid",
        "peroxycyanic acid",
        "dithioperoxycyanic acid",
        "cyano",
        "cyanato",
        "thiocyanato",
        "selenocyanato",
        "tellurocyanato",
        "cyanoperoxy",
        "cyanodisulfanyl",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-65.2.2"),
            "{name}: {:?}",
            parsed.decisions
        );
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
