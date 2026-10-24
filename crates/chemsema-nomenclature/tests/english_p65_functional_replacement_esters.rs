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
fn p656337_all_preferred_source_names_are_publicly_bidirectional() {
    for name in [
        "S-ethyl hexanethioate",
        "O-ethyl hexaneselenoate",
        "methyl ethanimidate",
        "ethyl propanehydrazonate",
        "methyl benzenecarboximidothioate",
        "ethyl N-sulfanylbenzenecarboximidothioate",
        "SO-methyl benzene(carbothioperoxoate)",
        "OS-ethyl ethanesulfono(thioperoxoate)",
        "S,S-dimethyl ethanebis(thioate)",
        "4-(methylsulfanyl)-4-sulfanylidenebutanethioic S-acid",
        "2-(propanimidoylselanyl)benzene-1-carboximidic acid",
        "2-[(methylsulfanyl)carbonothioyl]benzene-1-carboximidic acid",
        "O-methyl (ethylsulfanyl)(imino)ethanethioate",
        "S-methyl (ethylsulfanyl)(sulfanylidene)ethanethioate",
        "4-{[methoxy(oxo)ethanethioyl]oxy}phenyl methoxy(sulfanylidene)acetate",
        "3-ethyl 1-S-methyl 1-thiodicarbonate",
        "O,S-dimethyl carbonodithioate",
        "propan-2-yl thiocyanate",
        "{[(methylsulfanyl)(sulfanylidene)acetyl]oxy}ethane(dithioic acid)",
        "S-ethyl 3-(thiocyanato)propanethioate",
        "3-({[(sulfanylcarbonyl)oxy]carbonothioyl}oxy)propanoic acid",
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
                .any(|decision| decision.source_section.starts_with("P-65.6.3.3.7"))
        );
    }
}

#[test]
fn p656337_retained_alternatives_share_the_preferred_graph() {
    for (preferred, alternative) in [
        ("methyl ethanimidate", "methyl acetimidate"),
        ("ethyl propanehydrazonate", "ethyl propionohydrazonate"),
    ] {
        let preferred_graph = parse(preferred, NameKind::Preferred);
        let alternative_graph = parse(alternative, NameKind::Systematic);
        assert!(
            preferred_graph
                .is_isomorphic_to(&alternative_graph)
                .unwrap()
        );
    }
}

#[test]
fn p656337_printed_rejected_names_fail_at_the_public_boundary() {
    for name in [
        "O-methyl (4-{[methoxy(oxo)ethanethioyl]oxy}phenoxy)(oxo)ethanethioate",
        "methyl (4-{[methoxy(sulfanylidene)acetyl]oxy}phenoxy)(sulfanylidene)acetate",
    ] {
        assert!(
            EnglishIupac2013Engine
                .parse_name(&NameInput {
                    name: name.into(),
                    language: NamingLanguage::English,
                    kind: Some(NameKind::Preferred),
                })
                .is_err(),
            "{name}"
        );
    }
}

#[test]
fn p656337_generated_chalcogen_replacement_esters_are_publicly_bidirectional() {
    for name in [
        "O-propyl pentanethioate",
        "S-butyl heptanethioate",
        "O-ethyl butaneselenoate",
        "Se-propyl pentaneselenoate",
        "Te-methyl ethanetelluroate",
        "O-hexyl propanetelluroate",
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
                .any(|decision| { decision.source_section.contains("P-65.6.3.3.7.1") })
        );
    }
}
