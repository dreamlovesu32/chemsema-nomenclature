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

const PREFERRED: &[&str] = &[
    "bis(acetyloxy)borinic acid",
    "diacetic butanedioic dianhydride",
    "acetic methanedisulfonic propanoic dianhydride",
    "butanoic butanedioic propanoic dianhydride",
    "diacetic 2-methylbutanedioic dianhydride",
    "acetic butanedioic 4-(propanoyloxy)-4-oxobutanoic dianhydride",
    "acetic 3-(acetyloxy)-3-oxopropanoic butanedioic dianhydride",
    "4-[4-(acetyloxy)-4-oxobutanoic] 2-methylbutanedioic 1-propanoic dianhydride",
    "acetic butanedioic [(acetyloxy)sulfonyl]methanesulfonic dianhydride",
    "3,6-diacetic 2-propanoic naphthalene-2,3,6-tricarboxylic trianhydride",
    "6-acetic 3-[4-(acetyloxy)-2-methyl-4-oxobutanoic] 2-propanoic naphthalene-2,3,6-tricarboxylic trianhydride",
    "P,P′-diacetic P,P′-dipropanoic (ethane-1,2-diyl)bis(phosphonic) tetraanhydride",
    "3,6-diacetic 2-propanoic 8-[2-(acetyloxy)-2-oxoethyl]naphthalene-2,3,6-tricarboxylic trianhydride",
    "5-(acetyloxy)-5-oxopentanoic 6-(butanoyloxy)-6-oxohexanoic 4-oxo-4-(propanoyloxy)butanoic phosphoric trianhydride",
    "diacetic butanedioic bis(thioanhydride)",
    "diacetic methanedisulfonic bis(thioanhydride)",
    "acetic 5-(acetylsulfanyl)-5-oxopentanoic anhydride",
    "3,6-diacetic 2-propanoic naphthalene-2,3,6-tricarboxylic tris(thioanhydride)",
    "acetic 3-[(acetylsulfanyl)carbonyl]naphthalene-2-carboxylic anhydride",
    "acetic 1-[3-(acetylsulfanyl)-3-oxopropyl]naphthalene-2-carboxylic anhydride",
    "acetic butanedioic ethanethioic dianhydride",
    "diacetic butanebis(thioic) dianhydride",
    "acetic 4-[(ethanethioyl)sulfanyl]-4-sulfanylidenebutanethioic anhydride",
    "acetic butanedioic 4-oxo-4-(propanoylsulfanyl)butanoic dianhydride",
];

#[test]
fn p6576_all_preferred_source_examples_are_publicly_bidirectional() {
    for name in PREFERRED {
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
        assert_eq!(named.name, *name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section.starts_with("P-65.7.6"))
        );
    }
}

#[test]
fn p6576_general_alternatives_reconstruct_the_same_graphs() {
    for (preferred, general) in [
        ("bis(acetyloxy)borinic acid", "acetic boric dianhydride"),
        (
            "acetic butanedioic 4-(propanoyloxy)-4-oxobutanoic dianhydride",
            "acetic dibutanedioic propanoic trianhydride",
        ),
        (
            "acetic 3-(acetyloxy)-3-oxopropanoic butanedioic dianhydride",
            "acetic butanedioic propanedioic acetic trianhydride",
        ),
        (
            "4-[4-(acetyloxy)-4-oxobutanoic] 2-methylbutanedioic 1-propanoic dianhydride",
            "4-(acetic butanedioic) 2-methylbutanedioic 1-propanoic trianhydride",
        ),
        (
            "acetic butanedioic [(acetyloxy)sulfonyl]methanesulfonic dianhydride",
            "acetic butanedioic methanedisulfonic acetic trianhydride",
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
fn p6576_generated_linear_families_are_publicly_bidirectional() {
    for name in [
        "acetic pentanedioic hexanoic dianhydride",
        "dipropanoic hexanedioic dianhydride",
        "butanoic heptanedioic pentanoic bis(thioanhydride)",
        "dihexanoic octanedioic bis(thioanhydride)",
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
                .any(|decision| { decision.source_section.contains("P-65.7.6") })
        );
    }
}
