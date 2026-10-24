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
fn p656335_all_preferred_source_names_are_publicly_bidirectional() {
    for name in [
        "6-ethoxy-6-oxohexanoic acid",
        "7-propoxy-7-oxoheptanoic acid",
        "sodium 4-ethoxy-4-oxobutanoate",
        "lithium 4-(ethylsulfanyl)-4-oxobutanethioate",
        "potassium hydrogen 2-(2-ethoxy-2-oxoethyl)-2-hydroxybutanedioate",
        "2-chloro-6-(ethoxycarbonyl)benzoic acid",
        "3-chloro-2-(ethoxycarbonyl)benzoic acid",
        "5-butoxy-2-methyl-5-oxopentanoic acid",
        "2-(acetyloxy)-5-butoxy-2-methyl-5-oxopentanoic acid",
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
                .any(|decision| decision.source_section.starts_with("P-65.6.3.3.5"))
        );
    }
}

#[test]
fn p656335_general_and_retained_names_parse_to_the_same_source_graphs() {
    let groups: &[(&str, &[(&str, NameKind)])] = &[
        (
            "6-ethoxy-6-oxohexanoic acid",
            &[("ethyl hydrogen hexanedioate", NameKind::Systematic)],
        ),
        (
            "7-propoxy-7-oxoheptanoic acid",
            &[("propyl hydrogen heptanedioate", NameKind::Systematic)],
        ),
        (
            "sodium 4-ethoxy-4-oxobutanoate",
            &[("sodium ethyl succinate", NameKind::Systematic)],
        ),
        (
            "lithium 4-(ethylsulfanyl)-4-oxobutanethioate",
            &[("lithium S-ethyl butanebis(thioate)", NameKind::Systematic)],
        ),
        (
            "potassium hydrogen 2-(2-ethoxy-2-oxoethyl)-2-hydroxybutanedioate",
            &[
                (
                    "potassium 3-ethyl hydrogen 2-hydroxypropane-1,2,3-tricarboxylate",
                    NameKind::Systematic,
                ),
                ("potassium 3-ethyl hydrogen citrate", NameKind::Retained),
            ],
        ),
        (
            "2-chloro-6-(ethoxycarbonyl)benzoic acid",
            &[
                (
                    "1-ethyl hydrogen 3-chlorobenzene-1,2-dicarboxylate",
                    NameKind::Systematic,
                ),
                ("1-ethyl hydrogen 3-chlorophthalate", NameKind::Retained),
            ],
        ),
        (
            "3-chloro-2-(ethoxycarbonyl)benzoic acid",
            &[
                (
                    "2-ethyl hydrogen 3-chlorobenzene-1,2-dicarboxylate",
                    NameKind::Systematic,
                ),
                ("2-ethyl hydrogen 3-chlorophthalate", NameKind::Retained),
            ],
        ),
        (
            "5-butoxy-2-methyl-5-oxopentanoic acid",
            &[(
                "5-butyl hydrogen 2-methylpentanedioate",
                NameKind::Systematic,
            )],
        ),
        (
            "2-(acetyloxy)-5-butoxy-2-methyl-5-oxopentanoic acid",
            &[(
                "5-butyl hydrogen 2-(acetyloxy)-2-methylpentanedioate",
                NameKind::Systematic,
            )],
        ),
    ];
    for (preferred, alternatives) in groups {
        let preferred_graph = parse(preferred, NameKind::Preferred);
        for (alternative, kind) in *alternatives {
            let alternative_graph = parse(alternative, *kind);
            assert!(
                preferred_graph
                    .is_isomorphic_to(&alternative_graph)
                    .unwrap(),
                "{preferred} != {alternative}"
            );
        }
    }
}
