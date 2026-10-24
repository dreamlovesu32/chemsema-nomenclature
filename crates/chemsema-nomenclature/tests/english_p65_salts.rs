use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

#[test]
fn p6561_p6562_all_displayed_salts_are_publicly_bidirectional() {
    for (name, kind) in [
        ("potassium butanoate", NameKind::Preferred),
        ("lithium pentanoate", NameKind::Preferred),
        ("rubidium hexanoate", NameKind::Preferred),
        ("caesium acetate", NameKind::Preferred),
        ("sodium propane(dithioate)", NameKind::Preferred),
        ("calcium diacetate", NameKind::Preferred),
        ("sodium benzenesulfinate", NameKind::Preferred),
        ("potassium sodium butanedioate", NameKind::Preferred),
        ("potassium sodium succinate", NameKind::Retained),
        ("ammonium potassium hexanedioate", NameKind::Preferred),
        ("ammonium potassium adipate", NameKind::Retained),
        ("disodium carbonate", NameKind::Preferred),
        ("germanium tetraacetate", NameKind::Preferred),
        (
            "3,3′-spirobi[[2,4,3]benzodioxaplumbepine]-1,1′,5,5′-tetrone",
            NameKind::Preferred,
        ),
        ("potassium 6-carboxyhexanoate", NameKind::Preferred),
        ("potassium hydrogen heptanedioate", NameKind::Systematic),
        ("ammonium 3-carboxypropanoate", NameKind::Preferred),
        ("ammonium hydrogen butanedioate", NameKind::Systematic),
        ("ammonium hydrogen succinate", NameKind::Retained),
        (
            "sodium hydrogen 2-(carboxylatomethyl)benzoate",
            NameKind::Preferred,
        ),
        (
            "potassium sodium hydrogen propane-1,2,3-tricarboxylate",
            NameKind::Preferred,
        ),
        ("antimony tris(3-carboxypropanoate)", NameKind::Preferred),
        ("antimony tris(hydrogen butanedioate)", NameKind::Systematic),
        ("sodium hydrogen carbonate", NameKind::Preferred),
        ("potassium hydrogen methylphosphonate", NameKind::Preferred),
        ("sodium dihydrogenphosphate", NameKind::Systematic),
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(kind),
            })
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section.starts_with("P-65.6")),
            "{name}: {:?}",
            parsed.decisions
        );
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind,
                },
            )
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(named.name, name);
    }
}
