use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

#[test]
fn p656333_all_identical_and_different_anion_names_are_public() {
    for (name, kind) in [
        ("ethane-1,2-diyl diacetate", NameKind::Preferred),
        ("propane-1,3-diyl dipropanoate", NameKind::Preferred),
        ("butane-1,4-diyl diacetate", NameKind::Preferred),
        ("pentane-1,5-diyl dibutanoate", NameKind::Preferred),
        ("propane-1,3-diyl bis(chloroacetate)", NameKind::Preferred),
        (
            "1,2-phenylene di(propan-3,1-yl) diacetate",
            NameKind::Preferred,
        ),
        ("methylene acetate formate", NameKind::Preferred),
        ("(formyloxy)methyl acetate", NameKind::Systematic),
        ("1,4-phenylene acetate dichloroacetate", NameKind::Preferred),
        ("4-(acetyloxy)phenyl dichloroacetate", NameKind::Systematic),
        (
            "propane-1,2,3-triyl 1,2-diacetate 3-propanoate",
            NameKind::Preferred,
        ),
        ("2,3-bis(acetyloxy)propyl propanoate", NameKind::Systematic),
        (
            "propane-1,2,3-triyl 2-acetate 1-hexadecanoate 3-[(9Z)-octadec-9-enoate]",
            NameKind::Preferred,
        ),
        (
            "2-(acetyloxy)-3-(hexadecanoyloxy)propyl (9Z)-octadec-9-enoate",
            NameKind::Systematic,
        ),
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(kind),
            })
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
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
