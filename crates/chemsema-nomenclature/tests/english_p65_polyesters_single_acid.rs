use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

#[test]
fn p656332_all_names_and_rejections_are_public() {
    for (name, kind) in [
        ("dimethyl butanedioate", NameKind::Preferred),
        ("diethyl pentanedioate", NameKind::Preferred),
        ("ethyl propyl hexanedioate", NameKind::Preferred),
        ("butyl methyl heptanedioate", NameKind::Preferred),
        ("dimethyl succinate", NameKind::Retained),
        ("ethyl methyl propanedioate", NameKind::Preferred),
        ("ethyl methyl malonate", NameKind::Retained),
        ("ethyl methyl butanedioate", NameKind::Preferred),
        ("trimethyl butane-1,1,3-tricarboxylate", NameKind::Preferred),
        (
            "1,1-diethyl 3-methyl butane-1,1,3-tricarboxylate",
            NameKind::Preferred,
        ),
        (
            "dimethyl 2,6-dimethyl-4-(2-nitrophenyl)-1,4-dihydropyridine-3,5-dicarboxylate",
            NameKind::Preferred,
        ),
        (
            "4-[(3-ethoxy-3-oxopropanoyl)oxy]phenyl methyl butanedioate",
            NameKind::Preferred,
        ),
        ("dimethyl 3,3′-oxydibenzoate", NameKind::Preferred),
        ("3,3′-oxybis(methyl benzoate)", NameKind::Systematic),
        ("ethyl methyl 3,3′-oxydibenzoate", NameKind::Preferred),
        (
            "dimethyl butanedioylbis(oxy-2,1-phenylene)dibutanedioate",
            NameKind::Preferred,
        ),
        (
            "butanedioylbis(oxy-2,1-phenylene) bis(methyl butanedioate)",
            NameKind::Systematic,
        ),
        (
            "methyl 2-chloro-5-[3-(ethoxycarbonyl)phenoxy]benzoate",
            NameKind::Preferred,
        ),
        (
            "1′-ethyl 1-methyl 6-chloro-3,3′-oxydibenzoate",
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
        if kind==NameKind::Systematic {
            // P-65.6.3.3.2.2/P-12: a General source may be renamed
            // by the selected Preferred method. Check independent complete
            // structures rather than requiring one General spelling back.
            let targets:serde_json::Value=serde_json::from_str(include_str!("data/polyester_general_source_targets.json")).unwrap();
            let row=targets["cases"].as_array().unwrap().iter().find(|r|r["name"].as_str()==Some(name)).unwrap();
            let gold:chemsema_nomenclature::graph::ChemicalGraphV1=serde_json::from_value(row["graph"].clone()).unwrap();
            assert!(parsed.graph.is_isomorphic_to(&gold).unwrap(),"{name}");
            let renamed=EnglishIupac2013Engine.parse_name(&NameInput {name:named.name.clone(),language:NamingLanguage::English,kind:Some(named.kind)}).unwrap();
            assert!(renamed.graph.is_isomorphic_to(&gold).unwrap(),"{}",named.name);
        }else{assert_eq!(named.name,name);}
    }
    for rejected in [
        "ethyl 4-[(4-methoxy-4-oxobutanoyl)oxy]phenyl propanedioate",
        "bis{2-[(4-methoxy-4-oxobutanoyl)oxy]phenyl} butanedioate",
        "ethyl 3-[4-chloro-3-(methoxycarbonyl)phenoxy]benzoate",
    ] {
        assert!(
            EnglishIupac2013Engine
                .parse_name(&NameInput {
                    name: rejected.into(),
                    language: NamingLanguage::English,
                    kind: Some(NameKind::Preferred),
                })
                .is_err(),
            "{rejected}"
        );
    }
}
