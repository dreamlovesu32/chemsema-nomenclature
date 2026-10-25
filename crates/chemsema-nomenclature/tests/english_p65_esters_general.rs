use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

#[test]
fn p65631_p65632_all_displayed_esters_and_alternatives_are_public() {
    for (name, kind) in [
        ("trimethylsilyl acetate", NameKind::Preferred),
        (
            "S-(trimethylgermyl) ethanesulfonothioate",
            NameKind::Preferred,
        ),
        ("ethyl acetate", NameKind::Preferred),
        ("methyl propanoate", NameKind::Preferred),
        ("ethyl butanoate", NameKind::Preferred),
        ("propyl pentanoate", NameKind::Preferred),
        ("ethyl methyl butanedioate", NameKind::Preferred),
        ("methyl cyclohexanecarboxylate", NameKind::Preferred),
        ("methyl 4-ethylbenzene-1-sulfonate", NameKind::Preferred),
        ("propane-1,2,3-triyl triacetate", NameKind::Preferred),
        (
            "dimethyl 1,4-phenylene dipropanedioate",
            NameKind::Preferred,
        ),
        (
            "1,4-phenylene di(methyl propanedioate)",
            NameKind::Systematic,
        ),
        (
            "ethyl methyl 1,4-phenylene dipropanedioate",
            NameKind::Preferred,
        ),
        (
            "3-ethoxy-N,N,N-trimethyl-3-oxopropan-1-aminium bromide",
            NameKind::Preferred,
        ),
        (
            "[2-(ethoxycarbonyl)ethyl]tri(methyl)ammonium bromide",
            NameKind::Systematic,
        ),
        (
            "(3-ethoxy-3-oxopropyl)tri(methyl)azanium bromide",
            NameKind::Retained,
        ),
        ("3-(benzoyloxy)propanoic acid", NameKind::Preferred),
        (
            "3-[(phenylcarbonyl)oxy]propanoic acid",
            NameKind::Systematic,
        ),
        ("2-(acetyloxy)ethane-1-sulfonic acid", NameKind::Preferred),
        ("2-acetoxyethanesulfonic acid", NameKind::Systematic),
        (
            "methyl 4-(phenoxysulfinothioyl)naphthalene-1-carboxylate",
            NameKind::Preferred,
        ),
        (
            "methyl 4-[(phenylsulfanyl)sulfonyl]naphthalene-1-carboxylate",
            NameKind::Preferred,
        ),
        (
            "ethyl 2-[(ethoxycarbonyl)oxy]-4,4-dimethyl-3-oxopentanoate",
            NameKind::Preferred,
        ),
        (
            "3-[(pyridine-3-carbonyl)oxy]propanoic acid",
            NameKind::Preferred,
        ),
        ("3-(nicotinoyloxy)propanoic acid", NameKind::Systematic),
        (
            "[(quinoline-2-carbonyl)oxy]acetic acid",
            NameKind::Preferred,
        ),
        (
            "[(quinolin-2-ylcarbonyl)oxy]acetic acid",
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

#[test]
fn p656331_remaining_monoesters_and_rejected_substitutive_names_are_public() {
    for (name, kind) in [
        ("tert-butyl octanoate", NameKind::Preferred),
        ("1,1-dimethylethyl octanoate", NameKind::Systematic),
        (
            "S-(2-cyanoethyl) cyclohexanesulfinothioate",
            NameKind::Preferred,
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
            .unwrap();
        // P-65.6.3.3.1/P-12: the General source remains admissible;
        // a General-use request also permits the actual retained-child PIN.
        if name=="1,1-dimethylethyl octanoate" {
            let target=chemsema_nomenclature::smiles::parse_smiles("CCCCCCCC(=O)OC(C)(C)C").unwrap();
            assert!(parsed.graph.is_isomorphic_to(&target).unwrap());
            assert_eq!(named.name,"tert-butyl octanoate");
            assert!(EnglishIupac2013Engine.parse_name(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).is_err());
        }else{assert_eq!(named.name, name);}
    }
    for rejected in [
        "3-[(cyclohexanesulfinyl)sulfanyl]propanenitrile",
        "3-[(cyclohexylsulfinyl)sulfanyl]propanenitrile",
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
