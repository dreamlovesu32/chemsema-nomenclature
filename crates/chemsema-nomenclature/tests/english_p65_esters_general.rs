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

#[test]
fn grouped_general_multiplier_preserves_the_acid_unit_and_the_pin() {
    use chemsema_nomenclature::{analyze_name,chemistry,smiles,structure_to_name,english::general::NameDesignation};
    for (smiles,source,pin) in [
        ("COC(=O)CC(=O)Oc1ccc(OC(=O)CC(=O)OC)cc1","1,4-phenylene di(methyl propanedioate)","dimethyl 1,4-phenylene dipropanedioate"),
        ("COC(=O)CC(=O)Oc1cccc(OC(=O)CC(=O)OC)c1","1,3-phenylene di(methyl propanedioate)","dimethyl 1,3-phenylene dipropanedioate"),
        ("COC(=O)CCC(=O)Oc1ccc(OC(=O)CCC(=O)OC)cc1","1,4-phenylene bis(methyl butanedioate)","dimethyl 1,4-phenylene dibutanedioate"),
    ] {
        let mut target=smiles::parse_smiles(smiles).unwrap();
        for _ in 0..2 {
            for (kind,word) in [(NameKind::Preferred,pin),(NameKind::Systematic,source)] {
                let n=structure_to_name(&target,&NamingOptions{language:NamingLanguage::English,kind}).unwrap();
                assert_eq!(n.name,word);
            }
            target.atoms.rotate_left(5);target.bonds.reverse();
        }
        for kind in [NameKind::Preferred,NameKind::Systematic] {
            let a=analyze_name(&NameInput{name:source.into(),language:NamingLanguage::English,kind:Some(kind)},&Default::default()).unwrap();
            assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&target).unwrap());
            assert_eq!(a.supplied.designation,Some(NameDesignation::GeneralSystematic));
            assert_eq!(a.input_requirement.is_ok(),kind==NameKind::Systematic);
        }
    }
}
