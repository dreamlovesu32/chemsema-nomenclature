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
        ("methyl propanoate", NameKind::Preferred),
        ("ethyl butanoate", NameKind::Preferred),
        ("propyl pentanoate", NameKind::Preferred),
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
        // P-65.6.3.2.3: see the independent aminium ester tests
        // below for all three forms, including strict category checks.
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
        // P-12/P-65.6.3.2.3: these printed General alternatives
        // have no distinct General renderer. Check both the independent
        // target and the chosen functional-parent spelling.
        let alternative=match name {
            "2-acetoxyethanesulfonic acid"=>Some(("CC(=O)OCCS(=O)(=O)O","2-(acetyloxy)ethane-1-sulfonic acid")),
            "3-(nicotinoyloxy)propanoic acid"=>Some(("O=C(O)CCOC(=O)c1cccnc1","3-[(pyridine-3-carbonyl)oxy]propanoic acid")),
            "[(quinolin-2-ylcarbonyl)oxy]acetic acid"=>Some(("O=C(O)COC(=O)c1nc2ccccc2cc1","[(quinoline-2-carbonyl)oxy]acetic acid")),
            _=>None,
        };
        if let Some((sm,pin))=alternative {
            let target=chemsema_nomenclature::smiles::parse_smiles(sm).unwrap();
            assert!(parsed.graph.is_isomorphic_to(&target).unwrap(),"{name}");
            assert_eq!(named.name,pin);
        } else {assert_eq!(named.name, name);}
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


#[test]
fn aminium_ester_keeps_the_charged_suffix_and_real_ester_components() {
    use chemsema_nomenclature::{smiles,structure_to_name,analyze_name,english::ionic_plan::plan_ionic_graph};
    for (sm,word) in [
        ("CCOC(=O)CC[N+](C)(C)C.[Br-]","3-ethoxy-N,N,N-trimethyl-3-oxopropan-1-aminium bromide"),
        ("COC(=O)C[N+](C)(C)C.[Cl-]","2-methoxy-N,N,N-trimethyl-2-oxoethan-1-aminium chloride"),
        ("CCCOC(=O)CCC[N+](C)(C)C.[I-]","N,N,N-trimethyl-4-oxo-4-propoxybutan-1-aminium iodide"),
        ("CCOC(=O)CC[N+](CCCC)(C)C.[Br-]","N-(3-ethoxy-3-oxopropyl)-N,N-dimethylbutan-1-aminium bromide"),
        ("CCOC(=O)CC[NH3+].[Cl-]","3-ethoxy-3-oxopropan-1-aminium chloride"),
        ("CCOC(=O)CC[NH2+]C.[Br-]","3-ethoxy-N-methyl-3-oxopropan-1-aminium bromide"),
        ("CCOC(=O)CC[NH+](C)C.[Cl-]","3-ethoxy-N,N-dimethyl-3-oxopropan-1-aminium chloride"),
        ("COC(=O)CC[N+](CC)(C)C.[Br-]","N-ethyl-3-methoxy-N,N-dimethyl-3-oxopropan-1-aminium bromide"),
        ("CCOC(=O)C(Cl)C[N+](C)(C)C.[Cl-]","2-chloro-3-ethoxy-N,N,N-trimethyl-3-oxopropan-1-aminium chloride"),
    ] {
        let mut g=smiles::parse_smiles(sm).unwrap();
        let plan=plan_ionic_graph(&g).unwrap().unwrap();
        assert!(plan.components().iter().any(|c| c.is_aminium()));
        let n=plan.render(NameKind::Preferred).unwrap();
        assert!(n.decisions.iter().any(|d|d.source_section=="P-65.6.3.2.3"));
        assert_eq!(n.name,word);
        for _ in 0..2 {
            let opts=NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred};
            assert_eq!(structure_to_name(&g,&opts).unwrap().name,word);
            g.atoms.rotate_left(3);
            g.bonds.reverse();
            g.components.reverse();
            for b in &mut g.bonds {b.atoms.reverse();}
        }
        let a=analyze_name(&NameInput{name:word.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)},&Default::default()).unwrap();
        assert!(a.input_requirement.is_ok(),"{word}");
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
    }
}
#[test]
fn ammonium_and_azanium_alternatives_do_not_confer_retained_status_on_salts() {
    use chemsema_nomenclature::{smiles,structure_to_name,analyze_name,english::general::NameDesignation};
    let g=smiles::parse_smiles("CCOC(=O)CC[N+](C)(C)C.[Br-]").unwrap();
    let pin="3-ethoxy-N,N,N-trimethyl-3-oxopropan-1-aminium bromide";
    for word in ["[2-(ethoxycarbonyl)ethyl]tri(methyl)ammonium bromide","(3-ethoxy-3-oxopropyl)tri(methyl)azanium bromide"] {
        for kind in [NameKind::Systematic,NameKind::Preferred,NameKind::Retained] {
            let a=analyze_name(&NameInput{name:word.into(),language:NamingLanguage::English,kind:Some(kind)},&Default::default()).unwrap();
            assert_eq!(a.supplied.designation,Some(NameDesignation::GeneralSystematic));
            assert_eq!(a.input_requirement.is_ok(),kind==NameKind::Systematic);
            assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
            assert_eq!(a.parsed.canonical_name,pin);
        }
    }
    let options=NamingOptions{language:NamingLanguage::English,kind:NameKind::Systematic};
    assert_eq!(structure_to_name(&g,&options).unwrap().name,pin);
    assert!(structure_to_name(&g,&NamingOptions{kind:NameKind::Retained,..options}).is_err());
    let neutral=smiles::parse_smiles("CCOC(=O)CCN(C)C").unwrap();
    assert_eq!(structure_to_name(&neutral,&options).unwrap().name,"ethyl 3-(dimethylamino)propanoate");
}

#[test]
fn ester_sources_use_independent_acid_and_organyl_components() {
    use chemsema_nomenclature::{analyze_name,chemistry,smiles,structure_to_name,english::general::NameDesignation};
    for (sm,pin) in [
        ("CCOC(=O)C","ethyl acetate"),
        ("COC(=O)CCC(=O)OCC","ethyl methyl butanedioate"),
        ("CCCCCCCC(=O)OC(C)(C)C","tert-butyl octanoate"),
        ("CCOC(=O)C1CC1","ethyl cyclopropanecarboxylate"),
        ("COC(=O)C1CCCCC1","methyl cyclohexanecarboxylate"),
        ("COC(=O)C1CCCCCC1","methyl cycloheptanecarboxylate"),
        ("COC(=O)C1CC(Cl)CC1","methyl 3-chlorocyclopentane-1-carboxylate"),
        ("CCOC(=O)C1CCC(C)CC1","ethyl 4-methylcyclohexane-1-carboxylate"),
        ("O=C(O)CCOC(=O)c1ccccc1","3-(benzoyloxy)propanoic acid"),
    ] {
        let mut target=smiles::parse_smiles(sm).unwrap();
        let opts=NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred};
        let a=analyze_name(&NameInput{name:pin.into(),language:opts.language,kind:Some(opts.kind)},&Default::default()).unwrap();
        assert_eq!(a.supplied.designation,Some(NameDesignation::Preferred),"{pin}");
        assert!(a.input_requirement.is_ok());
        assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&target).unwrap(),"{pin}");
        for _ in 0..2 {
            assert_eq!(structure_to_name(&target,&opts).unwrap().name,pin);
            target.atoms.swap(2,5);
            target.bonds.reverse();
            for b in &mut target.bonds { b.atoms.reverse(); }
        }
    }
}

#[test]
fn benzoyloxy_general_sources_retain_their_own_qualification() {
    use chemsema_nomenclature::{analyze_name,chemistry,smiles,structure_to_name,english::general::NameDesignation};
    let target=smiles::parse_smiles("O=C(O)CCOC(=O)c1ccccc1").unwrap();
    let functional="3-hydroxypropanoic acid benzoate";
    for source in ["3-[(phenylcarbonyl)oxy]propanoic acid",functional] {
        for kind in [NameKind::Systematic,NameKind::Preferred] {
            let a=analyze_name(&NameInput{name:source.into(),language:NamingLanguage::English,kind:Some(kind)},&Default::default()).unwrap();
            assert_eq!(a.supplied.designation,Some(NameDesignation::GeneralSystematic));
            assert_eq!(a.input_requirement.is_ok(),kind==NameKind::Systematic);
            assert_eq!(a.parsed.canonical_name,"3-(benzoyloxy)propanoic acid");
            assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&target).unwrap());
        }
    }
    assert_eq!(structure_to_name(&target,&NamingOptions{language:NamingLanguage::English,kind:NameKind::Systematic}).unwrap().name,functional);
}

#[test]
fn fused_ester_suffix_and_sulfur_prefix_keep_distinct_peripheral_sites() {
    use chemsema_nomenclature::{smiles,structure_to_name,analyze_name};
    let opts=NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred};
    for (word,fragment) in [
        ("(phenoxysulfinothioyl)","S(=S)Oc3ccccc3"),
        ("[(phenylsulfanyl)sulfonyl]","S(=O)(=O)Sc3ccccc3"),
    ] {
        // P-65.6.3.2.3, p.615: both substituents are alpha to the
        // fusion bond. The old adjacent graph has a beta carboxylate.
        for (sm,unit,acid,sub) in [
            ("COC(=O)c1ccc(X)c2ccccc12","methyl",1,4),
            ("COC(=O)c1ccc2ccccc2c1X","methyl",2,1),
            ("CCOC(=O)c1c(X)ccc2ccccc12","ethyl",1,2),
            ("CCCOC(=O)c1cc(X)cc2ccccc12","propyl",1,3),
        ] {
            let name=format!("{unit} {sub}-{word}naphthalene-{acid}-carboxylate");
            let mut target=smiles::parse_smiles(&sm.replace('X',fragment)).unwrap();
            let a=analyze_name(&NameInput {name:name.clone(),language:opts.language,kind:Some(opts.kind)},&Default::default()).unwrap();
            assert!(a.input_requirement.is_ok());
            assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap(),"{name}");
            for _ in 0..2 {
                let n=structure_to_name(&target,&opts).unwrap();
                assert_eq!(n.name,name);
                assert!(n.decisions.iter().any(|d|d.source_section.contains("P-25.3.3.1.1")));
                target.atoms.swap(5,10);
                target.bonds.reverse();
                for b in &mut target.bonds {b.atoms.reverse();}
            }
        }
        let kekule=smiles::parse_smiles(&format!("COC(=O)C1=CC=C({fragment})C2=CC=CC=C12")).unwrap();
        assert_eq!(structure_to_name(&kekule,&opts).unwrap().name,format!("methyl 4-{word}naphthalene-1-carboxylate"));
        let a=analyze_name(&NameInput {name:format!("methyl 4-{word}naphthalene-3-carboxylate"),language:opts.language,kind:Some(opts.kind)},&Default::default()).unwrap();
        assert!(a.input_requirement.is_err());
        assert_eq!(a.parsed.canonical_name,format!("methyl 1-{word}naphthalene-2-carboxylate"));
    }
}

#[test]
fn carbonate_prefix_retains_both_oxygens_and_the_independent_senior_group() {
    use chemsema_nomenclature::{smiles,structure_to_name,analyze_name,chemistry};
    let opts=NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred};
    for (sm,word) in [
        ("CCOC(=O)C(OC(=O)OCC)C(=O)C(C)(C)C","ethyl 2-[(ethoxycarbonyl)oxy]-4,4-dimethyl-3-oxopentanoate"),
        ("COC(=O)C(OC(=O)OCC)C","methyl 2-[(ethoxycarbonyl)oxy]propanoate"),
        ("CCOC(=O)C(OC(=O)OC)C","ethyl 2-[(methoxycarbonyl)oxy]propanoate"),
        ("CCCOC(=O)CCOC(=O)OCC","propyl 3-[(ethoxycarbonyl)oxy]propanoate"),
        ("CCOC(=O)C(Cl)COC(=O)OC","ethyl 2-chloro-3-[(methoxycarbonyl)oxy]propanoate"),
        ("O=C(O)CCOC(=O)OCC","3-[(ethoxycarbonyl)oxy]propanoic acid"),
        ("COC(=O)COC(=O)OCC","methyl [(ethoxycarbonyl)oxy]acetate"),
        ("COC(=O)c1ccc(OC(=O)OCC)cc1","methyl 4-[(ethoxycarbonyl)oxy]benzoate"),
        ("COC(=O)C(OC(=O)OCC)COC(=O)OCC","methyl 2,3-bis[(ethoxycarbonyl)oxy]propanoate"),
        ("CCOC(=O)OCCOC(=O)C","2-[(ethoxycarbonyl)oxy]ethyl acetate"),
    ] {
        let mut target=smiles::parse_smiles(sm).unwrap();
        let a=analyze_name(&NameInput {name:word.into(),language:opts.language,kind:Some(opts.kind)},&Default::default()).unwrap();
        assert!(a.input_requirement.is_ok(),"{word}");
        assert!(chemistry::same_benzene_core_representation(&target,&a.parsed.graph).unwrap(),"{word}");
        for _ in 0..2 {
            let n=structure_to_name(&target,&opts).unwrap();
            assert_eq!(n.name,word);
            assert!(n.decisions.iter().any(|d|d.source_section.contains("P-42.2")));
            assert!(n.decisions.iter().any(|d|d.source_section=="P-65.6.3.2.3"));
            target.atoms.swap(1,6);
            target.atoms.rotate_left(4);
            target.bonds.reverse();
            for b in &mut target.bonds {b.atoms.reverse();}
        }
    }
}

#[test]
fn carbonate_syntax_and_reconnection_controls() {
    use chemsema_nomenclature::{smiles,structure_to_name,analyze_name,name_to_structure};
    let opts=NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred};
    let input=|name:&str|NameInput {name:name.into(),language:opts.language,kind:Some(opts.kind)};
    let carbonate=smiles::parse_smiles("COC(=O)C(OC(=O)OCC)C").unwrap();
    for word in ["methyl 2-((ethoxycarbonyl)oxy)propanoate","methyl 2-(ethoxycarbonyloxy)propanoate"] {
        let a=analyze_name(&input(word),&Default::default()).unwrap();
        assert!(a.input_requirement.is_err());
        assert!(a.parsed.graph.is_isomorphic_to(&carbonate).unwrap());
    }
    assert!(name_to_structure(&input("methyl 2-[(diethoxycarbonyl)oxy]propanoate")).is_err());
    let direct=analyze_name(&input("methyl 2-(ethoxycarbonyl)propanoate"),&Default::default()).unwrap();
    assert!(direct.input_requirement.is_err());
    assert!(!direct.parsed.graph.is_isomorphic_to(&carbonate).unwrap());
    assert!(direct.parsed.graph.is_isomorphic_to(&smiles::parse_smiles("COC(=O)C(C(=O)OCC)C").unwrap()).unwrap());
    let cyclic=smiles::parse_smiles("COC(=O)C1COC(=O)O1").unwrap();
    assert!(chemsema_nomenclature::english::plan::plan_organic_graph(&cyclic).unwrap().is_none());
    let pure=smiles::parse_smiles("CCOC(=O)OC").unwrap();
    assert_eq!(structure_to_name(&pure,&opts).unwrap().name,"ethyl methyl carbonate");
}
