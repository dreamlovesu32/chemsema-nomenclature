//! P65.6.3.3.3/P15.3.1.2.2/P29.4.2: independent complete structures.
use chemsema_nomenclature::*;
#[test]
fn actual_compound_organyl_components_name_without_complete_molecule_tables() {
 let data:serde_json::Value=serde_json::from_str(include_str!("data/compound_polyol_targets.json")).unwrap();
 for row in data["cases"].as_array().unwrap() {
  let graph:ChemicalGraphV1=serde_json::from_value(row["graph"].clone()).unwrap();
  let n=structure_to_name_with_context(&graph,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred},NameInterpretationContext::Molecular).unwrap();
  assert_eq!(n.name,row["name"].as_str().unwrap());
 }
}
#[test]
fn compound_organyl_grammar_constructs_independent_complete_targets() {
 let data:serde_json::Value=serde_json::from_str(include_str!("data/compound_polyol_targets.json")).unwrap();
 for row in data["cases"].as_array().unwrap() {
  let gold:ChemicalGraphV1=serde_json::from_value(row["graph"].clone()).unwrap();
  let parsed=name_to_structure(&NameInput {name:row["name"].as_str().unwrap().into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();
  assert!(parsed.graph.is_isomorphic_to(&gold).unwrap());
 }
}

fn permute_ester(g: &mut ChemicalGraphV1, seed: usize) {
  let map=g.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("unrelated-{}",(i*17+seed)%997))).collect::<std::collections::BTreeMap<_,_>>();
  for a in &mut g.atoms {a.id=map[&a.id].clone();}for b in &mut g.bonds {b.atoms=b.atoms.clone().map(|a|map[&a].clone());b.atoms.reverse();}for c in &mut g.components {c.atoms=c.atoms.iter().map(|a|map[a].clone()).collect();c.atoms.reverse();}
  g.atoms.sort_by_key(|a|(a.id.len()+seed,a.id.clone()));let n=g.atoms.len();g.atoms.rotate_left((seed*7+3)%n);g.bonds.reverse();
}
#[test]
fn compound_numbering_and_arm_ownership_ignore_arbitrary_storage() {
 let data:serde_json::Value=serde_json::from_str(include_str!("data/compound_polyol_targets.json")).unwrap();
 for row in data["cases"].as_array().unwrap() {for seed in 0..3 {
  let mut g:ChemicalGraphV1=serde_json::from_value(row["graph"].clone()).unwrap();
  permute_ester(&mut g, seed);
  let named=structure_to_name_with_context(&g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred},NameInterpretationContext::Molecular).unwrap();assert_eq!(named.name,row["name"].as_str().unwrap());
 }}
}
#[test]
fn reversed_local_arm_locants_keep_structure_without_preferred_qualification() {
 let data:serde_json::Value=serde_json::from_str(include_str!("data/compound_polyol_targets.json")).unwrap();let gold:ChemicalGraphV1=serde_json::from_value(data["cases"][0]["graph"].clone()).unwrap();
 let word="1,2-phenylenedi(propane-1,3-diyl) diacetate";
 let p=name_to_structure(&NameInput {name:word.into(),language:NamingLanguage::English,kind:None}).unwrap();assert!(p.graph.is_isomorphic_to(&gold).unwrap());
 assert!(name_to_structure(&NameInput {name:word.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).is_err());
}
#[test]
fn identical_monoacids_keep_longer_alcohol_arm() {
 let gold=smiles::parse_smiles("CC(=O)OCCc1ccccc1CCCOC(=O)C").unwrap();
 let opts=NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred};
 let n=structure_to_name_with_context(&gold,&opts,NameInterpretationContext::Molecular).unwrap();
 assert_eq!(n.name,"3-{2-[2-(acetyloxy)ethyl]phenyl}propyl acetate");
 let p=name_to_structure(&NameInput {name:n.name,language:opts.language,kind:Some(opts.kind)}).unwrap();
 assert!(chemistry::same_benzene_core_representation(&p.graph,&gold).unwrap());

}

#[test]
fn nonterminal_arm_source_does_not_silently_become_the_terminal_chain() {
 let e=name_to_structure(&NameInput {name:"1,2-phenylenedi(propane-2,1-diyl) diacetate".into(),language:NamingLanguage::English,kind:None}).unwrap_err();assert!(matches!(e,NamingFailure::Unresolved {..}));
}

#[test]
fn geminal_equal_arms_keep_the_other_ester_in_a_ring_prefix() {
    for (sm,name) in [
        ("C1(CCCOC(=O)C)(CCCOC(=O)C)C(CCCOC=O)CCCC1","2-[3-(formyloxy)propyl]cyclohexane-1,1-diyldi(propane-3,1-diyl) diacetate"),
        ("C1(CCOC(=O)CC)(CCOC(=O)CC)CC(CCOC(=O)C)CC1","3-[2-(acetyloxy)ethyl]cyclopentane-1,1-diyldi(ethane-2,1-diyl) dipropanoate"),
    ] {
        let gold=smiles::parse_smiles(sm).unwrap();
        let plan=english::ester_owner::plan_alcohol_polyester(&gold).unwrap().unwrap();
        assert_eq!(plan.graph(),&gold);
        assert_eq!(plan.arms.len(),2);
        let mut shuffled=gold.clone();
        shuffled.atoms.rotate_left(5);
        shuffled.bonds.reverse();
        for b in &mut shuffled.bonds {b.atoms.reverse();}
        assert_eq!(english::ester_owner::plan_alcohol_polyester(&shuffled).unwrap().unwrap().render(NameKind::Preferred).unwrap().name,name);
        let opts=NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred};
        assert_eq!(plan.render(opts.kind).unwrap().name,name);
        assert_eq!(structure_to_name(&gold,&opts).unwrap().name,name);
        let source=NameInput {name:name.into(),language:opts.language,kind:Some(opts.kind)};
        let a=analyze_name(&source,&Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&gold).unwrap());
        assert!(a.input_requirement.is_ok(),"{:?}",a.supplied);
    }
}

#[test]
fn central_prefix_marks_and_arm_direction_are_qualified_separately() {
    let gold=smiles::parse_smiles("C1(CCCOC(=O)C)(CCCOC(=O)C)C(CCCOC=O)CCCC1").unwrap();
    for name in [
        "2-(3-(formyloxy)propyl)cyclohexane-1,1-diyldi(propane-3,1-diyl) diacetate",
        "2-[3-(formyloxy)propyl]cyclohexane-1,1-diyldi(propane-1,3-diyl) diacetate",
        "6-[3-(formyloxy)propyl]cyclohexane-1,1-diyldi(propane-3,1-diyl) diacetate",
    ] {
        let source=NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
        let a=analyze_name(&source,&Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&gold).unwrap());
        assert!(a.input_requirement.is_err(),"{name}");
    }
}

#[test]
fn dioyl_oxygen_bridges_are_general_sources_for_real_polyesters() {
    for (word,sm,pin) in [
        ("propanedioylbis(oxyethane-2,1-diyl) diacetate","CC(=O)OCCOC(=O)CC(=O)OCCOC(=O)C","bis[2-(acetyloxy)ethyl] propanedioate"),
        ("butanedioylbis(oxyethane-2,1-diyl) acetate propanoate","CC(=O)OCCOC(=O)CCC(=O)OCCOC(=O)CC","2-(acetyloxy)ethyl 2-(propanoyloxy)ethyl butanedioate"),
        ("pentanedioylbis(oxypropane-3,1-diyl) diacetate","CC(=O)OCCCOC(=O)CCCC(=O)OCCCOC(=O)C","bis[3-(acetyloxy)propyl] pentanedioate"),
    ] {
        let gold=smiles::parse_smiles(sm).unwrap();
        let mut source=NameInput {name:word.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)};
        let a=analyze_name(&source,&Default::default()).unwrap_or_else(|e|panic!("{word} {e:?}"));
        assert!(a.parsed.graph.is_isomorphic_to(&gold).unwrap());
        assert_eq!(a.supplied.designation,Some(english::general::NameDesignation::GeneralSystematic));
        assert!(name_to_structure(&source).unwrap().graph.is_isomorphic_to(&gold).unwrap());
        source.kind=Some(NameKind::Preferred);assert!(name_to_structure(&source).is_err());
        assert_eq!(structure_to_name(&gold,&NamingOptions{language:source.language,kind:NameKind::Preferred}).unwrap().name,pin);
    }
}

#[test]
fn dioyl_source_distinguishes_word_order_direction_and_true_attachment() {
    for (word,sm) in [
        ("butanedioylbis(oxyethane-2,1-diyl) propanoate acetate","CC(=O)OCCOC(=O)CCC(=O)OCCOC(=O)CC"),
        ("propanedioylbis(oxyethane-1,2-diyl) diacetate","CC(=O)OCCOC(=O)CC(=O)OCCOC(=O)C"),
        ("propanedioylbis(oxyethane-2,1-diyl) acetate acetate","CC(=O)OCCOC(=O)CC(=O)OCCOC(=O)C"),
    ] {
        let source=NameInput {name:word.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)};
        let a=analyze_name(&source,&Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&smiles::parse_smiles(sm).unwrap()).unwrap());
        assert!(a.input_requirement.is_err(),"{word}");
    }
    for word in [
        "propanedioylbis(oxypropane-2,1-diyl) diacetate",
        "propanedioylbis(oxyethane-2,1-diyl) triacetate",
        "butanedioylbis(oxyethane-2,1-diyl) 4-acetate 6-propanoate",
    ] {
        assert!(name_to_structure(&NameInput {name:word.into(),language:NamingLanguage::English,kind:None}).is_err(),"{word}");
    }
}

#[test]
fn different_anions_on_equivalent_compound_alcohol_sites_need_no_flattened_locants(){
 let opts=NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred};
 for (sm,name,other) in [
 ("CC(=O)OCCCc1ccccc1CCCOC(=O)CC","1,2-phenylenedi(propane-3,1-diyl) acetate propanoate","1,2-phenylenedi(propane-3,1-diyl) propanoate acetate"),
 ("CCCC(=O)OCCc1ccc(CCOC(=O)C)cc1","1,4-phenylenedi(ethane-2,1-diyl) acetate butanoate","1,4-phenylenedi(ethane-2,1-diyl) butanoate acetate")
 ] {
 let mut g=smiles::parse_smiles(sm).unwrap();g.atoms.rotate_left(5);g.bonds.reverse();
 let n=structure_to_name(&g,&opts).unwrap_or_else(|e|panic!("{name} {e:?}"));assert_eq!(n.name,name);
 for word in [name,other]{
 let input=NameInput{name:word.into(),language:opts.language,kind:Some(opts.kind)};
 let a=analyze_name(&input,&Default::default()).unwrap_or_else(|e|panic!("{word} {e:?}"));
 assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&g).unwrap());assert_eq!(a.input_requirement.is_ok(),word==name);
 }
 }
}

#[test]
fn compound_acid_assignment_rejects_ambiguous_and_flattened_positions(){
 let input=|name:&str|NameInput{name:name.into(),language:NamingLanguage::English,kind:None};
 let ambiguous="3-chloro-1,2-phenylenedi(propane-3,1-diyl) acetate propanoate";
 let error=name_to_structure(&input(ambiguous)).unwrap_err();
 assert!(matches!(error,NamingFailure::Ambiguous{..}),"{error:?}");
 let left=smiles::parse_smiles("CC(=O)OCCCc1c(Cl)cccc1CCCOC(=O)CC").unwrap();
 let right=smiles::parse_smiles("CCC(=O)OCCCc1c(Cl)cccc1CCCOC(=O)C").unwrap();
 assert!(!left.is_isomorphic_to(&right).unwrap());
 for word in ["1,2-phenylenedi(propane-3,1-diyl) 7-acetate 10-propanoate","3-chloro-1,2-phenylenedi(propane-3,1-diyl) 7-acetate 10-propanoate"]{
 assert!(name_to_structure(&input(word)).is_err(),"{word}");
 }
}

#[test]
fn unlike_acids_on_unequal_alcohol_arms_keep_the_selected_ring_or_chain() {
    let pin=NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred};
    for (word,sm) in [
        ("3-{2-[2-(acetyloxy)ethyl]phenyl}propyl propanoate","CC(=O)OCCc1ccccc1CCCOC(=O)CC"),
        ("3-{2-[2-(propanoyloxy)ethyl]phenyl}propyl acetate","CCC(=O)OCCc1ccccc1CCCOC(=O)C"),
        ("4-[2-(propanoyloxy)ethyl]phenyl acetate","CC(=O)Oc1ccc(CCOC(=O)CC)cc1"),
        ("4-[2-(acetyloxy)ethyl]phenyl propanoate","CCC(=O)Oc1ccc(CCOC(=O)C)cc1"),
        ("4-[2-(butanoyloxy)ethyl]cyclohexyl acetate","CC(=O)OC1CCC(CCOC(=O)CCC)CC1"),
        ("3-{2-[2-(acetyloxy)ethyl]cyclopentyl}propyl butanoate","CC(=O)OCCC1C(CCCOC(=O)CCC)CCC1"),
        ("3-{2-[3-(acetyloxy)propyl]-3-chlorophenyl}propyl propanoate","CC(=O)OCCCc1c(Cl)cccc1CCCOC(=O)CC"),
        ("3-{2-[3-(acetyloxy)propyl]-6-chlorophenyl}propyl propanoate","CCC(=O)OCCCc1c(Cl)cccc1CCCOC(=O)C"),
    ] {
        let mut g=smiles::parse_smiles(sm).unwrap();
        g.atoms.rotate_left(5);
        for bond in &mut g.bonds {bond.atoms.reverse();}
        let n=structure_to_name(&g,&pin).unwrap_or_else(|e|panic!("{sm}: {e:?}"));
        assert!(n.decisions.iter().any(|d|d.source_section.contains(if word.contains("chloro"){"P-45.5"}else{"P-44.3.2"})));
        assert_eq!(n.name,word);
        let input=NameInput{name:word.into(),language:pin.language,kind:Some(pin.kind)};
        let a=name_to_structure(&input).unwrap_or_else(|e|panic!("{word}: {e:?}"));
        assert!(chemistry::same_benzene_core_representation(&a.graph,&g).unwrap() || a.graph.is_isomorphic_to(&g).unwrap());
    }
}

#[test]
fn competing_ester_alcohol_source_must_bind_the_selected_oxygen() {
    for (sm,word) in [
        ("CC(=O)OCCc1ccccc1CCCOC(=O)CC","2-{2-[3-(propanoyloxy)propyl]phenyl}ethyl acetate"),
        ("CC(=O)Oc1ccc(CCOC(=O)CC)cc1","2-[4-(acetyloxy)phenyl]ethyl propanoate"),
        ("CC(=O)OCCCc1c(Cl)cccc1CCCOC(=O)CC","3-{2-chloro-6-[3-(propanoyloxy)propyl]phenyl}propyl acetate"),
    ] {
        let gold=smiles::parse_smiles(sm).unwrap();
        let input=NameInput{name:word.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
        let a=analyze_name(&input,&Default::default()).unwrap_or_else(|e|panic!("{word}: {e:?}"));
        assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&gold).unwrap());
        assert!(a.input_requirement.is_err(),"{word}");
    }
}

#[test]
fn nitroso_ester_arms_use_the_longer_alcohol_and_keep_both_nitrogens() {
    for (sm,name) in [
        ("CC(=O)OCCCCN(COC(C)=O)N=O","4-{[(acetyloxy)methyl](nitroso)amino}butyl acetate"),
        ("CCC(=O)OCCCN(CCOC(C)=O)N=O","3-{[2-(acetyloxy)ethyl](nitroso)amino}propyl propanoate"),
    ] {
        let mut g=smiles::parse_smiles(sm).unwrap();
        for _ in 0..2 {
            let n=structure_to_name(&g,&NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap();
            assert_eq!(n.name,name);
            assert!(n.decisions.iter().any(|d|d.source_section.contains("P-61.5.2")));
            g.atoms.rotate_left(5);g.bonds.reverse();
        }
        let a=analyze_name(&NameInput{name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)},&Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
        assert!(a.input_requirement.is_ok(),"{name} {:?}",a.input_requirement);
    }
}

#[test]
fn shorter_nitroso_alcohol_preserves_structure_without_borrowing_pin() {
    let g=smiles::parse_smiles("CC(=O)OCCCCN(COC(C)=O)N=O").unwrap();
    for word in ["{[4-(acetyloxy)butyl](nitroso)amino}methyl acetate","((4-acetoxybutyl)(nitroso)amino)methyl acetate"] {
        let a=analyze_name(&NameInput{name:word.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)},&Default::default()).unwrap_or_else(|e|panic!("{word}: {e:?}"));
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
        assert!(a.input_requirement.is_err(),"{word}");
    }
}

#[test]
fn nitroso_without_a_senior_group_keeps_the_amide_parent() {
    let name=NameInput{name:"N-nitrosomethanamine".into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
    assert!(name_to_structure(&name).is_err());
    let g=smiles::parse_smiles("CNN=O").unwrap();
    assert_eq!(structure_to_name(&g,&NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,"methylnitrous amide");
}

#[test]
fn equivalent_alcohol_arms_keep_the_bridge_and_substitution() {
    for (sm, name) in [
        (
            "CC(=O)OCCOCCOCCOC(C)=O",
            "ethane-1,2-diylbis(oxyethane-2,1-diyl) diacetate",
        ),
        (
            "CC(=O)OCCCOCCCOCCCOC(=O)CC",
            "propane-1,3-diylbis(oxypropane-3,1-diyl) acetate propanoate",
        ),
        (
            "CC(=O)OCOCOCOC(=O)C",
            "methylenebis(oxymethylene) diacetate",
        ),
        (
            "COC(=O)CCC(=O)OCCOCCOC(=O)CCC(=O)OC",
            "dimethyl oxydi(ethane-2,1-diyl) dibutanedioate",
        ),
        (
            "CCOC(=O)CCC(=O)OCCN(C)CCOC(=O)CCC(=O)OC",
            "ethyl methyl (methylazanediyl)di(ethane-2,1-diyl) dibutanedioate",
        ),
        ("CC(=O)OCOCOC(C)=O", "oxybis(methylene) diacetate"),
        ("CC(=O)OCCOCCOC(C)=O", "oxydi(ethane-2,1-diyl) diacetate"),
        (
            "CC(=O)OCCNCCOC(=O)CC",
            "azanediyldi(ethane-2,1-diyl) acetate propanoate",
        ),
        (
            "CC(=O)OCN(C)COC(=O)C",
            "(methylazanediyl)bis(methylene) diacetate",
        ),
        (
            "CC(=O)OCCN(N=O)CCOC(=O)C",
            "(nitrosoazanediyl)di(ethane-2,1-diyl) diacetate",
        ),
        (
            "CCC(=O)OCCCN(CC)CCCOC(C)=O",
            "(ethylazanediyl)di(propane-3,1-diyl) acetate propanoate",
        ),
    ] {
        let mut target = smiles::parse_smiles(sm).unwrap();
        for _ in 0..2 {
            let n = structure_to_name(
                &target,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|e| panic!("{sm}: {e:?}"));
            assert_eq!(
                n.decisions
                    .iter()
                    .any(|d| d.source_section.contains("P-62.2.5.1")),
                sm.contains('N'),
                "{sm}"
            );
            assert_eq!(n.name, name);
            assert!(
                n.decisions
                    .iter()
                    .any(|d| d.source_section.contains("P-15.3.1.2.2"))
            );
            target.atoms.rotate_left(5);
            target.bonds.reverse();
        }
        let a = analyze_name(
            &NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            },
            &Default::default(),
        )
        .unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());
        assert!(
            a.input_requirement.is_ok(),
            "{name} {:?}",
            a.input_requirement
        );
    }
}
#[test]
fn unequal_alcohol_arms_rank_across_the_same_bridge() {
    for (sm, name) in [
        (
            "CC(=O)OCCCOCCOC(=O)C",
            "3-[2-(acetyloxy)ethoxy]propyl acetate",
        ),
        (
            "CC(=O)OCCCNCCOC(=O)C",
            "3-{[2-(acetyloxy)ethyl]amino}propyl acetate",
        ),
        (
            "CCC(=O)OCCCN(C)CCOC(=O)C",
            "3-{[2-(acetyloxy)ethyl](methyl)amino}propyl propanoate",
        ),
    ] {
        let mut target = smiles::parse_smiles(sm).unwrap();
        for _ in 0..2 {
            let n = structure_to_name(
                &target,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|e| panic!("{sm}: {e:?}"));
            assert_eq!(n.name, name);
            assert!(
                n.decisions
                    .iter()
                    .any(|d| d.source_section.contains("P-44.3.2"))
            );
            target.atoms.rotate_left(5);
            target.bonds.reverse();
        }
        let a = analyze_name(
            &NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            },
            &Default::default(),
        )
        .unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());
        assert!(
            a.input_requirement.is_ok(),
            "{name} {:?}",
            a.input_requirement
        );
    }
}

#[test]
fn alcohol_bridge_preserves_written_direction_and_rejects_other_topologies() {
    let target = smiles::parse_smiles("CC(=O)OCCOCCOC(C)=O").unwrap();
    for word in [
        "oxybis(ethane-2,1-diyl) diacetate",
        "oxydi(ethane-1,2-diyl) diacetate",
    ] {
        let a = analyze_name(
            &NameInput {
                name: word.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            },
            &Default::default(),
        )
        .unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());
        assert!(a.input_requirement.is_err(), "{word}");
    }
    for word in [
        "oxydi(propane-2,1-diyl) diacetate",
        "oxydi(ethane-2,1-diyl) acetate",
    ] {
        assert!(
            name_to_structure(&NameInput {
                name: word.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred)
            })
            .is_err()
        );
    }
    for sm in [
        "CC(=O)OCCOOCCOC(C)=O",
        "CC(=O)OCC[18O]CCOC(C)=O",
        "CC(=O)OCC(C)OCCOC(C)=O",
    ] {
        let g = smiles::parse_smiles(sm).unwrap();
        if let Ok(n) = structure_to_name(
            &g,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        ) {
            assert_ne!(n.name, "oxydi(ethane-2,1-diyl) diacetate");
            let a = name_to_structure(&NameInput {
                name: n.name,
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap();
            assert!(a.graph.is_isomorphic_to(&g).unwrap());
        }
    }
}

#[test]
fn oxyalkylene_arms_in_a_network_yield_to_the_four_heterounit_parent() {
    let gold = smiles::parse_smiles("COC(=O)CC(=O)OCCOCCOCCOC(=O)CC(=O)OC").unwrap();
    let source = NameInput {
        name: "dimethyl ethane-1,2-diylbis(oxyethane-2,1-diyl) dipropanedioate".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    };
    let a = analyze_name(&source, &Default::default()).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&gold).unwrap());
    assert_eq!(
        a.supplied.designation,
        Some(english::general::NameDesignation::GeneralSystematic)
    );
    assert!(a.input_requirement.is_err());
    let pin = structure_to_name(
        &gold,
        &NamingOptions {
            language: source.language,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(
        pin.name,
        "dimethyl 3,14-dioxo-4,7,10,13-tetraoxahexadecane-1,16-dioate"
    );
}

#[test]
fn halo_ether_arms_keep_local_direction_and_multiply_only_if_equivalent() {
    for (sm, word, rule) in [
        (
            "CC(=O)OC(Cl)C(Br)OC(Cl)C(Br)OC(C)=O",
            "2-[2-(acetyloxy)-1-bromo-2-chloroethoxy]-1-bromo-2-chloroethyl acetate",
            "P-45.2.3",
        ),
        (
            "CC(=O)OC(Cl)COCC(Br)OC(C)=O",
            "2-[2-(acetyloxy)-2-bromoethoxy]-1-chloroethyl acetate",
            "P-45.5",
        ),
        (
            "CC(=O)OC(Cl)COCC(Cl)OC(C)=O",
            "oxybis(1-chloroethane-2,1-diyl) diacetate",
            "P-15.3.1.2.2",
        ),
        (
            "CC(=O)OCC(Cl)OC(Cl)COC(C)=O",
            "oxybis(2-chloroethane-2,1-diyl) diacetate",
            "P-15.3.1.2.2",
        ),
        (
            "CC(=O)OCC(F)COCC(F)COC(=O)CC",
            "oxybis(2-fluoropropane-3,1-diyl) acetate propanoate",
            "P-15.3.1.2.2",
        ),
        (
            "CC(=O)OC(Cl)C(Br)OC(Br)C(Cl)OC(C)=O",
            "oxybis(2-bromo-1-chloroethane-2,1-diyl) diacetate",
            "P-15.3.1.2.2",
        ),
        (
            "CC(=O)OCC(Cl)OCCOC(C)=O",
            "2-[2-(acetyloxy)ethoxy]-2-chloroethyl acetate",
            "P-45.2.1",
        ),
        (
            "CC(=O)OCCOCC(Cl)OC(C)=O",
            "2-[2-(acetyloxy)ethoxy]-1-chloroethyl acetate",
            "P-45.2.1",
        ),
        (
            "CC(=O)OC(Cl)COC(Cl)COC(C)=O",
            "2-[2-(acetyloxy)-1-chloroethoxy]-1-chloroethyl acetate",
            "P-45.2.2",
        ),
    ] {
        let mut g = smiles::parse_smiles(sm).unwrap();
        for _ in 0..2 {
            let n = structure_to_name(
                &g,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|e| panic!("{sm} {e:?}"));
            assert_eq!(n.name, word, "{sm}");
            assert!(n.decisions.iter().any(|d| d.source_section.contains(rule)));
            g.atoms.rotate_left(4);
            g.bonds.reverse();
        }
        let a = analyze_name(
            &NameInput {
                name: word.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            },
            &Default::default(),
        )
        .unwrap_or_else(|e| panic!("{word} {e:?}"));
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
        assert!(
            a.input_requirement.is_ok(),
            "{word} {:?}",
            a.input_requirement
        );
    }
}
#[test]
fn halo_ether_arms_reverse_the_local_map_on_written_reversal() {
    let g = smiles::parse_smiles("CC(=O)OCC(Cl)OC(Cl)COC(C)=O").unwrap();
    for word in [
        "oxybis(1-chloroethane-1,2-diyl) diacetate",
        "oxydi(2-chloroethane-2,1-diyl) diacetate",
    ] {
        let a = analyze_name(
            &NameInput {
                name: word.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            },
            &Default::default(),
        )
        .unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
        assert!(a.input_requirement.is_err());
    }
}

#[test]
fn halo_ether_arms_reject_the_other_parent_as_preferred() {
    for (sm, other) in [
        (
            "CC(=O)OC(Cl)C(Br)OC(Cl)C(Br)OC(C)=O",
            "2-[2-(acetyloxy)-2-bromo-1-chloroethoxy]-2-bromo-1-chloroethyl acetate",
        ),
        (
            "CC(=O)OC(Cl)COCC(Br)OC(C)=O",
            "2-[2-(acetyloxy)-2-chloroethoxy]-1-bromoethyl acetate",
        ),
        (
            "CC(=O)OCCOCC(Cl)OC(C)=O",
            "2-[2-(acetyloxy)-2-chloroethoxy]ethyl acetate",
        ),
    ] {
        let g = smiles::parse_smiles(sm).unwrap();
        let a = analyze_name(
            &NameInput {
                name: other.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            },
            &Default::default(),
        )
        .unwrap_or_else(|e| panic!("{other} {e:?}"));
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap(), "{other}");
        assert!(a.input_requirement.is_err(), "{other}");
    }
    for word in [
        "oxybis(3-chloroethane-2,1-diyl) diacetate",
        "oxybis(1,1,1-trichloroethane-2,1-diyl) diacetate",
        "oxybis(2-chloropropane-2,1-diyl) diacetate",
    ] {
        assert!(
            name_to_structure(&NameInput {
                name: word.into(),
                language: NamingLanguage::English,
                kind: None
            })
            .is_err(),
            "{word}"
        );
    }
}

#[test]
fn polyvalent_alcohol_arms_map_each_ester_oxygen() {
    for (sm, word) in [
        (
            "CC(=O)OC(Cl)C(OC(C)=O)COCC(OC(C)=O)C(Cl)OC(C)=O",
            "oxybis(1-chloropropane-3,1,2-triyl) tetraacetate",
        ),
        (
            "CC(=O)OCC(OC(C)=O)C(Cl)COCC(Cl)C(OC(C)=O)COC(C)=O",
            "oxybis(3-chlorobutane-4,1,2-triyl) tetraacetate",
        ),
        (
            "CC(=O)OCC(F)C(OC(C)=O)COCC(OC(C)=O)C(F)COC(C)=O",
            "oxybis(3-fluorobutane-1,2,4-triyl) tetraacetate",
        ),
        (
            "CC(=O)OCC(OC(C)=O)N(C)C(OC(C)=O)COC(C)=O",
            "(methylazanediyl)di(ethane-1,1,2-triyl) tetraacetate",
        ),
        (
            "CC(=O)OCC(OC(C)=O)CCOCCC(OC(C)=O)COC(C)=O",
            "oxydi(butane-4,1,2-triyl) tetraacetate",
        ),
        (
            "CC(=O)OCCC(OC(C)=O)COCC(OC(C)=O)CCOC(C)=O",
            "oxydi(butane-1,2,4-triyl) tetraacetate",
        ),
        (
            "CC(=O)OCC(OC(C)=O)c1ccc(C(OC(C)=O)COC(C)=O)cc1",
            "1,4-phenylenedi(ethane-1,1,2-triyl) tetraacetate",
        ),
        (
            "CCC(=O)OCC(OC(=O)CC)C1CC(C(OC(=O)CC)COC(=O)CC)CCC1",
            "cyclohexane-1,3-diyldi(ethane-1,1,2-triyl) tetrapropanoate",
        ),
        (
            "CC(=O)OCC(OC(C)=O)COCC(OC(C)=O)COC(C)=O",
            "oxydi(propane-3,1,2-triyl) tetraacetate",
        ),
        (
            "CC(=O)OCC(OC(C)=O)C(OC(C)=O)OC(OC(C)=O)C(OC(C)=O)COC(C)=O",
            "oxydi(propane-1,1,2,3-tetrayl) hexaacetate",
        ),
    ] {
        let mut graph = smiles::parse_smiles(sm).unwrap();
        for _ in 0..2 {
            let n = structure_to_name(
                &graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|e| panic!("{sm} {e:?}"));
            assert_eq!(n.name, word);
            graph.atoms.rotate_left(7);
            graph.bonds.reverse();
        }
        let a = analyze_name(
            &NameInput {
                name: word.into(),
                kind: Some(NameKind::Preferred),
                language: NamingLanguage::English,
            },
            &Default::default(),
        )
        .unwrap_or_else(|e| panic!("{word} {e:?}"));
        assert!(chemistry::same_benzene_core_representation(&graph, &a.parsed.graph).unwrap());
        assert!(
            a.input_requirement.is_ok(),
            "{word} {:?}",
            a.input_requirement
        );
    }
}

#[test]
fn polyvalent_alcohol_arms_keep_ambiguous_sites_and_wrong_direction_distinct() {
    let gold = smiles::parse_smiles("CC(=O)OCC(OC(C)=O)CCOCCC(OC(C)=O)COC(C)=O").unwrap();
    for word in [
        "oxydi(butane-1,3,4-triyl) tetraacetate",
        "oxydi(butane-4,2,1-triyl) tetraacetate",
    ] {
        let a = analyze_name(
            &NameInput {
                name: word.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            },
            &Default::default(),
        )
        .unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&gold).unwrap());
        assert!(a.input_requirement.is_err());
    }
    let input = |word: &str| NameInput {
        name: word.into(),
        language: NamingLanguage::English,
        kind: None,
    };
    assert!(matches!(
        name_to_structure(&input("oxydi(propane-3,1,2-triyl) diacetate dipropanoate")),
        Err(NamingFailure::Ambiguous { .. })
    ));
    for word in [
        "oxydi(propane-3,1,2-triyl) triacetate",
        "oxydi(propane-3,1,4-triyl) tetraacetate",
        "oxydi(propane-3,1,1-triyl) tetraacetate",
    ] {
        assert!(name_to_structure(&input(word)).is_err(), "{word}");
    }
    let asymmetric = smiles::parse_smiles("CC(=O)OCC(OC(C)=O)CCOCC(OC(C)=O)CCOC(C)=O").unwrap();
    if let Ok(n) = structure_to_name(
        &asymmetric,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    ) {
        assert!(
            name_to_structure(&input(&n.name))
                .unwrap()
                .graph
                .is_isomorphic_to(&asymmetric)
                .unwrap()
        );
    }
}

#[test]
fn repeated_arm_local_positions_distinguish_equal_formula_allocations() {
    let mut targets = Vec::new();
    for (sm, word) in [
        ("CC(=O)OCC(F)C(OC(=O)CC)COCC(OC(C)=O)C(F)COC(=O)CC",
         "oxybis(3-fluorobutane-1,2,4-triyl) 2,4′-diacetate 2′,4-dipropanoate"),
        ("CC(=O)OCC(F)C(OC(=O)CC)COCC(OC(=O)CC)C(F)COC(C)=O",
         "oxybis(3-fluorobutane-1,2,4-triyl) 4,4′-diacetate 2,2′-dipropanoate"),
        ("CC(=O)OCC(OC(C)=O)COCC(OC(=O)CC)COC(=O)CC",
         "oxydi(propane-3,1,2-triyl) 1,2-diacetate 1′,2′-dipropanoate"),
        ("CC(=O)OCC(OC(=O)CC)COCC(OC(C)=O)COC(=O)CC",
         "oxydi(propane-3,1,2-triyl) 1,2′-diacetate 1′,2-dipropanoate"),
        ("CC(=O)OCC(OC(=O)CC)COCC(OC(=O)CC)COC(C)=O",
         "oxydi(propane-3,1,2-triyl) 1,1′-diacetate 2,2′-dipropanoate"),
        ("CCC(=O)OCC(OC(C)=O)COCC(OC(C)=O)COC(=O)CC",
         "oxydi(propane-3,1,2-triyl) 2,2′-diacetate 1,1′-dipropanoate"),
        ("CC(=O)OCCC(OC(=O)CC)COCC(OC(C)=O)CCOC(=O)CC",
         "oxydi(butane-1,2,4-triyl) 2,4′-diacetate 2′,4-dipropanoate"),
        ("CC(=O)OCC(OC(=O)CC)CN(C)CC(OC(C)=O)COC(=O)CC",
         "(methylazanediyl)di(propane-3,1,2-triyl) 1,2′-diacetate 1′,2-dipropanoate"),
    ] {
        let mut g = smiles::parse_smiles(sm).unwrap();
        for other in &targets {
            assert!(!g.is_isomorphic_to(other).unwrap());
        }
        let input = NameInput {
            name: word.into(), language: NamingLanguage::English, kind: Some(NameKind::Preferred),
        };
        let a = analyze_name(&input, &Default::default()).unwrap_or_else(|e|panic!("{word}: {e:?}"));
        assert!(a.input_requirement.is_ok(), "{word} {:?}", a.input_requirement);
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap(), "{word}");
        for _ in 0..3 {
            let n = structure_to_name(&g, &NamingOptions {
                language: NamingLanguage::English, kind: NameKind::Preferred,
            }).unwrap_or_else(|e|panic!("{word}: {e:?}"));
            assert_eq!(n.name, word);
            g.atoms.rotate_left(9);
            g.bonds.reverse();
        }
        targets.push(g);
    }
    for suffix in [
        "1,2-diacetate 1,2-dipropanoate",
        "1,2-diacetate 1′,3′-dipropanoate",
        "1,2-diacetate 1′,2′′-dipropanoate",
        "1,2-diacetate 4,5-dipropanoate",
    ] {
        assert!(name_to_structure(&NameInput {
            name: format!("oxydi(propane-3,1,2-triyl) {suffix}"),
            language: NamingLanguage::English, kind: None,
        }).is_err(), "{suffix}");
    }
    let a = analyze_name(&NameInput {
        name: "oxydi(propane-3,1,2-triyl) 1′,2-diacetate 1,2′-dipropanoate".into(),
        language: NamingLanguage::English, kind: Some(NameKind::Preferred),
    }, &Default::default()).unwrap();
    let exchanged = smiles::parse_smiles("CC(=O)OCC(OC(=O)CC)COCC(OC(C)=O)COC(=O)CC").unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&exchanged).unwrap());
    assert!(a.input_requirement.is_err());
}

#[test]
fn ring_centres_exchange_whole_arms_only_with_a_matching_ring_map() {
    for (sm, word) in [
        ("CC(=O)OCC(OC(=O)CC)c1ccc(C(OC(C)=O)COC(=O)CC)cc1",
         "1,4-phenylenedi(ethane-1,1,2-triyl) 1,2′-diacetate 1′,2-dipropanoate"),
        ("CC(=O)OCC(OC(=O)CC)c1ccc(C(OC(=O)CC)COC(C)=O)cc1",
         "1,4-phenylenedi(ethane-1,1,2-triyl) 2,2′-diacetate 1,1′-dipropanoate"),
        ("CC(=O)OCC(OC(=O)CC)C1CC(C(OC(C)=O)COC(=O)CC)CCC1",
         "cyclohexane-1,3-diyldi(ethane-1,1,2-triyl) 1,2′-diacetate 1′,2-dipropanoate"),
        ("CC(=O)OCC(OC(=O)CC)Cc1ccccc1CC(OC(C)=O)COC(=O)CC",
         "1,2-phenylenedi(propane-3,1,2-triyl) 1,2′-diacetate 1′,2-dipropanoate"),
        // Disjoint acid classes stay in P-65.6.3.3.4.2 / P-45.5.
        ("CC(=O)OCC(OC(C)=O)c1ccc(C(OC(=O)CC)COC(=O)CC)cc1",
         "1-{4-[1,2-bis(acetyloxy)ethyl]phenyl}ethane-1,2-diyl dipropanoate"),
    ] {
        let mut g = smiles::parse_smiles(sm).unwrap();
        for _ in 0..3 {
            let named = structure_to_name(&g, &NamingOptions {
                language: NamingLanguage::English, kind: NameKind::Preferred,
            }).unwrap_or_else(|e|panic!("{word}: {e:?}"));
            assert_eq!(named.name, word);
            if word.contains("bis(acetyloxy)") {
                assert!(named.decisions.iter().any(|d| d.source_section=="P-45.5"));
            }
            g.atoms.rotate_left(7);
            for bond in &mut g.bonds { bond.atoms.reverse(); }
            g.bonds.reverse();
        }
        let input = NameInput {
            name: word.into(), language: NamingLanguage::English, kind: Some(NameKind::Preferred),
        };
        let a = analyze_name(&input, &Default::default()).unwrap_or_else(|e|panic!("{word}: {e:?}"));
        assert!(a.input_requirement.is_ok(), "{word} {:?}", a.input_requirement);
        assert!(chemistry::same_benzene_core_representation(&g, &a.parsed.graph).unwrap());
    }
}

#[test]
fn disjoint_repeated_acids_keep_both_competing_parents() {
    // P-65.6.3.3.4.2, P-45.5. Both candidates have two oxygens,
    // two parent carbons and a single phenyl prefix at the same position.
    // The acetyloxy prefix precedes propanoyloxy.
    let g = smiles::parse_smiles("CC(=O)OCC(OC(C)=O)c1ccc(C(OC(=O)CC)COC(=O)CC)cc1").unwrap();
    for (word, preferred) in [
        ("1-{4-[1,2-bis(acetyloxy)ethyl]phenyl}ethane-1,2-diyl dipropanoate", true),
        ("1-{4-[1,2-bis(propanoyloxy)ethyl]phenyl}ethane-1,2-diyl diacetate", false),
    ] {
        let a = analyze_name(&NameInput {
            name: word.into(), language: NamingLanguage::English, kind: Some(NameKind::Preferred),
        }, &Default::default()).unwrap();
        assert!(chemistry::same_benzene_core_representation(&g, &a.parsed.graph).unwrap());
        assert_eq!(a.input_requirement.is_ok(), preferred);
    }
}

#[test]
fn polyvalent_halo_arms_preserve_written_direction_and_valence() {
    let gold = smiles::parse_smiles("CC(=O)OCC(OC(C)=O)C(Cl)COCC(Cl)C(OC(C)=O)COC(C)=O").unwrap();
    let input = |word: &str| NameInput {
        name: word.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    };
    for word in [
        "oxybis(2-chlorobutane-1,3,4-triyl) tetraacetate",
        "oxydi(3-chlorobutane-4,1,2-triyl) tetraacetate",
    ] {
        let a = analyze_name(&input(word), &Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&gold).unwrap());
        assert!(a.input_requirement.is_err());
    }
    for word in [
        "oxybis(2,2-dichlorobutane-4,1,2-triyl) tetraacetate",
        "oxybis(5-chlorobutane-4,1,2-triyl) tetraacetate",
    ] {
        let mut x = input(word);
        x.kind = None;
        assert!(name_to_structure(&x).is_err(), "{word}");
    }
}

#[test]
fn competing_ether_arms_select_the_parent_before_assigning_ester_words() {
    for (sm, word, rule) in [
        (
            "CC(=O)OCC(OC(C)=O)COCCCCCOC(C)=O",
            "3-{[5-(acetyloxy)pentyl]oxy}propane-1,2-diyl diacetate",
            "P-44.1.1",
        ),
        (
            "CC(=O)OCC(OC(C)=O)CCOCC(OC(C)=O)COC(C)=O",
            "4-[2,3-bis(acetyloxy)propoxy]butane-1,2-diyl diacetate",
            "P-44.3.2",
        ),
        (
            "CC(=O)OCC(OC(C)=O)CCOCC(OC(C)=O)CCOC(C)=O",
            "4-[2,4-bis(acetyloxy)butoxy]butane-1,2-diyl diacetate",
            "P-44.4.1.8",
        ),
        (
            "CC(=O)OCC(OC(C)=O)C(Cl)COCCC(OC(C)=O)COC(C)=O",
            "4-[3,4-bis(acetyloxy)butoxy]-3-chlorobutane-1,2-diyl diacetate",
            "P-45.2.1",
        ),
        (
            "CC(=O)OCC(OC(C)=O)C(Cl)COC(Cl)CC(OC(C)=O)COC(C)=O",
            "4-[3,4-bis(acetyloxy)-1-chlorobutoxy]-3-chlorobutane-1,2-diyl diacetate",
            "P-45.2.2",
        ),
        (
            "CC(=O)OCC(OC(C)=O)C(Br)COCC(Cl)C(OC(C)=O)COC(C)=O",
            "4-[3,4-bis(acetyloxy)-2-bromobutoxy]-3-chlorobutane-1,2-diyl diacetate",
            "P-45.5",
        ),
        (
            "CC(=O)OCC(OC(=O)CC)CCOCC(OC(C)=O)COC(C)=O",
            "4-[2,3-bis(acetyloxy)propoxy]butane-1,2-diyl 1-acetate 2-propanoate",
            "P-44.3.2",
        ),
        (
            "CC(=O)OCC(OC(C)=O)C(Br)C(Cl)OC(Br)C(Cl)C(OC(C)=O)COC(C)=O",
            "4-[3,4-bis(acetyloxy)-1-bromo-2-chlorobutoxy]-3-bromo-4-chlorobutane-1,2-diyl diacetate",
            "P-45.2.3",
        ),
        (
            "ClCC(=O)OCC(OC(C)=O)COCCCCCOC(C)=O",
            "3-{[5-(acetyloxy)pentyl]oxy}propane-1,2-diyl 2-acetate 1-chloroacetate",
            "P-44.1.1",
        ),
        (
            "ClCC(=O)OCC(OC(=O)CCl)COCCCCCOC(C)=O",
            "3-{[5-(acetyloxy)pentyl]oxy}propane-1,2-diyl bis(chloroacetate)",
            "P-44.1.1",
        ),
        (
            "CC(=O)OCC(OC(C)=O)CCOCC(OC(=O)CCl)COC(=O)CCl",
            "4-{2,3-bis[(chloroacetyl)oxy]propoxy}butane-1,2-diyl diacetate",
            "P-44.3.2",
        ),
        (
            "CC(=O)OCC(OC(C)=O)CCOCC(OC(=O)C(C)C)COC(=O)C(C)C",
            "4-{2,3-bis[(2-methylpropanoyl)oxy]propoxy}butane-1,2-diyl diacetate",
            "P-44.3.2",
        ),
        (
            "CC(=O)OCC(OC(C)=O)C(Cl)COCCC(OC(C)=O)COC(=O)CCl",
            "4-{3-(acetyloxy)-4-[(chloroacetyl)oxy]butoxy}-3-chlorobutane-1,2-diyl diacetate",
            "P-45.2.1",
        ),
        (
            "CC(C)C(=O)OCC(OC(C)=O)COCCCCCOC(C)=O",
            "3-{[5-(acetyloxy)pentyl]oxy}propane-1,2-diyl 2-acetate 1-(2-methylpropanoate)",
            "P-44.1.1",
        ),
    ] {
        let mut g = smiles::parse_smiles(sm).unwrap();
        for _ in 0..2 {
            let n = structure_to_name(
                &g,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|e| panic!("{sm} {e:?}"));
            assert_eq!(n.name, word, "{sm}");
            assert!(n.decisions.iter().any(|d| d.source_section.contains(rule)));
            g.atoms.rotate_left(4);
            g.bonds.reverse();
        }
        let a = analyze_name(
            &NameInput {
                name: word.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            },
            &Default::default(),
        )
        .unwrap_or_else(|e| panic!("{word} {e:?}"));
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
        assert!(
            a.input_requirement.is_ok(),
            "{word} {:?}",
            a.input_requirement
        );
    }
}
#[test]
fn competing_ether_arms_keep_junior_sources_and_ambiguous_allocations_distinct() {
    let input = |word: &str| NameInput {
        name: word.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    };
    for (word, sm) in [
        (
            "3-[3,4-bis(acetyloxy)butoxy]propane-1,2-diyl diacetate",
            "CC(=O)OCC(OC(C)=O)CCOCC(OC(C)=O)COC(C)=O",
        ),
        (
            "4-[3,4-bis(acetyloxy)-2-chlorobutoxy]butane-1,2-diyl diacetate",
            "CC(=O)OCC(OC(C)=O)C(Cl)COCCC(OC(C)=O)COC(C)=O",
        ),
    ] {
        let gold = smiles::parse_smiles(sm).unwrap();
        let a = analyze_name(&input(word), &Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&gold).unwrap());
        assert!(a.input_requirement.is_err(), "{word}");
    }
    let mut unassigned = input("4-[2,3-bis(acetyloxy)propoxy]butane-1,2-diyl acetate propanoate");
    unassigned.kind = None;
    assert!(matches!(name_to_structure(&unassigned), Err(NamingFailure::Ambiguous { .. })));
}

#[test]
fn competing_acid_preserves_unavailable_preferred_status() {
    let options = NamingOptions { language: NamingLanguage::English, kind: NameKind::Preferred };
    for sm in [
        "CC(=O)OCC(OC(C)=O)CCOCC(OC(C)=O)COC(=O)CN",
        "NCC(=O)OCC(OC(=O)CN)COCCCCCOC(C)=O",
    ] {
        let graph = smiles::parse_smiles(sm).unwrap();
        assert!(matches!(
            structure_to_name(&graph, &options),
            Err(NamingFailure::Unsupported { rule_area, .. }) if rule_area.contains("P-100")
        ));
    }
    let general = NamingOptions { kind: NameKind::Systematic, ..options };
    for (sm, word) in [
        (
            "NCC(=O)OCC(OC(=O)CN)COCCCCCOC(C)=O",
            "3-{[5-(acetyloxy)pentyl]oxy}propane-1,2-diyl diglycinate",
        ),
        (
            "NCCC(=O)OCC(OC(=O)CCN)COCCCCCOC(C)=O",
            "3-{[5-(acetyloxy)pentyl]oxy}propane-1,2-diyl di(β-alaninate)",
        ),
    ] {
        let graph = smiles::parse_smiles(sm).unwrap();
        assert_eq!(structure_to_name(&graph, &general).unwrap().name, word);
        let a = analyze_name(&NameInput {
            name: word.into(), language: NamingLanguage::English, kind: Some(NameKind::Preferred),
        }, &Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&graph).unwrap());
        assert!(a.input_requirement.is_err());
    }
}

#[test]
fn acid_local_locants_survive_when_equivalent_alcohol_sites_need_no_labels() {
    let target = smiles::parse_smiles("CC(=O)OCCOC(=O)C(C)C").unwrap();
    let input = NameInput {
        name: "ethane-1,2-diyl acetate 2-methylpropanoate".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    };
    let parsed = analyze_name(&input, &Default::default()).unwrap();
    assert!(parsed.parsed.graph.is_isomorphic_to(&target).unwrap());
    assert!(parsed.input_requirement.is_ok());
    let options = NamingOptions { language: NamingLanguage::English, kind: NameKind::Preferred };
    assert_eq!(structure_to_name(&target, &options).unwrap().name, input.name);
}

#[test]
fn nitrogen_bridge_selects_complete_alcohol_arms_in_both_directions() {
    for (sm, word) in [
        (
            "CC(=O)OCC(OC(C)=O)CCNCC(OC(C)=O)COC(C)=O",
            "4-{[2,3-bis(acetyloxy)propyl]amino}butane-1,2-diyl diacetate",
        ),
        (
            "CC(=O)OCC(OC(C)=O)CCN(C)CC(OC(C)=O)COC(C)=O",
            "4-{[2,3-bis(acetyloxy)propyl](methyl)amino}butane-1,2-diyl diacetate",
        ),
        (
            "CC(=O)OCC(OC(C)=O)CCN(CC)CC(OC(C)=O)COC(C)=O",
            "4-{[2,3-bis(acetyloxy)propyl](ethyl)amino}butane-1,2-diyl diacetate",
        ),
        (
            "CC(=O)OCC(OC(C)=O)CCN(N=O)CC(OC(C)=O)COC(C)=O",
            "4-{[2,3-bis(acetyloxy)propyl](nitroso)amino}butane-1,2-diyl diacetate",
        ),
        (
            "CC(=O)OCC(OC(C)=O)CN(C)CCCCCOC(C)=O",
            "3-{[5-(acetyloxy)pentyl](methyl)amino}propane-1,2-diyl diacetate",
        ),
        (
            "CC(=O)OCC(OC(C)=O)C(Cl)CN(C)CCC(OC(C)=O)COC(C)=O",
            "4-{[3,4-bis(acetyloxy)butyl](methyl)amino}-3-chlorobutane-1,2-diyl diacetate",
        ),
        (
            "CC(=O)OCC(OC(C)=O)C(Cl)CN(C)CC(Cl)C(OC(C)=O)COC(C)=O",
            "(methylazanediyl)bis(3-chlorobutane-4,1,2-triyl) tetraacetate",
        ),
        (
            "CC(=O)OCC(OC(C)=O)CCNCC(OC(C)=O)CCOC(C)=O",
            "4-{[2,4-bis(acetyloxy)butyl]amino}butane-1,2-diyl diacetate",
        ),
        (
            "CC(=O)OCC(Cl)N(C)C(Cl)COC(C)=O",
            "(methylazanediyl)bis(2-chloroethane-2,1-diyl) diacetate",
        ),
        (
            "CC(=O)OCC(Cl)N(N=O)C(Cl)COC(C)=O",
            "(nitrosoazanediyl)bis(2-chloroethane-2,1-diyl) diacetate",
        ),
    ] {
        let mut graph = smiles::parse_smiles(sm).unwrap();
        for _ in 0..2 {
            let n = structure_to_name(
                &graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|e| panic!("{sm} {e:?}"));
            assert_eq!(n.name, word);
            graph.atoms.rotate_left(7);
            graph.bonds.reverse();
        }
        let a = analyze_name(
            &NameInput {
                name: word.into(),
                kind: Some(NameKind::Preferred),
                language: NamingLanguage::English,
            },
            &Default::default(),
        )
        .unwrap_or_else(|e| panic!("{word} {e:?}"));
        assert!(graph.is_isomorphic_to(&a.parsed.graph).unwrap());
        assert!(
            a.input_requirement.is_ok(),
            "{word} {:?}",
            a.input_requirement
        );
    }
}

#[test]
fn competing_acid_components_keep_local_rings_and_unsaturation() {
    for (sm, word) in [
        (
            "CC(=O)OCC(OC(C)=O)Cc1ccc(C(OC(=O)c2ccccc2)COC(C)=O)cc1",
            "3-{4-[2-(acetyloxy)-1-(benzoyloxy)ethyl]phenyl}propane-1,2-diyl diacetate",
        ),
        (
            "CC(=O)OCC(OC(C)=O)CC1CCC(C(OC(=O)C2CC2)COC(C)=O)CC1",
            "3-{4-[2-(acetyloxy)-1-(cyclopropanecarbonyloxy)ethyl]cyclohexyl}propane-1,2-diyl diacetate",
        ),
        (
            "CC(=O)OCC(OC(C)=O)CCOCC(OC(C)=O)COC(=O)C=C",
            "4-{2-(acetyloxy)-3-[(prop-2-enoyl)oxy]propoxy}butane-1,2-diyl diacetate",
        ),
        (
            "CC(=O)OCC(OC(C)=O)CCOCC(OC(C)=O)COC(=O)CO",
            "4-{2-(acetyloxy)-3-[(hydroxyacetyl)oxy]propoxy}butane-1,2-diyl diacetate",
        ),
        (
            "OCC(=O)OCC(OC(=O)CO)COCCCCCOC(C)=O",
            "3-{[5-(acetyloxy)pentyl]oxy}propane-1,2-diyl bis(hydroxyacetate)",
        ),
        (
            "O=C(c1ccccc1)OCC(OC(=O)c1ccccc1)COCCCCCOC(C)=O",
            "3-{[5-(acetyloxy)pentyl]oxy}propane-1,2-diyl dibenzoate",
        ),
        (
            "C=CC(=O)OCC(OC(=O)C=C)COCCCCCOC(C)=O",
            "3-{[5-(acetyloxy)pentyl]oxy}propane-1,2-diyl di(prop-2-enoate)",
        ),
        (
            "C#CC(=O)OCC(OC(=O)C#C)COCCCCCOC(C)=O",
            "3-{[5-(acetyloxy)pentyl]oxy}propane-1,2-diyl di(prop-2-ynoate)",
        ),
        (
            "O=C(C1CC1)OCC(OC(=O)C1CC1)COCCCCCOC(C)=O",
            "3-{[5-(acetyloxy)pentyl]oxy}propane-1,2-diyl dicyclopropanecarboxylate",
        ),
        (
            "CC(=O)OCC(OC(C)=O)CCOCC(OC(C)=O)COC(=O)COC",
            "4-{2-(acetyloxy)-3-[(methoxyacetyl)oxy]propoxy}butane-1,2-diyl diacetate",
        ),
        (
            "CC(=O)OCC(OC(C)=O)CCOCC(OC(C)=O)COC(=O)CC#N",
            "4-{2-(acetyloxy)-3-[(cyanoacetyl)oxy]propoxy}butane-1,2-diyl diacetate",
        ),
        (
            "CC(=O)OCC(OC(C)=O)CCOCC(OC(C)=O)COC(=O)CC(N)=O",
            "4-{2-(acetyloxy)-3-[(3-amino-3-oxopropanoyl)oxy]propoxy}butane-1,2-diyl diacetate",
        ),
        (
            "NC(=O)CC(=O)OCC(OC(=O)CC(N)=O)COCCCCCOC(C)=O",
            "3-{[5-(acetyloxy)pentyl]oxy}propane-1,2-diyl bis(3-amino-3-oxopropanoate)",
        ),
        (
            "CC(=O)C(=O)OCC(OC(=O)C(=O)C)COCCCCCOC(C)=O",
            "3-{[5-(acetyloxy)pentyl]oxy}propane-1,2-diyl bis(2-oxopropanoate)",
        ),
    ] {
        let mut graph = smiles::parse_smiles(sm).unwrap();
        for _ in 0..2 {
            let n = structure_to_name(
                &graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|e| panic!("{sm} {e:?}"));
            assert_eq!(n.name, word);
            graph.atoms.rotate_left(7);
            graph.bonds.reverse();
        }
        let a = analyze_name(
            &NameInput {
                name: word.into(),
                kind: Some(NameKind::Preferred),
                language: NamingLanguage::English,
            },
            &Default::default(),
        )
        .unwrap_or_else(|e| panic!("{word} {e:?}"));
        assert!(chemistry::same_benzene_core_representation(&graph, &a.parsed.graph).unwrap());
        assert!(
            a.input_requirement.is_ok(),
            "{word} {:?}",
            a.input_requirement
        );
    }
}

#[test]
fn oxalyl_bridge_and_outer_oxalates_keep_both_carbonyls() {
    for (sm, word) in [
        (
            "COC(=O)CCC(=O)Oc1ccccc1OC(=O)C(=O)Oc1ccccc1OC(=O)CCC(=O)OC",
            "dimethyl oxalylbis(oxy-2,1-phenylene)dibutanedioate",
        ),
        (
            "COC(=O)C(=O)Oc1ccccc1OC(=O)C(=O)Oc1ccccc1OC(=O)C(=O)OC",
            "dimethyl oxalylbis(oxy-2,1-phenylene)dioxalate",
        ),
        (
            "CCOC(=O)CC(=O)Oc1ccc(OC(=O)C(=O)Oc2ccc(OC(=O)CC(=O)OC)cc2)cc1",
            "ethyl methyl oxalylbis(oxy-4,1-phenylene)dipropanedioate",
        ),
        (
            "COC(=O)C(=O)Oc1ccccc1OC(=O)CCC(=O)Oc1ccccc1OC(=O)C(=O)OC",
            "bis(2-{[methoxy(oxo)acetyl]oxy}phenyl) butanedioate",
        ),
        (
            "COC(=O)CCC(=O)Oc1ccccc1OC(=O)C(=O)Oc1cccc(OC(=O)CCC(=O)OC)c1",
            "2-[({3-[(4-methoxy-4-oxobutanoyl)oxy]phenoxy}(oxo)acetyl)oxy]phenyl methyl butanedioate",
        ),
        (
            "COC(=O)CCC(=O)Oc1ccccc1OC(=O)C(=O)Oc1ccccc1OC(=O)CC(=O)OC",
            "2-[({2-[(3-methoxy-3-oxopropanoyl)oxy]phenoxy}(oxo)acetyl)oxy]phenyl methyl butanedioate",
        ),
    ] {
        let mut graph = smiles::parse_smiles(sm).unwrap();
        for _ in 0..2 {
            let n = structure_to_name(
                &graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|e| panic!("{sm} {e:?}"));
            assert_eq!(n.name, word);
            graph.atoms.rotate_left(7);
            graph.bonds.reverse();
        }
        let a = analyze_name(
            &NameInput {
                name: word.into(),
                kind: Some(NameKind::Preferred),
                language: NamingLanguage::English,
            },
            &Default::default(),
        )
        .unwrap_or_else(|e| panic!("{word} {e:?}"));
        assert!(chemistry::same_benzene_core_representation(&graph, &a.parsed.graph).unwrap());
        assert!(
            a.input_requirement.is_ok(),
            "{word} {:?}",
            a.input_requirement
        );
    }
}

#[test]
fn oxalyl_general_aliases_do_not_replace_the_preferred_prefix() {
    for (sm, word) in [
        (
            "COC(=O)CCC(=O)Oc1ccccc1OC(=O)C(=O)Oc1ccccc1OC(=O)CCC(=O)OC",
            "dimethyl ethanedioylbis(oxy-2,1-phenylene)dibutanedioate",
        ),
        (
            "COC(=O)C(=O)Oc1ccccc1OC(=O)C(=O)Oc1ccccc1OC(=O)C(=O)OC",
            "dimethyl oxalylbis(oxy-2,1-phenylene)diethanedioate",
        ),
        (
            "CC(=O)OCCOC(=O)C(=O)OCCOC(C)=O",
            "oxalylbis(oxyethane-2,1-diyl) diacetate",
        ),
        (
            "COC(=O)C(=O)Oc1ccccc1OC(=O)C(=O)Oc1ccccc1OC(=O)C(=O)OC",
            "oxalylbis(oxy-2,1-phenylene) bis(methyl oxalate)",
        ),
        (
            "CC(=O)OCCOC(=O)C(=O)OCCOC(=O)CC",
            "ethanedioylbis(oxyethane-2,1-diyl) acetate propanoate",
        ),
    ] {
        let graph = smiles::parse_smiles(sm).unwrap();
        let a = analyze_name(&NameInput {
            name: word.into(), language: NamingLanguage::English, kind: Some(NameKind::Preferred),
        }, &Default::default()).unwrap_or_else(|e| panic!("{word} {e:?}"));
        assert!(chemistry::same_benzene_core_representation(&graph, &a.parsed.graph).unwrap());
        assert_eq!(a.supplied.general_use, Some(true), "{word}");
        assert!(a.input_requirement.is_err());
    }
    for word in [
        "oxalobis(oxyethane-2,1-diyl) diacetate",
        "dimethyl oxalobis(oxy-2,1-phenylene)dioxalate",
    ] {
        assert!(name_to_structure(&NameInput {
            name: word.into(), language: NamingLanguage::English, kind: None,
        }).is_err());
    }
}

#[test]
fn saturated_bridge_uses_ring_distance_and_compares_complete_unequal_links() {
    for (sm, word) in [
        (
            "COC(=O)CCC(=O)OC1CCCCC1OC(=O)CCC(=O)OC1CCCCC1OC(=O)CCC(=O)OC",
            "dimethyl butanedioylbis(oxycyclohexane-2,1-diyl)dibutanedioate",
        ),
        (
            "COC(=O)CCC(=O)OC1CC1OC(=O)C(=O)OC1CC1OC(=O)CCC(=O)OC",
            "dimethyl oxalylbis(oxycyclopropane-2,1-diyl)dibutanedioate",
        ),
        (
            "COC(=O)CCC(=O)OC1CCCC1OC(=O)CCC(=O)OC1CCCC1OC(=O)CCC(=O)OCC",
            "ethyl methyl butanedioylbis(oxycyclopentane-2,1-diyl)dibutanedioate",
        ),
        (
            "COC(=O)CCC(=O)OC1CCCCCC1OC(=O)CCC(=O)OC1CCCCCC1OC(=O)CCC(=O)OC",
            "dimethyl butanedioylbis(oxycycloheptane-2,1-diyl)dibutanedioate",
        ),
        (
            "COC(=O)CCC(=O)OC1CCCC(OC(=O)CCC(=O)OC2CCCC(OC(=O)CCC(=O)OC)C2)C1",
            "dimethyl butanedioylbis(oxycyclohexane-3,1-diyl)dibutanedioate",
        ),
        (
            "COC(=O)CCC(=O)OC1CCC(OC(=O)CCC(=O)OC2CCC(OC(=O)CCC(=O)OC)CC2)CC1",
            "dimethyl butanedioylbis(oxycyclohexane-4,1-diyl)dibutanedioate",
        ),
        (
            "COC(=O)CCC(=O)OC1CCCC(OC(=O)CCC(=O)OC2CCCC(OC(=O)CCC(=O)OC)CCC2)CCC1",
            "dimethyl butanedioylbis(oxycyclooctane-5,1-diyl)dibutanedioate",
        ),
        (
            "COC(=O)CCC(=O)OC1CCCCC1OC(=O)CCCC(=O)OC1CCCCC1OC(=O)CCC(=O)OC",
            "bis{2-[(4-methoxy-4-oxobutanoyl)oxy]cyclohexyl} pentanedioate",
        ),
        (
            "COC(=O)CCC(=O)OC1CCCCC1OC(=O)CCC(=O)OC1CCCC1OC(=O)CCC(=O)OC",
            "2-[(4-methoxy-4-oxobutanoyl)oxy]cyclohexyl methyl cyclopentane-1,2-diyl dibutanedioate",
        ),
        (
            "COC(=O)CCC(=O)OC1CCCCC1OC(=O)CCC(=O)Oc1ccccc1OC(=O)CCC(=O)OC",
            "2-[(4-methoxy-4-oxobutanoyl)oxy]cyclohexyl methyl 1,2-phenylene dibutanedioate",
        ),
        (
            "COC(=O)CCC(=O)OC1CCCCC1OC(=O)CCC(=O)OC2CCC(OC(=O)CCC(=O)OC)CC2",
            "2-[(4-methoxy-4-oxobutanoyl)oxy]cyclohexyl methyl cyclohexane-1,4-diyl dibutanedioate",
        ),
    ] {
        let mut graph = smiles::parse_smiles(sm).unwrap();
        for seed in 0..3 {
            let n = structure_to_name(
                &graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|e| panic!("{sm} {e:?}"));
            assert_eq!(n.name, word);
            if seed < 2 { permute_ester(&mut graph, seed); }
        }
        let a = analyze_name(
            &NameInput {
                name: word.into(),
                kind: Some(NameKind::Preferred),
                language: NamingLanguage::English,
            },
            &Default::default(),
        )
        .unwrap_or_else(|e| panic!("{word} {e:?}"));
        assert!(chemistry::same_benzene_core_representation(&graph, &a.parsed.graph).unwrap());
        assert!(
            a.input_requirement.is_ok(),
            "{word} {:?}",
            a.input_requirement
        );
    }
}

#[test]
fn saturated_bridge_requires_distinct_in_range_sites() {
    for unit in ["cyclopropane-4,1", "cyclohexane-1,1", "cyclopentane-0,1", "cycloethane-2,1"] {
        assert!(name_to_structure(&NameInput {
            name: format!("dimethyl butanedioylbis(oxy{unit}-diyl)dibutanedioate"),
            language: NamingLanguage::English,
            kind: None,
        }).is_err());
    }
}
