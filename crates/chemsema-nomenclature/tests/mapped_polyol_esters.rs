use chemsema_nomenclature::*;
use chemsema_nomenclature::graph::ChemicalGraphV1;
#[test]
fn complete_polyol_and_acid_components_use_the_public_preferred_plan() {
    let targets:serde_json::Value=serde_json::from_str(include_str!("data/polyol_ester_targets.json")).unwrap();
    for row in targets["cases"].as_array().unwrap() {
        let graph:ChemicalGraphV1=serde_json::from_value(row["graph"].clone()).unwrap();graph.validate().unwrap();
        let expected=row["name"].as_str().unwrap();
        let kind=if row["kind"].as_str()==Some("systematic"){NameKind::Systematic}else{NameKind::Preferred};
        let named=structure_to_name_with_context(&graph,&NamingOptions {language:NamingLanguage::English,kind},NameInterpretationContext::Molecular).unwrap_or_else(|e|panic!("{expected}: {e:?}"));
        assert_eq!(named.name,expected);
        assert!(named.decisions.iter().any(|d|d.source_section.contains("P-65.6.3.3.3")),"{named:?}");
    }
}
#[test]
fn direct_polyol_ester_grammar_builds_independent_complete_targets() {
    let targets:serde_json::Value=serde_json::from_str(include_str!("data/polyol_ester_targets.json")).unwrap();
    for row in targets["cases"].as_array().unwrap() {
        let expected:ChemicalGraphV1=serde_json::from_value(row["graph"].clone()).unwrap();
        let word=row["name"].as_str().unwrap();
        let kind=if row["kind"].as_str()==Some("systematic"){NameKind::Systematic}else{NameKind::Preferred};
        let parsed=name_to_structure(&NameInput {name:word.into(),language:NamingLanguage::English,kind:Some(kind)}).unwrap_or_else(|e|panic!("{word}: {e:?}"));
        assert!(parsed.graph.is_isomorphic_to(&expected).unwrap(),"{word}");
    }
}

#[test]
fn polyol_numbering_is_independent_of_arbitrary_storage_and_identifiers() {
    let targets:serde_json::Value=serde_json::from_str(include_str!("data/polyol_ester_targets.json")).unwrap();
    for row in targets["cases"].as_array().unwrap() {
        let original:ChemicalGraphV1=serde_json::from_value(row["graph"].clone()).unwrap();
        for seed in [3usize,7,13] {
            let mut g=original.clone();assert!(g.stereo.is_empty());
            let count=g.atoms.len();g.atoms.rotate_left(seed%count);g.atoms.sort_by_key(|a|((a.id.bytes().map(usize::from).sum::<usize>()*seed)%97,a.id.clone()));
            let map=g.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("independent-{seed}-{}",count-i))).collect::<std::collections::BTreeMap<_,_>>();
            for a in &mut g.atoms {a.id=map[&a.id].clone();}
            for b in &mut g.bonds {b.atoms=b.atoms.clone().map(|a|map[&a].clone());b.atoms.reverse();}g.bonds.reverse();
            for c in &mut g.components {c.atoms=c.atoms.iter().rev().map(|a|map[a].clone()).collect();}
            g.assumptions.push(chemsema_nomenclature::graph::GraphAssumptionV1 {code:"external-nonchemical-label".into(),detail:Some("unrelated stored name must not select a parent".into())});
            g.validate().unwrap();
            let kind=if row["kind"].as_str()==Some("systematic"){NameKind::Systematic}else{NameKind::Preferred};
            let named=structure_to_name_with_context(&g,&NamingOptions {language:NamingLanguage::English,kind},NameInterpretationContext::Molecular).unwrap();
            assert_eq!(named.name,row["name"].as_str().unwrap(),"seed {seed}");
        }
    }
}
#[test]
fn omitted_acid_positions_must_not_choose_between_nonisomorphic_structures() {
    let word="propane-1,2,3-triyl diacetate propanoate";
    let parsed=name_to_structure(&NameInput {name:word.into(),language:NamingLanguage::English,kind:None});
    assert!(matches!(parsed,Err(NamingFailure::Ambiguous {..})),"{parsed:?}");
}
#[test]
fn noncanonical_acid_locants_keep_structure_without_preferred_qualification() {
    let targets:serde_json::Value=serde_json::from_str(include_str!("data/polyol_ester_targets.json")).unwrap();
    let row=targets["cases"].as_array().unwrap().iter().find(|r|r["name"].as_str()==Some("propane-1,2,3-triyl 1,2-diacetate 3-propanoate")).unwrap();
    let target:ChemicalGraphV1=serde_json::from_value(row["graph"].clone()).unwrap();
    for word in ["propane-1,2,3-triyl 2,3-diacetate 1-propanoate","propane-1,2,3-triyl 01,02-diacetate 03-propanoate"] {
        let parsed=name_to_structure(&NameInput {name:word.into(),language:NamingLanguage::English,kind:None}).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&target).unwrap());
        assert!(matches!(name_to_structure(&NameInput {name:word.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}),Err(NamingFailure::Unsupported {..})),"{word}");
    }
}
#[test]
fn retained_amino_acid_arm_does_not_silently_become_a_whole_ester_pin() {
    let targets:serde_json::Value=serde_json::from_str(include_str!("data/polyol_ester_targets.json")).unwrap();
    let row=targets["cases"].as_array().unwrap().iter().find(|r|r["kind"].as_str()==Some("systematic")).unwrap();
    let graph:ChemicalGraphV1=serde_json::from_value(row["graph"].clone()).unwrap();
    let e=structure_to_name_with_context(&graph,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred},NameInterpretationContext::Molecular).unwrap_err();
    assert!(matches!(e,NamingFailure::Unsupported {..}));assert!(format!("{e:?}").contains("P-100"));
    let p=name_to_structure(&NameInput {name:row["name"].as_str().unwrap().into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap_err();
    assert!(matches!(p,NamingFailure::Unsupported {..}));assert!(format!("{p:?}").contains("P-100"));
}

#[test]
fn one_real_acid_cannot_borrow_distinct_component_status_from_lexical_aliases() {
    let word="ethane-1,2-diyl acetate ethanoate";
    let parsed=name_to_structure(&NameInput {name:word.into(),language:NamingLanguage::English,kind:None}).unwrap();
    assert_eq!(parsed.graph.atoms.iter().filter(|a|a.atomic_number==6).count(),6);
    for kind in [NameKind::Preferred,NameKind::Systematic] {
        assert!(matches!(name_to_structure(&NameInput {name:word.into(),language:NamingLanguage::English,kind:Some(kind)}),Err(NamingFailure::Unsupported {..})),"{kind:?}");
    }
}

#[test]
fn substitutive_single_anion_method_is_general_and_keeps_the_other_acid() {
    let targets:serde_json::Value=serde_json::from_str(include_str!("data/polyol_ester_targets.json")).unwrap();
    for (word,pin) in [
        ("2-(acetyloxy)ethyl propanoate","ethane-1,2-diyl acetate propanoate"),
        ("4-(acetyloxy)phenyl dichloroacetate","1,4-phenylene acetate dichloroacetate"),
        ("2,3-bis(acetyloxy)propyl propanoate","propane-1,2,3-triyl 1,2-diacetate 3-propanoate"),
        ("(formyloxy)methyl acetate","methylene acetate formate"),
    ] {
        let row=targets["cases"].as_array().unwrap().iter().find(|r|r["name"].as_str()==Some(pin)).unwrap();
        let gold:ChemicalGraphV1=serde_json::from_value(row["graph"].clone()).unwrap();
        let analysis=analyze_name(&NameInput {name:word.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)},&NameAnalysisOptions {context:NameInterpretationContext::Molecular,output_request:Some(NameKind::Preferred)}).unwrap();
        assert!(analysis.parsed.graph.is_isomorphic_to(&gold).unwrap());
        assert_eq!(analysis.supplied.designation,Some(english::general::NameDesignation::GeneralSystematic),"{word}");
        assert!(analysis.input_requirement.is_ok(),"{word}");
        assert_eq!(analysis.requested_output.unwrap().unwrap().name,pin);
        assert!(matches!(name_to_structure(&NameInput {name:word.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}),Err(NamingFailure::Unsupported {..})),"{word}");
    }
}
