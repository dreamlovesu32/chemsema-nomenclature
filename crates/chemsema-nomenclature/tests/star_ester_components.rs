//! P65.6.3.3.4.1/P29/P16: independent complete network targets.
use chemsema_nomenclature::*;
#[test]
fn actual_polyvalent_centres_and_complete_acid_terminal_arms_compose() {
 let data:serde_json::Value=serde_json::from_str(include_str!("data/star_ester_targets.json")).unwrap();for row in data["cases"].as_array().unwrap(){let g:ChemicalGraphV1=serde_json::from_value(row["graph"].clone()).unwrap();let n=structure_to_name_with_context(&g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred},NameInterpretationContext::Molecular).unwrap();assert_eq!(n.name,row["name"].as_str().unwrap());}
}
#[test]
fn actual_network_source_ast_builds_independent_full_graphs() {
 let data:serde_json::Value=serde_json::from_str(include_str!("data/star_ester_targets.json")).unwrap();for row in data["cases"].as_array().unwrap(){let gold:ChemicalGraphV1=serde_json::from_value(row["graph"].clone()).unwrap();let p=name_to_structure(&NameInput {name:row["name"].as_str().unwrap().into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();assert!(p.graph.is_isomorphic_to(&gold).unwrap());}
}

#[test]
fn central_and_arm_maps_ignore_arbitrary_identifiers_storage_and_labels() {
 let data:serde_json::Value=serde_json::from_str(include_str!("data/star_ester_targets.json")).unwrap();for row in data["cases"].as_array().unwrap(){for seed in 0..3 {
 let mut g:ChemicalGraphV1=serde_json::from_value(row["graph"].clone()).unwrap();let m=g.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("independent-{}",(i*19+seed)%997))).collect::<std::collections::BTreeMap<_,_>>();for a in &mut g.atoms{a.id=m[&a.id].clone();}for b in &mut g.bonds{b.atoms=b.atoms.clone().map(|a|m[&a].clone());b.atoms.reverse();}for c in &mut g.components{c.atoms=c.atoms.iter().map(|a|m[a].clone()).collect();c.atoms.reverse();}g.atoms.sort_by(|a,b|b.id.cmp(&a.id));let length=g.atoms.len();g.atoms.rotate_left((seed*5+3)%length);g.bonds.reverse();g.assumptions.push(graph::GraphAssumptionV1 {code:"unrelated-name-label".into(),detail:Some("a stored example cannot select the network".into())});let n=structure_to_name_with_context(&g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred},NameInterpretationContext::Molecular).unwrap();assert_eq!(n.name,row["name"].as_str().unwrap());assert!(n.decisions.iter().any(|d|d.rule_id=="en.iupac2013.p65.ester-network-component-map"));
 }}
}
#[test]
fn general_grouped_arms_have_their_own_source_designation() {
 let data:serde_json::Value=serde_json::from_str(include_str!("data/star_ester_targets.json")).unwrap();for (index,word) in [(0,"2-methylpropane-1,3-diyl bis(methyl butanedioate)"),(3,"propane-1,2,3-triyl tris(methyl butanedioate)"),(5,"ethane-1,2-diyl bis[(propan-2-yl) butanedioate]")] {
 let gold:ChemicalGraphV1=serde_json::from_value(data["cases"][index]["graph"].clone()).unwrap();let general=structure_to_name_with_context(&gold,&NamingOptions{language:NamingLanguage::English,kind:NameKind::Systematic},NameInterpretationContext::Molecular).unwrap();
 assert_eq!(general.name,word);
 assert_eq!(general.iupac_designation(),Some(english::general::NameDesignation::GeneralSystematic));
 let input=NameInput {name:word.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)};let a=analyze_name(&input,&NameAnalysisOptions {context:NameInterpretationContext::Molecular,output_request:Some(NameKind::Preferred)}).unwrap();assert!(a.parsed.graph.is_isomorphic_to(&gold).unwrap());assert_eq!(a.supplied.designation,Some(english::general::NameDesignation::GeneralSystematic));assert!(a.input_requirement.is_ok());assert_eq!(a.requested_output.unwrap().unwrap().name,data["cases"][index]["name"].as_str().unwrap());assert!(name_to_structure(&NameInput {kind:Some(NameKind::Preferred),..input}).is_err());
 }
}
#[test]
fn nonequivalent_acid_ports_and_unequal_arms_do_not_borrow_pin() {
 // Different chain lengths now have a rule-proved winner. The
 // symmetric multiplicative name still cannot be borrowed.
 let g=smiles::parse_smiles("COC(=O)CCC(=O)OCCOC(=O)CCCC(=O)OC").unwrap();
 let pin=structure_to_name_with_context(&g,&NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred},NameInterpretationContext::Molecular).unwrap();
 assert_eq!(pin.name,"2-[(4-methoxy-4-oxobutanoyl)oxy]ethyl methyl pentanedioate");
 assert!(pin.decisions.iter().any(|d|d.source_section.contains("P-44.3.2")));
 let branched=smiles::parse_smiles("COC(=O)C(C)CC(=O)OCCOC(=O)CCCC(=O)OC").unwrap();
 let n=structure_to_name_with_context(&branched,&NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred},NameInterpretationContext::Molecular).unwrap();
 assert_eq!(n.name,"2-[(4-methoxy-3-methyl-4-oxobutanoyl)oxy]ethyl methyl pentanedioate");
 let parsed=name_to_structure(&NameInput{name:n.name,language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();
 assert!(parsed.graph.is_isomorphic_to(&branched).unwrap());
 // Same bridge-facing port on both acids still requires multiplication.
 let g=smiles::parse_smiles("COC(=O)C(C)CC(=O)OCCOC(=O)CC(C)C(=O)OC").unwrap();
 assert_eq!(structure_to_name_with_context(&g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred},NameInterpretationContext::Molecular).unwrap().name,"1,1′-dimethyl ethane-1,2-diyl bis(2-methylbutanedioate)");
 let source=name_to_structure(&NameInput {name:"dimethyl ethane-1,2-diyl bis(2-methylbutanedioate)".into(),language:NamingLanguage::English,kind:None});assert!(matches!(source,Err(NamingFailure::Ambiguous {..})));
}
#[test]
fn two_equivalent_ring_acids_keep_their_own_positions() {
    let data:serde_json::Value=serde_json::from_str(include_str!("data/star_ester_targets.json")).unwrap();
    let row=&data["ring_pair"][0];
    let gold:ChemicalGraphV1=serde_json::from_value(row["graph"].clone()).unwrap();
    for (g,name) in [
        (gold,row["name"].as_str().unwrap()),
        (smiles::parse_smiles("COC(=O)C1CCC(C(=O)OCCCOC(=O)C2CCC(C(=O)OC)CC2)CC1").unwrap(),
         "dimethyl propane-1,3-diyl di(cyclohexane-1,4-dicarboxylate)"),
        (smiles::parse_smiles("CCOC(=O)c1ccc(C(=O)OCCOC(=O)c2ccc(C(=O)OC)cc2)cc1").unwrap(),
         "ethyl methyl ethane-1,2-diyl di(benzene-1,4-dicarboxylate)"),
    ] {
        let n=structure_to_name(&g,&NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap();
        assert_eq!(n.name,name);
        assert!(n.decisions.iter().any(|d|d.source_section.contains("P-52.2.5.1")));
        let a=analyze_name(&NameInput{name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)},
           &NameAnalysisOptions{context:NameInterpretationContext::Molecular,output_request:Some(NameKind::Preferred)}).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
        assert_eq!(a.supplied.designation,Some(english::general::NameDesignation::Preferred));
        assert!(a.input_requirement.is_ok());
        assert_eq!(a.requested_output.unwrap().unwrap().name,name);
    }
}

#[test]
fn four_rings_keep_unique_source_while_preferred_method_is_pending(){
    let name="diphenyl ethane-1,2-diyl di(benzene-1,3-dicarboxylate)";
    let gold=smiles::parse_smiles("O=C(Oc1ccccc1)c1cccc(C(=O)OCCOC(=O)c2cccc(C(=O)Oc3ccccc3)c2)c1").unwrap();
    let a=analyze_name(&NameInput{name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)},
        &NameAnalysisOptions{context:NameInterpretationContext::Molecular,output_request:Some(NameKind::Preferred)}).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&gold).unwrap());
    assert!(matches!(a.requested_output.unwrap(),Err(NamingFailure::Unresolved{..})));
    assert_eq!(a.supplied.designation,Some(english::general::NameDesignation::GeneralSystematic));
    assert!(a.input_requirement.is_ok());
    assert!(name_to_structure(&NameInput{name:name.into(),kind:Some(NameKind::Preferred),language:NamingLanguage::English}).is_err());
}
#[test]
fn retained_general_acid_cannot_borrow_permission_for_prohibited_substitution() {
 let data:serde_json::Value=serde_json::from_str(include_str!("data/star_ester_targets.json")).unwrap();let gold:ChemicalGraphV1=serde_json::from_value(data["cases"][8]["graph"].clone()).unwrap();let word="dimethyl ethane-1,2-diyl bis(3-methylglutarate)";let p=name_to_structure(&NameInput {name:word.into(),language:NamingLanguage::English,kind:None}).unwrap();assert!(p.graph.is_isomorphic_to(&gold).unwrap());for kind in [NameKind::Systematic,NameKind::Preferred]{assert!(name_to_structure(&NameInput {name:word.into(),language:NamingLanguage::English,kind:Some(kind)}).is_err());}
}

#[test]
fn general_child_prefix_is_independent_of_retained_acid_parent_policy() {
 let data:serde_json::Value=serde_json::from_str(include_str!("data/star_ester_targets.json")).unwrap();let row=&data["cases"][9];let gold:ChemicalGraphV1=serde_json::from_value(row["graph"].clone()).unwrap();let input=NameInput {name:"dimethyl ethane-1,2-diyl bis(3-isopropylpentanedioate)".into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)};let a=analyze_name(&input,&NameAnalysisOptions {context:NameInterpretationContext::Molecular,output_request:Some(NameKind::Preferred)}).unwrap();assert!(a.parsed.graph.is_isomorphic_to(&gold).unwrap());assert_eq!(a.supplied.designation,Some(english::general::NameDesignation::GeneralSystematic));assert!(a.input_requirement.is_ok());assert_eq!(a.requested_output.unwrap().unwrap().name,row["name"].as_str().unwrap());assert!(name_to_structure(&NameInput {kind:Some(NameKind::Preferred),..input}).is_err());
}


#[test]
fn terminal_allocation_depends_on_full_graph_symmetry() {
    let data: serde_json::Value = serde_json::from_str(include_str!("data/network_allocation_targets.json")).unwrap();
    let options = NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred};
    for row in data["groups"].as_array().unwrap() {
        let name = row["name"].as_str().unwrap();
        let input = NameInput {name:name.into(), language:NamingLanguage::English,kind:None};
        let graphs: Vec<ChemicalGraphV1> = serde_json::from_value(row["graphs"].clone()).unwrap();
        let unique = row["expected_classes"] == 1;
        assert_eq!(graphs[0].is_isomorphic_to(&graphs[1]).unwrap(),unique);
        if unique {
            let p = name_to_structure(&NameInput{kind:Some(NameKind::Preferred),..input}).unwrap();
            assert!(p.graph.is_isomorphic_to(&graphs[0]).unwrap());
        } else {
            assert!(graphs[0].is_isomorphic_to(&graphs[2]).unwrap());
            assert!(matches!(name_to_structure(&input),Err(NamingFailure::Ambiguous{..})));
        }
        for (index,mut graph) in graphs.into_iter().enumerate() {
            graph.atoms.rotate_left(7);
            graph.bonds.reverse();
            let result = structure_to_name_with_context(&graph,&options,NameInterpretationContext::Molecular);
            if unique {
                assert_eq!(result.unwrap().name,name);
            } else {
                let word=if index==1 {"dimethyl 2-[(4-ethoxy-4-oxobutanoyl)oxy]propane-1,3-diyl dibutanedioate"}else{"dimethyl 3-[(4-ethoxy-4-oxobutanoyl)oxy]propane-1,2-diyl dibutanedioate"};
                let n=result.unwrap();
                assert_eq!(n.name,word);
                assert!(n.decisions.iter().any(|d|d.source_section.contains("P-15.3.3.2.1")));
                let source=name_to_structure(&NameInput{name:word.into(),language:options.language,kind:Some(options.kind)}).unwrap();
                assert!(source.graph.is_isomorphic_to(&graph).unwrap());
            }
        }
    }
}

#[test]
fn terminal_order_and_multiplication_control_source_qualification_only() {
    for (name,smiles) in [
        ("methyl ethyl ethane-1,2-diyl dibutanedioate","COC(=O)CCC(=O)OCCOC(=O)CCC(=O)OCC"),
        ("methyl methyl ethane-1,2-diyl dibutanedioate","COC(=O)CCC(=O)OCCOC(=O)CCC(=O)OC"),
        ("isopropyl (propan-2-yl) ethane-1,2-diyl dibutanedioate","CC(C)OC(=O)CCC(=O)OCCOC(=O)CCC(=O)OC(C)C")
    ] {
        let input=NameInput{name:name.into(),language:NamingLanguage::English,kind:None};
        let parsed=name_to_structure(&input).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&smiles::parse_smiles(smiles).unwrap()).unwrap());
        for kind in [NameKind::Preferred,NameKind::Systematic] {
            assert!(name_to_structure(&NameInput{kind:Some(kind),..input.clone()}).is_err(),"{name}");
        }
    }
}

#[test]
fn repeated_and_distinct_terminal_groups_use_actual_centre_symmetry() {
    for (name,sm) in [
        ("ethyl dimethyl methanetriyl tributanedioate","CCOC(=O)CCC(=O)OC(OC(=O)CCC(=O)OC)OC(=O)CCC(=O)OC"),
        ("ethyl methyl 1,4-phenylene dibutanedioate","CCOC(=O)CCC(=O)Oc1ccc(OC(=O)CCC(=O)OC)cc1"),
        ("ethyl methyl 2-chloropropane-1,3-diyl dibutanedioate","CCOC(=O)CCC(=O)OCC(Cl)COC(=O)CCC(=O)OC"),
        ("methyl (propan-2-yl) ethane-1,2-diyl dibutanedioate","CC(C)OC(=O)CCC(=O)OCCOC(=O)CCC(=O)OC")
    ] {
        let mut g=smiles::parse_smiles(sm).unwrap();
        let ids = g.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("ester-child-{}",i*37%101))).collect::<std::collections::BTreeMap<_,_>>();
        for a in &mut g.atoms {a.id=ids[&a.id].clone();}
        for b in &mut g.bonds {b.atoms=b.atoms.clone().map(|a|ids[&a].clone());}
        for c in &mut g.components {c.atoms=c.atoms.iter().map(|a|ids[a].clone()).collect();}
        g.atoms.sort_by_key(|a|a.id.clone());
        let n=structure_to_name_with_context(&g,&NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred},NameInterpretationContext::Molecular).unwrap();
        assert_eq!(n.name,name);
        let parsed=name_to_structure(&NameInput{name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&g).unwrap());
    }
}

#[test]
fn terminal_count_and_resource_errors_are_preserved() {
    for terminals in ["ethyl","diethyl methyl"] {
        let name=format!("{terminals} ethane-1,2-diyl dibutanedioate");
        assert!(matches!(name_to_structure(&NameInput{name,language:NamingLanguage::English,kind:None}),Err(NamingFailure::InvalidInput{..})));
    }
    let name=format!("{}yl methyl ethane-1,2-diyl dibutanedioate","a".repeat(4097));
    let result=name_to_structure(&NameInput{name,language:NamingLanguage::English,kind:None});
    assert!(matches!(result,Err(NamingFailure::ResourceLimit{..})),"{result:?}");
}

#[test]
fn terminal_monoacids_are_retained_on_organyl_children_of_repeated_diacids() {
    for (name,sm) in [
        ("2-(acetyloxy)ethyl methyl ethane-1,2-diyl dibutanedioate","COC(=O)CCC(=O)OCCOC(=O)CCC(=O)OCCOC(=O)C"),
        ("ethyl 3-(propanoyloxy)propyl propane-1,3-diyl dibutanedioate","CCOC(=O)CCC(=O)OCCCOC(=O)CCC(=O)OCCCOC(=O)CC"),
    ] {
        let mut graph=smiles::parse_smiles(sm).unwrap();
        graph.atoms.rotate_left(5);
        graph.bonds.reverse();
        let named=structure_to_name(&graph,&NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap();
        assert_eq!(named.name,name);
        assert!(named.decisions.iter().any(|d|d.source_section.starts_with("P-65.6.3.3.4.2")));
        let parsed=name_to_structure(&NameInput{name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&graph).unwrap());
    }
}

#[test]
fn grouped_monoester_locant_selects_the_actual_terminal_acid_site() {
    let mut targets = Vec::new();
    for (loc, sm) in [
        (1, "COC(=O)C(C)CC(=O)OCCOC(=O)CC(C)C(=O)OC"),
        (4, "COC(=O)CC(C)C(=O)OCCOC(=O)C(C)CC(=O)OC"),
    ] {
        let mut gold = smiles::parse_smiles(sm).unwrap();
        gold.atoms.rotate_left(7);
        gold.bonds.reverse();
        let word = format!("ethane-1,2-diyl bis({loc}-methyl 2-methylbutanedioate)");
        let named = structure_to_name_with_context(&gold, &NamingOptions {
            language: NamingLanguage::English, kind: NameKind::Systematic,
        }, NameInterpretationContext::Molecular).unwrap();
        assert_eq!(named.name, word);
        assert_eq!(named.iupac_designation(), Some(english::general::NameDesignation::GeneralSystematic));
        let input = NameInput { name: word, language: NamingLanguage::English, kind: Some(NameKind::Systematic) };
        let a = analyze_name(&input, &NameAnalysisOptions {
            context: NameInterpretationContext::Molecular, output_request: Some(NameKind::Preferred),
        }).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&gold).unwrap());
        assert!(a.input_requirement.is_ok());
        assert_eq!(a.requested_output.unwrap().unwrap().name,format!("{loc},{loc}′-dimethyl ethane-1,2-diyl bis(2-methylbutanedioate)"));
        assert!(name_to_structure(&NameInput {kind: Some(NameKind::Preferred), ..input}).is_err());
        targets.push(gold);
    }
    assert!(!targets[0].is_isomorphic_to(&targets[1]).unwrap());
    for token in ["methyl", "2-methyl", "5-methyl", "01-methyl"] {
        assert!(name_to_structure(&NameInput {
            name: format!("ethane-1,2-diyl bis({token} 2-methylbutanedioate)"),
            language: NamingLanguage::English, kind: Some(NameKind::Systematic),
        }).is_err());
    }
}

#[test]
fn grouped_child_locants_do_not_select_acid_ports() {
    for (sm, word) in [
        ("CC(=O)OCCOC(=O)CCC(=O)OCCOC(=O)CCC(=O)OCCOC(=O)C",
         "ethane-1,2-diyl bis[2-(acetyloxy)ethyl butanedioate]"),
        ("CC(=O)OCCOC(=O)C(C)CC(=O)OCCOC(=O)CC(C)C(=O)OCCOC(=O)C",
         "ethane-1,2-diyl bis{1-[2-(acetyloxy)ethyl] 2-methylbutanedioate}"),
    ] {
        let gold = smiles::parse_smiles(sm).unwrap();
        let named = structure_to_name_with_context(&gold, &NamingOptions {
            language: NamingLanguage::English, kind: NameKind::Systematic,
        }, NameInterpretationContext::Molecular).unwrap();
        assert_eq!(named.name, word);
        let parsed = name_to_structure(&NameInput {
            name: word.into(), language: NamingLanguage::English, kind: Some(NameKind::Systematic),
        }).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&gold).unwrap());
    }
}

#[test]
fn substituted_central_diyl_separates_multiplication_from_end_assignment(){
    for (sm,name) in [
        ("COC(=O)c1cccc(C(=O)OCC(C)COC(=O)c2cccc(C(=O)OC)c2)c1",
         "dimethyl 2-methylpropane-1,3-diyl di(benzene-1,3-dicarboxylate)"),
        ("CCOC(=O)c1cccc(C(=O)OCC(C)COC(=O)c2cccc(C(=O)OC)c2)c1",
         "ethyl methyl 2-methylpropane-1,3-diyl di(benzene-1,3-dicarboxylate)"),
        ("COC(=O)c1cccc(C(=O)OCCC(C)OC(=O)c2cccc(C(=O)OC)c2)c1",
         "dimethyl butane-1,3-diyl di(benzene-1,3-dicarboxylate)"),
    ] {
        let g=smiles::parse_smiles(sm).unwrap();
        let n=structure_to_name(&g,&NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap();
        assert_eq!(n.name,name);
        let parsed=name_to_structure(&NameInput{name:name.into(),kind:Some(NameKind::Preferred),language:NamingLanguage::English}).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&g).unwrap());
    }
    let input=NameInput{name:"ethyl methyl butane-1,3-diyl di(benzene-1,3-dicarboxylate)".into(),kind:None,language:NamingLanguage::English};
    assert!(matches!(name_to_structure(&input),Err(NamingFailure::Ambiguous{..})));
}

#[test]
fn isolated_rings_on_acids_bridge_and_terminals_use_their_own_maps() {
    for (name, sm) in [
        ("dimethyl cyclohexane-1,4-diyl di(benzene-1,3-dicarboxylate)", "COC(=O)c1cccc(C(=O)OC3CCC(OC(=O)c2cccc(C(=O)OC)c2)CC3)c1"),
        ("dimethyl 1,4-phenylene di(benzene-1,3-dicarboxylate)", "COC(=O)c1cccc(C(=O)Oc3ccc(OC(=O)c2cccc(C(=O)OC)c2)cc3)c1"),
        ("diphenyl ethane-1,2-diyl dibutanedioate", "O=C(Oc1ccccc1)CCC(=O)OCCOC(=O)CCC(=O)Oc1ccccc1"),
        ("diphenyl 1,4-phenylene dibutanedioate", "O=C(Oc1ccccc1)CCC(=O)Oc1ccc(OC(=O)CCC(=O)Oc2ccccc2)cc1"),
    ] {
        let mut g = smiles::parse_smiles(sm).unwrap();
        let pin = NamingOptions { language:NamingLanguage::English, kind:NameKind::Preferred };
        g.atoms.rotate_left(5);
        g.bonds.reverse();
        assert_eq!(structure_to_name(&g,&pin).unwrap_or_else(|e|panic!("{sm}: {e:?}")).name,name);
        let parsed = name_to_structure(&NameInput { name:name.into(), language:pin.language, kind:Some(pin.kind) }).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&g).unwrap());
    }
    let mixed = smiles::parse_smiles("COC(=O)C1=CC=CC(C(=O)Oc3ccc(OC(=O)c2cccc(C(=O)OC)c2)cc3)=C1").unwrap();
    let pin = NamingOptions { language:NamingLanguage::English, kind:NameKind::Preferred };
    assert_eq!(structure_to_name(&mixed,&pin).unwrap().name,"dimethyl 1,4-phenylene di(benzene-1,3-dicarboxylate)");
}

#[test]
fn terminal_alcohol_prefixes_survive_acid_multiplication() {
    for (word,sm) in [
        ("bis(2-aminoethyl) 2-hydroxypropane-1,3-diyl dibutanedioate","NCCOC(=O)CCC(=O)OCC(O)COC(=O)CCC(=O)OCCN"),
        ("bis(3-chloro-2-hydroxypropyl) ethane-1,2-diyl dibutanedioate","ClCC(O)COC(=O)CCC(=O)OCCOC(=O)CCC(=O)OCC(O)CCl"),
        ("bis(2-hydroxyethyl) ethane-1,2-diyl dibutanedioate", "OCCOC(=O)CCC(=O)OCCOC(=O)CCC(=O)OCCO"),
        ("bis(2-aminoethyl) ethane-1,2-diyl dibutanedioate", "NCCOC(=O)CCC(=O)OCCOC(=O)CCC(=O)OCCN"),
        ("(2-aminoethyl) (2-hydroxyethyl) ethane-1,2-diyl dibutanedioate", "NCCOC(=O)CCC(=O)OCCOC(=O)CCC(=O)OCCO"),
        ("bis(2-hydroxyethyl) ethane-1,2-diyl di(benzene-1,3-dicarboxylate)", "OCCOC(=O)c1cccc(C(=O)OCCOC(=O)c2cccc(C(=O)OCCO)c2)c1"),
        ("bis(2-chloroethyl) ethane-1,2-diyl di(benzene-1,3-dicarboxylate)", "ClCCOC(=O)c1cccc(C(=O)OCCOC(=O)c2cccc(C(=O)OCCCl)c2)c1"),
    ] {
        let mut gold=smiles::parse_smiles(sm).unwrap();
        let pin=NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred};
        gold.atoms.rotate_right(7);
        gold.bonds.reverse();
        let n=structure_to_name(&gold,&pin).unwrap_or_else(|e| panic!("{sm}: {e:?}"));
        assert_eq!(n.name,word);
        for (rule,group) in [("P-63.1.4","hydroxy"),("P-62.2.3","amino"),("P-61.3.1","chloro")] {
            let present=word.contains(group);
            assert_eq!(n.decisions.iter().any(|d|d.source_section.starts_with(&format!("P-41/{rule}/"))),present,"{word}");
        }
        let input=NameInput{name:word.into(),language:pin.language,kind:Some(pin.kind)};
        let parsed=name_to_structure(&input).unwrap_or_else(|e| panic!("{word}: {e:?}"));
        assert!(parsed.graph.is_isomorphic_to(&gold).unwrap());
    }
}

#[test]
fn unequal_acids_keep_functionalized_alcohol_atoms() {
    for (word,sm) in [
        ("(2-hydroxyethyl) 2-[(3-methoxy-3-oxopropanoyl)oxy]ethyl butanedioate","COC(=O)CC(=O)OCCOC(=O)CCC(=O)OCCO"),
        ("2-{[3-(2-aminoethoxy)-3-oxopropanoyl]oxy}ethyl methyl butanedioate","NCCOC(=O)CC(=O)OCCOC(=O)CCC(=O)OC"),
    ] {
        let gold=smiles::parse_smiles(sm).unwrap();
        let pin=NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred};
        let n=structure_to_name(&gold,&pin).unwrap_or_else(|e| panic!("{sm}: {e:?}"));
        assert_eq!(n.name,word);
        let parsed=name_to_structure(&NameInput{name:word.into(),language:pin.language,kind:Some(pin.kind)}).unwrap_or_else(|e| panic!("{word}: {e:?}"));
        assert!(parsed.graph.is_isomorphic_to(&gold).unwrap());
    }
}

#[test]
fn terminal_alcohol_prefixes_preserve_assignment_and_method_boundaries() {
    let input=NameInput{name:"(2-aminoethyl) (2-hydroxyethyl) butane-1,3-diyl dibutanedioate".into(),kind:None,language:NamingLanguage::English};
    assert!(matches!(name_to_structure(&input),Err(NamingFailure::Ambiguous{..})));
    let pin=NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred};
    let wrong=NameInput{name:"di(2-aminoethyl) ethane-1,2-diyl dibutanedioate".into(),kind:Some(NameKind::Preferred),..input};
    assert!(name_to_structure(&wrong).is_err());
    let g=smiles::parse_smiles("NCCOC(=O)CCC(=O)OCCOC(=O)CCC(=O)OCC[15NH2]").unwrap();
    assert!(structure_to_name(&g,&pin).is_err());
}

#[test]
fn bridge_prefixes_keep_their_mapped_sites_across_acid_selection() {
    for (word,sm) in [
        ("dimethyl ethane-1,2-diyl bis(2-methylbenzene-1,3-dicarboxylate)","COC(=O)c1c(C)c(C(=O)OCCOC(=O)c2c(C)c(C(=O)OC)ccc2)ccc1"),
        ("dimethyl ethane-1,2-diyl bis(2-methylcyclohexane-1,3-dicarboxylate)","COC(=O)C1C(C)C(C(=O)OCCOC(=O)C2C(C)C(C(=O)OC)CCC2)CCC1"),
        ("dimethyl 2-hydroxypropane-1,3-diyl di(benzene-1,3-dicarboxylate)","COC(=O)c1cccc(C(=O)OCC(O)COC(=O)c2cccc(C(=O)OC)c2)c1"),
        ("dimethyl 2-chloropropane-1,3-diyl di(benzene-1,3-dicarboxylate)","COC(=O)c1cccc(C(=O)OCC(Cl)COC(=O)c2cccc(C(=O)OC)c2)c1"),
        ("dimethyl 2-aminopropane-1,3-diyl di(benzene-1,3-dicarboxylate)","COC(=O)c1cccc(C(=O)OCC(N)COC(=O)c2cccc(C(=O)OC)c2)c1"),
        ("dimethyl 2-chloro-1,4-phenylene di(benzene-1,3-dicarboxylate)","COC(=O)c1cccc(C(=O)Oc3c(Cl)cc(OC(=O)c2cccc(C(=O)OC)c2)cc3)c1"),
        ("2-hydroxy-3-[(3-methoxy-3-oxopropanoyl)oxy]propyl methyl butanedioate","COC(=O)CC(=O)OCC(O)COC(=O)CCC(=O)OC"),
    ] {
        let mut gold=smiles::parse_smiles(sm).unwrap();
        let pin=NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred};
        for _ in 0..2 {
            let n=structure_to_name(&gold,&pin).unwrap_or_else(|e|panic!("{word}: {e:?}"));
            assert_eq!(n.name,word);
            gold.atoms.rotate_left(8);
            gold.bonds.reverse();
        }
        let parsed=name_to_structure(&NameInput{name:word.into(),language:pin.language,kind:Some(pin.kind)}).unwrap_or_else(|e|panic!("{word}: {e:?}"));
        assert!(parsed.graph.is_isomorphic_to(&gold).unwrap());
    }
}

#[test]
fn external_monoester_sites_use_the_ring_carrier_locant() {
    let mut targets=Vec::new();
    for (word,sm) in [
        ("ethane-1,2-diyl bis(1-methyl 2-methylbenzene-1,4-dicarboxylate)","COC(=O)c1c(C)cc(C(=O)OCCOC(=O)c2ccc(C(=O)OC)c(C)c2)cc1"),
        ("ethane-1,2-diyl bis(4-methyl 2-methylbenzene-1,4-dicarboxylate)","COC(=O)c1ccc(C(=O)OCCOC(=O)c2c(C)cc(C(=O)OC)cc2)c(C)c1"),
    ] {
        let mut gold=smiles::parse_smiles(sm).unwrap();
        gold.atoms.rotate_left(7);
        gold.bonds.reverse();
        let opt=NamingOptions{language:NamingLanguage::English,kind:NameKind::Systematic};
        let n=structure_to_name(&gold,&opt).unwrap_or_else(|e|panic!("{word}: {e:?}"));
        assert_eq!(n.name,word);
        let a=analyze_name(&NameInput{name:word.into(),language:opt.language,kind:Some(opt.kind)},
            &NameAnalysisOptions{context:NameInterpretationContext::Molecular,output_request:Some(NameKind::Preferred)}).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&gold).unwrap());
        assert!(a.input_requirement.is_ok());
        let loc=if word.contains("bis(1-"){1}else{4};
        assert_eq!(a.requested_output.unwrap().unwrap().name,format!("{loc},{loc}′-dimethyl ethane-1,2-diyl bis(2-methylbenzene-1,4-dicarboxylate)"));
        targets.push(gold);
    }
    assert!(!targets[0].is_isomorphic_to(&targets[1]).unwrap());
    let input=NameInput{name:"ethane-1,2-diyl bis(methyl 2-methylbenzene-1,4-dicarboxylate)".into(),language:NamingLanguage::English,kind:None};
    assert!(matches!(name_to_structure(&input),Err(NamingFailure::Ambiguous{..})));
    assert!(name_to_structure(&NameInput{name:input.name.replace("bis(methyl","bis(2-methyl"),..input}).is_err());
}

#[test]
fn bridge_prefix_breaks_terminal_symmetry_and_wrong_labels_cannot_borrow_pin() {
    let source=NameInput{name:"ethyl methyl 2-chloro-1,4-phenylene di(benzene-1,3-dicarboxylate)".into(),language:NamingLanguage::English,kind:None};
    assert!(matches!(name_to_structure(&source),Err(NamingFailure::Ambiguous{..})));
    let source=NameInput{name:"dimethyl ethane-1,2-diyl di(2-methylbenzene-1,3-dicarboxylate)".into(),kind:Some(NameKind::Preferred),..source};
    assert!(name_to_structure(&source).is_err());
}

#[test]
fn acid_side_prefixes_are_real_parent_criteria() {
    for (word,sm,rule) in [
        ("1-{2-[(4-methoxy-4-oxobutanoyl)oxy]ethyl} 4-methyl 2-hydroxybutanedioate","COC(=O)CCC(=O)OCCOC(=O)C(O)CC(=O)OC","P-45.2.1"),
        ("1-{2-[(4-methoxy-4-oxobutanoyl)oxy]ethyl} 4-methyl 2-chlorobutanedioate","COC(=O)CCC(=O)OCCOC(=O)C(Cl)CC(=O)OC","P-45.2.1"),
        ("2-[(4-methoxy-4-oxobutanoyl)oxy]ethyl methyl 2,3-dihydroxybutanedioate","COC(=O)CCC(=O)OCCOC(=O)C(O)C(O)C(=O)OC","P-45.2.1"),
        ("dimethyl ethane-1,2-diyl bis(2-hydroxybenzene-1,3-dicarboxylate)","COC(=O)c1c(O)c(C(=O)OCCOC(=O)c2c(O)c(C(=O)OC)ccc2)ccc1",""),
        ("dimethyl ethane-1,2-diyl bis(2-chlorobenzene-1,3-dicarboxylate)","COC(=O)c1c(Cl)c(C(=O)OCCOC(=O)c2c(Cl)c(C(=O)OC)ccc2)ccc1",""),
        ("1-{2-[(3-hydroxy-5-methoxy-5-oxopentanoyl)oxy]ethyl} 5-methyl 2-hydroxypentanedioate","COC(=O)CC(O)CC(=O)OCCOC(=O)C(O)CCC(=O)OC","P-45.2.2"),
        ("1-{2-[(3-chloro-2-hydroxy-6-methoxy-6-oxohexanoyl)oxy]ethyl} 6-methyl 2-chloro-3-hydroxyhexanedioate","COC(=O)CCC(Cl)C(O)C(=O)OCCOC(=O)C(Cl)C(O)CCC(=O)OC","P-45.2.3"),
        ("2-[(2-hydroxy-4-methoxy-4-oxobutanoyl)oxy]ethyl methyl pentanedioate","COC(=O)CC(O)C(=O)OCCOC(=O)CCCC(=O)OC","P-44.3.2"),
        ("2-{[methoxy(oxo)acetyl]oxy}ethyl methyl butanedioate","COC(=O)C(=O)OCCOC(=O)CCC(=O)OC","P-44.3.2"),
        ("2-{[ethoxy(oxo)acetyl]oxy}ethyl methyl benzene-1,4-dicarboxylate","CCOC(=O)C(=O)OCCOC(=O)c1ccc(C(=O)OC)cc1","P-52.2.8"),
    ] {
        let mut gold=smiles::parse_smiles(sm).unwrap();
        let pin=NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred};
        for _ in 0..2 {
            let n=structure_to_name(&gold,&pin).unwrap_or_else(|e|panic!("{sm}: {e:?}"));
            assert_eq!(n.name,word);
            if !rule.is_empty() {assert!(n.decisions.iter().any(|d|d.source_section.ends_with(rule)),"{word}: {rule}");}
            gold.atoms.rotate_left(9);
            gold.bonds.reverse();
        }
        let parsed=name_to_structure(&NameInput{name:word.into(),language:pin.language,kind:Some(pin.kind)}).unwrap_or_else(|e|panic!("{word}: {e:?}"));
        assert!(parsed.graph.is_isomorphic_to(&gold).unwrap());
    }
}

#[test]
fn unframed_second_acetyl_prefix_does_not_qualify_as_preferred() {
    let name="2-[(methoxyoxoacetyl)oxy]ethyl methyl butanedioate";
    let gold=smiles::parse_smiles("COC(=O)C(=O)OCCOC(=O)CCC(=O)OC").unwrap();
    let a=analyze_name(&NameInput{name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)},
        &NameAnalysisOptions{context:NameInterpretationContext::Molecular,output_request:Some(NameKind::Preferred)}).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&gold).unwrap());
    assert!(a.input_requirement.is_err());
    assert_eq!(a.requested_output.unwrap().unwrap().name,"2-{[methoxy(oxo)acetyl]oxy}ethyl methyl butanedioate");
}

#[test]
fn three_arm_stars_keep_ring_acids_and_terminal_rings_on_their_actual_arms() {
    for (word,sm) in [
        ("trimethyl propane-1,2,3-triyl tri(benzene-1,4-dicarboxylate)","COC(=O)c1ccc(C(=O)OCC(OC(=O)c2ccc(C(=O)OC)cc2)COC(=O)c3ccc(C(=O)OC)cc3)cc1"),
        ("trimethyl propane-1,2,3-triyl tri(cyclohexane-1,4-dicarboxylate)","COC(=O)C1CCC(C(=O)OCC(OC(=O)C2CCC(C(=O)OC)CC2)COC(=O)C3CCC(C(=O)OC)CC3)CC1"),
        ("triphenyl propane-1,2,3-triyl tributanedioate","O=C(Oc1ccccc1)CCC(=O)OCC(OC(=O)CCC(=O)Oc2ccccc2)COC(=O)CCC(=O)Oc3ccccc3"),
        ("ethyl dimethyl methanetriyl tri(benzene-1,3-dicarboxylate)","CCOC(=O)c1cccc(C(=O)OC(OC(=O)c2cccc(C(=O)OC)c2)OC(=O)c3cccc(C(=O)OC)c3)c1"),
        ("methyl diphenyl benzene-1,3,5-triyl tributanedioate","COC(=O)CCC(=O)Oc1cc(OC(=O)CCC(=O)Oc2ccccc2)cc(OC(=O)CCC(=O)Oc3ccccc3)c1"),
    ] {
        let mut graph=smiles::parse_smiles(sm).unwrap();
        graph.atoms.rotate_left(7);
        graph.bonds.reverse();
        let pin=structure_to_name(&graph,&NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap_or_else(|e|panic!("{word}: {e:?}"));
        assert_eq!(pin.name,word);
        let source=NameInput{name:word.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
        let parsed=name_to_structure(&source).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&graph).unwrap());
    }
}

#[test]
fn opposite_acid_ports_require_both_substitutive_candidates() {
    for (word,sm) in [
        ("1-{2-[(4-methoxy-3-methyl-4-oxobutanoyl)oxy]ethyl} 4-methyl 2-methylbutanedioate","COC(=O)C(C)CC(=O)OCCOC(=O)C(C)CC(=O)OC"),
        ("1-{2-[(4-ethoxy-3-methyl-4-oxobutanoyl)oxy]ethyl} 4-methyl 2-methylbutanedioate","CCOC(=O)C(C)CC(=O)OCCOC(=O)C(C)CC(=O)OC"),
        ("4-{2-[(4-ethoxy-2-methyl-4-oxobutanoyl)oxy]ethyl} 1-methyl 2-methylbutanedioate","COC(=O)C(C)CC(=O)OCCOC(=O)C(C)CC(=O)OCC"),
        ("1-(2-{[4-(methoxycarbonyl)-3-methylbenzoyl]oxy}ethyl) 4-methyl 2-methylbenzene-1,4-dicarboxylate","COC(=O)c1c(C)cc(C(=O)OCCOC(=O)c2c(C)cc(C(=O)OC)cc2)cc1"),
    ] {
        let mut graph=smiles::parse_smiles(sm).unwrap();
        for offset in [0,7] {
            graph.atoms.rotate_left(offset);
            graph.bonds.reverse();
            let pin=structure_to_name(&graph,&NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap_or_else(|e|panic!("{word}: {e:?}"));
            assert_eq!(pin.name,word);
            assert!(pin.decisions.iter().any(|d|d.source_section.contains("P-45.5")));
            let source=NameInput{name:word.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
            assert!(name_to_structure(&source).unwrap().graph.is_isomorphic_to(&graph).unwrap());
        }
    }
    let other=NameInput{name:"4-{2-[(4-methoxy-2-methyl-4-oxobutanoyl)oxy]ethyl} 1-methyl 2-methylbutanedioate".into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
    let gold=smiles::parse_smiles("COC(=O)C(C)CC(=O)OCCOC(=O)C(C)CC(=O)OC").unwrap();
    let a=analyze_name(&other,&Default::default()).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&gold).unwrap());
    assert!(a.input_requirement.is_err(),"{:?}",a.supplied);
    let mixed=smiles::parse_smiles("COC(=O)C1=C(C)C=C(C(=O)OCCOC(=O)c2c(C)cc(C(=O)OC)cc2)C=C1").unwrap();
    let plan=english::ester_owner::plan_carboxylic_polyester(&mixed).unwrap().unwrap();
    assert_eq!(plan.graph(),&mixed);
    assert_eq!(plan.render(NameKind::Preferred).unwrap().name,"1-(2-{[4-(methoxycarbonyl)-3-methylbenzoyl]oxy}ethyl) 4-methyl 2-methylbenzene-1,4-dicarboxylate");
    let equal=smiles::parse_smiles("COC(=O)C1=C(C)C=C(C(=O)OCCOC(=O)c2ccc(C(=O)OC)c(C)c2)C=C1").unwrap();
    assert!(english::ester_owner::plan_carboxylic_polyester(&equal).unwrap().is_none());
}

#[test]
fn oriented_ports_keep_each_acid_copy_and_the_terminal_alcohol() {
    let opt=NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred};
    for (word,sm) in [
        ("1,1′-dimethyl ethane-1,2-diyl bis(2-methylbutanedioate)","COC(=O)C(C)CC(=O)OCCOC(=O)CC(C)C(=O)OC"),
        ("1-ethyl 1′-methyl ethane-1,2-diyl bis(2-methylbutanedioate)","CCOC(=O)C(C)CC(=O)OCCOC(=O)CC(C)C(=O)OC"),
        ("4,4′-dimethyl ethane-1,2-diyl bis(2-methylbutanedioate)","COC(=O)CC(C)C(=O)OCCOC(=O)C(C)CC(=O)OC"),
        ("4-ethyl 4′-methyl ethane-1,2-diyl bis(2-methylbutanedioate)","CCOC(=O)CC(C)C(=O)OCCOC(=O)C(C)CC(=O)OC"),
        ("1,1′-dimethyl ethane-1,2-diyl bis(2-methylbenzene-1,4-dicarboxylate)","COC(=O)c1c(C)cc(C(=O)OCCOC(=O)c2ccc(C(=O)OC)c(C)c2)cc1"),
        ("1-ethyl 1′-methyl ethane-1,2-diyl bis(2-methylbenzene-1,4-dicarboxylate)","CCOC(=O)c1c(C)cc(C(=O)OCCOC(=O)c2ccc(C(=O)OC)c(C)c2)cc1"),
        ("4,4′-dimethyl ethane-1,2-diyl bis(2-methylbenzene-1,4-dicarboxylate)","COC(=O)c1ccc(C(=O)OCCOC(=O)c2c(C)cc(C(=O)OC)cc2)c(C)c1"),
        ("4-ethyl 4′-methyl ethane-1,2-diyl bis(2-methylbenzene-1,4-dicarboxylate)","CCOC(=O)c1ccc(C(=O)OCCOC(=O)c2c(C)cc(C(=O)OC)cc2)c(C)c1"),
        ("1-ethyl 1′,1′′-dimethyl methanetriyl tris(2-methylbutanedioate)","CCOC(=O)C(C)CC(=O)OC(OC(=O)CC(C)C(=O)OC)OC(=O)CC(C)C(=O)OC"),
        ("4,4′,4′′-trimethyl propane-1,2,3-triyl tris(2-methylbutanedioate)","COC(=O)CC(C)C(=O)OCC(OC(=O)C(C)CC(=O)OC)COC(=O)C(C)CC(=O)OC"),
    ] {
        let mut gold=smiles::parse_smiles(sm).unwrap();
        gold.atoms.rotate_left(5);
        gold.bonds.reverse();
        let n=structure_to_name(&gold,&opt).unwrap_or_else(|e|panic!("{word}: {e:?}"));
        assert_eq!(n.name,word);
        let input=NameInput{name:word.into(),language:opt.language,kind:Some(opt.kind)};
        let a=name_to_structure(&input).unwrap_or_else(|e|panic!("{word}: {e:?}"));
        assert!(a.graph.is_isomorphic_to(&gold).unwrap());
    }
    let ambiguous=NameInput{name:"1-ethyl 1′,1′′-dimethyl propane-1,2,3-triyl tris(2-methylbutanedioate)".into(),language:opt.language,kind:None};
    assert!(matches!(name_to_structure(&ambiguous),Err(NamingFailure::Ambiguous{..})));
    let reversed=NameInput{name:"1′-ethyl 1-methyl ethane-1,2-diyl bis(2-methylbutanedioate)".into(),language:opt.language,kind:None};
    let g=name_to_structure(&reversed).unwrap().graph;
    assert!(g.is_isomorphic_to(&smiles::parse_smiles("CCOC(=O)C(C)CC(=O)OCCOC(=O)CC(C)C(=O)OC").unwrap()).unwrap());
    assert!(name_to_structure(&NameInput{kind:Some(opt.kind),..reversed}).is_err());
    for token in ["1,1-dimethyl","1,4′-dimethyl","2,2′-dimethyl","1,1′′-dimethyl","1-ethyl 1-methyl","1-ethyl methyl","1,1′-ethyl methyl","01,01′-dimethyl"] {
        let input=NameInput{name:format!("{token} ethane-1,2-diyl bis(2-methylbutanedioate)"),language:opt.language,kind:Some(opt.kind)};
        assert!(name_to_structure(&input).is_err(),"{token}");
    }
}

#[test]
fn terminal_ether_oxygen_is_local_to_its_alcohol() {
    let opt=NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred};
    for (word,sm) in [
        ("bis(2-methoxyethyl) ethane-1,2-diyl dibutanedioate","COCCOC(=O)CCC(=O)OCCOC(=O)CCC(=O)OCCOC"),
        ("(2-ethoxyethyl) methyl ethane-1,2-diyl dibutanedioate","CCOCCOC(=O)CCC(=O)OCCOC(=O)CCC(=O)OC"),
        ("(2-ethoxyethyl) (2-methoxyethyl) ethane-1,2-diyl dibutanedioate","CCOCCOC(=O)CCC(=O)OCCOC(=O)CCC(=O)OCCOC"),
        ("1-(2-methoxyethyl) 1′-methyl ethane-1,2-diyl bis(2-methylbutanedioate)","COCCOC(=O)C(C)CC(=O)OCCOC(=O)CC(C)C(=O)OC"),
        ("(2-methoxyethyl) methyl 3,6,9,12-tetraoxatetradecane-1,14-dioate","COCCOC(=O)COCCOCCOCCOCC(=O)OC"),
        ("(2-methoxyethyl) methyl 3,3′-oxydibenzoate","COCCOC(=O)c1cccc(Oc2cccc(C(=O)OC)c2)c1"),
        ("(2-methoxyethyl) methyl butanedioate","COCCOC(=O)CCC(=O)OC"),
    ] {
        let mut gold=smiles::parse_smiles(sm).unwrap();
        gold.atoms.rotate_left(3);
        gold.bonds.reverse();
        let n=structure_to_name(&gold,&opt).unwrap_or_else(|e|panic!("{word}: {e:?}"));
        assert_eq!(n.name,word);
        let input=NameInput{name:word.into(),language:opt.language,kind:Some(opt.kind)};
        let a=name_to_structure(&input).unwrap_or_else(|e|panic!("{word}: {e:?}"));
        assert!(a.graph.is_isomorphic_to(&gold).unwrap());
    }
}

#[test]
fn terminal_ether_replacement_competition_is_not_flattened() {
    let pin=NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred};
    for (word,sm) in [
        ("methyl (2,5,8,11-tetraoxatridecan-13-yl) butanedioate","COCCOCCOCCOCCOC(=O)CCC(=O)OC"),
        ("(2-methoxyethyl) (2,5,8,11-tetraoxatridecan-13-yl) ethane-1,2-diyl dibutanedioate","COCCOCCOCCOCCOC(=O)CCC(=O)OCCOC(=O)CCC(=O)OCCOC"),
        ("methyl (2,5,8,11-tetraoxatridecan-13-yl) 3,6,9,12-tetraoxatetradecane-1,14-dioate","COCCOCCOCCOCCOC(=O)COCCOCCOCCOCC(=O)OC"),
        ("di(2,5,8,11-tetraoxatridecan-13-yl) butanedioate","COCCOCCOCCOCCOC(=O)CCC(=O)OCCOCCOCCOCCOC"),
        ("methyl (2,5,8,11-tetraoxatetradecan-14-yl) butanedioate","COCCOCCOCCOCCCOC(=O)CCC(=O)OC"),
        ("methyl (3,6,9,12-tetraoxatetradecan-1-yl) butanedioate","CCOCCOCCOCCOCCOC(=O)CCC(=O)OC"),
    ] {
        let mut g=smiles::parse_smiles(sm).unwrap();
        g.atoms.rotate_right(5);
        g.bonds.reverse();
        let n=structure_to_name(&g,&pin).unwrap_or_else(|e|panic!("{sm}: {e:?}"));
        assert!(n.decisions.iter().any(|d|d.source_section.contains("P-29.3.2")));
        assert_eq!(n.name,word);
        let input=NameInput{name:word.into(),language:pin.language,kind:Some(pin.kind)};
        let a=name_to_structure(&input).unwrap_or_else(|e|panic!("{word}: {e:?}"));
        assert!(a.graph.is_isomorphic_to(&g).unwrap());
    }
    for token in ["2,5,8,11-tetraoxatridecan-2-yl", "2,5,8,11-trioxatridecan-13-yl",
                  "2,5,5,11-tetraoxatridecan-13-yl", "2,5,8,13-tetraoxatridecan-13-yl"] {
        assert!(name_to_structure(&NameInput{name:format!("methyl ({token}) butanedioate"),
            language:pin.language,kind:Some(pin.kind)}).is_err(),"{token}");
    }
    for word in [
        "methyl (3,6,9,12-tetraoxatridecan-1-yl) butanedioate",
        "(2-{2-[2-(2-methoxyethoxy)ethoxy]ethoxy}ethyl) methyl butanedioate",
    ] {
        let input=NameInput{name:word.into(),language:pin.language,kind:None};
        let a=name_to_structure(&input).unwrap_or_else(|e|panic!("{word}: {e:?}"));
        assert!(a.graph.is_isomorphic_to(&smiles::parse_smiles("COCCOCCOCCOCCOC(=O)CCC(=O)OC").unwrap()).unwrap());
        assert!(name_to_structure(&NameInput{kind:Some(pin.kind),..input}).is_err());
    }
}

#[test]
fn asymmetric_centre_requires_two_complete_candidates() {
    let pin=NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred};
    for (word,sm) in [
        ("3-[(4-ethoxy-4-oxobutanoyl)oxy]butyl methyl butanedioate","COC(=O)CCC(=O)OCCC(C)OC(=O)CCC(=O)OCC"),
        ("1-[(4-ethoxy-4-oxobutanoyl)oxy]butan-2-yl methyl butanedioate","CCOC(=O)CCC(=O)OCC(CC)OC(=O)CCC(=O)OC"),
        ("2-[(4-ethoxy-4-oxobutanoyl)oxy]propyl methyl butanedioate","COC(=O)CCC(=O)OCC(C)OC(=O)CCC(=O)OCC"),
        ("1-[(4-ethoxy-4-oxobutanoyl)oxy]propan-2-yl methyl butanedioate","CCOC(=O)CCC(=O)OCC(C)OC(=O)CCC(=O)OC"),
        ("4-{[4-(2-aminoethoxy)-4-oxobutanoyl]oxy}butan-2-yl (2-hydroxyethyl) butanedioate","NCCOC(=O)CCC(=O)OCCC(C)OC(=O)CCC(=O)OCCO"),
        ("4-{[4-(2-methoxyethoxy)-4-oxobutanoyl]oxy}butan-2-yl methyl butanedioate","COCCOC(=O)CCC(=O)OCCC(C)OC(=O)CCC(=O)OC"),
    ] {
        let mut g=smiles::parse_smiles(sm).unwrap();
        g.atoms.rotate_left(8);
        g.bonds.reverse();
        let n=structure_to_name(&g,&pin).unwrap_or_else(|e|panic!("{sm}: {e:?}"));
        assert_eq!(n.name,word);
        assert!(n.decisions.iter().any(|d|d.source_section.contains("P-45.5")));
        let input=NameInput{name:word.into(),language:pin.language,kind:Some(pin.kind)};
        let a=name_to_structure(&input).unwrap_or_else(|e|panic!("{word}: {e:?}"));
        assert!(a.graph.is_isomorphic_to(&g).unwrap());
    }
    // A lower-ranked acid candidate preserves the structure but cannot
    // acquire Preferred status through its own ordinary polyacid spelling.
    let alternate=NameInput{name:"ethyl 2-[(4-methoxy-4-oxobutanoyl)oxy]propyl butanedioate".into(),language:pin.language,kind:None};
    let other=name_to_structure(&alternate).unwrap();
    assert!(other.graph.is_isomorphic_to(&smiles::parse_smiles("CCOC(=O)CCC(=O)OCC(C)OC(=O)CCC(=O)OC").unwrap()).unwrap());
    assert!(name_to_structure(&NameInput{kind:Some(pin.kind),..alternate}).is_err());
    let input=NameInput{name:"ethyl methyl propane-1,2-diyl dibutanedioate".into(),language:pin.language,kind:None};
    assert!(matches!(name_to_structure(&input),Err(NamingFailure::Ambiguous{..})));
}

#[test]
fn three_arm_partial_multiplication_must_retain_the_selected_pair() {
    let pin=NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred};
    for (word,sm) in [
        ("diethyl 3-[(4-methoxy-4-oxobutanoyl)oxy]propane-1,2-diyl dibutanedioate","COC(=O)CCC(=O)OCC(OC(=O)CCC(=O)OCC)COC(=O)CCC(=O)OCC"),
        ("dimethyl 2-[(3-ethoxy-3-oxopropanoyl)oxy]propane-1,3-diyl dipropanedioate","COC(=O)CC(=O)OCC(OC(=O)CC(=O)OCC)COC(=O)CC(=O)OC"),
        ("ethyl methyl 2-[(4-oxo-4-propoxybutanoyl)oxy]propane-1,3-diyl dibutanedioate","CCOC(=O)CCC(=O)OCC(OC(=O)CCC(=O)OCCC)COC(=O)CCC(=O)OC"),
    ] {
        let mut g=smiles::parse_smiles(sm).unwrap();
        g.atoms.rotate_right(5);
        g.bonds.reverse();
        let n=structure_to_name(&g,&pin).unwrap_or_else(|e|panic!("{sm}: {e:?}"));
        assert_eq!(n.name,word);
        let input=NameInput{name:word.into(),language:pin.language,kind:Some(pin.kind)};
        let a=name_to_structure(&input).unwrap_or_else(|e|panic!("{word}: {e:?}"));
        assert!(a.graph.is_isomorphic_to(&g).unwrap());
    }
    let input=NameInput{name:"ethyl methyl 2-[(4-methoxy-4-oxobutanoyl)oxy]propane-1,3-diyl dibutanedioate".into(),language:NamingLanguage::English,kind:None};
    let a=name_to_structure(&input).unwrap();
    let g=smiles::parse_smiles("CCOC(=O)CCC(=O)OCC(OC(=O)CCC(=O)OC)COC(=O)CCC(=O)OC").unwrap();
    assert!(a.graph.is_isomorphic_to(&g).unwrap());
    assert!(name_to_structure(&NameInput{kind:Some(NameKind::Preferred),..input}).is_err());
    let lower=NameInput{name:"dimethyl 2-[(4-methoxy-4-oxobutanoyl)oxy]propane-1,3-diyl dibutanedioate".into(),language:NamingLanguage::English,kind:None};
    let b=name_to_structure(&lower).unwrap();
    assert!(b.graph.is_isomorphic_to(&smiles::parse_smiles("COC(=O)CCC(=O)OCC(OC(=O)CCC(=O)OC)COC(=O)CCC(=O)OC").unwrap()).unwrap());
    assert!(name_to_structure(&NameInput{kind:Some(NameKind::Preferred),..lower}).is_err());
}

#[test]
fn maximal_multiplication_preserves_the_complete_distinct_arm() {
    let pin = NamingOptions { language: NamingLanguage::English, kind: NameKind::Preferred };
    let mut targets = Vec::new();
    for (sm, word) in [
        ("CCOC(=O)CCC(=O)OCC(OC(=O)CCC(=O)OC)C(OC(=O)CCC(=O)OC)COC(=O)CCC(=O)OC",
         "trimethyl 4-[(4-ethoxy-4-oxobutanoyl)oxy]butane-1,2,3-triyl tributanedioate"),
        ("COC(=O)CCC(=O)OCC(OC(=O)CCC(=O)OCC)C(OC(=O)CCC(=O)OC)COC(=O)CCC(=O)OC",
         "trimethyl 3-[(4-ethoxy-4-oxobutanoyl)oxy]butane-1,2,4-triyl tributanedioate"),
        ("CCOC(=O)CC(=O)OCC(OC(=O)CC(=O)OC)C(OC(=O)CC(=O)OC)C(OC(=O)CC(=O)OC)COC(=O)CC(=O)OC",
         "tetramethyl 5-[(3-ethoxy-3-oxopropanoyl)oxy]pentane-1,2,3,4-tetrayl tetrapropanedioate"),
    ] {
        let mut g = smiles::parse_smiles(sm).unwrap();
        for _ in 0..2 {
            let n = structure_to_name(&g, &pin).unwrap_or_else(|e| panic!("{word}: {e:?}"));
            assert_eq!(n.name, word);
            assert!(n.decisions.iter().any(|d|d.source_section.contains("P-15.3.3.2.1")));
            g.atoms.rotate_left(11);
            g.bonds.reverse();
        }
        let input = NameInput { name: word.into(), kind: Some(pin.kind), language: pin.language };
        let parsed = name_to_structure(&input).unwrap_or_else(|e| panic!("{word}: {e:?}"));
        assert!(parsed.graph.is_isomorphic_to(&g).unwrap());
        targets.push(g);
    }
    assert!(!targets[0].is_isomorphic_to(&targets[1]).unwrap());
    for word in [
        "ethyl trimethyl butane-1,2,3,4-tetrayl tetrabutanedioate",
        "ethyl tetramethyl pentane-1,2,3,4,5-pentayl pentapropanedioate",
    ] {
        let input = NameInput { name: word.into(), kind: None, language: pin.language };
        assert!(matches!(name_to_structure(&input),Err(NamingFailure::Ambiguous{..})), "{word}");
    }
}

#[test]
fn multiple_prefix_arms_preserve_maximum_unique_multiplicity() {
    let options=NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred};
    // The independent target binds terminal alkyl lengths along a fixed
    // polyol chain, including all 2+2 positional isomers up to reflection.
    let target=|lengths:&[usize]| {
        let mut sm=String::new();
        for &n in lengths {
            sm.push_str("C(OC(=O)CCC(=O)O");
            sm.push_str(&"C".repeat(n));
            sm.push(')');
        }
        smiles::parse_smiles(&sm).unwrap()
    };
    let mut failures=Vec::new();
    let mut targets=Vec::<ChemicalGraphV1>::new();
    for (lengths,word) in [
        (&[2,2,1,1][..],"diethyl 3,4-bis[(4-methoxy-4-oxobutanoyl)oxy]butane-1,2-diyl dibutanedioate"),
        (&[2,1,2,1],"diethyl 2,4-bis[(4-methoxy-4-oxobutanoyl)oxy]butane-1,3-diyl dibutanedioate"),
        (&[2,1,1,2],"diethyl 2,3-bis[(4-methoxy-4-oxobutanoyl)oxy]butane-1,4-diyl dibutanedioate"),
        (&[1,2,2,1],"diethyl 1,4-bis[(4-methoxy-4-oxobutanoyl)oxy]butane-2,3-diyl dibutanedioate"),
        (&[2,1,1,1,2],"trimethyl 1,5-bis[(4-ethoxy-4-oxobutanoyl)oxy]pentane-2,3,4-triyl tributanedioate"),
        (&[1,1,2,2,3],"diethyl 4,5-bis[(4-methoxy-4-oxobutanoyl)oxy]-1-[(4-oxo-4-propoxybutanoyl)oxy]pentane-2,3-diyl dibutanedioate"),
        (&[1,2,1,2,3],"diethyl 1,3-bis[(4-methoxy-4-oxobutanoyl)oxy]-5-[(4-oxo-4-propoxybutanoyl)oxy]pentane-2,4-diyl dibutanedioate"),
    ] {
        let mut g=target(lengths);
        assert!(targets.iter().all(|t|!t.is_isomorphic_to(&g).unwrap()));
        targets.push(g.clone());
        for _ in 0..2{
            let n=structure_to_name(&g,&options).unwrap();
            assert_eq!(n.name,word);
            assert!(n.decisions.iter().any(|d|d.source_section.contains("P-51.3.2.1")));
            g.atoms.sort_by_key(|a|a.id.bytes().fold(0u32,|v,b|(v*31+u32::from(b))%53));
            g.bonds.reverse();
        }
        let input=NameInput{name:word.into(),language:options.language,kind:Some(options.kind)};
        match name_to_structure(&input) {
            Ok(p) if p.graph.is_isomorphic_to(&g).unwrap()=>(),
            Ok(_)=>failures.push(format!("{lengths:?} wrong graph")),
            Err(e)=>failures.push(format!("{lengths:?} {e:?}")),
        }
    }
    assert!(failures.is_empty(),"{failures:?}");
    for word in ["diethyl dimethyl butane-1,2,3,4-tetrayl tetrabutanedioate","diethyl methyl 4-[(4-methoxy-4-oxobutanoyl)oxy]butane-1,2,3-triyl tributanedioate"]{
        assert!(matches!(name_to_structure(&NameInput{name:word.into(),kind:None,language:options.language}),Err(NamingFailure::Ambiguous{..})));
    }
    for (order,pin) in [
        (&[1,2,3,4][..],"1-[(4-butoxy-4-oxobutanoyl)oxy]-3-[(4-ethoxy-4-oxobutanoyl)oxy]-4-[(4-methoxy-4-oxobutanoyl)oxy]butan-2-yl propyl butanedioate"),
        (&[2,1,3,4],"1-[(4-butoxy-4-oxobutanoyl)oxy]-4-[(4-ethoxy-4-oxobutanoyl)oxy]-3-[(4-methoxy-4-oxobutanoyl)oxy]butan-2-yl propyl butanedioate"),
        (&[1,3,2,4],"4-[(4-butoxy-4-oxobutanoyl)oxy]-3-[(4-ethoxy-4-oxobutanoyl)oxy]-1-[(4-methoxy-4-oxobutanoyl)oxy]butan-2-yl propyl butanedioate"),
        (&[1,2,3,4,5],"2-[(4-butoxy-4-oxobutanoyl)oxy]-4-[(4-ethoxy-4-oxobutanoyl)oxy]-5-[(4-methoxy-4-oxobutanoyl)oxy]-1-{[4-oxo-4-(pentyloxy)butanoyl]oxy}pentan-3-yl propyl butanedioate"),
    ]{
        let mut g=target(order);
        assert!(targets.iter().all(|t|!t.is_isomorphic_to(&g).unwrap()));
        targets.push(g.clone());
        for _ in 0..2{
            let n=structure_to_name(&g,&options).unwrap();
            assert_eq!(n.name,pin);
            assert!(n.decisions.iter().any(|d|d.source_section.contains("P-51.3.2.1/P-45.5")));
            g.atoms.rotate_left(13);g.bonds.reverse();
        }
        let p=name_to_structure(&NameInput{name:pin.into(),kind:Some(options.kind),language:options.language}).unwrap_or_else(|e|panic!("{order:?} {e:?}"));
        assert!(p.graph.is_isomorphic_to(&g).unwrap());
    }
    let lower="butyl 2-[(4-ethoxy-4-oxobutanoyl)oxy]-3-[(4-methoxy-4-oxobutanoyl)oxy]-4-[(4-oxo-4-propoxybutanoyl)oxy]butyl butanedioate";
    let a=analyze_name(&NameInput{name:lower.into(),language:options.language,kind:Some(options.kind)},&Default::default()).unwrap();
    assert!(a.input_requirement.is_err());
    assert!(a.parsed.graph.is_isomorphic_to(&target(&[4,2,1,3])).unwrap());
}

#[test]
fn senior_acid_paths_precede_multiplication_on_a_shared_polyol() {
    let pin = NamingOptions { language: NamingLanguage::English, kind: NameKind::Preferred };
    for (sm, word) in [
        ("COC(=O)CCC(=O)OCC(OC(=O)CC(=O)OC)COC(=O)CCC(=O)OC",
         "dimethyl 2-[(3-methoxy-3-oxopropanoyl)oxy]propane-1,3-diyl dibutanedioate"),
        ("COC(=O)CC(=O)OCC(OC(=O)CCC(=O)OC)COC(=O)CC(=O)OC",
         "1,3-bis[(3-methoxy-3-oxopropanoyl)oxy]propan-2-yl methyl butanedioate"),
        ("CCOC(=O)CCC(=O)OCC(OC(=O)CCC(=O)OCC)COC(=O)CC(=O)OC",
         "diethyl 3-[(3-methoxy-3-oxopropanoyl)oxy]propane-1,2-diyl dibutanedioate"),
        ("CCOC(=O)CCC(=O)OCC(OC(=O)CC(=O)OCCC)COC(=O)CCC(=O)OC",
         "ethyl methyl 2-[(3-oxo-3-propoxypropanoyl)oxy]propane-1,3-diyl dibutanedioate"),
        ("CCOC(=O)CCCC(=O)OCC(OC(=O)CCC(=O)OC)COC(=O)CC(=O)OC",
         "ethyl 2-[(4-methoxy-4-oxobutanoyl)oxy]-3-[(3-methoxy-3-oxopropanoyl)oxy]propyl pentanedioate"),
        ("COC(=O)CCC(=O)OCC(OC(=O)CCC(=O)OC)C(OC(=O)CC(=O)OC)COC(=O)CCC(=O)OC",
         "trimethyl 3-[(3-methoxy-3-oxopropanoyl)oxy]butane-1,2,4-triyl tributanedioate"),
    ] {
        let mut graph = smiles::parse_smiles(sm).unwrap();
        let input = NameInput { name: word.into(), language: pin.language, kind: Some(pin.kind) };
        let source = name_to_structure(&input).unwrap();
        assert!(source.graph.is_isomorphic_to(&graph).unwrap());
        for _ in 0..2 {
            let named = structure_to_name(&graph, &pin).unwrap();
            assert_eq!(named.name, word);
            graph.atoms.rotate_left(9);
            graph.bonds.reverse();
            for bond in &mut graph.bonds {
                bond.atoms.reverse();
            }
        }
    }
}

#[test]
fn shorter_repeated_acids_and_unneeded_locants_do_not_select_the_parent() {
    for (sm, word) in [
        ("COC(=O)CC(=O)OCC(OC(=O)CCC(=O)OC)COC(=O)CC(=O)OC",
         "1-{1,3-bis[(3-methoxy-3-oxopropanoyl)oxy]propan-2-yl} 4-methyl butanedioate"),
        ("CCOC(=O)CCCC(=O)OCC(OC(=O)CCC(=O)OC)COC(=O)CC(=O)OC",
         "1-ethyl 5-{2-[(4-methoxy-4-oxobutanoyl)oxy]-3-[(3-methoxy-3-oxopropanoyl)oxy]propyl} pentanedioate"),
        ("COC(=O)CC(=O)OCC(OC(=O)CCC(=O)OC)COC(=O)CC(=O)OC",
         "dimethyl 2-[(4-methoxy-4-oxobutanoyl)oxy]propane-1,3-diyl dipropanedioate"),
    ] {
        let graph = smiles::parse_smiles(sm).unwrap();
        let input = NameInput { name: word.into(), language: NamingLanguage::English, kind: None };
        assert!(name_to_structure(&input).unwrap().graph.is_isomorphic_to(&graph).unwrap());
        assert!(name_to_structure(&NameInput { kind: Some(NameKind::Preferred), ..input }).is_err());
    }
}

#[test]
fn mixed_star_skeleton_then_multiplication_then_prefixes() {
    let pin = NamingOptions { language: NamingLanguage::English, kind: NameKind::Preferred };
    for (smiles, word, section) in [
        ("COC(=O)C=CC(=O)OCC(OC(=O)CCC(=O)OC)COC(=O)C=CC(=O)OC",
         "dimethyl 2-[(4-methoxy-4-oxobutanoyl)oxy]propane-1,3-diyl di(but-2-enedioate)", "P-44.4.1.1"),
        ("COC(=O)C#CC(=O)OCC(OC(=O)CCC(=O)OC)COC(=O)C#CC(=O)OC",
         "dimethyl 2-[(4-methoxy-4-oxobutanoyl)oxy]propane-1,3-diyl di(but-2-ynedioate)", "P-44.4.1.1"),
        ("COC(=O)CCC(=O)OCC(OC(=O)C=CC(=O)OC)COC(=O)CCC(=O)OC",
         "1,3-bis[(4-methoxy-4-oxobutanoyl)oxy]propan-2-yl methyl but-2-enedioate", "P-44.4.1.1"),
        ("COC(=O)CCCC(=O)OCC(OC(=O)C=CC(=O)OC)COC(=O)CCCC(=O)OC",
         "dimethyl 2-[(4-methoxy-4-oxobut-2-enoyl)oxy]propane-1,3-diyl di(pentanedioate)", "P-44.3.2"),
        ("COC(=O)C(C)CC(=O)OCC(OC(=O)CCC(=O)OC)COC(=O)CC(C)C(=O)OC",
         "1,1′-dimethyl 2-[(4-methoxy-4-oxobutanoyl)oxy]propane-1,3-diyl bis(2-methylbutanedioate)", "P-45.1"),
        ("COC(=O)CC(C)C(=O)OCC(OC(=O)CCC(=O)OC)COC(=O)C(C)CC(=O)OC",
         "4,4′-dimethyl 2-[(4-methoxy-4-oxobutanoyl)oxy]propane-1,3-diyl bis(2-methylbutanedioate)", "P-45.1"),
        ("COC(=O)C(Cl)CC(=O)OCC(OC(=O)CCC(=O)OC)COC(=O)CC(Cl)C(=O)OC",
         "1,1′-dimethyl 2-[(4-methoxy-4-oxobutanoyl)oxy]propane-1,3-diyl bis(2-chlorobutanedioate)", "P-45.1"),
        ("COC(=O)CC(Cl)C(=O)OCC(OC(=O)CCC(=O)OC)COC(=O)C(Cl)CC(=O)OC",
         "4,4′-dimethyl 2-[(4-methoxy-4-oxobutanoyl)oxy]propane-1,3-diyl bis(2-chlorobutanedioate)", "P-45.1"),
        ("COC(=O)C(O)CC(=O)OCC(OC(=O)CCC(=O)OC)COC(=O)CC(O)C(=O)OC",
         "1,1′-dimethyl 2-[(4-methoxy-4-oxobutanoyl)oxy]propane-1,3-diyl bis(2-hydroxybutanedioate)", "P-45.1"),
        ("COC(=O)CC(O)C(=O)OCC(OC(=O)CCC(=O)OC)COC(=O)C(O)CC(=O)OC",
         "4,4′-dimethyl 2-[(4-methoxy-4-oxobutanoyl)oxy]propane-1,3-diyl bis(2-hydroxybutanedioate)", "P-45.1"),
        ("COC(=O)C(C)CC(=O)OCC(OC(=O)CCC(=O)OC)COC(=O)C(C)CC(=O)OC",
         "1-{3-[(4-methoxy-3-methyl-4-oxobutanoyl)oxy]-2-[(4-methoxy-4-oxobutanoyl)oxy]propyl} 4-methyl 2-methylbutanedioate", "P-45.5"),
        ("COC(=O)CCC(=O)OCC(OC(=O)C(C)CC(=O)OC)COC(=O)CCC(=O)OC",
         "dimethyl 2-[(4-methoxy-2-methyl-4-oxobutanoyl)oxy]propane-1,3-diyl dibutanedioate", "P-45.1"),
        ("COC(=O)C=CC(=O)OCC(OC(=O)C#CC(=O)OC)COC(=O)C=CC(=O)OC",
         "dimethyl 2-[(4-methoxy-4-oxobut-2-ynoyl)oxy]propane-1,3-diyl di(but-2-enedioate)", "P-44.4.1.2"),
        ("COC(=O)C(Cl)CC(=O)OCC(OC(=O)C(C)CC(=O)OC)COC(=O)CC(Cl)C(=O)OC",
         "1,1′-dimethyl 2-[(4-methoxy-2-methyl-4-oxobutanoyl)oxy]propane-1,3-diyl bis(2-chlorobutanedioate)", "P-45.1"),
        ("COC(=O)C(Cl)CC(=O)OCC(OC(=O)C(C)C(C)C(=O)OC)COC(=O)CCC(=O)OC",
         "1-[(3-chloro-4-methoxy-4-oxobutanoyl)oxy]-3-[(4-methoxy-4-oxobutanoyl)oxy]propan-2-yl methyl 2,3-dimethylbutanedioate", "P-45.2.1"),
        ("COC(=O)C(Cl)CC(=O)OCC(OC(=O)C(C)CC(=O)OC)COC(=O)CCC(=O)OC",
         "1-{1-[(3-chloro-4-methoxy-4-oxobutanoyl)oxy]-3-[(4-methoxy-4-oxobutanoyl)oxy]propan-2-yl} 4-methyl 2-methylbutanedioate", "P-45.5"),
        ("COC(=O)C(C)CC(=O)OCC(OC(=O)CCC(=O)OC)C(OC(=O)CCC(=O)OC)COC(=O)CC(C)C(=O)OC",
         "1,1′-dimethyl 2,3-bis[(4-methoxy-4-oxobutanoyl)oxy]butane-1,4-diyl bis(2-methylbutanedioate)", "P-45.2.1"),
        ("COC(=O)c1ccc(C(=O)OCC(OC(=O)CCC(=O)OC)COC(=O)c2ccc(C(=O)OC)cc2)cc1",
         "dimethyl 2-[(4-methoxy-4-oxobutanoyl)oxy]propane-1,3-diyl di(benzene-1,4-dicarboxylate)", "P-52.2.8"),
        ("COC(=O)CCC(=O)OCC(OC(=O)c1ccc(C(=O)OC)cc1)COC(=O)CCC(=O)OC",
         "1,3-bis[(4-methoxy-4-oxobutanoyl)oxy]propan-2-yl methyl benzene-1,4-dicarboxylate", "P-52.2.8"),
        ("COC(=O)C1CCC(C(=O)OCC(OC(=O)CCC(=O)OC)COC(=O)C2CCC(C(=O)OC)CC2)CC1",
         "dimethyl 2-[(4-methoxy-4-oxobutanoyl)oxy]propane-1,3-diyl di(cyclohexane-1,4-dicarboxylate)", "P-52.2.8"),
        ("COC(=O)c1ccc(C(=O)OCC(OC(=O)c2cccc(C(=O)OC)c2)COC(=O)c2ccc(C(=O)OC)cc2)cc1",
         "1,3-bis{[4-(methoxycarbonyl)benzoyl]oxy}propan-2-yl methyl benzene-1,3-dicarboxylate", "P-44.4.1.8"),
        ("COC(=O)CCC(=O)Oc1cc(OC(=O)CC(=O)OC)cc(OC(=O)CCC(=O)OC)c1",
         "dimethyl 5-[(3-methoxy-3-oxopropanoyl)oxy]-1,3-phenylene dibutanedioate", "P-44.3.2"),

    ] {
        let mut graph = smiles::parse_smiles(smiles).unwrap();
        let src = NameInput { name: word.into(), language: pin.language, kind: Some(pin.kind) };
        let a = analyze_name(&src, &Default::default()).unwrap();
        assert!(a.input_requirement.is_ok(), "{word}");
        assert!(a.parsed.graph.is_isomorphic_to(&graph).unwrap(), "{word}");
        assert!(name_to_structure_v2(&src).unwrap().graph.is_isomorphic_to(&ChemicalGraphV2::from_v1(&graph)).unwrap());
        for _ in 0..2 {
            let n = structure_to_name(&graph, &pin).unwrap();
            assert_eq!(n.name, word, "{smiles}");
            assert!(n.decisions.iter().any(|d| d.source_section.contains(section)), "{word} {section}");
            graph.atoms.rotate_left(11);
            graph.bonds.rotate_right(3);
            for b in &mut graph.bonds { b.atoms.reverse(); }
        }
    }
}

#[test]
fn mixed_star_wrong_parent_or_missing_enclosure_keeps_the_structure_only() {
    for (smiles, word) in [
        ("COC(=O)CCCC(=O)OCC(OC(=O)C=CC(=O)OC)COC(=O)CCCC(=O)OC",
         "dimethyl 2-[(4-methoxy-4-oxobut-2-enoyl)oxy]propane-1,3-diyl dipentanedioate"),
        ("COC(=O)CCC(=O)OCC(OC(=O)C=CC(=O)OC)COC(=O)CCC(=O)OC",
         "dimethyl 2-[(4-methoxy-4-oxobut-2-enoyl)oxy]propane-1,3-diyl dibutanedioate"),
    ] {
        let target = smiles::parse_smiles(smiles).unwrap();
        let src = NameInput { name: word.into(), language: NamingLanguage::English, kind: Some(NameKind::Preferred) };
        let a = analyze_name(&src, &Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());
        assert!(a.input_requirement.is_err());
        assert!(name_to_structure(&src).is_err());
    }
}
