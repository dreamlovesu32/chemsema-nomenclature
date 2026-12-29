//! P-65.6.3.3.2.1: independently supplied complete ester graphs.
use chemsema_nomenclature::*;
use english::general::NameDesignation;
fn opts()->NamingOptions {NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}}
fn input(name:&str)->NameInput {NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}}
fn pair(smiles:&str,name:&str,count:usize,locants:bool) {
    let graph=smiles::parse_smiles(smiles).unwrap();
    let plan=english::ester_owner::plan_carboxylic_polyester(&graph).unwrap_or_else(|e|panic!("{name}: {e:?}")).unwrap_or_else(||panic!("missing plan {name}"));
    assert_eq!(plan.graph(),&graph);assert_eq!(plan.sites().len(),count);assert_eq!(plan.locants_required(),locants,"{name}");
    assert_eq!(plan.render(NameKind::Preferred).unwrap().name,name);
    assert_eq!(structure_to_name(&graph,&opts()).unwrap().name,name);
    let analysis=analyze_name(&input(name),&Default::default()).unwrap_or_else(|e|panic!("{name}: {e:?}"));
    assert!(chemistry::same_benzene_core_representation(&analysis.parsed.graph,&graph).unwrap(),"{name}");
    assert_eq!(analysis.supplied.designation,Some(NameDesignation::Preferred),"{name}");
    assert!(analysis.input_requirement.is_ok(),"{name}: {:?}",analysis.supplied);
    assert!(chemistry::same_benzene_core_representation(&name_to_structure(&input(name)).unwrap().graph,&graph).unwrap());
}
#[test]
fn one_acid_all_real_organyl_sites_and_printed_examples() {
    for (s,n,c,l) in [
        ("COC(=O)CCC(=O)OC","dimethyl butanedioate",2,false),
        ("CCOC(=O)CC(=O)OC","ethyl methyl propanedioate",2,false),
        ("CCOC(=O)CCC(=O)OC","ethyl methyl butanedioate",2,false),
        ("CC(C(=O)OC)CC(C(=O)OC)C(=O)OC","trimethyl butane-1,1,3-tricarboxylate",3,false),
        ("CC(C(=O)OC)CC(C(=O)OCC)C(=O)OCC","1,1-diethyl 3-methyl butane-1,1,3-tricarboxylate",3,true),
        ("CCOC(=O)CC(Cl)C(=O)OC","4-ethyl 1-methyl 2-chlorobutanedioate",2,true),
    ] {pair(s,n,c,l);}
}
#[test]
fn existing_carbon_ring_and_complete_rooted_child_consumers_compose() {
    for (s,n,c,l) in [
        ("COC(=O)C1CCC(C(=O)OC)CC1","dimethyl cyclohexane-1,4-dicarboxylate",2,false),
        ("COC(=O)c1ccc(C(=O)OCC)cc1","ethyl methyl benzene-1,4-dicarboxylate",2,false),
        ("COC(=O)CCC(=O)Oc1ccccc1","methyl phenyl butanedioate",2,false),
        ("COC(=O)CCC(=O)OC1CC1","cyclopropyl methyl butanedioate",2,false),
        ("ClCCOC(=O)CCC(=O)OCCCl","bis(2-chloroethyl) butanedioate",2,false),
        ("CC(C)OC(=O)CCC(=O)OC(C)C","di(propan-2-yl) butanedioate",2,false),
        ("CCOC(=O)C=CC(=O)OC","ethyl methyl but-2-enedioate",2,false),
    ] {pair(s,n,c,l);}
}
#[test]
fn structural_ambiguity_is_distinct_from_raw_source_qualification() {
    for n in ["ethyl methyl 2-chlorobutanedioate","diethyl methyl butane-1,1,3-tricarboxylate"] {
        assert!(matches!(analyze_name(&input(n),&Default::default()),Err(NamingFailure::Ambiguous {..})),"{n}");
    }
    for (s,n) in [
        ("CCOC(=O)CC(Cl)C(=O)OC","04-ethyl 1-methyl 2-chlorobutanedioate"),
        ("CCOC(=O)CCC(=O)OC","1-ethyl 4-methyl butanedioate"),
        ("CCOC(=O)CCC(=O)OC","methyl ethyl butanedioate"),
        ("COC(=O)CCC(=O)OC","methyl methyl butanedioate"),
    ] {
        let a=analyze_name(&input(n),&Default::default()).unwrap_or_else(|e|panic!("{n}: {e:?}"));
        assert!(a.parsed.graph.is_isomorphic_to(&smiles::parse_smiles(s).unwrap()).unwrap(),"{n}");
        assert_eq!(a.supplied.designation,None,"{n}");assert!(a.input_requirement.is_err());
    }
}
#[test]
fn source_parent_and_organyl_general_status_remain_separate_from_pin() {
    for (s,n) in [
        ("COC(=O)CCC(=O)OC","dimethyl succinate"),
        ("CCOC(=O)CC(=O)OC","ethyl methyl malonate"),
        ("CC(C)OC(=O)CCC(=O)OC(C)C","diisopropyl butanedioate"),
    ] {
        let a=analyze_name(&input(n),&Default::default()).unwrap_or_else(|e|panic!("{n}: {e:?}"));
        assert!(a.parsed.graph.is_isomorphic_to(&smiles::parse_smiles(s).unwrap()).unwrap(),"{n}");
        assert!(a.supplied.designation.is_some_and(|d|!matches!(d,NameDesignation::Preferred|NameDesignation::RetainedPreferred)),"{n}: {:?}",a.supplied);
        assert!(a.input_requirement.is_err());
        assert!(name_to_structure(&NameInput {kind:Some(NameKind::Systematic),..input(n)}).is_ok());
    }
}
#[test]
fn all_ester_atoms_survive_arbitrary_storage_ids_and_public_v2() {
    let g=smiles::parse_smiles("CC(C(=O)OC)CC(C(=O)OCC)C(=O)OCC").unwrap();
    let name="1,1-diethyl 3-methyl butane-1,1,3-tricarboxylate";let mut seed=2183u64;
    for _ in 0..12 {
        let mut p=g.clone();for i in (1..p.atoms.len()).rev() {seed=seed.wrapping_mul(6364136223846793005).wrapping_add(1);p.atoms.swap(i,seed as usize%(i+1));}
        let ids=p.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("ester-child-{}",i*17))).collect::<std::collections::BTreeMap<_,_>>();
        for a in &mut p.atoms {a.id=ids[&a.id].clone();}for b in &mut p.bonds {b.atoms=b.atoms.clone().map(|a|ids[&a].clone());b.atoms.swap(0,1);}p.bonds.reverse();
        for c in &mut p.components {c.atoms=c.atoms.iter().rev().map(|a|ids[a].clone()).collect();}
        p.assumptions.push(graph::GraphAssumptionV1 {code:"source-name".into(),detail:Some("methane".into())});
        assert_eq!(structure_to_name(&p,&opts()).unwrap().name,name);
    }
    let v2=ChemicalGraphV2::from_v1(&g);
    assert_eq!(EnglishIupac2013GraphV2Engine.name_graph_v2(&v2,&opts()).unwrap().name,name);
    assert!(name_to_structure_v2(&input(name)).unwrap().graph.is_isomorphic_to(&v2).unwrap());
    pair(&format!("COC(=O){}C(=O)OC","C".repeat(19)),"dimethyl henicosanedioate",2,false);
}
#[test]
fn senior_acid_and_shared_alcohol_are_not_erased_into_independent_organyls() {
    for s in ["O=C(O)CCC(=O)OCCOC(=O)CC", "O=C1OCCOC(=O)CC1", "CC(=O)OCCOC(C)=O", "COC(=O)CCC(=O)OC(=O)CC"] {
        let g=smiles::parse_smiles(s).unwrap();assert!(english::ester_owner::plan_carboxylic_polyester(&g).unwrap().is_none(),"{s}");
    }
}
#[test]
fn complete_written_locant_lists_are_qualified_separately_from_unique_allocation() {
    for n in ["3,1-diethyl 2-methyl propane-1,2,3-tricarboxylate","4-ethyl methyl 2-chlorobutanedioate"] {
        let a=analyze_name(&input(n),&Default::default()).unwrap();
        assert_eq!(a.supplied.designation,None,"{n}");assert!(a.input_requirement.is_err());
    }
}
#[test]
fn temporary_construction_bond_ids_do_not_restrict_valid_input_ids() {
    let mut g=smiles::parse_smiles("COC(=O)CCC(=O)OC").unwrap();
    for (i,b) in g.bonds.iter_mut().enumerate() {b.id=format!("ester-bond-{}",i+7);}
    g.validate().unwrap();
    assert_eq!(structure_to_name(&g,&opts()).unwrap().name,"dimethyl butanedioate");
}

#[test]
fn unique_polyacid_keeps_terminal_monoacids_as_mapped_organyl_prefixes() {
    for (sm,name) in [
        ("COC(=O)CCC(=O)OCCOC(=O)C","2-(acetyloxy)ethyl methyl butanedioate"),
        ("CC(=O)OCCOC(=O)CC(=O)OCCOC(=O)C","bis[2-(acetyloxy)ethyl] propanedioate"),
        ("CC(=O)OCCOC(=O)CCC(=O)OCCOC(=O)CC","2-(acetyloxy)ethyl 2-(propanoyloxy)ethyl butanedioate"),
        ("CCOC(=O)CCCC(=O)OCCCOC(=O)CC","ethyl 3-(propanoyloxy)propyl pentanedioate"),
    ] {pair(sm,name,2,false);}
}
#[test]
fn contracted_organyl_locant_is_local_and_general() {
    let sm="COC(=O)CCC(=O)OCCOC(=O)C";
    let mut source=input("2-acetoxyethyl methyl butanedioate");
    source.kind=Some(NameKind::Systematic);
    let analysis=analyze_name(&source,&Default::default()).unwrap();
    assert!(analysis.parsed.graph.is_isomorphic_to(&smiles::parse_smiles(sm).unwrap()).unwrap());
    assert_eq!(analysis.supplied.designation,Some(NameDesignation::GeneralSystematic));
    assert!(analysis.input_requirement.is_ok());
    assert!(name_to_structure(&input(&source.name)).is_err());
}

#[test]
fn acyloxy_aliases_cannot_split_a_real_multiplier() {
    let gold=smiles::parse_smiles("CC(=O)OCCOC(=O)CCC(=O)OCCOC(=O)C").unwrap();
    for word in ["2-acetoxyethyl 2-(acetyloxy)ethyl butanedioate","2-(acetyloxy)ethyl 2-acetoxyethyl butanedioate"] {
        let mut source=input(word);
        source.kind=None;
        let parsed=name_to_structure(&source).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&gold).unwrap());
        source.kind=Some(NameKind::Systematic);
        assert!(name_to_structure(&source).is_err(),"{word}");
    }
    let named=structure_to_name(&gold,&opts()).unwrap();
    assert_eq!(named.name,"bis[2-(acetyloxy)ethyl] butanedioate");
}

#[test]
fn acyl_local_positions_are_independent_of_ester_suffix_positions() {
    for (sm,name,locants) in [
        ("COC(=O)C(Cl)CC(=O)OCCOC(=O)C","4-[2-(acetyloxy)ethyl] 1-methyl 2-chlorobutanedioate",true),
        ("COC(=O)CCC(=O)OCCOC(=O)C(Cl)C","2-[(2-chloropropanoyl)oxy]ethyl methyl butanedioate",false),
        ("COC(=O)CCC(=O)OCCOC(=O)c1ccccc1","2-(benzoyloxy)ethyl methyl butanedioate",false),
    ] {pair(sm,name,2,locants);}
    assert!(matches!(name_to_structure(&input("2-(acetyloxy)ethyl methyl 2-chlorobutanedioate")),Err(NamingFailure::Ambiguous{..})));
}

#[test]
fn substituted_benzoic_candidate_wins_on_real_prefix_count() {
    for (sm,name) in [
        ("O=C(Oc1ccccc1)c1cccc(OC(=O)c2ccccc2)c1","phenyl 3-(benzoyloxy)benzoate"),
        ("COC(=O)c1ccc(OC(=O)c2ccccc2)cc1","methyl 4-(benzoyloxy)benzoate"),
        ("O=C(c1ccccc1)Oc1ccccc1C(=O)OCC","ethyl 2-(benzoyloxy)benzoate"),
    ] {pair(sm,name,1,false);}
}

#[test]
fn alternate_benzoic_parent_keeps_constitution_without_pin() {
    let gold=smiles::parse_smiles("O=C(Oc1ccccc1)c1cccc(OC(=O)c2ccccc2)c1").unwrap();
    for word in ["3-(phenoxycarbonyl)phenyl benzoate","phenyl 5-(benzoyloxy)benzoate"] {
        let source=input(word);
        let a=analyze_name(&source,&Default::default()).unwrap_or_else(|e|panic!("{word} {e:?}"));
        assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&gold).unwrap());
        assert!(a.input_requirement.is_err(),"{word}");
        assert!(name_to_structure(&source).is_err());
    }
}

#[test]
fn aromatic_parent_counts_ignore_component_and_atom_order() {
    let mut graph=smiles::parse_smiles("O=C(c1ccccc1)Oc1cccc(C(=O)Oc2ccccc2)c1").unwrap();
    for i in 1..5 {
        graph.atoms.rotate_left(i);
        graph.bonds.reverse();
        for b in &mut graph.bonds { b.atoms.reverse(); }
        assert_eq!(structure_to_name(&graph,&opts()).unwrap().name,"phenyl 3-(benzoyloxy)benzoate");
    }
}

#[test]
fn competing_ester_positions_precede_complete_name_comparison() {
    let graph=smiles::parse_smiles("COC(=O)c1ccccc1OC(=O)c1ccc(Cl)cc1").unwrap();
    let name=structure_to_name(&graph,&opts()).unwrap();
    assert_eq!(name.name,"methyl 2-[(4-chlorobenzoyl)oxy]benzoate");
    let parsed=name_to_structure(&input(&name.name)).unwrap();
    assert!(chemistry::same_benzene_core_representation(&parsed.graph,&graph).unwrap());
    pair("COC(=O)C1=CC=CC=C1OC(=O)C1=CC=C(Cl)C=C1",&name.name,1,false);
    let tied=smiles::parse_smiles("COC(=O)c1ccc(OC(=O)c2ccc(Cl)cc2)cc1").unwrap();
    let a=analyze_name(&input("methyl 4-[(4-chlorobenzoyl)oxy]benzoate"),&Default::default()).unwrap();
    assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&tied).unwrap());
    assert!(a.input_requirement.is_err());
    assert_eq!(a.supplied.designation,None);
    let winner=structure_to_name(&tied,&opts()).unwrap();
    assert_eq!(winner.name,"4-(methoxycarbonyl)phenyl 4-chlorobenzoate");
    assert!(winner.decisions.iter().any(|d|d.source_section=="P-45.5"));
    pair("COC(=O)c1ccc(OC(=O)c2ccc(Cl)cc2)cc1",&winner.name,1,false);
    // Vary the alkyl component independently of the acid rings.
    pair("CCOC(=O)c1ccc(OC(=O)c2ccc(Cl)cc2)cc1","4-(ethoxycarbonyl)phenyl 4-chlorobenzoate",1,false);
}

#[test]
fn benzoate_lower_locants_can_reverse_the_selected_ester_bond() {
    let graph=smiles::parse_smiles("COC(=O)c1ccc(OC(=O)c2ccccc2Cl)cc1").unwrap();
    let named=structure_to_name(&graph,&opts()).unwrap();
    assert_eq!(named.name,"4-(methoxycarbonyl)phenyl 2-chlorobenzoate");
    let parsed=name_to_structure(&input(&named.name)).unwrap();
    assert!(chemistry::same_benzene_core_representation(&parsed.graph,&graph).unwrap());
}

#[test]
fn citation_order_breaks_equal_benzoate_prefix_sets() {
    // P-45.2.3: bromo before chloromethylbenzoyloxy gives [4,2].
    // Chloro before methyl gives [2,4] on the opposite parent.
    pair("COC(=O)c1c(OC(=O)c2c(Cl)cc(C)cc2)cc(Br)cc1",
         "5-bromo-2-(methoxycarbonyl)phenyl 2-chloro-4-methylbenzoate",1,false);
    let gold=smiles::parse_smiles("COC(=O)c1c(Cl)cc(C)cc1").unwrap();
    assert_eq!(structure_to_name(&gold,&opts()).unwrap().name,"methyl 2-chloro-4-methylbenzoate");
    let parsed=name_to_structure(&input("methyl 2-chloro-4-methylbenzoate")).unwrap();
    assert!(chemistry::same_benzene_core_representation(&parsed.graph,&gold).unwrap());
}

#[test]
fn dual_role_monoacids_keep_their_ester_on_the_selected_organyl() {
    for (sm,name) in [
        ("COC(=O)COC(=O)CCC(=O)Oc1cccc(C(=O)OC)c1","3-(methoxycarbonyl)phenyl 2-methoxy-2-oxoethyl butanedioate"),
        ("COC(=O)c1cccc(OC(=O)CCC(=O)Oc2cccc(C(=O)OC)c2)c1","bis[3-(methoxycarbonyl)phenyl] butanedioate"),
        ("CCOC(=O)c1ccc(OC(=O)CC(=O)OC)cc1","4-(ethoxycarbonyl)phenyl methyl propanedioate"),
        ("COC(=O)COC(=O)CCC(=O)OCC(=O)OC","bis(2-methoxy-2-oxoethyl) butanedioate"),
    ] { pair(sm,name,2,false); }
}

#[test]
fn dual_role_positions_and_order_remain_local_to_the_written_groups() {
    let sm="COC(=O)COC(=O)CCC(=O)Oc1cccc(C(=O)OC)c1";
    let mut g=smiles::parse_smiles(sm).unwrap();
    for n in [3,7,11] {
        g.atoms.rotate_left(n);
        g.bonds.reverse();
        for b in &mut g.bonds {b.atoms.reverse();}
        assert_eq!(structure_to_name(&g,&opts()).unwrap().name,"3-(methoxycarbonyl)phenyl 2-methoxy-2-oxoethyl butanedioate");
    }
    for word in [
        "2-methoxy-2-oxoethyl 3-(methoxycarbonyl)phenyl butanedioate",
        "5-(methoxycarbonyl)phenyl 2-methoxy-2-oxoethyl butanedioate",
        "3-(methoxycarbonyl)phenyl 2-oxo-2-methoxyethyl butanedioate",
        "[3-(methoxycarbonyl)phenyl] (2-methoxy-2-oxoethyl) butanedioate",
    ] {
        let a=analyze_name(&input(word),&Default::default()).unwrap_or_else(|e|panic!("{word}: {e:?}"));
        assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&g).unwrap(),"{word}");
        assert!(a.input_requirement.is_err(),"{word}");
    }
    let split="3-(methoxycarbonyl)phenyl 3-(methoxycarbonyl)phenyl butanedioate";
    let a=analyze_name(&input(split),&Default::default()).unwrap();
    assert!(a.input_requirement.is_err());
    assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&smiles::parse_smiles("COC(=O)c1cccc(OC(=O)CCC(=O)Oc2cccc(C(=O)OC)c2)c1").unwrap()).unwrap());
}

#[test]
fn dual_role_external_positions_bind_the_complete_group() {
    pair("COC(=O)C(Cl)CC(=O)Oc1ccc(C(=O)OC)cc1",
         "4-[4-(methoxycarbonyl)phenyl] 1-methyl 2-chlorobutanedioate",2,true);
    let wrong=analyze_name(&input("1-methyl 4-[4-(methoxycarbonyl)phenyl] 2-chlorobutanedioate"),&Default::default()).unwrap();
    assert!(wrong.input_requirement.is_err());
    assert!(chemistry::same_benzene_core_representation(&wrong.parsed.graph,&smiles::parse_smiles("COC(=O)C(Cl)CC(=O)Oc1ccc(C(=O)OC)cc1").unwrap()).unwrap());
    assert!(matches!(name_to_structure(&input("methyl 4-(methoxycarbonyl)phenyl 2-chlorobutanedioate")),Err(NamingFailure::Ambiguous {..})));
}

#[test]
fn ring_chain_ester_parent_uses_attachment_and_length() {
    for (sm,name) in [
        ("CC(=O)Oc1ccccc1CCOC(=O)C","2-[2-(acetyloxy)ethyl]phenyl acetate"),
        ("CC(=O)OCc1ccccc1CCOC(=O)C","2-{2-[(acetyloxy)methyl]phenyl}ethyl acetate"),
        ("CC(=O)OCCc1ccccc1CCCOC(=O)C","3-{2-[2-(acetyloxy)ethyl]phenyl}propyl acetate"),
        ("CCC(=O)Oc1ccc(CCOC(=O)CC)cc1","4-[2-(propanoyloxy)ethyl]phenyl propanoate"),
        ("CC(=O)OC1CCC(CCOC(=O)C)CC1","4-[2-(acetyloxy)ethyl]cyclohexyl acetate"),
    ] {
        pair(sm,name,1,false);
        let mut g=smiles::parse_smiles(sm).unwrap();
        g.bonds.reverse();g.atoms.rotate_left(5);
        for b in &mut g.bonds {b.atoms.reverse();}
        assert_eq!(structure_to_name(&g,&opts()).unwrap().name,name);
    }
}

#[test]
fn ring_chain_source_does_not_borrow_the_preferred_attachment() {
    for (sm,wrong) in [
        ("CC(=O)Oc1ccccc1CCOC(=O)C","2-[2-(acetyloxy)phenyl]ethyl acetate"),
        ("CC(=O)OCc1ccccc1CCOC(=O)C","{2-[2-(acetyloxy)ethyl]phenyl}methyl acetate"),
    ] {
        let gold=smiles::parse_smiles(sm).unwrap();
        let a=analyze_name(&input(wrong),&Default::default()).unwrap_or_else(|e|panic!("{wrong} {e:?}"));
        assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&gold).unwrap());
        assert!(a.input_requirement.is_err(),"{wrong}");
    }
}

#[test]
fn competing_polyol_chains_retain_the_other_ester_sites() {
    for (sm,name,other) in [
        ("C1(C(OC(=O)CCC)COC(=O)CC)C(C(OC=O)COC(=O)C)CCCC1",
         "1-{2-[2-(acetyloxy)-1-(formyloxy)ethyl]cyclohexyl}ethane-1,2-diyl 1-butanoate 2-propanoate",
         "1-{2-[1-(butanoyloxy)-2-(propanoyloxy)ethyl]cyclohexyl}ethane-1,2-diyl 2-acetate 1-formate"),
        ("C1(C(OC(=O)C)COC=O)CC(C(OC(=O)CC)COC(=O)CCCC)CC1",
         "1-{3-[1-(acetyloxy)-2-(formyloxy)ethyl]cyclopentyl}ethane-1,2-diyl 2-pentanoate 1-propanoate",
         "1-{3-[2-(pentanoyloxy)-1-(propanoyloxy)ethyl]cyclopentyl}ethane-1,2-diyl 1-acetate 2-formate"),
    ] {
        let mut g=smiles::parse_smiles(sm).unwrap();
        for _ in 0..3 {
            let p=english::ester_owner::plan_alcohol_polyester(&g).unwrap().unwrap();
            assert_eq!(p.graph(),&g);
            assert!(p.locants_required);
            assert_eq!(p.arms.len(),2);
            assert_eq!(p.render(NameKind::Preferred).unwrap().name,name);
            let named=structure_to_name(&g,&opts()).unwrap();
            assert_eq!(named.name,name);
            assert!(named.decisions.iter().any(|d|d.source_section=="P-45.5"));
            g.atoms.rotate_left(9);g.bonds.reverse();
        }
        for source in [name,other] {
            let a=analyze_name(&input(source),&Default::default()).unwrap();
            assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&g).unwrap());
            assert_eq!(a.input_requirement.is_ok(),source==name);
            assert_eq!(a.supplied.designation,if source==name {Some(NameDesignation::Preferred)}else{None});
        }
    }
}

#[test]
fn nitrogen_ring_outranks_the_carbocyclic_alcohol() {
    for (sm,name,wrong) in [
        ("CC(=O)Oc1ccc(-c2ncc(OC(=O)C)cc2)cc1","6-[4-(acetyloxy)phenyl]pyridin-3-yl acetate","4-[5-(acetyloxy)pyridin-2-yl]phenyl acetate"),
        ("CCC(=O)Oc1cccc(-c2ccnc(OC(=O)CCC)c2)c1","4-[3-(propanoyloxy)phenyl]pyridin-2-yl butanoate","3-[2-(butanoyloxy)pyridin-4-yl]phenyl propanoate"),
    ] {
        let g=smiles::parse_smiles(sm).unwrap();
        let p=english::ester_owner::plan_heteroaryl_ester(&g).unwrap().expect("missing N ring");
        assert_eq!(p.graph(),&g);
        assert_eq!(p.render(NameKind::Preferred).unwrap().name,name);
        assert_eq!(structure_to_name(&g,&opts()).unwrap().name,name);
        for word in [name,wrong] {
            let a=analyze_name(&input(word),&Default::default()).unwrap_or_else(|e|panic!("{word}: {e:?}"));
            assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap(),"{word}");
            assert_eq!(a.input_requirement.is_ok(),word==name,"{word}");
        }
    }
}

#[test]
fn nitrogen_ring_numbering_is_physical_and_yl_precedes_the_prefix() {
    for sm in [
        "CC(=O)Oc1ccc(-c2ncc(OC(=O)C)cc2)cc1",
        "CC(=O)OC1=CC=C(C2=NC=C(OC(=O)C)C=C2)C=C1",
    ] {
        let mut g=smiles::parse_smiles(sm).unwrap();
        for i in 1..=5 {
            g.atoms.rotate_left(i);g.bonds.reverse();
            for b in &mut g.bonds{b.atoms.reverse();}
            assert_eq!(structure_to_name(&g,&opts()).unwrap().name,"6-[4-(acetyloxy)phenyl]pyridin-3-yl acetate");
        }
    }
    let g=smiles::parse_smiles("CC(=O)Oc1ccc(-c2ncc(OC(=O)C)cc2)cc1").unwrap();
    for word in ["2-[4-(acetyloxy)phenyl]pyridin-5-yl acetate","06-[4-(acetyloxy)phenyl]pyridin-3-yl acetate","6-(4-(acetyloxy)phenyl)pyridin-3-yl acetate"] {
        let a=analyze_name(&input(word),&Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
        assert!(a.input_requirement.is_err());
    }
    for word in ["1-[4-(acetyloxy)phenyl]pyridin-3-yl acetate","3-[4-(acetyloxy)phenyl]pyridin-3-yl acetate","4-[2-(acetyloxy)pyridin-2-yl]phenyl acetate"] {
        assert!(name_to_structure(&input(word)).is_err());
    }
    for sm in ["CC(=O)Oc1ccc(-C2NCC(OC(=O)C)CC2)cc1","CC(=O)Oc1ccc(-c2ncc(OC(=O)C)nc2)cc1","CC(=O)Oc1ccc(-c2ncc(OC(=O)[13CH3])cc2)cc1"] {
        let g=smiles::parse_smiles(sm).unwrap();
        assert!(english::ester_owner::plan_heteroaryl_ester(&g).unwrap().is_none());
    }
}

#[test]
fn replacement_heterounits_exclude_terminal_esters() {
    for (name,sm) in [
        ("dimethyl 3,8,10,15-tetraoxo-4,7,11,14-tetraoxaheptadecane-1,17-dioate","COC(=O)CC(=O)OCCOC(=O)CC(=O)OCCOC(=O)CC(=O)OC"),
        ("dimethyl 4,9,12,17-tetraoxo-5,8,13,16-tetraoxaicosane-1,20-dioate","COC(=O)CCC(=O)OCCOC(=O)CCC(=O)OCCOC(=O)CCC(=O)OC"),
        ("dimethyl 3,10,12,19-tetraoxo-4,6,9,13,16,18-hexaoxahenicosane-1,21-dioate","COC(=O)CC(=O)OCOCCOC(=O)CC(=O)OCCOCOC(=O)CC(=O)OC"),
        ("dimethyl 3,7,9,13,16,21-hexaoxo-4,6,10,12,17,20-hexaoxatricosane-1,23-dioate","COC(=O)CC(=O)OCOC(=O)CC(=O)OCOC(=O)CCC(=O)OCCOC(=O)CC(=O)OC"),
        ("diethyl 3,8,10,15-tetraoxo-4,7,11,14-tetraoxaheptadecane-1,17-dioate","CCOC(=O)CC(=O)OCCOC(=O)CC(=O)OCCOC(=O)CC(=O)OCC"),
    ] {
        let mut g=smiles::parse_smiles(sm).unwrap();
        for _ in 0..2{
            let p=english::ester_owner::plan_replacement_ester(&g).unwrap().expect("missing replacement plan");
            assert_eq!(p.graph(),&g);
            assert_eq!(p.render(NameKind::Preferred).unwrap().name,name);
            assert_eq!(structure_to_name(&g,&opts()).unwrap().name,name);
            g.atoms.rotate_left(8);g.bonds.reverse();
        }
        let a=analyze_name(&input(name),&Default::default()).unwrap_or_else(|e|panic!("{name} {e:?}"));
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
        a.input_requirement.unwrap();
    }
}

#[test]
fn replacement_general_sources_keep_method_and_actual_connectivity(){
    for (word,sm,pin) in [
        ("di(propan-2-yl) ethane-1,2-diylbis(oxyethane-2,1-diyl) dipropanedioate","CC(C)OC(=O)CC(=O)OCCOCCOCCOC(=O)CC(=O)OC(C)C","di(propan-2-yl) 3,14-dioxo-4,7,10,13-tetraoxahexadecane-1,16-dioate"),
        ("ethyl methyl ethane-1,2-diylbis(oxyethane-2,1-diyl) dipropanedioate","CCOC(=O)CC(=O)OCCOCCOCCOC(=O)CC(=O)OC","ethyl methyl 3,14-dioxo-4,7,10,13-tetraoxahexadecane-1,16-dioate"),
        ("dimethyl ethane-1,2-diylbis(oxyethane-2,1-diyl) dipropanedioate","COC(=O)CC(=O)OCCOCCOCCOC(=O)CC(=O)OC","dimethyl 3,14-dioxo-4,7,10,13-tetraoxahexadecane-1,16-dioate"),
        ("dimethyl 3,6,9,12-tetraoxatetradecane-1,14-diyl dipropanedioate","COC(=O)CC(=O)OCCOCCOCCOCCOCCOC(=O)CC(=O)OC","dimethyl 3,20-dioxo-4,7,10,13,16,19-hexaoxadocosane-1,22-dioate"),
        ("dimethyl ethane-1,2-diylbis(oxyethane-2,1-diyl) di(pentanedioate)","COC(=O)CCCC(=O)OCCOCCOCCOC(=O)CCCC(=O)OC","dimethyl 5,16-dioxo-6,9,12,15-tetraoxaicosane-1,20-dioate"),
        ("dimethyl methylenebis(carbonyloxyethane-2,1-diyl) dipropanedioate","COC(=O)CC(=O)OCCOC(=O)CC(=O)OCCOC(=O)CC(=O)OC","dimethyl 3,8,10,15-tetraoxo-4,7,11,14-tetraoxaheptadecane-1,17-dioate"),
        ("dimethyl ethane-1,2-diylbis(carbonyloxyethane-2,1-diyl) dibutanedioate","COC(=O)CCC(=O)OCCOC(=O)CCC(=O)OCCOC(=O)CCC(=O)OC","dimethyl 4,9,12,17-tetraoxo-5,8,13,16-tetraoxaicosane-1,20-dioate"),
        ("dimethyl 6,8-dioxo-2,5,9,12-tetraoxatridecane-1,13-diyl dipropanedioate","COC(=O)CC(=O)OCOCCOC(=O)CC(=O)OCCOCOC(=O)CC(=O)OC","dimethyl 3,10,12,19-tetraoxo-4,6,9,13,16,18-hexaoxahenicosane-1,21-dioate"),
        ("dimethyl propanedioylbis(oxyethane-2,1-diyloxymethylene) dipropanedioate","COC(=O)CC(=O)OCOCCOC(=O)CC(=O)OCCOCOC(=O)CC(=O)OC","dimethyl 3,10,12,19-tetraoxo-4,6,9,13,16,18-hexaoxahenicosane-1,21-dioate"),
        ("diethyl methylenebis(carbonyloxyethane-2,1-diyl) dipropanedioate","CCOC(=O)CC(=O)OCCOC(=O)CC(=O)OCCOC(=O)CC(=O)OCC","diethyl 3,8,10,15-tetraoxo-4,7,11,14-tetraoxaheptadecane-1,17-dioate"),
        ("2-{[(methoxycarbonyl)acetyl]oxy}ethyl 3,5,9,11-tetraoxo-2,6,8,12-tetraoxatridecan-1-yl butanedioate","COC(=O)CC(=O)OCOC(=O)CC(=O)OCOC(=O)CCC(=O)OCCOC(=O)CC(=O)OC","dimethyl 3,7,9,13,16,21-hexaoxo-4,6,10,12,17,20-hexaoxatricosane-1,23-dioate"),
    ] {
        let g=smiles::parse_smiles(sm).unwrap();
        let a=analyze_name(&input(word),&Default::default()).unwrap_or_else(|e|panic!("{word} {e:?}"));
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap(),"{word}");
        assert_eq!(a.supplied.designation,Some(NameDesignation::GeneralSystematic),"{word}");
        assert!(a.input_requirement.is_err());
        let parsed=name_to_structure(&NameInput{kind:Some(NameKind::Systematic),..input(word)}).unwrap();
        assert_eq!(parsed.canonical_name,pin);
        assert!(parsed.graph.is_isomorphic_to(&g).unwrap());
    }
}
#[test]
fn replacement_wrong_spelling_and_reversed_numbering_do_not_grant_pin(){
    for (name,sm) in [
        ("dimethyl 4,9,12,17-tetraoxo-5,8,13,16-tetraoxaeicosane-1,20-dioate","COC(=O)CCC(=O)OCCOC(=O)CCC(=O)OCCOC(=O)CCC(=O)OC"),
        ("dimethyl 3,10,12,19-tetraoxo-4,6,9,13,16,18-hexaoxaheneicosane-1,21-dioate","COC(=O)CC(=O)OCOCCOC(=O)CC(=O)OCCOCOC(=O)CC(=O)OC"),
        ("dimethyl 3,8,11,15,17,21-hexaoxo-4,7,12,14,18,20-hexaoxatricosane-1,23-dioate","COC(=O)CC(=O)OCOC(=O)CC(=O)OCOC(=O)CCC(=O)OCCOC(=O)CC(=O)OC"),
    ] {
        let a=analyze_name(&input(name),&Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&smiles::parse_smiles(sm).unwrap()).unwrap(),"{name}");
        assert_eq!(a.supplied.designation,None);
        assert!(a.input_requirement.is_err());
    }
}

#[test]
fn replacement_scope_requires_real_internal_heterounits_and_distinct_sites(){
    for sm in [
        "COC(=O)CCC(=O)OCCOC(=O)CCC(=O)OC",
        "COC(=O)CC(=O)OCCOC(=O)CC(=O)OC(C)COC(=O)CC(=O)OC",
        "COC(=O)CC(=O)OCCOC(=O)CC(=O)OCCOC(=O)[13CH2]C(=O)OC",
    ]{
        let g=smiles::parse_smiles(sm).unwrap();
        assert!(english::ester_owner::plan_replacement_ester(&g).unwrap().is_none());
    }
    for word in [
        "dimethyl 3,8,10,15-trioxo-4,7,11,14-tetraoxaheptadecane-1,17-dioate",
        "dimethyl 3,8,10,15-tetraoxo-4,7,11,11-tetraoxaheptadecane-1,17-dioate",
        "dimethyl 3,8,10,15-tetraoxo-3,7,11,14-tetraoxaheptadecane-1,17-dioate",
        "dimethyl 3,8,10,15-tetraoxo-4,7,11,14-tetraoxaheptadecane-1,16-dioate",
    ]{
        assert!(english::ester_owner::analyze_source(word).is_err());
    }
    let word="dimethyl methylenebis(carbonyloxyethane-1,2-diyl) dipropanedioate";
    let a=analyze_name(&input(word),&Default::default()).unwrap();
    assert_eq!(a.supplied.designation,None);
    assert!(a.parsed.graph.is_isomorphic_to(&smiles::parse_smiles("COC(=O)CC(=O)OCCOC(=O)CC(=O)OCCOC(=O)CC(=O)OC").unwrap()).unwrap());
}

#[test]
fn replacement_unequal_alkyl_groups_bind_to_written_ports(){
    for (name,sm) in [
        ("ethyl methyl 3,8,10,15-tetraoxo-4,7,11,14-tetraoxaheptadecane-1,17-dioate","CCOC(=O)CC(=O)OCCOC(=O)CC(=O)OCCOC(=O)CC(=O)OC"),
        ("1-ethyl 23-methyl 3,7,9,13,16,21-hexaoxo-4,6,10,12,17,20-hexaoxatricosane-1,23-dioate","CCOC(=O)CC(=O)OCOC(=O)CC(=O)OCOC(=O)CCC(=O)OCCOC(=O)CC(=O)OC"),
        ("23-ethyl 1-methyl 3,7,9,13,16,21-hexaoxo-4,6,10,12,17,20-hexaoxatricosane-1,23-dioate","COC(=O)CC(=O)OCOC(=O)CC(=O)OCOC(=O)CCC(=O)OCCOC(=O)CC(=O)OCC"),
    ]{
        let mut g=smiles::parse_smiles(sm).unwrap();
        for _ in 0..3{
            let p=english::ester_owner::plan_replacement_ester(&g).unwrap().unwrap();
            assert_eq!(p.render(NameKind::Preferred).unwrap().name,name);
            assert_eq!(structure_to_name(&g,&opts()).unwrap().name,name);
            g.atoms.reverse();g.bonds.rotate_left(8);
        }
        let a=analyze_name(&input(name),&Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
        a.input_requirement.unwrap();
        let (first,rest)=name.split_once(' ').unwrap();
        let (second,tail)=rest.split_once(' ').unwrap();
        let reverse=analyze_name(&input(&format!("{second} {first} {tail}")),&Default::default()).unwrap();
        assert!(reverse.parsed.graph.is_isomorphic_to(&g).unwrap());
        assert!(reverse.input_requirement.is_err());
    }
    let symmetric=smiles::parse_smiles("COC(=O)CC(=O)OCCOC(=O)CC(=O)OCCOC(=O)CC(=O)OCC").unwrap();
    for name in [
        "1-ethyl 17-methyl 3,8,10,15-tetraoxo-4,7,11,14-tetraoxaheptadecane-1,17-dioate",
        "17-ethyl 1-methyl 3,8,10,15-tetraoxo-4,7,11,14-tetraoxaheptadecane-1,17-dioate",
    ]{
        let a=analyze_name(&input(name),&Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&symmetric).unwrap());
        assert!(a.input_requirement.is_err());
    }
    let wrong="23-ethyl 1-methyl 3,8,11,15,17,21-hexaoxo-4,7,12,14,18,20-hexaoxatricosane-1,23-dioate";
    let a=analyze_name(&input(wrong),&Default::default()).unwrap();
    let gold=smiles::parse_smiles("CCOC(=O)CC(=O)OCOC(=O)CC(=O)OCOC(=O)CCC(=O)OCCOC(=O)CC(=O)OC").unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&gold).unwrap());
    assert!(a.input_requirement.is_err());
    let body="3,7,9,13,16,21-hexaoxo-4,6,10,12,17,20-hexaoxatricosane-1,23-dioate";
    assert!(matches!(name_to_structure(&input(&format!("ethyl methyl {body}"))),Err(NamingFailure::Ambiguous{..})));
    assert!(name_to_structure(&input(&format!("1-ethyl 1-methyl {body}"))).is_err());
}

#[test]
fn phane_mapped_linear_ester_bridges_and_local_positions(){
    for (name,sm) in [
        ("dimethyl 2,6,8,16-tetraoxo-3,5,9,12,15-pentaoxa-1,17(1),4(1,4),7(1,3)-tetrabenzenaheptadecaphane-1³,17³-dicarboxylate","COC(=O)c1cccc(C(=O)Oc2ccc(OC(=O)c3cccc(C(=O)OCCOCCOC(=O)c4cccc(C(=O)OC)c4)c3)cc2)c1"),
        ("17³-ethyl 1³-methyl 2,6,8,16-tetraoxo-3,5,9,12,15-pentaoxa-1,17(1),4(1,4),7(1,3)-tetrabenzenaheptadecaphane-1³,17³-dicarboxylate","COC(=O)c1cccc(C(=O)Oc2ccc(OC(=O)c3cccc(C(=O)OCCOCCOC(=O)c4cccc(C(=O)OCC)c4)c3)cc2)c1"),
        ("dimethyl 2,6,8,17-tetraoxo-3,5,9,13,16-pentaoxa-1,18(1),4(1,4),7(1,3)-tetrabenzenaoctadecaphane-1³,18³-dicarboxylate","COC(=O)c1cccc(C(=O)Oc2ccc(OC(=O)c3cccc(C(=O)OCCCOCCOC(=O)c4cccc(C(=O)OC)c4)c3)cc2)c1"),
        ("dimethyl 2,6,8,12-tetraoxo-3,5,9,11-tetraoxa-1,13(1),4,7,10(1,3)-pentabenzenatridecaphane-1³,13³-dicarboxylate","COC(=O)c1cccc(C(=O)Oc2cccc(OC(=O)c3cccc(C(=O)Oc4cccc(OC(=O)c5cccc(C(=O)OC)c5)c4)c3)c2)c1"),
        ("dimethyl 2,6,8,13-tetraoxo-3,5,9,12-tetraoxa-1,14(1),4(1,4),7(1,3)-tetrabenzenatetradecaphane-1³,14³-dicarboxylate","COC(=O)c1cccc(C(=O)Oc2ccc(OC(=O)c3cccc(C(=O)OCCOC(=O)c4cccc(C(=O)OC)c4)c3)cc2)c1"),
        ("1³-ethyl 14³-methyl 2,6,8,13-tetraoxo-3,5,9,12-tetraoxa-1,14(1),4(1,4),7(1,3)-tetrabenzenatetradecaphane-1³,14³-dicarboxylate","CCOC(=O)c1cccc(C(=O)Oc2ccc(OC(=O)c3cccc(C(=O)OCCOC(=O)c4cccc(C(=O)OC)c4)c3)cc2)c1"),
        ("14³-ethyl 1³-methyl 2,6,8,13-tetraoxo-3,5,9,12-tetraoxa-1,14(1),4(1,4),7(1,3)-tetrabenzenatetradecaphane-1³,14³-dicarboxylate","COC(=O)c1cccc(C(=O)Oc2ccc(OC(=O)c3cccc(C(=O)OCCOC(=O)c4cccc(C(=O)OCC)c4)c3)cc2)c1"),
        ("ethyl methyl 2,6,8,12-tetraoxo-3,5,9,11-tetraoxa-1,13(1),4,10(1,2),7(1,4)-pentabenzenatridecaphane-1³,13³-dicarboxylate","CCOC(=O)c1cccc(C(=O)Oc2ccccc2OC(=O)c3ccc(C(=O)Oc4ccccc4OC(=O)c5cccc(C(=O)OC)c5)cc3)c1"),
        ("dimethyl 2,7,9,14,16,22-hexaoxo-3,6,10,13,17,21-hexaoxa-1,23(1),8(1,4),15(1,3)-tetrabenzenatricosaphane-1³,23³-dicarboxylate","COC(=O)c1cccc(C(=O)OCCOC(=O)c2ccc(C(=O)OCCOC(=O)c3cccc(C(=O)OCCCOC(=O)c4cccc(C(=O)OC)c4)c3)cc2)c1"),
        ("dimethyl 2,7,9,14,16,21-hexaoxo-3,6,10,13,17,20-hexaoxa-1,22(1),8(1,2),15(1,4)-tetrabenzenadocosaphane-1⁴,22³-dicarboxylate","COC(=O)c1ccc(C(=O)OCCOC(=O)c2ccccc2C(=O)OCCOC(=O)c3ccc(C(=O)OCCOC(=O)c4cccc(C(=O)OC)c4)cc3)cc1"),
        ("phenyl 2,5,8-trioxo-3,6,9-trioxa-1,10(1),4(1,2),7(1,4)-tetrabenzenadecaphane-10³-carboxylate","O=C(Oc1ccccc1)c2cccc(OC(=O)c3ccc(OC(=O)c4ccccc4OC(=O)c5ccccc5)cc3)c2"),
        ("ethyl methyl 2,7,9,14,16,21-hexaoxo-3,6,10,13,17,20-hexaoxa-1,22(1),8,15(1,3)-tetrabenzenadocosaphane-1³,22³-dicarboxylate","CCOC(=O)c1cccc(C(=O)OCCOC(=O)c2cccc(C(=O)OCCOC(=O)c3cccc(C(=O)OCCOC(=O)c4cccc(C(=O)OC)c4)c3)c2)c1"),
        ("1³-ethyl 23³-methyl 2,7,9,14,16,22-hexaoxo-3,6,10,13,17,21-hexaoxa-1,23(1),8(1,4),15(1,3)-tetrabenzenatricosaphane-1³,23³-dicarboxylate","CCOC(=O)c1cccc(C(=O)OCCOC(=O)c2ccc(C(=O)OCCOC(=O)c3cccc(C(=O)OCCCOC(=O)c4cccc(C(=O)OC)c4)c3)cc2)c1"),
        ("23³-ethyl 1³-methyl 2,7,9,14,16,22-hexaoxo-3,6,10,13,17,21-hexaoxa-1,23(1),8(1,4),15(1,3)-tetrabenzenatricosaphane-1³,23³-dicarboxylate","COC(=O)c1cccc(C(=O)OCCOC(=O)c2ccc(C(=O)OCCOC(=O)c3cccc(C(=O)OCCCOC(=O)c4cccc(C(=O)OCC)c4)c3)cc2)c1"),
        ("22³-ethyl 1⁴-methyl 2,7,9,14,16,21-hexaoxo-3,6,10,13,17,20-hexaoxa-1,22(1),8(1,2),15(1,4)-tetrabenzenadocosaphane-1⁴,22³-dicarboxylate","COC(=O)c1ccc(C(=O)OCCOC(=O)c2ccccc2C(=O)OCCOC(=O)c3ccc(C(=O)OCCOC(=O)c4cccc(C(=O)OCC)c4)cc3)cc1"),
        ("phenyl 3,6,9-trioxo-2,5,8-trioxa-1,10(1),4,7(1,3)-tetrabenzenadecaphane-1³-carboxylate","O=C(Oc1ccccc1)c2cccc(OC(=O)c3cccc(OC(=O)c4cccc(OC(=O)c5ccccc5)c4)c3)c2"),
        ("dimethyl 2,7,9,14,16,21-hexaoxo-3,6,10,13,17,20-hexaoxa-1,22(1),8,15(1,3)-tetrabenzenadocosaphane-1³,22³-dicarboxylate","COC(=O)c1cccc(C(=O)OCCOC(=O)c2cccc(C(=O)OCCOC(=O)c3cccc(C(=O)OCCOC(=O)c4cccc(C(=O)OC)c4)c3)c2)c1"),
        ("diethyl 2,7,9,14,16,21-hexaoxo-3,6,10,13,17,20-hexaoxa-1,22(1),8,15(1,3)-tetrabenzenadocosaphane-1³,22³-dicarboxylate","CCOC(=O)c1cccc(C(=O)OCCOC(=O)c2cccc(C(=O)OCCOC(=O)c3cccc(C(=O)OCCOC(=O)c4cccc(C(=O)OCC)c4)c3)c2)c1"),
        ("phenyl 3,6,9-trioxo-2,5,8-trioxa-1,10(1),4,7(1,4)-tetrabenzenadecaphane-1⁴-carboxylate","O=C(Oc1ccccc1)c2ccc(OC(=O)c3ccc(OC(=O)c4ccc(OC(=O)c5ccccc5)cc4)cc3)cc2"),
        ("phenyl 3,6,9,12-tetraoxo-2,5,8,11-tetraoxa-1,13(1),4,7,10(1,3)-pentabenzenatridecaphane-1³-carboxylate","O=C(Oc1ccccc1)c2cccc(OC(=O)c3cccc(OC(=O)c4cccc(OC(=O)c5cccc(OC(=O)c6ccccc6)c5)c4)c3)c2"),
    ]{
        let mut g=smiles::parse_smiles(sm).unwrap();
        for _ in 0..2{
            let p=english::ester_owner::plan_phane_ester(&g).unwrap().unwrap_or_else(||panic!("missing plan for {name}"));
            assert_eq!(p.graph(),&g);
            assert_eq!(p.render(NameKind::Preferred).unwrap().name,name);
            assert_eq!(structure_to_name(&g,&opts()).unwrap().name,name);
            g.atoms.reverse();g.bonds.rotate_left(7);
        }
        let a=analyze_name(&input(name),&Default::default()).unwrap_or_else(|e|panic!("{name}: {e:?}"));
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
        a.input_requirement.unwrap();
    }
}

#[test]
fn phane_ester_positions_retain_original_structure_and_threshold(){
    let sm="O=C(Oc1ccccc1)c2cccc(OC(=O)c3cccc(OC(=O)c4cccc(OC(=O)c5ccccc5)c4)c3)c2";
    let gold=smiles::parse_smiles(sm).unwrap();
    for source in [
        "phenyl 3,6,9-trioxo-2,5,8-trioxa-1(1),10(1),4,7(1,3)-tetrabenzenadecaphane-1³-carboxylate",
        "phenyl 3,6,9-trioxo-2,5,8-trioxa-1,10(1),4,7(1,3)-tetrabenzenadecaphane-1⁵-carboxylate",
        "phenyl 2,5,8-trioxo-3,6,9-trioxa-1,10(1),4,7(1,3)-tetrabenzenadecaphane-10³-carboxylate",
    ]{
        let a=analyze_name(&input(source),&Default::default()).unwrap_or_else(|e|panic!("{source} {e:?}"));
        assert!(a.parsed.graph.is_isomorphic_to(&gold).unwrap());
        assert!(a.input_requirement.is_err());
    }
    for source in [
        "phenyl 3,6,9-trioxo-2,5,8-trioxa-1,10(1),4,7(1,3)-tetrabenzenadecaphane-1¹-carboxylate",
        "phenyl 3,6,9-trioxo-2,5,8-trioxa-1,10(1),4,7(1,3)-tetrabenzenadecaphane-1⁷-carboxylate",
        "phenyl 2,6,9-trioxo-2,5,8-trioxa-1,10(1),4,7(1,3)-tetrabenzenadecaphane-1³-carboxylate",
    ]{assert!(english::ester_owner::analyze_source(source).is_err());}
    let reverse="14³-ethyl 1³-methyl 2,7,9,13-tetraoxo-3,6,10,12-tetraoxa-1,14(1),8(1,3),11(1,4)-tetrabenzenatetradecaphane-1³,14³-dicarboxylate";
    let a=analyze_name(&input(reverse),&Default::default()).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&smiles::parse_smiles("CCOC(=O)c1cccc(C(=O)Oc2ccc(OC(=O)c3cccc(C(=O)OCCOC(=O)c4cccc(C(=O)OC)c4)c3)cc2)c1").unwrap()).unwrap());
    assert!(a.input_requirement.is_err());
    for sm in [
        "COC(=O)c1cccc(C(=O)Oc2ccc(OC(=O)c3cccc(C(=O)OC)c3)cc2)c1",
        "COC(=O)c1cccc(C(=O)Oc2ccc(OC(=O)c3cccc(C(=O)OCCOC(=O)c4cccc(C(=O)OC)c4)c3)cc2C)c1",
        "COC(=O)c1cccc(C(=O)OCCOC(=O)c2cccc(C(=O)OCCOC(=O)c3cccc(C(=O)OC)c3)c2)c1",
        "O=C(Oc1ccccc1)c2cccc(OC(=O)c3cccc(OC(=O)c4ccccc4)c3)c2",
        "CCOC(=O)c1cccc(C(=O)OCCOC(=O)c2cccc(C(=O)OCCOC(=O)c3cccc(C(=O)OCCOC(=O)c4cccc(C(=O)OC)c4)c3)c2)c1C",
    ]{assert!(english::ester_owner::plan_phane_ester(&smiles::parse_smiles(sm).unwrap()).unwrap().is_none());}
}

#[test]
fn unequal_diacids_preserve_the_losing_acid_and_its_terminal_alcohol(){
    for (sm,name,wrong) in [
        ("CCOC(=O)CC(=O)Oc1ccc(OC(=O)CCC(=O)OC)cc1","4-[(3-ethoxy-3-oxopropanoyl)oxy]phenyl methyl butanedioate","ethyl 4-[(4-methoxy-4-oxobutanoyl)oxy]phenyl propanedioate"),
        ("COC(=O)CCC(=O)Oc1cccc(OC(=O)CCCC(=O)OCC)c1","ethyl 3-[(4-methoxy-4-oxobutanoyl)oxy]phenyl pentanedioate","3-[(5-ethoxy-5-oxopentanoyl)oxy]phenyl methyl butanedioate"),
    ]{
        pair(sm,name,2,false);
        let mut g=smiles::parse_smiles(sm).unwrap();
        g.atoms.reverse();g.bonds.rotate_left(6);
        let n=structure_to_name(&g,&opts()).unwrap();assert_eq!(n.name,name);
        assert!(n.decisions.iter().any(|d|d.source_section.contains("P-44.3.2")));
        let a=analyze_name(&input(wrong),&Default::default()).unwrap();
        assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&g).unwrap());
        assert_eq!(a.supplied.designation,None);
        assert!(a.input_requirement.is_err());
    }
}

#[test]
fn unequal_diacids_compare_numbered_parents_before_unsaturation() {
    for (sm,word,locants) in [
        ("CCOC(=O)CC(=O)Oc1ccc(OC(=O)C(C)CC(=O)OC)cc1",
         "1-{4-[(3-ethoxy-3-oxopropanoyl)oxy]phenyl} 4-methyl 2-methylbutanedioate",true),
        ("CCOC(=O)CC(=O)Oc1ccc(OC(=O)C=CC(=O)OC)cc1",
         "4-[(3-ethoxy-3-oxopropanoyl)oxy]phenyl methyl but-2-enedioate",false),
        ("CCOC(=O)CC(=O)Oc1ccc(OC(=O)CCC(=O)OC(C)C)cc1",
         "4-[(3-ethoxy-3-oxopropanoyl)oxy]phenyl (propan-2-yl) butanedioate",false),
    ] {
        pair(sm,word,2,locants);
    }
}

#[test]
fn equal_chains_compare_prefix_count_and_locants_after_parent_selection() {
    for (sm,name,criterion) in [
        ("CCOC(=O)CCC(=O)Oc1ccc(OC(=O)C(C)CC(=O)OC)cc1",
         "1-{4-[(4-ethoxy-4-oxobutanoyl)oxy]phenyl} 4-methyl 2-methylbutanedioate","P-45.2.1"),
        ("COC(=O)CC(C)CC(=O)OCCOC(=O)C(C)CCC(=O)OC",
         "1-{2-[(5-methoxy-3-methyl-5-oxopentanoyl)oxy]ethyl} 5-methyl 2-methylpentanedioate","P-45.2.2"),
        ("COC(=O)CCC(CC)C(C)C(=O)OCCOC(=O)C(CC)C(C)CCC(=O)OC",
         "1-{2-[(3-ethyl-6-methoxy-2-methyl-6-oxohexanoyl)oxy]ethyl} 6-methyl 2-ethyl-3-methylhexanedioate","P-45.2.3"),
    ] {
        pair(sm,name,2,true);
        let mut g=smiles::parse_smiles(sm).unwrap();
        g.atoms.rotate_left(6);
        g.bonds.reverse();
        let n=structure_to_name(&g,&opts()).unwrap();
        assert_eq!(n.name,name);
        assert!(n.decisions.iter().any(|d|d.source_section.ends_with(criterion)));
    }
    // The two acid prefixes tie; both complete candidates are needed.
    let sm="CCOC(=O)CC(CC)C(=O)Oc1ccc(OC(=O)C(C)CC(=O)OC)cc1";
    let g=smiles::parse_smiles(sm).unwrap();
    let n=structure_to_name(&g,&opts()).unwrap();
    assert_eq!(n.name,"1-{4-[(4-ethoxy-2-ethyl-4-oxobutanoyl)oxy]phenyl} 4-methyl 2-methylbutanedioate");
    assert!(n.decisions.iter().any(|d|d.source_section.ends_with("P-45.5")));
    pair(sm,"1-{4-[(4-ethoxy-2-ethyl-4-oxobutanoyl)oxy]phenyl} 4-methyl 2-methylbutanedioate",2,true);
    let other="4-ethyl 1-{4-[(4-methoxy-2-methyl-4-oxobutanoyl)oxy]phenyl} 2-ethylbutanedioate";
    let a=analyze_name(&input(other),&Default::default()).unwrap();
    assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&g).unwrap());
    assert!(a.input_requirement.is_err());
    let mut rotated=g.clone();
    rotated.atoms.reverse();
    rotated.bonds.rotate_left(9);
    assert_eq!(structure_to_name(&rotated,&opts()).unwrap().name,n.name);
}

#[test]
fn unlike_oxybenzoates_select_the_ring_with_more_prefixes(){
    pair("COC(=O)c1c(Cl)ccc(Oc2cccc(C(=O)OCC)c2)c1","methyl 2-chloro-5-[3-(ethoxycarbonyl)phenoxy]benzoate",1,false);
}
#[test]
fn oxybenzoates_multiply_equivalent_acid_sites_before_comparing_alcohols(){
 for (sm,pin,general) in [
 ("COC(=O)c1cccc(Oc2cccc(C(=O)OC)c2)c1","dimethyl 3,3′-oxydibenzoate","3,3′-oxybis(methyl benzoate)"),
 ("CCOC(=O)c1ccc(Oc2ccc(C(=O)OCC)cc2)cc1","diethyl 4,4′-oxydibenzoate","4,4′-oxybis(ethyl benzoate)"),
 ("COC(=O)c1ccccc1Oc1ccccc1C(=O)OCCC","methyl propyl 2,2′-oxydibenzoate",""),
 ("COC(=O)c1c(Cl)ccc(Oc2cccc(C(=O)OCC)c2)c1","methyl 2-chloro-5-[3-(ethoxycarbonyl)phenoxy]benzoate","1′-ethyl 1-methyl 6-chloro-3,3′-oxydibenzoate"),
 ]{
 let mut g=smiles::parse_smiles(sm).unwrap();g.atoms.rotate_left(4);g.bonds.reverse();
 assert_eq!(structure_to_name(&g,&opts()).unwrap().name,pin);
 for word in [pin,general].into_iter().filter(|w|!w.is_empty()){
 let a=analyze_name(&input(word),&Default::default()).unwrap_or_else(|e|panic!("{word} {e:?}"));
 assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&g).unwrap(),"{word}");
 assert_eq!(a.input_requirement.is_ok(),word==pin);
 assert_eq!(a.supplied.designation,Some(if word==pin{NameDesignation::Preferred}else{NameDesignation::GeneralSystematic}));
 }
 }
 let sm="COC(=O)c1c(Cl)ccc(Oc2cccc(C(=O)OCC)c2)c1";
 let g=smiles::parse_smiles(sm).unwrap();
 let a=analyze_name(&input("ethyl 3-[4-chloro-3-(methoxycarbonyl)phenoxy]benzoate"),&Default::default()).unwrap();
 assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&g).unwrap());
 assert!(a.input_requirement.is_err());
 for bad in ["ethyl methyl 2,4′-oxydibenzoate","dimethyl 1,1′-oxydibenzoate","1-ethyl 1-methyl 6-chloro-3,3′-oxydibenzoate"]{assert!(name_to_structure(&input(bad)).is_err(),"{bad}");}
}

#[test]
fn numbered_alcohols_on_oxybenzoates_do_not_follow_citation_order(){
 let word="1-ethyl 1′-methyl 6-chloro-3,3′-oxydibenzoate";
 let g=smiles::parse_smiles("CCOC(=O)c1c(Cl)ccc(Oc2cccc(C(=O)OC)c2)c1").unwrap();
 let a=analyze_name(&input(word),&Default::default()).unwrap();
 assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&g).unwrap());
 assert_eq!(a.supplied.designation,Some(NameDesignation::GeneralSystematic));
 assert_eq!(structure_to_name(&g,&opts()).unwrap().name,"ethyl 2-chloro-5-[3-(methoxycarbonyl)phenoxy]benzoate");
}

#[test]
fn oxybenzoates_distinguish_unequal_links_and_noncanonical_locants() {
 let sm="COC(=O)c1cccc(Oc2ccc(C(=O)OC)cc2)c1";
 pair(sm,"methyl 3-[4-(methoxycarbonyl)phenoxy]benzoate",1,false);
 for word in ["dimethyl 5,5′-oxydibenzoate","dimethyl 03,3′-oxydibenzoate","methyl methyl 3,3′-oxydibenzoate"] {
    let a=analyze_name(&input(word),&Default::default()).unwrap();
    let g=smiles::parse_smiles("COC(=O)c1cccc(Oc2cccc(C(=O)OC)c2)c1").unwrap();
    assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&g).unwrap());
    assert!(a.input_requirement.is_err(),"{word}");
 }
}

#[test]
fn complete_ester_owner_designation_precedes_subordinate_prefix_hints(){
    for word in ["phenyl 3-(benzoyloxy)benzoate","methyl 2-chloro-5-[3-(ethoxycarbonyl)phenoxy]benzoate","methyl 3-[4-(methoxycarbonyl)phenoxy]benzoate"] {
        let a=analyze_name(&input(word),&Default::default()).unwrap();
        let n=structure_to_name(&a.parsed.graph,&opts()).unwrap();
        assert_eq!(n.name,word);
        assert_eq!(n.iupac_designation(),Some(NameDesignation::Preferred),"{word}");
        assert_eq!(a.parsed.iupac_designation(),Some(NameDesignation::Preferred));
    }
    for wrong in ["phenyl 5-(benzoyloxy)benzoate","ethyl 3-[4-chloro-3-(methoxycarbonyl)phenoxy]benzoate"] {
        assert_eq!(english::general::qualified_public_name_designation(wrong,NameKind::Preferred),None);
    }
}
#[test]
fn dioyl_bridge_acids_multiply_both_outer_parents(){
 for (sm,pin,general) in [
 ("COC(=O)CCC(=O)Oc1ccccc1OC(=O)CCC(=O)Oc1ccccc1OC(=O)CCC(=O)OC","dimethyl butanedioylbis(oxy-2,1-phenylene)dibutanedioate","butanedioylbis(oxy-2,1-phenylene) bis(methyl butanedioate)"),
 ("CCOC(=O)CCC(=O)Oc1cccc(OC(=O)CCC(=O)Oc2cccc(OC(=O)CCC(=O)OCC)c2)c1","diethyl butanedioylbis(oxy-3,1-phenylene)dibutanedioate","butanedioylbis(oxy-3,1-phenylene) bis(ethyl butanedioate)"),
 ("CCOC(=O)CC(=O)Oc1ccc(OC(=O)CC(=O)Oc2ccc(OC(=O)CC(=O)OC)cc2)cc1","ethyl methyl propanedioylbis(oxy-4,1-phenylene)dipropanedioate","")
 ]{
 let mut g=smiles::parse_smiles(sm).unwrap();g.atoms.rotate_left(8);g.bonds.reverse();
 let n=structure_to_name(&g,&opts()).unwrap();assert_eq!(n.name,pin);assert_eq!(n.iupac_designation(),Some(NameDesignation::Preferred));
 for word in [pin,general].into_iter().filter(|s|!s.is_empty()){
 let a=analyze_name(&input(word),&Default::default()).unwrap_or_else(|e|panic!("{word}: {e:?}"));
 assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&g).unwrap(),"{word}");
 assert_eq!(a.supplied.designation,Some(if word==pin{NameDesignation::Preferred}else{NameDesignation::GeneralSystematic}));
 assert_eq!(a.input_requirement.is_ok(),word==pin);
 }
 }
 let sm="COC(=O)CCC(=O)Oc1ccccc1OC(=O)CCC(=O)Oc1ccccc1OC(=O)CCC(=O)OC";
 let g=smiles::parse_smiles(sm).unwrap();
 for wrong in ["bis{2-[(4-methoxy-4-oxobutanoyl)oxy]phenyl} butanedioate","dimethyl butanedioylbis(oxy-1,2-phenylene)dibutanedioate"]{
 let a=analyze_name(&input(wrong),&Default::default()).unwrap_or_else(|e|panic!("{wrong}: {e:?}"));
 assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&g).unwrap());
 assert!(a.input_requirement.is_err(),"{wrong}");
 }
}

#[test]
fn dioyl_bridge_acids_do_not_borrow_symmetry_or_drop_descriptors(){
 for invalid in ["dimethyl butanedioylbis(oxy-1,1-phenylene)dibutanedioate","dimethyl butanedioylbis(oxy2,1-phenylene)dibutanedioate","dimethyl butanedioylbis(oxy-7,1-phenylene)dibutanedioate"]{
 assert!(name_to_structure(&input(invalid)).is_err(),"{invalid}");
 }
 for sm in [
 "COC(=O)CCC(=O)Oc1ccccc1OC(=O)[13CH2]CC(=O)Oc1ccccc1OC(=O)CCC(=O)OC",
 "COC(=O)CCC(=O)Oc1ccccc1OC(=O)CC(=O)Oc1cccc(OC(=O)CCC(=O)[18O]C)c1"]{
 let g=smiles::parse_smiles(sm).unwrap();assert!(structure_to_name(&g,&opts()).is_err(),"{sm}");
 }
}
#[test]
fn hydrogenated_pyridine_esters_use_physical_nitro_and_ester_atoms(){
 for (sm,word) in [
 ("COC(=O)C1=C(C)NC(C)=C(C(=O)OC)C1c1ccccc1[N+](=O)[O-]","dimethyl 2,6-dimethyl-4-(2-nitrophenyl)-1,4-dihydropyridine-3,5-dicarboxylate"),
 ("CCOC(=O)C1=C(C)NC(C)=C(C(=O)OCC)C1c1cccc([N+]([O-])=O)c1","diethyl 2,6-dimethyl-4-(3-nitrophenyl)-1,4-dihydropyridine-3,5-dicarboxylate"),
 ("COC(=O)C1=CNC=C(C(=O)OC)C1c1ccc([N+](=O)[O-])cc1","dimethyl 4-(4-nitrophenyl)-1,4-dihydropyridine-3,5-dicarboxylate"),
 ("COC(=O)C1=C(C)NC(C)=C(C(=O)OC)C1c1ccccc1","dimethyl 2,6-dimethyl-4-phenyl-1,4-dihydropyridine-3,5-dicarboxylate"),
 ("CCOC(=O)C1=CNC=C(C(=O)OCC)C1","diethyl 1,4-dihydropyridine-3,5-dicarboxylate")
 ]{
 let mut g=smiles::parse_smiles(sm).unwrap();g.atoms.reverse();g.bonds.rotate_left(4);
 let n=structure_to_name(&g,&opts()).unwrap_or_else(|e|panic!("{word} {e:?}"));
 assert_eq!(n.name,word);assert_eq!(n.iupac_designation(),Some(NameDesignation::Preferred));
 let a=analyze_name(&input(word),&Default::default()).unwrap();
 assert!(a.input_requirement.is_ok());assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
 assert!(name_to_structure(&input(word)).unwrap().graph.is_isomorphic_to(&g).unwrap());
 }
}

#[test]
fn hydrogenated_pyridine_preserves_local_charges_and_ring_assignment(){
 let pin="dimethyl 2,6-dimethyl-4-(2-nitrophenyl)-1,4-dihydropyridine-3,5-dicarboxylate";
 let kekule="COC(=O)C1=C(C)NC(C)=C(C(=O)OC)C1C1=CC=CC=C1[N+](=O)[O-]";
 let g=smiles::parse_smiles(kekule).unwrap();
 assert_eq!(structure_to_name(&g,&opts()).unwrap().name,pin);
 let a=analyze_name(&input(&pin.replace("2-nitro","6-nitro")),&Default::default()).unwrap();
 assert!(a.input_requirement.is_err());
 assert!(a.parsed.graph.is_isomorphic_to(&name_to_structure(&input(pin)).unwrap().graph).unwrap());
 for bad in [
 "COC(=O)C1=C(C)NC(C)=C(C(=O)OC)C1c1ccccc1N=O",
 "COC(=O)C1=C(C)NC(C)=C(C(=O)OC)C1c1ccccc1O[N+](=O)[O-]",
 "COC(=O)C1=C(C)NC(C)=C(C(=O)OC)C1c1ccccc1[15N+](=O)[O-]",
 "COC(=O)C1=C(C)NC(C)=C(C(=O)OC)C1c1ccccc1[N+](=O)[O-].[Na+]"
 ]{
 let other=smiles::parse_smiles(bad).unwrap();
 assert!(!matches!(structure_to_name(&other,&opts()),Ok(n) if n.name==pin),"{bad}");
 }
}

#[test]
fn unequal_linear_acids_on_alkylene_diols_retain_both_ends(){
 for (sm,name,other) in [
 ("COC(=O)CCC(=O)OCCOC(=O)CCCC(=O)OC","2-[(4-methoxy-4-oxobutanoyl)oxy]ethyl methyl pentanedioate","2-[(5-methoxy-5-oxopentanoyl)oxy]ethyl methyl butanedioate"),
 ("CCOC(=O)CC(=O)OCCCOC(=O)CCC(=O)OC","3-[(3-ethoxy-3-oxopropanoyl)oxy]propyl methyl butanedioate","ethyl 3-[(4-methoxy-4-oxobutanoyl)oxy]propyl propanedioate"),
 ]{
 pair(sm,name,2,false);
 let mut g=smiles::parse_smiles(sm).unwrap();g.atoms.rotate_left(7);g.bonds.reverse();
 assert_eq!(structure_to_name(&g,&opts()).unwrap().name,name);
 let a=analyze_name(&input(other),&Default::default()).unwrap();
 assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());assert!(a.input_requirement.is_err());assert_eq!(a.supplied.designation,None);
 }
}

#[test]
fn diacid_unsaturation_uses_only_the_selected_parent_bonds() {
    for (sm,name,criterion) in [
        ("COC(=O)CCC(=O)OCCOC(=O)C=CC(=O)OC",
         "2-[(4-methoxy-4-oxobutanoyl)oxy]ethyl methyl but-2-enedioate","P-44.4.1.1"),
        ("COC(=O)C#CC(=O)OCCOC(=O)C=CC(=O)OC",
         "2-[(4-methoxy-4-oxobut-2-ynoyl)oxy]ethyl methyl but-2-enedioate","P-44.4.1.2"),
        ("COC(=O)C=CC(=O)OCCOC(=O)CCCC(=O)OC",
         "2-[(4-methoxy-4-oxobut-2-enoyl)oxy]ethyl methyl pentanedioate","P-44.3.2"),
    ] {
        pair(sm,name,2,false);
        let mut g=smiles::parse_smiles(sm).unwrap();
        g.atoms.rotate_left(7);
        g.bonds.reverse();
        let n=structure_to_name(&g,&opts()).unwrap();
        assert_eq!(n.name,name);
        assert!(n.decisions.iter().any(|d|d.source_section.ends_with(criterion)));
    }
}

#[test]
fn equal_ene_counts_use_the_acid_path_locants() {
    let sm="COC(=O)CC=CCC(=O)OCCOC(=O)C=CCCC(=O)OC";
    let name="1-{2-[(6-methoxy-6-oxohex-3-enoyl)oxy]ethyl} 6-methyl hex-2-enedioate";
    pair(sm,name,2,true);
    let g=smiles::parse_smiles(sm).unwrap();
    let n=structure_to_name(&g,&opts()).unwrap();
    assert!(n.decisions.iter().any(|d|d.source_section.ends_with("P-44.4.1.10.1")));
}

#[test]
fn diacid_ring_precedes_chain_for_equal_carboxyl_counts() {
    for (sm,name) in [
        ("COC(=O)CCC(=O)OCCOC(=O)c1ccc(C(=O)OC)cc1",
         "2-[(4-methoxy-4-oxobutanoyl)oxy]ethyl methyl benzene-1,4-dicarboxylate"),
        ("CCOC(=O)CCCCCC(=O)OCCOC(=O)C1CC(C(=O)OC)C1",
         "2-[(7-ethoxy-7-oxoheptanoyl)oxy]ethyl methyl cyclobutane-1,3-dicarboxylate"),
        ("COC(=O)C=CC(=O)OCCCOC(=O)C1CCC(C(=O)OCC)CC1",
         "ethyl 3-[(4-methoxy-4-oxobut-2-enoyl)oxy]propyl cyclohexane-1,4-dicarboxylate"),
    ] {
        pair(sm,name,2,false);
        let mut g=smiles::parse_smiles(sm).unwrap();
        g.atoms.rotate_left(5);g.bonds.reverse();
        let n=structure_to_name(&g,&opts()).unwrap();
        assert_eq!(n.name,name);
        assert!(n.decisions.iter().any(|d|d.source_section.ends_with("P-52.2.8")));
    }
}

#[test]
fn diacid_comparison_does_not_borrow_the_alcohol_ring() {
    for (sm,name) in [
        ("COC(=O)CC(=O)OC1CCC(OC(=O)CCC(=O)OC)CC1",
         "4-[(3-methoxy-3-oxopropanoyl)oxy]cyclohexyl methyl butanedioate"),
        ("COC(=O)CC(=O)OCCOC(=O)CCC(=O)OC1CC1",
         "cyclopropyl 2-[(3-methoxy-3-oxopropanoyl)oxy]ethyl butanedioate"),
    ] {
        pair(sm,name,2,false);
        let g=smiles::parse_smiles(sm).unwrap();
        let n=structure_to_name(&g,&opts()).unwrap();
        assert!(n.decisions.iter().any(|d|d.source_section.ends_with("P-44.3.2")));
        assert!(!n.decisions.iter().any(|d|d.source_section.ends_with("P-52.2.8")));
    }
}

#[test]
fn distinct_ring_acids_use_size_unsaturation_and_actual_suffix_positions() {
    for (sm,name,rule) in [
        ("COC(=O)C1CC(C(=O)OCCOC(=O)C2CCC(C(=O)OC)CC2)C1",
         "2-{[3-(methoxycarbonyl)cyclobutane-1-carbonyl]oxy}ethyl methyl cyclohexane-1,4-dicarboxylate","P-44.2.1.6"),
        ("COC(=O)C1CCC(C(=O)OCCOC(=O)c2ccc(C(=O)OC)cc2)CC1",
         "2-{[4-(methoxycarbonyl)cyclohexane-1-carbonyl]oxy}ethyl methyl benzene-1,4-dicarboxylate","P-44.4.1.1"),
        ("COC(=O)c1ccc(C(=O)OCCOC(=O)c2cccc(C(=O)OC)c2)cc1",
         "2-{[4-(methoxycarbonyl)benzoyl]oxy}ethyl methyl benzene-1,3-dicarboxylate","P-44.4.1.8"),
    ] {
        pair(sm,name,2,false);
        let mut g=smiles::parse_smiles(sm).unwrap();
        g.atoms.rotate_left(5);g.bonds.reverse();
        let n=structure_to_name(&g,&opts()).unwrap();
        assert_eq!(n.name,name);
        assert!(n.decisions.iter().any(|d|d.source_section.ends_with(rule)));
    }
}

#[test]
fn substituted_ring_acyl_requires_its_own_locant() {
    let omitted="2-{[3-(methoxycarbonyl)cyclobutanecarbonyl]oxy}ethyl methyl cyclohexane-1,4-dicarboxylate";
    assert!(name_to_structure(&input(omitted)).is_err());
    let g=smiles::parse_smiles("COC(=O)C1CCC(C(=O)OCCOC(=O)C2=CC=C(C(=O)OC)C=C2)CC1").unwrap();
    let n=structure_to_name(&g,&opts()).unwrap();
    assert_eq!(n.name,"2-{[4-(methoxycarbonyl)cyclohexane-1-carbonyl]oxy}ethyl methyl benzene-1,4-dicarboxylate");
}

#[test]
fn unequal_acid_chains_keep_substituted_bridges(){
    pair("COC(=O)CC(=O)OCC(C)COC(=O)CCC(=O)OC","3-[(3-methoxy-3-oxopropanoyl)oxy]-2-methylpropyl methyl butanedioate",2,false);
}

#[test]
fn isolated_bridge_ring_is_not_an_acid_candidate() {
    for (sm,name,rule) in [
        ("COC(=O)CC(=O)Oc1ccc(OC(=O)c2ccc(C(=O)OC)cc2)cc1",
         "4-[(3-methoxy-3-oxopropanoyl)oxy]phenyl methyl benzene-1,4-dicarboxylate","P-52.2.8"),
        ("COC(=O)c1ccc(C(=O)Oc3ccc(OC(=O)c2cccc(C(=O)OC)c2)cc3)cc1",
         "4-{[4-(methoxycarbonyl)benzoyl]oxy}phenyl methyl benzene-1,3-dicarboxylate","P-44.4.1.8"),
    ] {
        pair(sm,name,2,false);
        let g=smiles::parse_smiles(sm).unwrap();
        let n=structure_to_name(&g,&opts()).unwrap();
        assert!(n.decisions.iter().any(|d|d.source_section.ends_with(rule)));
    }
}

#[test]
fn phane_opposite_numbering_preserves_graph_without_pin_qualification() {
    for (source,sm) in [
        ("dimethyl 2,8,10,15,17,22-hexaoxo-3,7,11,14,18,21-hexaoxa-1,23(1),9(1,3),16(1,4)-tetrabenzenatricosaphane-1³,23³-dicarboxylate","COC(=O)c1cccc(C(=O)OCCOC(=O)c2ccc(C(=O)OCCOC(=O)c3cccc(C(=O)OCCCOC(=O)c4cccc(C(=O)OC)c4)c3)cc2)c1"),
        ("dimethyl 2,7,9,14,16,21-hexaoxo-3,6,10,13,17,20-hexaoxa-1,22(1),8(1,4),15(1,2)-tetrabenzenadocosaphane-1³,22⁴-dicarboxylate","COC(=O)c1ccc(C(=O)OCCOC(=O)c2ccccc2C(=O)OCCOC(=O)c3ccc(C(=O)OCCOC(=O)c4cccc(C(=O)OC)c4)cc3)cc1"),
        ("phenyl 3,6,9-trioxo-2,5,8-trioxa-1,10(1),4(1,4),7(1,2)-tetrabenzenadecaphane-1³-carboxylate","O=C(Oc1ccccc1)c2cccc(OC(=O)c3ccc(OC(=O)c4ccccc4OC(=O)c5ccccc5)cc3)c2"),
    ] {
        let gold=smiles::parse_smiles(sm).unwrap();
        let a=analyze_name(&input(source),&Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&gold).unwrap(),"{source}");
        assert!(a.input_requirement.is_err(),"{source}");
    }
}

#[test]
fn phane_terminal_allocation_uses_both_levels_of_the_written_locant() {
    let acid="2,7,9,14,16,22-hexaoxo-3,6,10,13,17,21-hexaoxa-1,23(1),8(1,4),15(1,3)-tetrabenzenatricosaphane-1³,23³-dicarboxylate";
    let gold=smiles::parse_smiles("CCOC(=O)c1cccc(C(=O)OCCOC(=O)c2ccc(C(=O)OCCOC(=O)c3cccc(C(=O)OCCCOC(=O)c4cccc(C(=O)OC)c4)c3)cc2)c1").unwrap();
    let swapped=name_to_structure(&input(&format!("23³-ethyl 1³-methyl {acid}"))).unwrap();
    assert!(!swapped.graph.is_isomorphic_to(&gold).unwrap());
    let reverse="23³-ethyl 1³-methyl 2,8,10,15,17,22-hexaoxo-3,7,11,14,18,21-hexaoxa-1,23(1),9(1,3),16(1,4)-tetrabenzenatricosaphane-1³,23³-dicarboxylate";
    let a=analyze_name(&input(reverse),&Default::default()).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&gold).unwrap());
    assert!(a.input_requirement.is_err());
    assert!(matches!(analyze_name(&input(&format!("ethyl methyl {acid}")),&Default::default()),Err(NamingFailure::Ambiguous{..})));
    for head in ["1³-ethyl 1³-methyl","1²-ethyl 23³-methyl","8³-ethyl 23³-methyl","1-ethyl 23-methyl"] {
        assert!(english::ester_owner::analyze_source(&format!("{head} {acid}")).is_err());
    }
    for head in ["23³-methyl 1³-ethyl","1³-ethyl methyl","ethyl 23³-methyl"] {
        let a=analyze_name(&input(&format!("{head} {acid}")),&Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&gold).unwrap());
        assert!(a.input_requirement.is_err());
    }
}

#[test]
fn dual_role_hydroxy_acids_keep_free_prefixes_and_all_principal_ports() {
    for (sm,word,n,locants) in [
        ("COC(=O)C(O)CC(=O)OCC(=O)OC","4-(2-methoxy-2-oxoethyl) 1-methyl 2-hydroxybutanedioate",2,true),
        ("COC(=O)C(O)COC(=O)CCC(=O)OC","2-hydroxy-3-methoxy-3-oxopropyl methyl butanedioate",2,false),
        ("COC(=O)C(O)COC(=O)CCC(=O)OCC(O)C(=O)OC","bis(2-hydroxy-3-methoxy-3-oxopropyl) butanedioate",2,false),
        ("COC(=O)COC(=O)c1cc(C(=O)OCC(=O)OC)cc(C(=O)OCC(=O)OC)c1","tris(2-methoxy-2-oxoethyl) benzene-1,3,5-tricarboxylate",3,false),
        ("COC(=O)COC(=O)CC(O)(C(=O)OCC(=O)OC)CC(=O)OCC(=O)OC","tris(2-methoxy-2-oxoethyl) 2-hydroxypropane-1,2,3-tricarboxylate",3,false),
        ("COC(=O)CC(O)C(=O)OCC(=O)OC","1-(2-methoxy-2-oxoethyl) 4-methyl 2-hydroxybutanedioate",2,true),
        ("COC(=O)CC(O)(C(=O)OCC(=O)OC)CC(=O)OC","2-(2-methoxy-2-oxoethyl) 1,3-dimethyl 2-hydroxypropane-1,2,3-tricarboxylate",3,true),
        ("COC(=O)COC(=O)CC(O)(C(=O)OC)CC(=O)OC","1-(2-methoxy-2-oxoethyl) 2,3-dimethyl 2-hydroxypropane-1,2,3-tricarboxylate",3,true),
    ] {
        pair(sm,word,n,locants);
    }
    for omitted in [
        "2-methoxy-2-oxoethyl methyl 2-hydroxybutanedioate",
        "2-methoxy-2-oxoethyl dimethyl 2-hydroxypropane-1,2,3-tricarboxylate",
    ] {
        assert!(matches!(name_to_structure(&input(omitted)),Err(NamingFailure::Ambiguous {..})),"{omitted}");
    }
}

#[test]
fn mixed_junctions_preserve_acyl_and_alcohol_leaf_directions() {
    for (sm,word,n,locants) in [
        ("CC(=O)OCCOC(=O)CCC(=O)OCC(=O)OC","2-(acetyloxy)ethyl 2-methoxy-2-oxoethyl butanedioate",2,false),
        ("CC(=O)OCCOC(=O)CCC(=O)Oc1cccc(C(=O)OC)c1","2-(acetyloxy)ethyl 3-(methoxycarbonyl)phenyl butanedioate",2,false),
        ("CC(=O)OCCOC(=O)C(Cl)CC(=O)OCC(=O)OC","1-[2-(acetyloxy)ethyl] 4-(2-methoxy-2-oxoethyl) 2-chlorobutanedioate",2,true),
        ("CC(=O)OCCOC(=O)CC(Cl)C(=O)OCC(=O)OC","4-[2-(acetyloxy)ethyl] 1-(2-methoxy-2-oxoethyl) 2-chlorobutanedioate",2,true),
        ("COC(=O)COC(=O)CC(O)(C(=O)OCCOC(=O)C)CC(=O)OCC(=O)OC","2-[2-(acetyloxy)ethyl] 1,3-bis(2-methoxy-2-oxoethyl) 2-hydroxypropane-1,2,3-tricarboxylate",3,true),
        ("COC(=O)C(OC(=O)C)COC(=O)CCC(=O)OC","2-(acetyloxy)-3-methoxy-3-oxopropyl methyl butanedioate",2,false),
        ("COC(=O)C(OC(=O)C)COC(=O)CCC(=O)OCC(OC(=O)C)C(=O)OC","bis[2-(acetyloxy)-3-methoxy-3-oxopropyl] butanedioate",2,false),
    ] {
        pair(sm,word,n,locants);
    }
    assert!(matches!(name_to_structure(&input(
        "2-(acetyloxy)ethyl 2-methoxy-2-oxoethyl 2-chlorobutanedioate"
    )),Err(NamingFailure::Ambiguous {..})));
}

#[test]
fn oxybenzoates_compare_the_complete_ring_before_multiplication() {
    for (word,sm) in [
        ("dimethyl 4,4′-oxybis(2-bromobenzoate)","COC(=O)c1c(Br)cc(Oc2ccc(C(=O)OC)c(Br)c2)cc1"),
        ("ethyl methyl 3,3′-oxybis(6-chlorobenzoate)","CCOC(=O)c1c(Cl)ccc(Oc2ccc(Cl)c(C(=O)OC)c2)c1"),
        ("dimethyl 2,2′-oxybis(5-fluorobenzoate)","COC(=O)c1cc(F)ccc1Oc1ccc(F)cc1C(=O)OC"),
        ("ethyl methyl 4,4′-oxybis(3-iodobenzoate)","CCOC(=O)c1cc(I)c(Oc2c(I)cc(C(=O)OC)cc2)cc1"),
    ] {
        let mut graph=smiles::parse_smiles(sm).unwrap();
        for offset in [0,7] {
            graph.atoms.rotate_left(offset);
            graph.bonds.reverse();
            let pin=structure_to_name(&graph,&opts()).unwrap_or_else(|e|panic!("{word}: {e:?}"));
            assert_eq!(pin.name,word);
            assert!(name_to_structure(&input(word)).unwrap().graph.is_isomorphic_to(&graph).unwrap());
        }
    }
}

#[test]
fn oxybenzoates_assign_terminals_by_whole_substituted_arm() {
    for word in [
        "ethyl methyl 3,5′-oxybis(2-chlorobenzoate)",
        "ethyl methyl 6-bromo-3,3′-oxydibenzoate",
        "ethyl methyl 3,4′-oxydibenzoate",
    ] {
        assert!(matches!(name_to_structure(&NameInput{kind:None,..input(word)}),Err(NamingFailure::Ambiguous{..})),"{word}");
    }
    for (word,sm) in [
        ("1′-ethyl 1-methyl 3,4′-oxydibenzoate","COC(=O)c1cccc(Oc2ccc(C(=O)OCC)cc2)c1"),
        ("1-ethyl 1′-methyl 3,4′-oxydibenzoate","CCOC(=O)c1cccc(Oc2ccc(C(=O)OC)cc2)c1"),
        ("1′-ethyl 1-methyl 6-bromo-3,3′-oxydibenzoate","COC(=O)c1c(Br)ccc(Oc2cccc(C(=O)OCC)c2)c1"),
        ("dimethyl 6-fluoro-3,3′-oxydibenzoate","COC(=O)c1c(F)ccc(Oc2cccc(C(=O)OC)c2)c1"),
    ] {
        let a=analyze_name(&input(word),&Default::default()).unwrap_or_else(|e|panic!("{word}: {e:?}"));
        assert!(a.parsed.graph.is_isomorphic_to(&smiles::parse_smiles(sm).unwrap()).unwrap());
        assert_eq!(a.supplied.designation,Some(NameDesignation::GeneralSystematic),"{word}");
        assert!(a.input_requirement.is_err());
    }
    for word in ["dimethyl 4,4′-oxybis(4-chlorobenzoate)","1-ethyl 1-methyl 3,4′-oxydibenzoate","dimethyl 4,4′-oxybis(6-bromobenzoate)"] {
        assert!(name_to_structure(&input(word)).is_err(),"{word}");
    }
}

#[test]
fn oxybenzoates_unlike_halos_or_positions_require_substitutive_comparison() {
    pair("COC(=O)c1cc(F)ccc1Oc1ccc(Br)cc1C(=O)OC","methyl 2-[4-bromo-2-(methoxycarbonyl)phenoxy]-5-fluorobenzoate",1,false);
    pair("COC(=O)c1c(Br)cc(Oc2c(Br)cc(C(=O)OC)cc2)cc1","methyl 2-bromo-4-[2-bromo-4-(methoxycarbonyl)phenoxy]benzoate",1,false);
}

#[test]
fn dioyl_bridge_acids_compare_senior_chain_before_multiplication() {
    for (word,sm) in [
        ("dimethyl propanedioylbis(oxy-2,1-phenylene)dibutanedioate","COC(=O)CCC(=O)Oc1ccccc1OC(=O)CC(=O)Oc1ccccc1OC(=O)CCC(=O)OC"),
        ("ethyl methyl butanedioylbis(oxy-3,1-phenylene)di(pentanedioate)","CCOC(=O)CCCC(=O)Oc1cccc(OC(=O)CCC(=O)Oc2cccc(OC(=O)CCCC(=O)OC)c2)c1"),
        ("bis{2-[(3-methoxy-3-oxopropanoyl)oxy]phenyl} butanedioate","COC(=O)CC(=O)Oc1ccccc1OC(=O)CCC(=O)Oc1ccccc1OC(=O)CC(=O)OC"),
        ("3-[(4-methoxy-4-oxobutanoyl)oxy]phenyl 2-[(3-methoxy-3-oxopropanoyl)oxy]phenyl pentanedioate","COC(=O)CC(=O)Oc1ccccc1OC(=O)CCCC(=O)Oc1cccc(OC(=O)CCC(=O)OC)c1"),
        ("2-[(4-{3-[(3-methoxy-3-oxopropanoyl)oxy]phenoxy}-4-oxobutanoyl)oxy]phenyl methyl pentanedioate","COC(=O)CCCC(=O)Oc1ccccc1OC(=O)CCC(=O)Oc1cccc(OC(=O)CC(=O)OC)c1"),
    ] {
        let mut graph=smiles::parse_smiles(sm).unwrap();
        graph.atoms.rotate_left(11);
        graph.bonds.reverse();
        let pin=structure_to_name(&graph,&opts()).unwrap_or_else(|e|panic!("{word}: {e:?}"));
        assert_eq!(pin.name,word);
        assert!(pin.decisions.iter().any(|d|d.source_section.contains("P-44.3.2")));
        assert!(name_to_structure(&input(word)).unwrap().graph.is_isomorphic_to(&graph).unwrap());
    }
    let other="dimethyl butanedioylbis(oxy-2,1-phenylene)dipropanedioate";
    let a=analyze_name(&input(other),&Default::default()).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&smiles::parse_smiles("COC(=O)CC(=O)Oc1ccccc1OC(=O)CCC(=O)Oc1ccccc1OC(=O)CC(=O)OC").unwrap()).unwrap());
    assert!(a.input_requirement.is_err());
    assert_eq!(a.supplied.designation,Some(NameDesignation::GeneralSystematic));
    assert_eq!(structure_to_name(&a.parsed.graph,&opts()).unwrap().name,"bis{2-[(3-methoxy-3-oxopropanoyl)oxy]phenyl} butanedioate");
}

#[test]
fn dioyl_bridge_adjacent_senior_pair_uses_its_own_phenylene() {
    for (word,sm) in [
        ("2-[(3-methoxy-3-oxopropanoyl)oxy]phenyl methyl 1,2-phenylene dibutanedioate","COC(=O)CCC(=O)Oc1ccccc1OC(=O)CCC(=O)Oc1ccccc1OC(=O)CC(=O)OC"),
        ("ethyl 3-[(4-methoxy-4-oxobutanoyl)oxy]phenyl 1,4-phenylene di(pentanedioate)","COC(=O)CCC(=O)Oc1cccc(OC(=O)CCCC(=O)Oc2ccc(OC(=O)CCCC(=O)OCC)cc2)c1"),
    ] {
        let graph=smiles::parse_smiles(sm).unwrap();
        let pin=structure_to_name(&graph,&opts()).unwrap_or_else(|e|panic!("{word}: {e:?}"));
        assert_eq!(pin.name,word);
        assert!(name_to_structure(&input(word)).unwrap().graph.is_isomorphic_to(&graph).unwrap());
    }
    let omitted="ethyl methyl butanedioylbis(oxy-3,1-phenylene)dipentanedioate";
    let a=analyze_name(&input(omitted),&Default::default()).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&smiles::parse_smiles("CCOC(=O)CCCC(=O)Oc1cccc(OC(=O)CCC(=O)Oc2cccc(OC(=O)CCCC(=O)OC)c2)c1").unwrap()).unwrap());
    assert!(a.input_requirement.is_err());
}

#[test]
fn dioyl_bridge_tied_adjacent_pairs_compare_both_complete_names() {
    for (word,sm) in [
        ("2-[(4-methoxy-4-oxobutanoyl)oxy]phenyl methyl 1,3-phenylene dibutanedioate","COC(=O)CCC(=O)Oc1ccccc1OC(=O)CCC(=O)Oc1cccc(OC(=O)CCC(=O)OC)c1"),
        ("2-[(4-ethoxy-4-oxobutanoyl)oxy]phenyl methyl 1,3-phenylene dibutanedioate","CCOC(=O)CCC(=O)Oc1ccccc1OC(=O)CCC(=O)Oc1cccc(OC(=O)CCC(=O)OC)c1"),
        ("2-[(3-{3-[(4-methoxy-4-oxobutanoyl)oxy]phenoxy}-3-oxopropanoyl)oxy]phenyl methyl butanedioate","COC(=O)CCC(=O)Oc1ccccc1OC(=O)CC(=O)Oc1cccc(OC(=O)CCC(=O)OC)c1"),
    ] {
        let mut graph=smiles::parse_smiles(sm).unwrap();
        for offset in [0, 9] {
            graph.atoms.rotate_left(offset);
            graph.bonds.reverse();
            let pin=structure_to_name(&graph,&opts()).unwrap_or_else(|e|panic!("{word}: {e:?}"));
            assert_eq!(pin.name,word);
            assert!(pin.decisions.iter().any(|d|d.source_section.contains("P-45.5")));
            assert!(name_to_structure(&input(word)).unwrap().graph.is_isomorphic_to(&graph).unwrap());
        }
    }
    let other="3-[(4-methoxy-4-oxobutanoyl)oxy]phenyl methyl 1,2-phenylene dibutanedioate";
    let a=analyze_name(&input(other),&Default::default()).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&smiles::parse_smiles("COC(=O)CCC(=O)Oc1ccccc1OC(=O)CCC(=O)Oc1cccc(OC(=O)CCC(=O)OC)c1").unwrap()).unwrap());
    assert!(a.input_requirement.is_err());
    let single="2-[(4-methoxy-4-oxobutanoyl)oxy]phenyl 3-[(4-methoxy-4-oxobutanoyl)oxy]phenyl butanedioate";
    let a=analyze_name(&input(single),&Default::default()).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&smiles::parse_smiles("COC(=O)CCC(=O)Oc1ccccc1OC(=O)CCC(=O)Oc1cccc(OC(=O)CCC(=O)OC)c1").unwrap()).unwrap());
    assert!(a.input_requirement.is_err());
}

#[test]
fn replacement_ether_carriers_count_heterounits_instead_of_ester_sites() {
    for (word,sm) in [
        ("dimethyl 3,14-dioxo-4,7,10,13-tetraoxahexadecane-1,16-dioate","COC(=O)CC(=O)OCCOCCOCCOC(=O)CC(=O)OC"),
        ("ethyl methyl 3,14-dioxo-4,7,10,13-tetraoxahexadecane-1,16-dioate","CCOC(=O)CC(=O)OCCOCCOCCOC(=O)CC(=O)OC"),
        ("1-ethyl 17-methyl 3,14-dioxo-4,7,10,13-tetraoxaheptadecane-1,17-dioate","CCOC(=O)CC(=O)OCCOCCOCCOC(=O)CCC(=O)OC"),
        ("17-ethyl 1-methyl 3,14-dioxo-4,7,10,13-tetraoxaheptadecane-1,17-dioate","COC(=O)CC(=O)OCCOCCOCCOC(=O)CCC(=O)OCC"),
        ("dimethyl 4,18-dioxo-5,8,11,14,17-pentaoxahenicosane-1,21-dioate","COC(=O)CCC(=O)OCCOCCOCCOCCOC(=O)CCC(=O)OC"),
        ("dimethyl 4,7,10,13-tetraoxo-3,6,11,14-tetraoxahexadecane-1,16-dioate","COC(=O)COC(=O)COC(=O)CCC(=O)OCC(=O)OCC(=O)OC"),
        ("dimethyl 4,7,9,12-tetraoxo-3,6,10,13-tetraoxapentadecane-1,15-dioate","COC(=O)COC(=O)COC(=O)CC(=O)OCC(=O)OCC(=O)OC"),
        ("dimethyl 4,7,10,13-tetraoxo-3,6,9,14-tetraoxahexadecane-1,16-dioate","COC(=O)COC(=O)COC(=O)COC(=O)CCC(=O)OCC(=O)OC"),
        ("dimethyl 3,6,9,12-tetraoxatetradecane-1,14-dioate","COC(=O)COCCOCCOCCOCC(=O)OC"),
        ("ethyl methyl 3,6,9,12-tetraoxatetradecane-1,14-dioate","CCOC(=O)COCCOCCOCCOCC(=O)OC"),
        ("15-ethyl 1-methyl 3,6,9,12-tetraoxapentadecane-1,15-dioate","COC(=O)COCCOCCOCCOCCC(=O)OCC"),
    ] {
        let mut graph=smiles::parse_smiles(sm).unwrap();
        graph.atoms.rotate_left(9);
        graph.bonds.reverse();
        let plan=english::ester_owner::plan_replacement_ester(&graph).unwrap().unwrap_or_else(||panic!("{word}"));
        assert_eq!(plan.graph(),&graph);
        assert_eq!(plan.render(NameKind::Preferred).unwrap().name,word);
        assert_eq!(structure_to_name(&graph,&opts()).unwrap().name,word);
        assert!(name_to_structure(&input(word)).unwrap().graph.is_isomorphic_to(&graph).unwrap());
    }
    for sm in [
        "COC(=O)CC(=O)OCCOCCOC(=O)CC(=O)OC",
        "COC(=O)CC(=O)OCCOCCOCCOC(=O)[13CH2]C(=O)OC",
        "COC(=O)CC(=O)OCCOCC(O)CCOC(=O)CC(=O)OC",
    ] {
        let graph=smiles::parse_smiles(sm).unwrap();
        assert!(english::ester_owner::plan_replacement_ester(&graph).unwrap().is_none());
    }
    assert!(matches!(name_to_structure(&input("ethyl methyl 3,14-dioxo-4,7,10,13-tetraoxaheptadecane-1,17-dioate")),Err(NamingFailure::Ambiguous{..})));
    for word in [
        "dimethyl 4,7,10,13-tetraoxapentadecane-1,15-dioate",
        "dimethyl 3,6,9,12-tetraoxatetradecane-1,13-dioate",
        "dimethyl 3,6,9,12-tetraoxatetradecanedioate",
        "dimethyl 3,6-dioxo-3,6,9,12-tetraoxatetradecane-1,14-dioate",
        "dimethyl ethane-1,2-diylbis(oxyethane-1,2-diyl) dipropanedioate",
    ] {
        assert!(name_to_structure(&input(word)).is_err(),"{word}");
    }
}

#[test]
fn replacement_organyls_compare_attachments_instead_of_carbon_counts() {
    for (word,sm) in [
        ("di(propan-2-yl) 3,6,9,12-tetraoxatetradecane-1,14-dioate","CC(C)OC(=O)COCCOCCOCCOCC(=O)OC(C)C"),
        ("bis(2-methylpropyl) 3,6,9,12-tetraoxatetradecane-1,14-dioate","CC(C)COC(=O)COCCOCCOCCOCC(=O)OCC(C)C"),
        ("(propan-2-yl) propyl 3,6,9,12-tetraoxatetradecane-1,14-dioate","CC(C)OC(=O)COCCOCCOCCOCC(=O)OCCC"),
        ("methyl (propan-2-yl) 3,6,9,12-tetraoxatetradecane-1,14-dioate","COC(=O)COCCOCCOCCOCC(=O)OC(C)C"),
        ("1-(propan-2-yl) 15-propyl 3,6,9,12-tetraoxapentadecane-1,15-dioate","CC(C)OC(=O)COCCOCCOCCOCCC(=O)OCCC"),
        ("15-(propan-2-yl) 1-propyl 3,6,9,12-tetraoxapentadecane-1,15-dioate","CCCOC(=O)COCCOCCOCCOCCC(=O)OC(C)C"),
        ("di(propan-2-yl) 3,14-dioxo-4,7,10,13-tetraoxahexadecane-1,16-dioate","CC(C)OC(=O)CC(=O)OCCOCCOCCOC(=O)CC(=O)OC(C)C"),
        ("bis(2-chloroethyl) 3,6,9,12-tetraoxatetradecane-1,14-dioate","ClCCOC(=O)COCCOCCOCCOCC(=O)OCCCl"),
        ("(2-hydroxyethyl) methyl 3,6,9,12-tetraoxatetradecane-1,14-dioate","OCCOC(=O)COCCOCCOCCOCC(=O)OC"),
        ("bis(2-aminoethyl) 3,6,9,12-tetraoxatetradecane-1,14-dioate","NCCOC(=O)COCCOCCOCCOCC(=O)OCCN"),
    ] {
        let mut g=smiles::parse_smiles(sm).unwrap();
        for n in [0,7] {
            g.atoms.rotate_left(n);
            g.bonds.reverse();
            let plan=english::ester_owner::plan_replacement_ester(&g).unwrap().unwrap_or_else(||panic!("{word}"));
            assert_eq!(plan.graph(),&g);
            assert_eq!(plan.render(NameKind::Preferred).unwrap().name,word);
            assert_eq!(structure_to_name(&g,&opts()).unwrap().name,word);
        }
        let parsed=name_to_structure(&input(word)).unwrap_or_else(|e|panic!("{word} {e:?}"));
        assert!(parsed.graph.is_isomorphic_to(&g).unwrap());
    }
    assert!(matches!(name_to_structure(&input("(propan-2-yl) propyl 3,6,9,12-tetraoxapentadecane-1,15-dioate")),Err(NamingFailure::Ambiguous{..})));
    for sm in ["COC(=O)COCCOCCNCCOCCOCC(=O)OC","OCCOC(=O)COCCOCCOCC(=O)OCCO"] {
        let graph=smiles::parse_smiles(sm).unwrap();
        assert!(english::ester_owner::plan_replacement_ester(&graph).unwrap().is_none());
    }
    for word in ["1-(propan-2-yl) propyl 3,6,9,12-tetraoxapentadecane-1,15-dioate","1-(propan-2-yl) 1-propyl 3,6,9,12-tetraoxapentadecane-1,15-dioate","bis(propan-2-yl) 3,6,9,12-tetraoxatetradecane-1,14-dioate"] {
        assert!(name_to_structure(&input(word)).is_err(),"{word}");
    }
}

#[test]
fn phane_organyls_preserve_attachment_roots_and_composite_positions() {
    for (word,sm) in [
        ("(propan-2-yl) propyl 2,7,9,14,16,21-hexaoxo-3,6,10,13,17,20-hexaoxa-1,22(1),8,15(1,3)-tetrabenzenadocosaphane-1³,22³-dicarboxylate","CC(C)OC(=O)c1cccc(C(=O)OCCOC(=O)c2cccc(C(=O)OCCOC(=O)c3cccc(C(=O)OCCOC(=O)c4cccc(C(=O)OCCC)c4)c3)c2)c1"),
        ("1³-(propan-2-yl) 23³-propyl 2,7,9,14,16,22-hexaoxo-3,6,10,13,17,21-hexaoxa-1,23(1),8(1,4),15(1,3)-tetrabenzenatricosaphane-1³,23³-dicarboxylate","CC(C)OC(=O)c1cccc(C(=O)OCCOC(=O)c2ccc(C(=O)OCCOC(=O)c3cccc(C(=O)OCCCOC(=O)c4cccc(C(=O)OCCC)c4)c3)cc2)c1"),
        ("23³-(propan-2-yl) 1³-propyl 2,7,9,14,16,22-hexaoxo-3,6,10,13,17,21-hexaoxa-1,23(1),8(1,4),15(1,3)-tetrabenzenatricosaphane-1³,23³-dicarboxylate","CCCOC(=O)c1cccc(C(=O)OCCOC(=O)c2ccc(C(=O)OCCOC(=O)c3cccc(C(=O)OCCCOC(=O)c4cccc(C(=O)OC(C)C)c4)c3)cc2)c1"),
        ("di(propan-2-yl) 2,7,9,14,16,22-hexaoxo-3,6,10,13,17,21-hexaoxa-1,23(1),8(1,4),15(1,3)-tetrabenzenatricosaphane-1³,23³-dicarboxylate","CC(C)OC(=O)c1cccc(C(=O)OCCOC(=O)c2ccc(C(=O)OCCOC(=O)c3cccc(C(=O)OCCCOC(=O)c4cccc(C(=O)OC(C)C)c4)c3)cc2)c1"),
        ("bis(2-chloroethyl) 2,7,9,14,16,22-hexaoxo-3,6,10,13,17,21-hexaoxa-1,23(1),8(1,4),15(1,3)-tetrabenzenatricosaphane-1³,23³-dicarboxylate","ClCCOC(=O)c1cccc(C(=O)OCCOC(=O)c2ccc(C(=O)OCCOC(=O)c3cccc(C(=O)OCCCOC(=O)c4cccc(C(=O)OCCCl)c4)c3)cc2)c1"),
        ("1³-(2-hydroxyethyl) 23³-methyl 2,7,9,14,16,22-hexaoxo-3,6,10,13,17,21-hexaoxa-1,23(1),8(1,4),15(1,3)-tetrabenzenatricosaphane-1³,23³-dicarboxylate","OCCOC(=O)c1cccc(C(=O)OCCOC(=O)c2ccc(C(=O)OCCOC(=O)c3cccc(C(=O)OCCCOC(=O)c4cccc(C(=O)OC)c4)c3)cc2)c1"),
        ("1³-(2-aminoethyl) 23³-methyl 2,7,9,14,16,22-hexaoxo-3,6,10,13,17,21-hexaoxa-1,23(1),8(1,4),15(1,3)-tetrabenzenatricosaphane-1³,23³-dicarboxylate","NCCOC(=O)c1cccc(C(=O)OCCOC(=O)c2ccc(C(=O)OCCOC(=O)c3cccc(C(=O)OCCCOC(=O)c4cccc(C(=O)OC)c4)c3)cc2)c1"),
    ] {
        let mut g=smiles::parse_smiles(sm).unwrap();
        for n in [0,17] {
            g.atoms.rotate_left(n);
            g.bonds.reverse();
            let plan=english::ester_owner::plan_phane_ester(&g).unwrap().unwrap_or_else(||panic!("{word}"));
            assert_eq!(plan.graph(),&g);
            assert_eq!(plan.render(NameKind::Preferred).unwrap().name,word);
            assert_eq!(structure_to_name(&g,&opts()).unwrap().name,word);
        }
        let parsed=name_to_structure(&input(word)).unwrap_or_else(|e|panic!("{word} {e:?}"));
        assert!(parsed.graph.is_isomorphic_to(&g).unwrap());
    }
    let acid="2,7,9,14,16,22-hexaoxo-3,6,10,13,17,21-hexaoxa-1,23(1),8(1,4),15(1,3)-tetrabenzenatricosaphane-1³,23³-dicarboxylate";
    assert!(matches!(name_to_structure(&input(&format!("(propan-2-yl) propyl {acid}"))),Err(NamingFailure::Ambiguous{..})));
    for head in ["1³-(propan-2-yl) 1³-propyl","1²-(propan-2-yl) 23³-propyl","1³-(propan-2-yl) propyl","bis(propan-2-yl)"] {
        assert!(name_to_structure(&input(&format!("{head} {acid}"))).is_err(),"{head}");
    }
}

#[test]
fn multiplied_ester_organyls_retain_branches_and_prefixes() {
    for (word,sm) in [
        ("di(propan-2-yl) 3,3′-oxydibenzoate","CC(C)OC(=O)c1cccc(Oc2cccc(C(=O)OC(C)C)c2)c1"),
        ("(propan-2-yl) propyl 3,3′-oxydibenzoate","CC(C)OC(=O)c1cccc(Oc2cccc(C(=O)OCCC)c2)c1"),
        ("bis(2-chloroethyl) 4,4′-oxybis(2-bromobenzoate)","ClCCOC(=O)c1c(Br)cc(Oc2ccc(C(=O)OCCCl)c(Br)c2)cc1"),
        ("(2-hydroxyethyl) methyl 3,3′-oxydibenzoate","OCCOC(=O)c1cccc(Oc2cccc(C(=O)OC)c2)c1"),
        ("di(propan-2-yl) butanedioylbis(oxy-2,1-phenylene)dibutanedioate","CC(C)OC(=O)CCC(=O)Oc1ccccc1OC(=O)CCC(=O)Oc1ccccc1OC(=O)CCC(=O)OC(C)C"),
        ("(propan-2-yl) propyl propanedioylbis(oxy-4,1-phenylene)dipropanedioate","CC(C)OC(=O)CC(=O)Oc1ccc(OC(=O)CC(=O)Oc2ccc(OC(=O)CC(=O)OCCC)cc2)cc1"),
        ("bis(2-hydroxyethyl) propanedioylbis(oxy-3,1-phenylene)dibutanedioate","OCCOC(=O)CCC(=O)Oc1cccc(OC(=O)CC(=O)Oc2cccc(OC(=O)CCC(=O)OCCO)c2)c1"),
        ("ethyl methyl 1,4-dihydropyridine-3,5-dicarboxylate","CCOC(=O)C1=CNC=C(C(=O)OC)C1"),
        ("(propan-2-yl) propyl 2,6-dimethyl-4-(2-nitrophenyl)-1,4-dihydropyridine-3,5-dicarboxylate","CC(C)OC(=O)C1=C(C)NC(C)=C(C(=O)OCCC)C1c1ccccc1[N+](=O)[O-]"),
        ("bis(2-chloroethyl) 2,6-dimethyl-4-phenyl-1,4-dihydropyridine-3,5-dicarboxylate","ClCCOC(=O)C1=C(C)NC(C)=C(C(=O)OCCCl)C1c1ccccc1"),
        ("(2-aminoethyl) methyl 1,4-dihydropyridine-3,5-dicarboxylate","NCCOC(=O)C1=CNC=C(C(=O)OC)C1"),
    ] {
        let mut g=smiles::parse_smiles(sm).unwrap();
        for n in [0,7] {
            g.atoms.rotate_left(n);
            g.bonds.reverse();
            let pin=structure_to_name(&g,&opts()).unwrap_or_else(|e|panic!("{word} {e:?}"));
            assert_eq!(pin.name,word);
        }
        let parsed=name_to_structure(&input(word)).unwrap_or_else(|e|panic!("{word} {e:?}"));
        assert!(parsed.graph.is_isomorphic_to(&g).unwrap());
    }
    assert!(matches!(name_to_structure(&input("(propan-2-yl) propyl 3,4′-oxydibenzoate")),Err(NamingFailure::Ambiguous{..})));
    for word in ["1-propyl 1′-(propan-2-yl) 3,3′-oxydibenzoate","bis(propan-2-yl) 3,3′-oxydibenzoate","1-(propan-2-yl) 1-propyl 3,4′-oxydibenzoate"] {
        assert!(name_to_structure(&input(word)).is_err(),"{word}");
    }
    for (word,sm) in [
        ("1′-(propan-2-yl) 1-propyl 3,4′-oxydibenzoate","CCCOC(=O)c1cccc(Oc2ccc(C(=O)OC(C)C)cc2)c1"),
        ("1-(propan-2-yl) 1′-propyl 3,4′-oxydibenzoate","CC(C)OC(=O)c1cccc(Oc2ccc(C(=O)OCCC)cc2)c1"),
        ("butanedioylbis(oxy-2,1-phenylene) bis[(propan-2-yl) butanedioate]","CC(C)OC(=O)CCC(=O)Oc1ccccc1OC(=O)CCC(=O)Oc1ccccc1OC(=O)CCC(=O)OC(C)C"),
        ("3,3′-oxybis[(propan-2-yl) benzoate]","CC(C)OC(=O)c1cccc(Oc2cccc(C(=O)OC(C)C)c2)c1"),
    ] {
        let a=analyze_name(&input(word),&Default::default()).unwrap_or_else(|e|panic!("{word}: {e:?}"));
        assert!(a.parsed.graph.is_isomorphic_to(&smiles::parse_smiles(sm).unwrap()).unwrap());
        assert_eq!(a.supplied.designation,Some(NameDesignation::GeneralSystematic),"{word}");
        assert!(a.input_requirement.is_err());
    }
    for word in ["1′-methyl 1-methyl 3,4′-oxydibenzoate","3-ethyl 5-methyl 1,4-dihydropyridine-3,5-dicarboxylate","3,3′-oxybis((propan-2-yl) benzoate)"] {
        assert!(name_to_structure(&NameInput{kind:Some(NameKind::Systematic),..input(word)}).is_err(),"{word}");
    }
}

#[test]
fn paired_cyclic_terminals_preserve_ring_budget_and_suffix_orientation() {
    for (word,sm) in [
        ("methyl phenyl 3,3′-oxydibenzoate","COC(=O)c1cccc(Oc2cccc(C(=O)Oc3ccccc3)c2)c1"),
        ("cyclohexyl methyl 4,4′-oxybis(2-bromobenzoate)","COC(=O)c1c(Br)cc(Oc2ccc(C(=O)OC3CCCCC3)c(Br)c2)cc1"),
        ("methyl phenyl butanedioylbis(oxy-2,1-phenylene)dibutanedioate","COC(=O)CCC(=O)Oc1ccccc1OC(=O)CCC(=O)Oc1ccccc1OC(=O)CCC(=O)Oc1ccccc1"),
        ("dicyclohexyl 3,6,9,12-tetraoxatetradecane-1,14-dioate","C1CCCCC1OC(=O)COCCOCCOCCOCC(=O)OC1CCCCC1"),
        ("1-methyl 15-phenyl 3,6,9,12-tetraoxapentadecane-1,15-dioate","COC(=O)COCCOCCOCCOCCC(=O)Oc1ccccc1"),
        ("15-methyl 1-phenyl 3,6,9,12-tetraoxapentadecane-1,15-dioate","c1ccccc1OC(=O)COCCOCCOCCOCCC(=O)OC"),
        ("diphenyl 1,4-dihydropyridine-3,5-dicarboxylate","c1ccccc1OC(=O)C1=CNC=C(C(=O)Oc2ccccc2)C1"),
        ("cyclopropyl methyl 2,6-dimethyl-4-(2-nitrophenyl)-1,4-dihydropyridine-3,5-dicarboxylate","COC(=O)C1=C(C)NC(C)=C(C(=O)OC2CC2)C1c1ccccc1[N+](=O)[O-]"),
    ] {
        let mut g=smiles::parse_smiles(sm).unwrap();
        for n in [0,6] {
            g.atoms.rotate_left(n);
            g.bonds.reverse();
            let pin=structure_to_name(&g,&opts()).unwrap_or_else(|e|panic!("{word} {e:?}"));
            assert_eq!(pin.name,word);
        }
        let parsed=name_to_structure(&input(word)).unwrap_or_else(|e|panic!("{word} {e:?}"));
        assert!(parsed.graph.is_isomorphic_to(&g).unwrap());
    }
    let symmetric=smiles::parse_smiles("COC(=O)C1=CC=CC(OC2=CC=CC(C(=O)OC3=CC=CC=C3)=C2)=C1").unwrap();
    assert_eq!(structure_to_name(&symmetric,&opts()).unwrap().name,"methyl phenyl 3,3′-oxydibenzoate");
    for (word,sm) in [
        ("diphenyl 3,3′-oxydibenzoate","c1ccccc1OC(=O)c1cccc(Oc2cccc(C(=O)Oc3ccccc3)c2)c1"),
        ("diphenyl butanedioylbis(oxy-2,1-phenylene)dibutanedioate","c1ccccc1OC(=O)CCC(=O)Oc1ccccc1OC(=O)CCC(=O)Oc1ccccc1OC(=O)CCC(=O)Oc1ccccc1"),
        ("diphenyl 2,6-dimethyl-4-phenyl-1,4-dihydropyridine-3,5-dicarboxylate","c1ccccc1OC(=O)C1=C(C)NC(C)=C(C(=O)Oc2ccccc2)C1c1ccccc1"),
    ] {
        let g=smiles::parse_smiles(sm).unwrap();
        let a=analyze_name(&input(word),&Default::default()).unwrap_or_else(|e|panic!("{word} {e:?}"));
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
        assert!(a.input_requirement.is_err());
        assert!(name_to_structure(&input(word)).is_err(),"{word}");
        let result=structure_to_name(&g,&opts());
        assert!(matches!(&result,Err(NamingFailure::Unresolved{rule_area,..}) if rule_area.contains("P-52.2.5.1")),"{sm} {result:?}");
    }
    assert!(matches!(name_to_structure(&input("methyl phenyl 3,6,9,12-tetraoxapentadecane-1,15-dioate")),Err(NamingFailure::Ambiguous{..})));
}

#[test]
fn pendant_polyols_rank_site_count_before_length_and_locants() {
    for (name,sm,rule) in [
        ("1-{2-[3-(acetyloxy)propyl]cyclohexyl}ethane-1,2-diyl 1-butanoate 2-propanoate","C1(C(OC(=O)CCC)COC(=O)CC)C(CCCOC(=O)C)CCCC1","P-44.1.1"),
        ("1-{2-[2-(acetyloxy)-1-(formyloxy)ethyl]cyclohexyl}propane-1,3-diyl 1-butanoate 3-propanoate","C1(C(OC(=O)CCC)CCOC(=O)CC)C(C(OC=O)COC(=O)C)CCCC1","P-44.3.2"),
        ("1-{2-[3-(acetyloxy)-1-(formyloxy)propyl]cyclohexyl}propane-1,2-diyl 1-butanoate 2-propanoate","C1(C(OC(=O)CCC)C(OC(=O)CC)C)C(C(OC=O)CCOC(=O)C)CCCC1","P-44.4.1.8"),
        ("3-{2-[2-(acetyloxy)-1-(formyloxy)ethyl]cyclohexyl}propane-1,2-diyl 2-butanoate 1-propanoate","C1(CC(OC(=O)CCC)COC(=O)CC)C(C(OC=O)COC(=O)C)CCCC1","P-44.3.2"),
        ("1-{2-[3-(acetyloxy)-2-(formyloxy)propyl]cyclohexyl}propane-1,2-diyl 1-butanoate 2-propanoate","C1(C(OC(=O)CCC)C(OC(=O)CC)C)C(CC(OC=O)COC(=O)C)CCCC1","P-45.2.2"),
        ("1-{2-[3-(acetyloxy)propyl]phenyl}ethane-1,2-diyl 1-butanoate 2-propanoate","c1(C(OC(=O)CCC)COC(=O)CC)c(CCCOC(=O)C)cccc1","P-44.1.1"),
        ("1-{2-[3-(acetyloxy)propyl]cyclohexyl}ethane-1,2-diyl dipropanoate","C1(C(OC(=O)CC)COC(=O)CC)C(CCCOC(=O)C)CCCC1","P-44.1.1"),
        ("1-{2-[3-(acetyloxy)propyl]cyclohexyl}ethane-1,2-diyl 1-acetate 2-propanoate","C1(C(OC(=O)C)COC(=O)CC)C(CCCOC(=O)C)CCCC1","P-44.1.1"),
        ("1-{2-[3-(acetyloxy)propyl]phenyl}ethane-1,2-diyl 1-butanoate 2-propanoate","C1(C(OC(=O)CCC)COC(=O)CC)=C(CCCOC(=O)C)C=CC=C1","P-44.1.1"),
    ] {
        let mut g=smiles::parse_smiles(sm).unwrap();
        for _ in 0..2 {
            let out=structure_to_name(&g,&opts()).unwrap_or_else(|e|panic!("{name}: {e:?}"));
            assert_eq!(out.name,name);
            assert!(out.decisions.iter().any(|d|d.source_section==rule),"{name} needs {rule}");
            assert!(!out.decisions.iter().any(|d|d.source_section=="P-45.5"));
            g.atoms.rotate_left(7);g.bonds.reverse();
        }
        let a=analyze_name(&input(name),&Default::default()).unwrap();
        assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&g).unwrap());
        assert!(a.input_requirement.is_ok(),"{name} {:?}",a.input_requirement);
    }
}

#[test]
fn shorter_pendant_source_does_not_inherit_the_preferred_designation() {
    let g=smiles::parse_smiles("C1(C(OC(=O)CCC)CCOC(=O)CC)C(C(OC=O)COC(=O)C)CCCC1").unwrap();
    let other="1-{2-[1-(butanoyloxy)-3-(propanoyloxy)propyl]cyclohexyl}ethane-1,2-diyl 2-acetate 1-formate";
    let a=analyze_name(&input(other),&Default::default()).unwrap();
    assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&g).unwrap());
    assert!(a.input_requirement.is_err());
    assert_eq!(a.supplied.designation,None);
}

#[test]
fn ether_linked_diacids_compare_every_acid_and_preserve_the_other_arm() {
    for (sm, name) in [
        (
            "COC(=O)CCC(=O)OCCOCCOC(=O)CC(=O)OC",
            "2-{2-[(3-methoxy-3-oxopropanoyl)oxy]ethoxy}ethyl methyl butanedioate",
        ),
        (
            "CCOC(=O)CCCC(=O)OCCCOCCOC(=O)CCC(=O)OC",
            "ethyl 3-{2-[(4-methoxy-4-oxobutanoyl)oxy]ethoxy}propyl pentanedioate",
        ),
        (
            "COC(=O)CCC(=O)OCCOCCCOC(=O)CCC(=O)OC",
            "3-{2-[(4-methoxy-4-oxobutanoyl)oxy]ethoxy}propyl methyl butanedioate",
        ),
        (
            "CCOC(=O)CCC(=O)OCCOCCCOC(=O)CCC(=O)OC",
            "3-{2-[(4-ethoxy-4-oxobutanoyl)oxy]ethoxy}propyl methyl butanedioate",
        ),
    ] {
        pair(sm, name, 2, false);
        let mut g = smiles::parse_smiles(sm).unwrap();
        g.atoms.rotate_left(7);
        g.bonds.reverse();
        assert_eq!(structure_to_name(&g, &opts()).unwrap().name, name);
    }
}

#[test]
fn ether_linked_diacids_bind_source_parent_and_count_internal_units() {
    for (sm, other) in [
        (
            "COC(=O)CCC(=O)OCCOCCOC(=O)CC(=O)OC",
            "2-{2-[(4-methoxy-4-oxobutanoyl)oxy]ethoxy}ethyl methyl propanedioate",
        ),
        (
            "COC(=O)CCC(=O)OCCOCCCOC(=O)CCC(=O)OC",
            "2-{3-[(4-methoxy-4-oxobutanoyl)oxy]propoxy}ethyl methyl butanedioate",
        ),
        (
            "CCOC(=O)CCC(=O)OCCOCCCOC(=O)CCC(=O)OC",
            "ethyl 2-{3-[(4-methoxy-4-oxobutanoyl)oxy]propoxy}ethyl butanedioate",
        ),
    ] {
        let g = smiles::parse_smiles(sm).unwrap();
        let a = analyze_name(&input(other), &Default::default())
            .unwrap_or_else(|e| panic!("{other}: {e:?}"));
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
        assert!(a.input_requirement.is_err(), "{other}");
    }
    let g = smiles::parse_smiles("CCOC(=O)CCC(=O)OCCOCCOCCOC(=O)CC(=O)OC").unwrap();
    assert_eq!(
        structure_to_name(&g, &opts()).unwrap().name,
        "17-ethyl 1-methyl 3,14-dioxo-4,7,10,13-tetraoxaheptadecane-1,17-dioate"
    );
    assert!(
        english::ester_owner::plan_carboxylic_polyester(&g)
            .unwrap()
            .is_none()
    );
}

#[test]
fn established_linear_phane_keeps_cyclic_ester_alcohols_outside_the_parent() {
    for (sm, word) in [
        ("O=C(Oc5ccccc5)c1cccc(C(=O)OCCOC(=O)c2cccc(C(=O)OCCOC(=O)c3cccc(C(=O)OCCOC(=O)c4cccc(C(=O)Oc6ccccc6)c4)c3)c2)c1",
         "diphenyl 2,7,9,14,16,21-hexaoxo-3,6,10,13,17,20-hexaoxa-1,22(1),8,15(1,3)-tetrabenzenadocosaphane-1³,22³-dicarboxylate"),
        ("O=C(OC5CCCCC5)c1cccc(C(=O)OCCOC(=O)c2cccc(C(=O)OCCOC(=O)c3cccc(C(=O)OCCOC(=O)c4cccc(C(=O)Oc6ccccc6)c4)c3)c2)c1",
         "cyclohexyl phenyl 2,7,9,14,16,21-hexaoxo-3,6,10,13,17,20-hexaoxa-1,22(1),8,15(1,3)-tetrabenzenadocosaphane-1³,22³-dicarboxylate"),
        ("O=C(Oc5ccccc5)c1cccc(C(=O)OCCOC(=O)c2ccc(C(=O)OCCOC(=O)c3cccc(C(=O)OCCCOC(=O)c4cccc(C(=O)OC)c4)c3)cc2)c1",
         "23³-methyl 1³-phenyl 2,7,9,14,16,22-hexaoxo-3,6,10,13,17,21-hexaoxa-1,23(1),8(1,4),15(1,3)-tetrabenzenatricosaphane-1³,23³-dicarboxylate"),
    ] {
        let mut g = smiles::parse_smiles(sm).unwrap();
        for _ in 0..2 {
            let n = structure_to_name(&g, &opts()).unwrap_or_else(|e|panic!("{word}: {e:?}"));
            assert_eq!(n.name, word);
            g.atoms.rotate_left(13);
            g.bonds.reverse();
        }
        let a = analyze_name(&input(word), &Default::default()).unwrap_or_else(|e|panic!("{word}: {e:?}"));
        assert!(a.input_requirement.is_ok(), "{word}: {:?}", a.input_requirement);
        assert!(chemistry::same_benzene_core_representation(&g, &a.parsed.graph).unwrap());
    }
}

#[test]
fn phane_mixed_carbon_rings_rank_after_superatom_positions() {
    for (name, sm) in [
        ("dimethyl 2,6,8,13-tetraoxo-3,5,9,12-tetraoxa-1,14(1),4,7(1,2)-tetracyclohexanatetradecaphane-1²,14²-dicarboxylate",
         "COC(=O)C1CCCCC1C(=O)OC1CCCCC1OC(=O)C1CCCCC1C(=O)OCCOC(=O)C1CCCCC1C(=O)OC"),
        ("dimethyl 2,6,8,13-tetraoxo-3,5,9,12-tetraoxa-1,14(1),4,7(1,2)-tetracyclopentanatetradecaphane-1²,14²-dicarboxylate",
         "COC(=O)C1CCCC1C(=O)OC1CCCC1OC(=O)C1CCCC1C(=O)OCCOC(=O)C1CCCC1C(=O)OC"),
        ("dimethyl 2,6,8,13-tetraoxo-3,5,9,12-tetraoxa-1,14(1),7(1,2)-tribenzena-4(1,2)-cyclohexanatetradecaphane-1²,14²-dicarboxylate",
         "COC(=O)c1ccccc1C(=O)OC1CCCCC1OC(=O)c1ccccc1C(=O)OCCOC(=O)c1ccccc1C(=O)OC"),
        ("dimethyl 2,6,8,13-tetraoxo-3,5,9,12-tetraoxa-4(1,2),14(1)-dibenzena-7(1,2)-cyclohexana-1(1)-cyclopentanatetradecaphane-1²,14²-dicarboxylate",
         "COC(=O)C1CCCC1C(=O)Oc1ccccc1OC(=O)C1CCCCC1C(=O)OCCOC(=O)c1ccccc1C(=O)OC"),
        ("14²-ethyl 1²-methyl 2,6,8,13-tetraoxo-3,5,9,12-tetraoxa-4(1,2),14(1)-dibenzena-1(1),7(1,2)-dicyclohexanatetradecaphane-1²,14²-dicarboxylate",
         "COC(=O)C1CCCCC1C(=O)Oc1ccccc1OC(=O)C1CCCCC1C(=O)OCCOC(=O)c1ccccc1C(=O)OCC"),
        ("phenyl 3,6,9-trioxo-2,5,8-trioxa-1(1),7(1,2)-dibenzena-4(1,2),10(1)-dicyclohexanadecaphane-1²-carboxylate",
         "O=C(Oc1ccccc1)c1ccccc1OC(=O)C1CCCCC1OC(=O)c1ccccc1OC(=O)C1CCCCC1"),
        ("phenyl 2,5,8-trioxo-3,6,9-trioxa-1(1)-cycloheptana-4(1,2)-benzena-7(1,2)-cyclohexana-10(1)-cyclopentanadecaphane-10²-carboxylate",
         "O=C(Oc1ccccc1)C1CCCC1OC(=O)C1CCCCC1OC(=O)c1ccccc1OC(=O)C1CCCCCC1"),
        ("phenyl 3,6,9-trioxo-2,5,8-trioxa-4(1,2)-benzena-1,10(1),7(1,2)-tricyclohexanadecaphane-1²-carboxylate",
         "O=C(Oc1ccccc1)C1CCCCC1OC(=O)c1ccccc1OC(=O)C1CCCCC1OC(=O)C1CCCCC1"),
        ("phenyl 3,6,9-trioxo-2,5,8-trioxa-4(1,2)-cycloheptana-1,10(1)-dicyclohexana-7(1,2)-cyclopentanadecaphane-1²-carboxylate",
         "O=C(Oc1ccccc1)C1CCCCC1OC(=O)C1CCCCCC1OC(=O)C1CCCC1OC(=O)C1CCCCC1"),
    ]{
        let mut g=smiles::parse_smiles(sm).unwrap();
        for _ in 0..2{
            let p=english::ester_owner::plan_phane_ester(&g).unwrap().unwrap_or_else(||panic!("missing plan for {name}"));
            assert_eq!(p.graph(),&g);
            assert_eq!(p.render(NameKind::Preferred).unwrap().name,name);
            assert_eq!(structure_to_name(&g,&opts()).unwrap().name,name);
            g.atoms.sort_by_key(|a| a.id.clone());g.atoms.rotate_left(9);g.bonds.reverse();
        }
        let a=analyze_name(&input(name),&Default::default()).unwrap_or_else(|e|panic!("{name}: {e:?}"));
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
        a.input_requirement.unwrap();
    }
}

#[test]
fn linear_phane_requires_a_ring_on_the_path_not_a_pendant_cycle() {
    for bridge in ["C1C=CCCC1", "C1CCC2CCCCC2C1", "CC(C1CCCCC1)C"] {
        let sm = format!("COC(=O)C1CCCCC1C(=O)O{bridge}OC(=O)c1ccccc1C(=O)OCCOC(=O)c1ccccc1C(=O)OC");
        let g = smiles::parse_smiles(&sm).unwrap();
        if bridge.starts_with("CC(") {
            assert!(english::ester_owner::plan_phane_ester(&g).unwrap().is_none());
        } else {
            assert!(matches!(structure_to_name(&g, &opts()),
                Err(NamingFailure::Unresolved {rule_area,..}) if rule_area.contains("P-52.2.5")));
        }
    }
}

#[test]
fn mixed_phane_sources_keep_ring_sizes_and_reject_false_locants() {
    let name = "phenyl 3,6,9-trioxo-2,5,8-trioxa-1(1),7(1,2)-dibenzena-4(1,2),10(1)-dicyclohexanadecaphane-1²-carboxylate";
    let g = smiles::parse_smiles("O=C(Oc1ccccc1)c1ccccc1OC(=O)C1CCCCC1OC(=O)c1ccccc1OC(=O)C1CCCCC1").unwrap();
    for altered in [name.replace("4(1,2)", "4(1,6)"),
        name.replace("1(1),7(1,2)-dibenzena-4(1,2),10(1)-dicyclohexana",
                     "4(1,2),10(1)-dicyclohexana-1(1),7(1,2)-dibenzena")] {
        let a = analyze_name(&input(&altered), &Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
        assert!(a.input_requirement.is_err());
    }
    for bad in ["4(1,7)", "4(2,2)", "4(0,2)", "7(1,2)"] {
        assert!(english::ester_owner::analyze_source(&name.replace("4(1,2)", bad)).is_err());
    }
}

#[test]
fn each_chain_acid_cut_preserves_the_other_ester_and_compares_its_real_prefixes() {
    for (sm,word,criterion) in [
        ("COC(=O)CCOC(C)=O","methyl 3-(acetyloxy)propanoate","P-44.3.2"),
        ("COC(=O)CCOC(=O)CCC","3-methoxy-3-oxopropyl butanoate","P-44.3.2"),
        ("COC(=O)CCOC(=O)C=C","3-methoxy-3-oxopropyl prop-2-enoate","P-44.4.1.1"),
        ("COC(=O)COC(C)=O","methyl (acetyloxy)acetate","P-45.2.1"),
        ("COC(=O)CCOC(=O)C(Cl)C","3-methoxy-3-oxopropyl 2-chloropropanoate","P-45.2.2"),
        ("COC(=O)C(OC(=O)CCCl)C","methyl 2-[(3-chloropropanoyl)oxy]propanoate","P-45.2.2"),
        ("COC(=O)CCOC(=O)CCCl","3-methoxy-3-oxopropyl 3-chloropropanoate","P-45.5")
    ] {
        pair(sm,word,1,false);
        let mut g=smiles::parse_smiles(sm).unwrap();
        g.atoms.rotate_left(4);
        g.bonds.reverse();
        for b in &mut g.bonds {b.atoms.swap(0,1);}
        let n=structure_to_name(&g,&opts()).unwrap();
        assert_eq!(n.name,word);
        assert!(n.decisions.iter().any(|d|d.source_section==format!("P-65.6.3.3.4.2/{criterion}")));
    }
    let target=smiles::parse_smiles("COC(=O)CCOC(=O)CCC").unwrap();
    let a=analyze_name(&input("methyl 3-(butanoyloxy)propanoate"),&Default::default()).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());
    assert!(a.input_requirement.is_err());
    assert_eq!(a.supplied.designation,None);
}
