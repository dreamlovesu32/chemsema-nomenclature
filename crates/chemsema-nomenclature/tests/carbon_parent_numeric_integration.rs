//! P-21.2.1/P-14.2/P-44/P-46: actual long parent/root integration.
use chemsema_nomenclature::*;
fn targets()->Vec<(String,&'static str)> {vec![
    (format!("{}O","C".repeat(21)),"henicosan-1-ol"),
    (format!("O{}O","C".repeat(22)),"docosane-1,22-diol"),
    (format!("OCC={}O","C".repeat(20)),"docos-2-ene-1,22-diol"),
    (format!("{}C(=O)O","C".repeat(20)),"henicosanoic acid"),
    (format!("{}C(=O)N","C".repeat(20)),"henicosanamide"),
    (format!("{}C#N","C".repeat(20)),"henicosanenitrile"),
    (format!("{}C(=O){}","C".repeat(10),"C".repeat(10)),"henicosan-11-one"),
    (format!("{}C=O","C".repeat(20)),"henicosanal"),
    (format!("{}N","C".repeat(21)),"henicosan-1-amine"),
    (format!("OCC({}Cl)CO","C".repeat(21)),"2-(21-chlorohenicosyl)propane-1,3-diol"),
    (format!("OCC({}=C)CO","C".repeat(20)),"2-(henicos-20-en-1-yl)propane-1,3-diol"),
    (format!("{}O","C".repeat(70)),"heptacontan-1-ol"),
    ("C".repeat(23),"tricosane"),
]}
fn input(name:&str,kind:NameKind)->NameInput {NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(kind)}}
#[test]
fn actual_parent_and_complete_root_words_have_no_c20_molecule_boundary() {
    for (smiles,name) in targets() {
        let g=smiles::parse_smiles(&smiles).unwrap();
        let n=structure_to_name(&g,&NamingOptions {kind:NameKind::Preferred,language:NamingLanguage::English}).unwrap_or_else(|e|panic!("{name}: {e:?}"));
        assert_eq!(n.name,name,"{smiles}");
        let a=analyze_name(&input(name,NameKind::Preferred),&Default::default()).unwrap_or_else(|e|panic!("{name}: {e:?}"));
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap(),"{name}");
        assert!(a.input_requirement.is_ok(),"{name}: {:?}",a.supplied);
        assert!(name_to_structure(&input(name,NameKind::Preferred)).unwrap().graph.is_isomorphic_to(&g).unwrap());
    }
}
#[test]
fn long_organyl_alcohol_general_method_keeps_its_actual_graph() {
    let g=smiles::parse_smiles(&format!("{}O","C".repeat(21))).unwrap();
    let n=structure_to_name(&g,&NamingOptions {kind:NameKind::Systematic,language:NamingLanguage::English}).unwrap();
    assert_eq!(n.name,"henicosyl alcohol");
    assert!(name_to_structure(&input(&n.name,NameKind::Systematic)).unwrap().graph.is_isomorphic_to(&g).unwrap());
    assert!(name_to_structure(&input(&n.name,NameKind::Preferred)).is_err());
}
#[test]
fn mapped_budget_is_explicit_and_does_not_relabel_chemistry_as_invalid() {
    let g=smiles::parse_smiles(&format!("{}O","C".repeat(256))).unwrap();
    assert!(matches!(structure_to_name(&g,&NamingOptions {kind:NameKind::Preferred,language:NamingLanguage::English}),Err(NamingFailure::ResourceLimit{..})));
    assert!(matches!(name_to_structure(&input("hectan-1-ol",NameKind::Preferred)),Ok(_)),"100-carbon OH is within the declared atom budget");
}

#[test]
fn same_numerical_grammar_composes_suffix_and_senior_group_prefix_multiplicity() {
    let sites=(1..=21).map(|n|n.to_string()).collect::<Vec<_>>().join(",");
    let acid_sites=(2..=22).map(|n|n.to_string()).collect::<Vec<_>>().join(",");
    for (smiles,name) in [
        ("C(O)".repeat(21),format!("henicosane-{sites}-henicosol")),
        (format!("O=C(O){}","C(O)".repeat(21)),format!("{acid_sites}-henicosahydroxydocosanoic acid")),
        (format!("OCC({})({})CO","C".repeat(21),"C".repeat(21)),"2,2-di(henicosyl)propane-1,3-diol".into()),
        (format!("OCC({}Cl)({}Cl)CO","C".repeat(21),"C".repeat(21)),"2,2-bis(21-chlorohenicosyl)propane-1,3-diol".into()),
    ] {
        let g=smiles::parse_smiles(&smiles).unwrap();
        let named=structure_to_name(&g,&NamingOptions {kind:NameKind::Preferred,language:NamingLanguage::English}).unwrap_or_else(|e|panic!("{name}: {e:?}"));
        assert_eq!(named.name,name);
        let parsed=name_to_structure(&input(&name,NameKind::Preferred)).unwrap_or_else(|e|panic!("{name}: {e:?}"));
        assert!(parsed.graph.is_isomorphic_to(&g).unwrap());
    }
}

#[test]
fn long_source_numbering_and_child_marks_do_not_borrow_a_pin() {
    for (name,smiles) in [
        ("henicosan-21-ol",format!("{}O","C".repeat(21))),
        ("henicosan-01-ol",format!("{}O","C".repeat(21))),
        ("2,2-dihenicosylpropane-1,3-diol",format!("OCC({})({})CO","C".repeat(21),"C".repeat(21))),
        ("2,2-bis(henicosyl)propane-1,3-diol",format!("OCC({})({})CO","C".repeat(21),"C".repeat(21))),
        ("2,2-di(21-chlorohenicosyl)propane-1,3-diol",format!("OCC({}Cl)({}Cl)CO","C".repeat(21),"C".repeat(21))),
    ] {
        let a=analyze_name(&input(name,NameKind::Preferred),&Default::default()).unwrap_or_else(|e|panic!("{name}: {e:?}"));
        assert!(a.parsed.graph.is_isomorphic_to(&smiles::parse_smiles(&smiles).unwrap()).unwrap(),"{name}");
        assert_eq!(a.supplied.designation,None,"{name}");assert!(a.input_requirement.is_err());
    }
}
#[test]
fn inverse_allocation_limit_is_explicit_and_large_bare_hydrides_keep_their_owner() {
    for name in ["hexapentacontadictan-1-ol","heptapentacontadictan-1-ol"] {
        assert!(matches!(name_to_structure(&input(name,NameKind::Preferred)),Err(NamingFailure::ResourceLimit{..})),"{name}");
    }
    let boundary=name_to_structure(&input("pentapentacontadictan-1-ol",NameKind::Preferred)).unwrap();
    assert!(boundary.graph.is_isomorphic_to(&smiles::parse_smiles(&format!("{}O","C".repeat(255))).unwrap()).unwrap());
    let a=name_to_structure(&input("trictane",NameKind::Preferred)).unwrap();
    assert_eq!(a.graph.atoms.len(),300);assert!(a.graph.atoms.iter().all(|a|a.atomic_number==6));
    assert!(a.graph.is_isomorphic_to(&smiles::parse_smiles(&"C".repeat(300)).unwrap()).unwrap());
}
#[test]
fn long_parent_and_root_choices_are_invariant_to_arbitrary_atom_storage() {
    for (smiles,name) in targets().into_iter().filter(|(_,n)|n.contains("chlorohenicosyl")||n.contains("docos-2-ene")) {
        let g=smiles::parse_smiles(&smiles).unwrap();
        for seed in 1..=3u64 {
            let mut p=g.clone();let mut state=seed;
            for i in (1..p.atoms.len()).rev(){state=state.wrapping_mul(6364136223846793005).wrapping_add(1);p.atoms.swap(i,state as usize%(i+1));}
            let ids=p.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("id-{seed}-{i}"))).collect::<std::collections::HashMap<_,_>>();
            for a in &mut p.atoms {a.id=ids[&a.id].clone();}p.bonds.reverse();
            for b in &mut p.bonds {for id in &mut b.atoms {*id=ids[id].clone();}b.atoms.swap(0,1);}
            for c in &mut p.components {for id in &mut c.atoms {*id=ids[id].clone();}}
            assert!(p.is_isomorphic_to(&g).unwrap());
            assert_eq!(structure_to_name(&p,&NamingOptions{kind:NameKind::Preferred,language:NamingLanguage::English}).unwrap().name,name);
        }
    }
}

#[test]
fn twenty_one_actual_ketones_use_general_suffix_words_without_a_table_panic() {
    let g=smiles::parse_smiles(&format!("{}C","CC(=O)".repeat(21))).unwrap();
    let sites=(1..=21).map(|i|(2*i).to_string()).collect::<Vec<_>>().join(",");
    let name=format!("tritetracontane-{sites}-henicosone");
    assert_eq!(structure_to_name(&g,&NamingOptions {kind:NameKind::Preferred,language:NamingLanguage::English}).unwrap().name,name);
    assert!(name_to_structure(&input(&name,NameKind::Preferred)).unwrap().graph.is_isomorphic_to(&g).unwrap());
}
#[test]
fn printed_pentacosane_tetrone_uses_a_elision_and_independent_carbonyl_sites() {
    // Literal carbonyl positions from PDF553, not the name parser.
    let smiles=(1..=25).map(|i|if [7,9,17,19].contains(&i) {"C(=O)"}else{"C"}).collect::<String>();
    let g=smiles::parse_smiles(&smiles).unwrap();let name="pentacosane-7,9,17,19-tetrone";
    assert_eq!(structure_to_name(&g,&NamingOptions {kind:NameKind::Preferred,language:NamingLanguage::English}).unwrap().name,name);
    assert!(name_to_structure(&input(name,NameKind::Preferred)).unwrap().graph.is_isomorphic_to(&g).unwrap());
}
#[test]
fn more_than_forty_two_actual_amines_share_direct_saturated_and_unsaturated_grammar() {
    let sites=(1..=43).map(|i|i.to_string()).collect::<Vec<_>>().join(",");
    for (smiles,parent) in [("C(N)".repeat(43),"tritetracontane".to_string()),(format!("C(N)C(N)={}","C(N)".repeat(41)),"tritetracont-2-ene".into())] {
        let g=smiles::parse_smiles(&smiles).unwrap();let name=format!("{parent}-{sites}-tritetracontamine");
        assert_eq!(structure_to_name(&g,&NamingOptions {kind:NameKind::Preferred,language:NamingLanguage::English}).unwrap_or_else(|e|panic!("{name}: {e:?}")).name,name);
        assert!(name_to_structure(&input(&name,NameKind::Preferred)).unwrap_or_else(|e|panic!("{name}: {e:?}")).graph.is_isomorphic_to(&g).unwrap());
    }
}

#[test]
fn actual_amino_occurrences_choose_maximum_suffix_path_and_keep_other_nitrogens() {
    // Printed PDF514 target is independently connected here, not parsed
    // from either the preferred or inferior written parent choice.
    let target=smiles::parse_smiles("NCC(CN)CN").unwrap();
    let name="2-(aminomethyl)propane-1,3-diamine";
    assert_eq!(structure_to_name(&target,&NamingOptions {kind:NameKind::Preferred,language:NamingLanguage::English}).unwrap().name,name);
    assert!(name_to_structure(&input(name,NameKind::Preferred)).unwrap().graph.is_isomorphic_to(&target).unwrap());
    let a=analyze_name(&input("2,2-bis(aminomethyl)ethan-1-amine",NameKind::Preferred),&Default::default()).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());assert_eq!(a.supplied.designation,None);assert!(a.input_requirement.is_err());
}

#[test]
fn unsaturated_functional_source_ast_keeps_raw_parent_writing_independent_of_renaming() {
    for (name,smiles) in [
        ("2-methylbut-02-ene-1,4-diamine","NCC(C)=CCN"),
        ("2-methylbut-02-enoic acid","O=C(O)C(C)=CC"),
        ("2-methylbut-02-enamide","NC(=O)C(C)=CC"),
        ("2-methylbut-02-enenitrile","N#CC(C)=CC"),
        ("ethyl 2-methylbut-02-enoate","CCOC(=O)C(C)=CC"),
    ] {
        let parsed=english::organic_parser::parse_organic_name(name).unwrap().unwrap();
        assert!(parsed.graph.is_isomorphic_to(&smiles::parse_smiles(smiles).unwrap()).unwrap(),"{name}");
        assert!(parsed.ast.unqualified_syntax,"{name}: source AST must preserve its own spelling qualification");
        let proper=name.replace("-02-","-2-");
        let valid=english::organic_parser::parse_organic_name(&proper).unwrap().unwrap();
        assert!(!valid.ast.unqualified_syntax,"{proper}");
        assert!(valid.graph.is_isomorphic_to(&parsed.graph).unwrap());
    }
}
