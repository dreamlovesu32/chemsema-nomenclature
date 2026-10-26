//! P-65.1.2/P-66.1.1.1/P-66.5.1.1: complete independent target graphs.
use chemsema_nomenclature::*;
use english::plan::{GroupRole,plan_organic_graph};
fn options()->NamingOptions {NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}}
fn forward(smiles:&str,name:&str,count:usize,role:GroupRole) {
 let g=smiles::parse_smiles(smiles).unwrap();
 let p=plan_organic_graph(&g).unwrap_or_else(|e|panic!("{name}: {e:?}")).unwrap_or_else(||panic!("no shared plan for {name}")).structure.unwrap();
 assert_eq!(p.graph(),&g);
 assert_eq!(p.groups().iter().filter(|a|a.role==role).count(),count,"{name}");
 assert_eq!(p.render().unwrap().name,name);
 assert_eq!(structure_to_name(&g,&options()).unwrap().name,name);
 let direct=english::organic_parser::parse_organic_name(name).unwrap_or_else(|e|panic!("direct {name}: {e:?}")).unwrap_or_else(||panic!("no direct AST: {name}"));
 assert!(chemistry::same_benzene_core_representation(&direct.graph,&g).unwrap(),"direct {name}");
 let source=NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
 let parsed=name_to_structure(&source).unwrap_or_else(|e|panic!("public {name}: {e:?}"));
 assert!(chemistry::same_benzene_core_representation(&parsed.graph,&g).unwrap(),"public {name}");
}
#[test]
fn all_terminal_families_use_actual_external_ring_and_polychain_sites() {
 for (s,n,c,r) in [
  ("O=C(O)C1CCCCC1","cyclohexanecarboxylic acid",1,GroupRole::PrincipalAcid),
  ("O=C(O)C1CCC(C(=O)O)CC1","cyclohexane-1,4-dicarboxylic acid",2,GroupRole::PrincipalAcid),
  ("O=C(O)c1ccc(C(=O)O)cc1","benzene-1,4-dicarboxylic acid",2,GroupRole::PrincipalAcid),
  ("NC(=O)C1CCC(C(N)=O)CC1","cyclohexane-1,4-dicarboxamide",2,GroupRole::PrincipalAmide),
  ("NC(=O)CC(C(N)=O)CC(N)=O","propane-1,2,3-tricarboxamide",3,GroupRole::PrincipalAmide),
  ("N#CC1CCCCC1","cyclohexanecarbonitrile",1,GroupRole::PrincipalNitrile),
  ("N#CC1CCC(C#N)CC1","cyclohexane-1,4-dicarbonitrile",2,GroupRole::PrincipalNitrile),
  ("N#CCC(C#N)CC#N","propane-1,2,3-tricarbonitrile",3,GroupRole::PrincipalNitrile),
 ] {forward(s,n,c,r);}
}
#[test]
fn retained_functional_parents_and_incorporated_endpoints_are_preserved() {
 for (s,n,c,r) in [
  ("O=C(O)c1ccccc1","benzoic acid",1,GroupRole::PrincipalAcid),
  ("NC(=O)c1ccccc1","benzamide",1,GroupRole::PrincipalAmide),
  ("N#Cc1ccccc1","benzonitrile",1,GroupRole::PrincipalNitrile),
  ("O=C(O)CCC(=O)O","butanedioic acid",2,GroupRole::PrincipalAcid),
  ("NC(=O)CCC(N)=O","butanediamide",2,GroupRole::PrincipalAmide),
  ("N#CCCC#N","butanedinitrile",2,GroupRole::PrincipalNitrile),
 ] {forward(s,n,c,r);}
}
#[test]
fn actual_suffix_count_beats_ring_preference_without_losing_other_carboxyls() {
 // P-14.3.4.6: the sole substitutable carbon of propanedioic acid
 // omits its2 locant, including when the real child has its own locants.
 forward("O=C(O)C1CCC(C(C(=O)O)C(=O)O)CC1","(4-carboxycyclohexyl)propanedioic acid",2,GroupRole::PrincipalAcid);
 // P-65.1.2.2.3 printed example: the third acid remains a complete
 // carboxymethyl child; its characteristic carbon cannot lengthen that child.
 forward("O=C(O)CC(CC(=O)O)CCCC(=O)O","3-(carboxymethyl)heptanedioic acid",2,GroupRole::PrincipalAcid);
}

#[test]
fn counted_words_and_original_hydride_capacity_are_shared_beyond_small_tables() {
 forward("NC(=O)C(C(N)=O)C(N)=O","methanetricarboxamide",3,GroupRole::PrincipalAmide);
 forward("N#CC(C#N)C#N","methanetricarbonitrile",3,GroupRole::PrincipalNitrile);
 forward("N#CC(C#N)(C#N)C#N","methanetetracarbonitrile",4,GroupRole::PrincipalNitrile);
 forward(&format!("N#CC1{}1","C".repeat(20)),"cyclohenicosanecarbonitrile",1,GroupRole::PrincipalNitrile);
}

#[test]
fn raw_source_sites_preserve_complete_graphs_without_borrowing_pin() {
 for (s,n) in [
  ("O=C(O)C1CCC(C(=O)O)CC1","cyclohexane-01,4-dicarboxylic acid"),
  ("NC(=O)C1CCC(C(N)=O)CC1","cyclohexane-4,1-dicarboxamide"),
  ("N#CC1CCC(C#N)CC1","cyclohexane-1,04-dicarbonitrile"),
  ("N#CC(C#N)(C#N)C#N","methane-1,1,1,1-tetracarbonitrile"),
  ("N#CC1CCC(C(=O)O)CC1","4-carboxycyclohexane-1-carbonitrile"),
 ] {
  let g=smiles::parse_smiles(s).unwrap();
  let source=NameInput {name:n.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
  let a=analyze_name(&source,&Default::default()).unwrap_or_else(|e|panic!("{n}: {e:?}"));
  assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap(),"{n}");
  assert_eq!(a.supplied.designation,None,"{n}");assert!(a.input_requirement.is_err());
 }
}

#[test]
fn terminal_sites_and_prefixed_ring_numbers_follow_connectivity_in_v1_v2() {
 let g=smiles::parse_smiles("N#CC1CC(Cl)C(C#N)CC1").unwrap();
 let name="2-chlorocyclohexane-1,4-dicarbonitrile";
 let mut seed=717u64;
 for _ in 0..16 {
  let mut p=g.clone();
  for i in (1..p.atoms.len()).rev(){seed=seed.wrapping_mul(6364136223846793005).wrapping_add(1);p.atoms.swap(i,(seed as usize)%(i+1));}
  p.bonds.reverse();p.components[0].atoms.rotate_left(3);
  let ids=p.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("site-{}",i*37))).collect::<std::collections::BTreeMap<_,_>>();
  for a in &mut p.atoms {a.id=ids[&a.id].clone();}
  for b in &mut p.bonds {b.atoms=b.atoms.clone().map(|id|ids[&id].clone());b.atoms.swap(0,1);}
  for c in &mut p.components {c.atoms=c.atoms.iter().map(|id|ids[id].clone()).collect();}
  p.assumptions.push(graph::GraphAssumptionV1 {code:"source-name".into(),detail:Some("methane".into())});
  assert_eq!(structure_to_name(&p,&options()).unwrap().name,name);
 }
 let source=NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
 assert!(name_to_structure_v2(&source).unwrap().graph.is_isomorphic_to(&ChemicalGraphV2::from_v1(&g)).unwrap());
}

#[test]
fn general_chain_emphasis_keeps_its_own_real_suffix_atoms_and_qualification() {
 for (s,pin,general,role) in [
  ("O=C(O)C1CCC(CCCCCC(=O)O)CC1","4-(5-carboxypentyl)cyclohexane-1-carboxylic acid","6-(4-carboxycyclohexyl)hexanoic acid",GroupRole::PrincipalAcid),
  ("N#CC1CCC(CCCCCC#N)CC1","4-(5-cyanopentyl)cyclohexane-1-carbonitrile","6-(4-cyanocyclohexyl)hexanenitrile",GroupRole::PrincipalNitrile),
 ] {
  forward(s,pin,1,role);
  let source=NameInput {name:general.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
  let a=analyze_name(&source,&Default::default()).unwrap_or_else(|e|panic!("{general}: {e:?}"));
  assert!(a.parsed.graph.is_isomorphic_to(&smiles::parse_smiles(s).unwrap()).unwrap());
  assert_eq!(a.supplied.designation,Some(english::general::NameDesignation::GeneralSystematic),"{general}");
  assert!(a.input_requirement.is_err());
  assert!(name_to_structure(&NameInput {kind:Some(NameKind::Systematic),..source}).is_ok());
 }
}

#[test]
fn systematic_benzene_expansions_do_not_borrow_retained_functional_pin() {
 for (s,name) in [("NC(=O)c1ccccc1","benzenecarboxamide"),("N#Cc1ccccc1","benzenecarbonitrile"),("O=C(O)c1ccccc1","benzenecarboxylic acid")] {
  let source=NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
  let a=analyze_name(&source,&Default::default()).unwrap_or_else(|e|panic!("{name}: {e:?}"));
  assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&smiles::parse_smiles(s).unwrap()).unwrap());
  assert_eq!(a.supplied.designation,Some(english::general::NameDesignation::GeneralSystematic),"{name}");assert!(a.input_requirement.is_err());
 }
}

#[test]
fn existing_unique_amide_n_children_join_the_new_external_parent_operation() {
 for (s,n) in [
  ("CNC(=O)C1CCCCC1","N-methylcyclohexanecarboxamide"),
  ("CN(C)C(=O)C1CCC(Cl)CC1","4-chloro-N,N-dimethylcyclohexane-1-carboxamide"),
  ("O=C(NC1CC1)C1CCCCC1","N-cyclopropylcyclohexanecarboxamide"),
  ("CNC(=O)C1CCC(C)CC1","N,4-dimethylcyclohexane-1-carboxamide"),
 ] {
  let g=smiles::parse_smiles(s).unwrap();
  let p=english::amide_plan::plan_substituted_amide(&g).unwrap().unwrap();
  assert_eq!(p.graph(),&g);assert!(!p.nitrogen_children().is_empty());
  assert_eq!(p.render().unwrap().name,n);
  assert_eq!(structure_to_name(&g,&options()).unwrap().name,n);
  let source=NameInput {name:n.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
  let direct=english::organic_parser::parse_organic_name(n).unwrap().unwrap();
  assert!(direct.graph.is_isomorphic_to(&g).unwrap());
  assert!(!direct.ast.unqualified_syntax,"{n}: {:?}",direct.ast);
  assert!(name_to_structure(&source).unwrap_or_else(|e|panic!("{n}: {e:?}")).graph.is_isomorphic_to(&g).unwrap());
 }
}

#[test]
fn terminal_parent_reuse_does_not_preempt_acyl_cyanide_or_nitrile_oxide_owners() {
 for (s,n) in [("N#CC(=O)C1CC1","cyclopropanecarbonyl cyanide"),("Nc1ccc(C#[N+][O-])cc1","4-aminobenzonitrile oxide")] {
  let g=smiles::parse_smiles(s).unwrap();
  assert_eq!(structure_to_name(&g,&options()).unwrap_or_else(|e|panic!("{n}: {e:?}")).name,n);
  let source=NameInput {name:n.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
  let p=name_to_structure(&source).unwrap_or_else(|e|panic!("{n}: {e:?}"));
  assert!(chemistry::same_benzene_core_representation(&p.graph,&g).unwrap());
  let analysis=analyze_name(&source,&Default::default()).unwrap();
  assert_eq!(analysis.supplied.designation,Some(english::general::NameDesignation::Preferred),"{n}");
  assert!(analysis.input_requirement.is_ok(),"{n}");
 }
}

#[test]
fn declared_external_terminal_budget_is_not_a_hidden_unsupported_ring_size() {
 for s in [format!("N#CC1{}1","C".repeat(254)),format!("NC(=O)C1{}1","C".repeat(253)),format!("O=C(O)C1{}1","C".repeat(253))] {
  let g=smiles::parse_smiles(&s).unwrap();
  assert_eq!(g.atoms.len(),257);
  assert!(matches!(structure_to_name(&g,&options()),Err(NamingFailure::ResourceLimit {limit:256,actual:257,..})));
 }
}

#[test]
fn rule_provenance_follows_actual_terminal_operations_and_nested_groups() {
 for (s,n,section) in [
  ("NC(=O)CC(C)C","3-methylbutanamide","P-66.1.1.1.1.1"),
  ("NC(=O)C(C)CC(N)=O","2-methylbutanediamide","P-66.1.1.1.1.1"),
  ("NC(=O)CC(C(N)=O)CC(N)=O","propane-1,2,3-tricarboxamide","P-66.1.1.1.1.2"),
  ("N#CCC(CC#N)CC#N","3-(cyanomethyl)pentanedinitrile","P-66.5.1.1.4"),
  ("N#CC1CCC(Cl)CC1","4-chlorocyclohexane-1-carbonitrile","P-66.5.2"),
  ("NC(=O)C1CCCCC1","cyclohexanecarboxamide","P-66.1.1.1.1.3"),
  ("N#CC(=O)C1CC1","cyclopropanecarbonyl cyanide","P-66.5.1.3.1"),
 ] {
  let g=smiles::parse_smiles(s).unwrap();
  let named=structure_to_name(&g,&options()).unwrap();
  assert_eq!(named.name,n);
  assert!(named.decisions.iter().any(|d|d.source_section.contains(section)),"{n}: {:?}",named.decisions);
  let parsed=name_to_structure(&NameInput {name:n.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();
  assert!(parsed.graph.is_isomorphic_to(&g).unwrap(),"{n}");
 }
}

#[test]
fn subordinate_cyano_source_cannot_supply_nitrile_oxide_qualification() {
 let bad="3-cyanopropanoic acid oxide";
 assert_eq!(english::general::qualified_public_name_designation(bad,NameKind::Preferred),None);
 assert!(name_to_structure(&NameInput {name:bad.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).is_err());
 let g=smiles::parse_smiles("OCCCC#[N+][O-]").unwrap();
 let parsed=name_to_structure(&NameInput {name:"4-hydroxybutanenitrile oxide".into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();
 assert!(parsed.graph.is_isomorphic_to(&g).unwrap());
}
