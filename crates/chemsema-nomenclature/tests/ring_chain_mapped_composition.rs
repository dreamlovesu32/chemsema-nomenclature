//! P-44.1/P-52.2.8/P-29/P-57: independent ring/chain competition targets.
use chemsema_nomenclature::*;
fn cases()->Vec<(&'static str,&'static str)> {vec![
 ("Oc1ccccc1CO","2-(hydroxymethyl)phenol"),
 ("OC1CCCCC1CO","2-(hydroxymethyl)cyclohexan-1-ol"),
 ("Oc1ccccc1C(CO)CO","2-(2-hydroxyphenyl)propane-1,3-diol"),
 ("OC1CCCCC1C(CO)CO","2-(2-hydroxycyclohexyl)propane-1,3-diol"),
 ("Nc1ccccc1CN","2-(aminomethyl)aniline"),
 ("NC1CCCCC1CN","2-(aminomethyl)cyclohexan-1-amine"),
 ("Nc1ccccc1C(CN)CN","2-(2-aminophenyl)propane-1,3-diamine"),
 ("OC(CO)c1ccc(Cl)cc1","1-(4-chlorophenyl)ethane-1,2-diol"),
 ("OCC1CCCCC1","cyclohexylmethanol"),
 ("OCCC1CCCCC1","2-cyclohexylethan-1-ol"),
 ("OCCc1ccccc1","2-phenylethan-1-ol"),
 ("O=C1CCCCC1CC(C)=O","2-(2-oxopropyl)cyclohexan-1-one"),
 ("O=C1CCCCC1C(CC(C)=O)CC(C)=O","4-(2-oxocyclohexyl)heptane-2,6-dione"),
 ("Oc1ccc(CO)cc1O","4-(hydroxymethyl)benzene-1,2-diol"),
]}
fn input(n:&str)->NameInput {NameInput {name:n.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}}
#[test]
fn count_before_ring_before_length_keeps_all_atoms() {
 for (s,n) in cases() {let g=smiles::parse_smiles(s).unwrap();
  let p=structure_to_name(&g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap_or_else(|e|panic!("{n}: {e:?}"));
  assert_eq!(p.name,n,"{s}");
 }
}
#[test]
fn source_constructs_independent_target_before_preferred_map_analysis() {
 for (s,n) in cases() {let g=smiles::parse_smiles(s).unwrap();
  let a=analyze_name(&input(n),&Default::default()).unwrap_or_else(|e|panic!("{n}: {e:?}"));
  assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap(),"{n}");
  assert!(a.input_requirement.is_ok(),"{n}: {:?}",a.supplied);
 }
}

#[test]
fn arbitrary_atom_storage_and_ids_preserve_actual_ring_walk_and_parent_choice() {
 for (s,n) in cases() {
  let source=smiles::parse_smiles(s).unwrap();
  for seed in 1..=8usize {
   let mut g=source.clone();
   let names=g.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("v{}",(i*37+seed*11)%1009))).collect::<std::collections::HashMap<_,_>>();
   for a in &mut g.atoms {a.id=names[&a.id].clone();}
   for b in &mut g.bonds {for a in &mut b.atoms {*a=names[a].clone();}b.atoms.reverse();}
   for c in &mut g.components {for a in &mut c.atoms {*a=names[a].clone();}}
   let mut k=seed as u64;
   for i in (1..g.atoms.len()).rev() {k=k.wrapping_mul(6364136223846793005).wrapping_add(1);g.atoms.swap(i,(k%(i+1) as u64) as usize);}
   g.bonds.reverse();
   assert!(g.is_isomorphic_to(&source).unwrap());
   assert_eq!(structure_to_name(&g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,n,"{s} seed{seed}");
  }
 }
}

#[test]
fn aromatic_and_kekule_ring_children_and_mothers_have_the_same_choice() {
 for (s,n) in [
  ("OC1=CC=CC=C1CO","2-(hydroxymethyl)phenol"),
  ("OC1=CC=CC=C1C(CO)CO","2-(2-hydroxyphenyl)propane-1,3-diol"),
  ("OC1=CC=C(CO)C=C1O","4-(hydroxymethyl)benzene-1,2-diol"),
  ("OC(CO)C1=CC=C(Cl)C=C1","1-(4-chlorophenyl)ethane-1,2-diol"),
 ] {
  let g=smiles::parse_smiles(s).unwrap();
  assert_eq!(structure_to_name(&g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,n);
 }
}

#[test]
fn child_numbering_enclosure_and_raw_source_qualify_independently_from_graph() {
 for (n,s) in [
  ("2-(6-hydroxyphenyl)propane-1,3-diol","Oc1ccccc1C(CO)CO"),
  ("2-(02-hydroxyphenyl)propane-1,3-diol","Oc1ccccc1C(CO)CO"),
  ("2-[2-hydroxyphenyl]propane-1,3-diol","Oc1ccccc1C(CO)CO"),
  ("2-(2-hydroxycyclohexyl)propane-3,1-diol","OC1CCCCC1C(CO)CO"),
  ("2-(aminomethyl)cyclohexan-01-amine","NC1CCCCC1CN"),
 ] {
  let a=analyze_name(&input(n),&Default::default()).unwrap_or_else(|e|panic!("{n}: {e:?}"));
  assert!(a.parsed.graph.is_isomorphic_to(&smiles::parse_smiles(s).unwrap()).unwrap(),"{n}");
  assert_eq!(a.supplied.designation,None,"{n}");assert!(a.input_requirement.is_err());
 }
}

#[test]
fn a_legal_chain_alternative_remains_general_when_the_equal_count_ring_is_preferred() {
 for (n,s) in [
  ("2-(2-hydroxyphenyl)ethan-1-ol","Oc1ccccc1CCO"),
  ("2-(2-aminophenyl)ethan-1-amine","Nc1ccccc1CCN"),
  ("1-(2-oxocyclohexyl)propan-2-one","O=C1CCCCC1CC(C)=O"),
 ] {
  let g=smiles::parse_smiles(s).unwrap();
  let a=analyze_name(&input(n),&Default::default()).unwrap_or_else(|e|panic!("{n}: {e:?}"));
  assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap(),"{n}");
  assert_eq!(a.supplied.designation,Some(english::general::NameDesignation::GeneralSystematic),"{n}");
  assert!(a.input_requirement.is_err());
  assert!(name_to_structure(&NameInput {kind:Some(NameKind::Systematic),..input(n)}).unwrap().graph.is_isomorphic_to(&g).unwrap());
 }
}

#[test]
fn simple_alicyclic_alcohol_class_has_a_real_general_graph_and_phenol_keeps_its_name() {
 let g=smiles::parse_smiles("OC1CCCCC1").unwrap();
 let general=structure_to_name(&g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Systematic}).unwrap();
 assert_eq!(general.name,"cyclohexyl alcohol");
 assert!(name_to_structure(&NameInput{kind:Some(NameKind::Systematic),..input("cyclohexyl alcohol")}).unwrap().graph.is_isomorphic_to(&g).unwrap());
 assert!(name_to_structure(&input("cyclohexyl alcohol")).is_err());
 for s in ["Oc1ccccc1","OC1=CC=CC=C1"] {
  assert_eq!(structure_to_name(&smiles::parse_smiles(s).unwrap(),&NamingOptions {language:NamingLanguage::English,kind:NameKind::Systematic}).unwrap().name,"phenol");
 }
}

#[test]
fn the_same_ring_vocabulary_and_explicit_budget_reach_oxygen_and_nitrogen_consumers() {
 for (s,n) in [
  (format!("OC1{}1","C".repeat(20)),"cyclohenicosanol"),
  (format!("NC1{}1","C".repeat(20)),"cyclohenicosanamine"),
  (format!("O=C1{}1","C".repeat(20)),"cyclohenicosanone"),
 ] {
  let g=smiles::parse_smiles(&s).unwrap();
  assert_eq!(structure_to_name(&g,&NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,n);
  assert!(name_to_structure(&input(n)).unwrap().graph.is_isomorphic_to(&g).unwrap(),"{n}");
 }
 let g=smiles::parse_smiles(&format!("OC1{}1","C".repeat(255))).unwrap();
 assert!(matches!(structure_to_name(&g,&NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred}),Err(NamingFailure::ResourceLimit{..})));
}

#[test]
fn general_ring_chain_permission_cannot_borrow_a_more_senior_suffix_or_omit_a_site() {
 for (n,s) in [
  ("1-hydroxy-2-(2-hydroxyphenyl)ethan-1-amine","NC(O)Cc1ccccc1O"),
  ("2-hydroxy-2-(2,3-dihydroxyphenyl)ethan-1-ol","OCC(O)c1cccc(O)c1O"),
 ] {
  let a=analyze_name(&input(n),&Default::default()).unwrap_or_else(|e|panic!("{n}: {e:?}"));
  assert!(a.parsed.graph.is_isomorphic_to(&smiles::parse_smiles(s).unwrap()).unwrap(),"{n}");
  assert_eq!(a.supplied.designation,None,"{n}");
  assert!(name_to_structure(&NameInput{kind:Some(NameKind::Systematic),..input(n)}).is_err());
 }
}

#[test]
fn retained_benzyl_is_selected_from_the_actual_child_and_its_expansion_is_general() {
 let s="OCC(Cc1ccccc1)CO";let g=smiles::parse_smiles(s).unwrap();
 let n="2-benzylpropane-1,3-diol";
 assert_eq!(structure_to_name(&g,&NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,n);
 assert!(name_to_structure(&input(n)).unwrap().graph.is_isomorphic_to(&g).unwrap());
 let a=analyze_name(&input("2-(phenylmethyl)propane-1,3-diol"),&Default::default()).unwrap();
 assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
 assert_eq!(a.supplied.designation,Some(english::general::NameDesignation::GeneralSystematic));
 assert!(a.input_requirement.is_err());
}

#[test]
fn complete_uniform_ring_substitution_uses_actual_ring_hydrogen_capacity() {
 for (s,n) in [
  ("OCC(c1c(F)c(F)c(F)c(F)c1F)CO","2-(pentafluorophenyl)propane-1,3-diol"),
  ("OCC(C1(F)C(F)(F)C1(F)F)CO","2-(pentafluorocyclopropyl)propane-1,3-diol"),
 ] {
  let g=smiles::parse_smiles(s).unwrap();
  let a=analyze_name(&input(n),&Default::default()).unwrap_or_else(|e|panic!("{n}: {e:?}"));
  assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());assert!(a.input_requirement.is_ok(),"{n}: {:?}",a.supplied);
  assert_eq!(structure_to_name(&g,&NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,n);
 }
}

#[test]
fn complete_cyclic_children_compose_through_real_oxygen_and_sulfur_carriers() {
 for (s,n) in [
  ("N#CCSC1CC1","(cyclopropylsulfanyl)acetonitrile"),
  ("N#CCOC1CC1","(cyclopropyloxy)acetonitrile"),
  ("N#CCOc1ccccc1","phenoxyacetonitrile"),
  ("N#CCOCc1ccccc1","(benzyloxy)acetonitrile"),
  ("OCCSC1CC1","2-(cyclopropylsulfanyl)ethan-1-ol"),
  ("OCCOc1ccc(Cl)cc1","2-(4-chlorophenoxy)ethan-1-ol"),
 ] {
  let g=smiles::parse_smiles(s).unwrap();
  assert_eq!(structure_to_name(&g,&NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap_or_else(|e|panic!("{n}: {e:?}")).name,n);
  assert!(name_to_structure(&input(n)).unwrap_or_else(|e|panic!("{n}: {e:?}")).graph.is_isomorphic_to(&g).unwrap(),"{n}");
 }
}

#[test]
fn a_retained_benzylidene_keeps_its_real_double_attachment_beside_principal_hydroxy() {
 let g=smiles::parse_smiles("OCC(=Cc1ccccc1)CO").unwrap();let n="2-benzylidenepropane-1,3-diol";
 assert_eq!(structure_to_name(&g,&NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,n);
 assert!(name_to_structure(&input(n)).unwrap().graph.is_isomorphic_to(&g).unwrap());
}

#[test]
fn uniform_omission_and_sole_parent_locant_keep_their_own_source_properties() {
 for (n,s) in [
  ("2-(2,3,4,5,6-pentafluorophenyl)propane-1,3-diol","OCC(c1c(F)c(F)c(F)c(F)c1F)CO"),
  ("2-(1,2,2,3,3-pentafluorocyclopropyl)propane-1,3-diol","OCC(C1(F)C(F)(F)C1(F)F)CO"),
 ] {
  let a=analyze_name(&input(n),&Default::default()).unwrap();
  assert!(a.parsed.graph.is_isomorphic_to(&smiles::parse_smiles(s).unwrap()).unwrap());
  assert_eq!(a.supplied.designation,None,"{n}");assert!(a.input_requirement.is_err());
 }
 let n="2-(cyclopropylsulfanyl)acetonitrile";
 let a=analyze_name(&input(n),&Default::default()).unwrap();
 assert!(a.parsed.graph.is_isomorphic_to(&smiles::parse_smiles("N#CCSC1CC1").unwrap()).unwrap());
 assert_eq!(a.supplied.designation,Some(english::general::NameDesignation::GeneralSystematic));assert!(a.input_requirement.is_err());
}

#[test]
fn uniform_replacement_refers_to_original_parent_sites_not_introduced_child_hydrogens() {
 for (smiles,name) in [
    ("OCC(c1c(N)c(N)c(N)c(N)c1N)CO","2-(pentaaminophenyl)propane-1,3-diol"),
    ("OCC(c1c(C)c(C)c(C)c(C)c1C)CO","2-(pentamethylphenyl)propane-1,3-diol"),
 ] {
  let g=smiles::parse_smiles(smiles).unwrap();
  assert_eq!(structure_to_name(&g,&NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,name);
  let a=analyze_name(&input(name),&Default::default()).unwrap();
  assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());assert!(a.input_requirement.is_ok());
 }
}

#[test]
fn bare_carbon_rings_are_not_rejected_by_the_old_aromatic_hydrocarbon_slice() {
 for (s,n) in [
  ("CCCCCCCc1ccccc1".into(),"heptylbenzene"),
  ("C=CC1CCCCC1".into(),"ethenylcyclohexane"),
  (format!("{}c1ccccc1{}","C".repeat(13),"C".repeat(13)),"1,2-di(tridecyl)benzene"),
  ("Cc1ccccc1".into(),"toluene"),
  ("Cc1ccccc1C".into(),"1,2-xylene"),
  ("Cc1cc(C)cc(C)c1".into(),"1,3,5-trimethylbenzene"),
  ("Clc1ccc(C)cc1".into(),"1-chloro-4-methylbenzene"),
  ("ClCc1ccccc1".into(),"(chloromethyl)benzene"),
 ] {
  let g=smiles::parse_smiles(&s).unwrap();
  assert_eq!(structure_to_name(&g,&NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap_or_else(|e|panic!("{n}: {e:?}")).name,n);
 }
}

#[test]
fn bare_ring_sources_and_a_general_chain_use_real_structures_and_retained_parent_policy() {
 for (s,n) in [
  ("CCCCCCCc1ccccc1".into(),"heptylbenzene"),
  ("C=CC1CCCCC1".into(),"ethenylcyclohexane"),
  (format!("{}c1ccccc1{}","C".repeat(13),"C".repeat(13)),"1,2-di(tridecyl)benzene"),
  ("Cc1ccccc1".into(),"toluene"),
  ("Cc1ccccc1C".into(),"1,2-xylene"),
  ("Cc1cc(C)cc(C)c1".into(),"1,3,5-trimethylbenzene"),
  ("Clc1ccc(C)cc1".into(),"1-chloro-4-methylbenzene"),
  ("ClCc1ccccc1".into(),"(chloromethyl)benzene"),
 ] {
  let g=smiles::parse_smiles(&s).unwrap();let p=name_to_structure(&input(n)).unwrap_or_else(|e|panic!("{n}: {e:?}"));
  assert!(chemistry::same_benzene_core_representation(&p.graph,&g).unwrap(),"{n}");
 }
 for (s,n) in [("CCCCCCCc1ccccc1","1-phenylheptane"),("Cc1ccccc1","methylbenzene"),("Cc1ccccc1C","1,2-dimethylbenzene")] {
  let a=analyze_name(&input(n),&Default::default()).unwrap_or_else(|e|panic!("{n}: {e:?}"));
  assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&smiles::parse_smiles(s).unwrap()).unwrap());
  assert_eq!(a.supplied.designation,Some(english::general::NameDesignation::GeneralSystematic),"{n}");assert!(a.input_requirement.is_err());
  assert!(name_to_structure(&NameInput{kind:Some(NameKind::Systematic),..input(n)}).is_ok());
 }
 for n in ["1-heptylbenzene","1-(chloromethyl)benzene","7-phenylheptane"] {
  let a=analyze_name(&input(n),&Default::default()).unwrap_or_else(|e|panic!("{n}: {e:?}"));
  assert_eq!(a.supplied.designation,None,"{n}");assert!(a.input_requirement.is_err());
 }
}

#[test]
fn general_carbon_chain_may_emphasize_unsaturation_without_changing_ring_preference() {
 for (s,n) in [("C=CC1CCCCC1","cyclohexylethene"),("C=CCCCCCc1ccccc1","7-phenylhept-1-ene")] {
  let g=smiles::parse_smiles(s).unwrap();
  let a=analyze_name(&input(n),&Default::default()).unwrap_or_else(|e|panic!("{n}: {e:?}"));
  assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&g).unwrap(),"{n}");
  assert_eq!(a.supplied.designation,Some(english::general::NameDesignation::GeneralSystematic),"{n}");assert!(a.input_requirement.is_err());
  assert!(name_to_structure(&NameInput{kind:Some(NameKind::Systematic),..input(n)}).is_ok());
 }
}

#[test]
fn uniform_bare_ring_modification_omits_parent_locants_and_preserves_the_full_graph() {
 for (s,n,bad) in [
  ("Clc1c(Cl)c(Cl)c(Cl)c(Cl)c1Cl","hexachlorobenzene","1,2,3,4,5,6-hexachlorobenzene"),
  ("Cc1c(C)c(C)c(C)c(C)c1C","hexamethylbenzene","1,2,3,4,5,6-hexamethylbenzene"),
 ] {
  let g=smiles::parse_smiles(s).unwrap();
  assert_eq!(structure_to_name(&g,&NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,n);
  assert!(name_to_structure(&input(n)).unwrap().graph.is_isomorphic_to(&g).unwrap());
  let a=analyze_name(&input(bad),&Default::default()).unwrap();
  assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());assert_eq!(a.supplied.designation,None);assert!(a.input_requirement.is_err());
 }
}
