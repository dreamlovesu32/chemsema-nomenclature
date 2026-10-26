//! P-62.2.3/P-57.1.2/.5/P-66.1.1.3.1.1: actual cyclic R groups on N.
use chemsema_nomenclature::*;
fn input(name:&str)->NameInput {NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}}
fn check(smiles:&str,name:&str) {
 let graph=smiles::parse_smiles(smiles).unwrap();
 let output=structure_to_name(&graph,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap_or_else(|e|panic!("{name}: {e:?}"));
 assert_eq!(output.name,name);
 let parsed=name_to_structure(&input(name)).unwrap_or_else(|e|panic!("{name}: {e:?}"));
 assert!(chemistry::same_benzene_core_representation(&parsed.graph,&graph).unwrap(),"{name}");
}
#[test]
fn cyclic_r_groups_compose_with_senior_alcohol_and_acid_in_both_directions() {
 for (s,n) in [
  ("OCCNC1CC1","2-(cyclopropylamino)ethan-1-ol"),
  ("OCCN(C)C1CC1","2-[cyclopropyl(methyl)amino]ethan-1-ol"),
  ("OCCNC1CCC(Cl)CC1","2-[(4-chlorocyclohexyl)amino]ethan-1-ol"),
  ("O=C(O)CCNC1CC1","3-(cyclopropylamino)propanoic acid"),
 ] {check(s,n);}
}
#[test]
fn retained_benzyl_is_simple_inside_an_amino_prefix() {
 check("OCCNCc1ccccc1","2-(benzylamino)ethan-1-ol");
}
#[test]
fn the_same_complete_ring_ast_attaches_to_actual_amide_nitrogen() {
 check("CC(=O)NC1CC1","N-cyclopropylacetamide");
 check("O=C(NC1CC1)c1ccccc1","N-cyclopropylbenzamide");
}
#[test]
fn n_group_words_and_assembly_do_not_have_a_separate_c20_limit() {
 check(&format!("OCCN{}","C".repeat(21)),"2-(henicosylamino)ethan-1-ol");
 check(&format!("OCCNC1{}1","C".repeat(20)),"2-(cyclohenicosylamino)ethan-1-ol");
}
#[test]
fn general_n_parent_source_keeps_every_ring_atom_without_claiming_pin() {
 let graph=smiles::parse_smiles("CNC1CC1").unwrap();
 let a=analyze_name(&input("cyclopropyl(methyl)azane"),&Default::default()).unwrap();
 assert!(a.parsed.graph.is_isomorphic_to(&graph).unwrap());
 assert_eq!(a.supplied.designation,Some(english::general::NameDesignation::GeneralSystematic));
 assert!(a.input_requirement.is_err());
 assert!(name_to_structure(&NameInput {kind:Some(NameKind::Systematic),..input("cyclopropyl(methyl)azane")}).is_ok());
}

#[test]
fn source_ring_locants_and_general_cycloalkanyl_word_keep_their_own_properties() {
 let graph=smiles::parse_smiles("OCCNC1CCC(Cl)CC1").unwrap();
 for name in ["2-[(04-chlorocyclohexyl)amino]ethan-1-ol","2-((4-chlorocyclohexyl)amino)ethan-1-ol"] {
  let a=analyze_name(&input(name),&Default::default()).unwrap_or_else(|e|panic!("{name}: {e:?}"));
  assert!(a.parsed.graph.is_isomorphic_to(&graph).unwrap());
  assert_eq!(a.supplied.designation,None,"{name}");assert!(a.input_requirement.is_err());
 }
 let name="2-(cyclopropanylamino)ethan-1-ol";
 let a=analyze_name(&input(name),&Default::default()).unwrap();
 assert!(a.parsed.graph.is_isomorphic_to(&smiles::parse_smiles("OCCNC1CC1").unwrap()).unwrap());
 assert_eq!(a.supplied.designation,Some(english::general::NameDesignation::GeneralSystematic));assert!(a.input_requirement.is_err());
}
#[test]
fn cyclic_n_children_keep_actual_connectivity_under_storage_permutations_and_v2() {
 let graph=smiles::parse_smiles("OCCNC1CCC(Cl)CC1").unwrap();let name="2-[(4-chlorocyclohexyl)amino]ethan-1-ol";
 let mut seed=73u64;
 for _ in 0..12 {
  let mut permuted=graph.clone();
  for i in (1..permuted.atoms.len()).rev() {seed=seed.wrapping_mul(6364136223846793005).wrapping_add(1);permuted.atoms.swap(i,(seed as usize)%(i+1));}
  permuted.bonds.reverse();permuted.components[0].atoms.reverse();
  assert_eq!(structure_to_name(&permuted,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,name);
 }
 let parsed=name_to_structure_v2(&input(name)).unwrap();
 assert!(parsed.graph.is_isomorphic_to(&ChemicalGraphV2::from_v1(&graph)).unwrap());
}

#[test]
fn expanded_decorated_phenylamino_is_not_silently_labelled_pin() {
 // P-62.2.1.1.1/.3: full substituted-anilino construction remains open;
 // preserve interpreted structure, never publish its expansion as preferred.
 let graph=smiles::parse_smiles("OCCNc1ccc(Cl)cc1").unwrap();
 assert!(matches!(structure_to_name(&graph,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}),Err(NamingFailure::Unresolved {..})));
 let a=analyze_name(&input("2-[(4-chlorophenyl)amino]ethan-1-ol"),&Default::default()).unwrap();
 assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&graph).unwrap());
 assert!(!matches!(a.supplied.designation,Some(english::general::NameDesignation::Preferred|english::general::NameDesignation::RetainedPreferred)));
}
