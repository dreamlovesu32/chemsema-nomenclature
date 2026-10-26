//! P-44/P-52/P-66.6.1: literal structures, actual suffix operation.
use chemsema_nomenclature::*;
use chemsema_nomenclature::english::plan::{plan_organic_graph,AldehydeSuffixOperation,GroupRole};
fn check(smiles:&str,name:&str,operation:AldehydeSuffixOperation,count:usize) {
 let graph=smiles::parse_smiles(smiles).unwrap();
 let plan=plan_organic_graph(&graph).unwrap_or_else(|e|panic!("{name}: {e:?}")).unwrap().structure.unwrap();
 assert_eq!(plan.graph(),&graph);assert_eq!(plan.aldehyde_suffix_operation(),Some(operation));
 assert_eq!(plan.groups().iter().filter(|a|a.role==GroupRole::PrincipalAldehyde).count(),count);
 let actual=structure_to_name(&graph,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap_or_else(|e|panic!("{name}: {e:?}"));
 assert_eq!(actual.name,name);
}
#[test]
fn two_actual_incorporated_aldehydes_beat_one_ring_suffix() {
 check("O=CC1CCCCC1C(C=O)C=O","2-(2-formylcyclohexyl)propanedial",AldehydeSuffixOperation::Incorporated,2);
 check("O=Cc1ccccc1C(C=O)C=O","2-(2-formylphenyl)propanedial",AldehydeSuffixOperation::Incorporated,2);
}
#[test]
fn external_cho_operation_keeps_three_suffixes_and_the_full_ring_child() {
 check("O=CCC(C=O)(C1CCCCC1)CC=O","2-cyclohexylpropane-1,2,3-tricarbaldehyde",AldehydeSuffixOperation::External,3);
 check("O=CCC(C=O)CC=O","propane-1,2,3-tricarbaldehyde",AldehydeSuffixOperation::External,3);
}
#[test]
fn ring_aldehyde_uses_generic_carbon_roots_in_the_common_plan() {
 check(&format!("O=CC1{}1","C".repeat(20)),"cyclohenicosanecarbaldehyde",AldehydeSuffixOperation::External,1);
}
#[test]
fn printed_equal_count_ring_choice_survives_operation_migration() {
 check("O=CCCCCCCC1CCCC1C=O","2-(7-oxoheptyl)cyclopentane-1-carbaldehyde",AldehydeSuffixOperation::External,1);
}

#[test]
fn direct_suffix_ast_matches_each_independent_target_before_pin_analysis() {
 for (smiles,name) in [
 ("O=CC1CCCCC1C(C=O)C=O".into(),"2-(2-formylcyclohexyl)propanedial"),
 ("O=Cc1ccccc1C(C=O)C=O".into(),"2-(2-formylphenyl)propanedial"),
 ("O=CCC(C=O)(C1CCCCC1)CC=O".into(),"2-cyclohexylpropane-1,2,3-tricarbaldehyde"),
 ("O=CCC(C=O)CC=O".into(),"propane-1,2,3-tricarbaldehyde"),
 (format!("O=CC1{}1","C".repeat(20)),"cyclohenicosanecarbaldehyde"),
 ] {
  let expected=smiles::parse_smiles(&smiles).unwrap();
  let input=NameInput {name:name.into(),kind:Some(NameKind::Preferred),language:NamingLanguage::English};
  let a=analyze_name(&input,&Default::default()).unwrap_or_else(|e|panic!("{name}: {e:?}"));
  assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&expected).unwrap(),"{name}");
  assert!(a.input_requirement.is_ok(),"{name}: {:?}",a.supplied);
 }
}
#[test]
fn printed_general_chain_alternative_keeps_the_real_ring_formyl_group() {
 let expected=smiles::parse_smiles("O=CCCCCCCC1CCCC1C=O").unwrap();
 let input=NameInput {name:"7-(2-formylcyclopentyl)heptanal".into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
 let a=analyze_name(&input,&Default::default()).unwrap();
 assert!(a.parsed.graph.is_isomorphic_to(&expected).unwrap());
 assert_eq!(a.supplied.designation,Some(english::general::NameDesignation::GeneralSystematic));assert!(a.input_requirement.is_err());
}

#[test]
fn exhaustive_external_suffixes_use_parent_capacity_and_keep_consonant_multiplier_a() {
 for (smiles,name) in [
  ("C(C=O)(C=O)(C=O)C=O".into(),"methanetetracarbaldehyde"),
  (format!("C1(C=O)(C=O){}1","C(C=O)(C=O)".repeat(20)),"cyclohenicosanedotetracontacarbaldehyde"),
 ] {
  let graph=smiles::parse_smiles(&smiles).unwrap();
  let input=NameInput {name:name.into(),kind:Some(NameKind::Preferred),language:NamingLanguage::English};
  assert_eq!(structure_to_name(&graph,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,name);
  assert!(name_to_structure(&input).unwrap_or_else(|e|panic!("{name}: {e:?}")).graph.is_isomorphic_to(&graph).unwrap());
 }
}
#[test]
fn written_positions_do_not_borrow_qualification_from_the_correct_carbonyl_graph() {
 for (name,smiles) in [
  ("propane-01,2,3-tricarbaldehyde","O=CCC(C=O)CC=O"),
  ("methane-1,1,1,1-tetracarbaldehyde","C(C=O)(C=O)(C=O)C=O"),
  ("methanecarbaldehyde","CC=O"),
 ] {
  let a=analyze_name(&NameInput {name:name.into(),kind:Some(NameKind::Preferred),language:NamingLanguage::English},&Default::default()).unwrap_or_else(|e|panic!("{name}: {e:?}"));
  assert!(a.parsed.graph.is_isomorphic_to(&smiles::parse_smiles(smiles).unwrap()).unwrap());
  assert_eq!(a.supplied.designation,None,"{name}");assert!(a.input_requirement.is_err());
 }
}
#[test]
fn storage_permutations_and_external_suffix_resources_keep_the_same_semantics() {
 let mut graph=smiles::parse_smiles("O=CCC(C=O)(C1CCCCC1)CC=O").unwrap();let name="2-cyclohexylpropane-1,2,3-tricarbaldehyde";
 let mut seed=91u64;
 for _ in 0..12 {
  for i in (1..graph.atoms.len()).rev(){seed=seed.wrapping_mul(6364136223846793005).wrapping_add(1);graph.atoms.swap(i,seed as usize%(i+1));}
  graph.bonds.reverse();graph.components[0].atoms.reverse();
  assert_eq!(structure_to_name(&graph,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,name);
 }
 let source=NameInput {name:"cyclohexapentacontadictanecarbaldehyde".into(),kind:None,language:NamingLanguage::English};
 assert!(matches!(name_to_structure(&source),Err(NamingFailure::ResourceLimit {..})));
}

#[test]
fn existing_incorporated_imino_and_heterocyclic_aldehydes_keep_their_owners() {
 // P-66.6.1/P-66.6.4/P-62.3: no external-suffix comparison is needed
 // for this carbon tree; the separate heteroring family is not a carbon tree.
 for (smiles,name) in [("O=CC(=N)C","2-iminopropanal"),("O=Cc1oc(CO)cc1Br","3-bromo-5-(hydroxymethyl)furan-2-carbaldehyde")] {
  let expected=smiles::parse_smiles(smiles).unwrap();
  assert_eq!(structure_to_name(&expected,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,name);
  let source=NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
  assert!(chemistry::same_benzene_core_representation(&name_to_structure(&source).unwrap().graph,&expected).unwrap());
 }
}
