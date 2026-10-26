//! P-65.6.3.1.1/.3.1: independently specified complete ester sides.
use chemsema_nomenclature::*;
fn options()->NamingOptions {NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}}
fn input(name:&str)->NameInput {NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}}
fn check(s:&str,name:&str) {
 let g=smiles::parse_smiles(s).unwrap();
 let plan=english::plan::plan_organic_graph(&g).unwrap().unwrap_or_else(||panic!("no mapped plan: {name}")).structure.unwrap();
 assert_eq!(plan.graph(),&g);
 assert_eq!(plan.render().unwrap().name,name);
 assert_eq!(structure_to_name(&g,&options()).unwrap().name,name);
 let source=english::organic_parser::parse_organic_name(name).unwrap().unwrap_or_else(||panic!("no direct AST: {name}"));
 assert!(source.graph.is_isomorphic_to(&g).unwrap(),"direct {name}");
 let p=name_to_structure(&input(name)).unwrap_or_else(|e|panic!("{name}: {e:?}"));
 assert!(p.graph.is_isomorphic_to(&g).unwrap(),"public {name}");
}
#[test]
fn actual_ring_alcohol_and_phenol_components_share_the_ester_organyl_plan() {
 for (s,n) in [
  ("CC(=O)Oc1ccccc1","phenyl acetate"),
  ("O=C(OC1CCCCC1)c1ccc(Cl)cc1","cyclohexyl 4-chlorobenzoate"),
  ("CC(=O)OC1CCC(Cl)CC1","4-chlorocyclohexyl acetate"),
  ("CC(=O)Oc1ccc(Br)cc1","4-bromophenyl acetate"),
  ("CC(=O)OC1CC1","cyclopropyl acetate"),
 ] {check(s,n);}
}
#[test]
fn the_same_ring_child_composes_with_functional_replacement_and_partial_esters() {
 check("CC(=S)Oc1ccccc1","O-phenyl ethanethioate");
 check("CC(=O)SC1CCCCC1","S-cyclohexyl ethanethioate");
 // P-65.6.3.2.3: the senior acid keeps a real ester as mapped
 // oxo and cyclic-organyloxy prefixes on its incorporated carbonyl carbon.
 check("O=C(O)CCCCC(=O)OC1CC1","6-(cyclopropyloxy)-6-oxohexanoic acid");
}
#[test]
fn raw_child_locants_and_general_ring_word_cannot_borrow_preferred_qualification() {
 let g=smiles::parse_smiles("CC(=O)OC1CCC(Cl)CC1").unwrap();
 let a=analyze_name(&input("04-chlorocyclohexyl acetate"),&Default::default()).unwrap();
 assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
 assert_eq!(a.supplied.designation,None);assert!(a.input_requirement.is_err());
 let a=analyze_name(&input("cyclohexanyl acetate"),&Default::default()).unwrap();
 assert!(a.parsed.graph.is_isomorphic_to(&smiles::parse_smiles("CC(=O)OC1CCCCC1").unwrap()).unwrap());
 assert_eq!(a.supplied.designation,Some(english::general::NameDesignation::GeneralSystematic));
 assert!(a.input_requirement.is_err());
}
#[test]
fn independently_numbered_ester_sides_survive_arbitrary_storage_and_v2() {
 let g=smiles::parse_smiles("O=C(OC1CCC(Cl)CC1)c1ccc(Br)cc1").unwrap();
 let name="4-chlorocyclohexyl 4-bromobenzoate";let mut seed=541u64;
 for _ in 0..12 {
  let mut p=g.clone();
  for i in (1..p.atoms.len()).rev() {seed=seed.wrapping_mul(6364136223846793005).wrapping_add(1);p.atoms.swap(i,(seed as usize)%(i+1));}
  p.bonds.reverse();p.components[0].atoms.rotate_left(3);
  assert_eq!(structure_to_name(&p,&options()).unwrap().name,name);
 }
 assert!(name_to_structure_v2(&input(name)).unwrap().graph.is_isomorphic_to(&ChemicalGraphV2::from_v1(&g)).unwrap());
}
#[test]
fn cyclic_organyl_vocabulary_uses_the_common_numerical_stem() {
 check(&format!("CC(=O)OC1{}1","C".repeat(20)),"cyclohenicosyl acetate");
}
