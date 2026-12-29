//! P-66.1.1.3.1/P-14.4: literal targets independent of either name direction.
use chemsema_nomenclature::*;
use english::general::{NameDesignation,compare_typed_locant_sets};
use english::fundamentals::Locant;
fn opts()->NamingOptions{NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred}}
fn input(n:&str)->NameInput{NameInput{name:n.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}}
fn pair(s:&str,n:&str,sites:usize){
 let g=smiles::parse_smiles(s).unwrap();
 let p=english::amide_plan::plan_substituted_amide(&g).unwrap_or_else(|e|panic!("{n}: {e:?}")).unwrap_or_else(||panic!("missing actual amide plan: {n}"));
 assert_eq!(p.graph(),&g);assert_eq!(p.nitrogen_locants().len(),sites);
 assert_eq!(p.render().unwrap().name,n);
 assert_eq!(structure_to_name(&g,&opts()).unwrap().name,n);
 let direct=english::organic_parser::parse_organic_name(n).unwrap_or_else(|e|panic!("direct {n}: {e:?}")).unwrap();
 assert!(chemistry::same_benzene_core_representation(&direct.graph,&g).unwrap(),"{n}");
 assert!(!direct.ast.unqualified_syntax,"{n}: {:?}",direct.ast);
 let source=analyze_name(&input(n),&Default::default()).unwrap();
 assert_eq!(source.supplied.designation,Some(NameDesignation::Preferred),"{n}");assert!(source.input_requirement.is_ok(),"{n}");
 assert!(chemistry::same_benzene_core_representation(&name_to_structure(&input(n)).unwrap().graph,&g).unwrap());
}
#[test]
fn independent_diamide_n_sites_share_counted_prefix_and_carbon_parent_operations(){
 for (s,n) in [
  ("CNC(=O)CCC(N)=O","N¹-methylbutanediamide"),
  ("CNC(=O)CCCC(=O)NC","N¹,N⁵-dimethylpentanediamide"),
  ("CNC(=O)C(N)CC(=O)NC","2-amino-N¹,N⁴-dimethylbutanediamide"),
  ("CNC(=O)CC(Cl)C(N)=O","3-chloro-N¹-methylbutanediamide"),
  ("N#CCCNC(=O)CCC(=O)NC","N¹-(2-cyanoethyl)-N⁴-methylbutanediamide"),
  ("CNC(=O)C1CCC(C(=O)NCC)CC1","N¹-ethyl-N⁴-methylcyclohexane-1,4-dicarboxamide"),
  ("CNC(=O)c1ccc(C(=O)NCC)cc1","N¹-ethyl-N⁴-methylbenzene-1,4-dicarboxamide"),
  ("CNC(=O)C1CCC(C)CC1C(=O)NC","N¹,N²,4-trimethylcyclohexane-1,2-dicarboxamide"),
 ] {pair(s,n,2);}
}
#[test]
fn multi_digit_n_indices_and_carbon_parent_are_not_cut_at_c20(){
 pair(&format!("CNC(=O){}C(=O)NC","C".repeat(19)),"N¹,N²¹-dimethylhenicosanediamide",2);
}
#[test]
fn printed_geminal_examples_have_distinct_actual_n_child_allocations(){
 // Frozen PDF641: the first unprimed N¹ bears TWO methyls, not ethyl+methyl.
 // The second has two equally substituted N atoms; ethyl receives unprimed N¹.
 for (s,n) in [
  ("CNC(=O)CCC(C(=O)N(C)C)C(=O)NCC","N′¹-ethyl-N¹,N¹,N³-trimethylpropane-1,1,3-tricarboxamide"),
  ("CNC(=O)CCC(C(=O)NC)C(=O)NCC","N¹-ethyl-N′¹,N³-dimethylpropane-1,1,3-tricarboxamide"),
  ("CNC(=O)CCC(C(=O)N(C)CC)C(=O)NC","N¹-ethyl-N¹,N′¹,N³-trimethylpropane-1,1,3-tricarboxamide"),
 ] {pair(s,n,3);}
}
#[test]
fn indexed_letter_locants_are_numeric_then_primed_and_roundtrip_the_same_words(){
 let locants=["N¹","N′¹","N²","N³","N¹²"].map(|s|Locant::Composite(s.into()));
 for adjacent in locants.windows(2){assert!(compare_typed_locant_sets(&adjacent[..1],&adjacent[1..]).unwrap().is_lt());}
 for l in &locants{let word=l.render().unwrap().plain_text();assert_eq!(Locant::parse(&word,english::orthography::TextStyle::Roman).unwrap(),*l);}
}
#[test]
fn nonpreferred_source_n_sites_preserve_connectivity_without_borrowing_pin(){
 for (s,n) in [
  ("CNC(=O)CCC(N)=O","N⁴-methylbutanediamide"),
  ("CNC(=O)CCC(N)=O","N1-methylbutanediamide"),
  ("CNC(=O)CC(Cl)C(N)=O","2-chloro-N⁴-methylbutanediamide"),
  ("CNC(=O)CCC(C(=O)NC)C(=O)NCC","N¹-ethyl-N¹′,N³-dimethylpropane-1,1,3-tricarboxamide"),
 ] {
  let a=analyze_name(&input(n),&Default::default()).unwrap_or_else(|e|panic!("{n}: {e:?}"));
  assert!(a.parsed.graph.is_isomorphic_to(&smiles::parse_smiles(s).unwrap()).unwrap(),"{n}");
  assert_eq!(a.supplied.designation,None,"{n}");assert!(a.input_requirement.is_err());
  assert!(name_to_structure(&input(n)).is_err());
 }
}
#[test]
fn n_site_assignment_is_invariant_under_storage_ids_and_v2(){
 let g=smiles::parse_smiles("CNC(=O)CCC(C(=O)N(C)C)C(=O)NCC").unwrap();
 let n="N′¹-ethyl-N¹,N¹,N³-trimethylpropane-1,1,3-tricarboxamide";
 let mut seed=7531u64;
 for _ in 0..12{
  let mut p=g.clone();for i in (1..p.atoms.len()).rev(){seed=seed.wrapping_mul(6364136223846793005).wrapping_add(1);p.atoms.swap(i,seed as usize%(i+1));}
  let ids=p.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("nsite-{}",i*17))).collect::<std::collections::BTreeMap<_,_>>();
  for a in &mut p.atoms{a.id=ids[&a.id].clone();}for b in &mut p.bonds{b.atoms=b.atoms.clone().map(|a|ids[&a].clone());b.atoms.swap(0,1);}p.bonds.reverse();
  for c in &mut p.components{c.atoms=c.atoms.iter().rev().map(|a|ids[a].clone()).collect();}
  p.assumptions.push(graph::GraphAssumptionV1{code:"source-name".into(),detail:Some("methane".into())});
  assert_eq!(structure_to_name(&p,&opts()).unwrap().name,n);
 }
 let v2=ChemicalGraphV2::from_v1(&g);assert_eq!(EnglishIupac2013GraphV2Engine.name_graph_v2(&v2,&opts()).unwrap().name,n);
 assert!(name_to_structure_v2(&input(n)).unwrap().graph.is_isomorphic_to(&v2).unwrap());
}
#[test]
fn shared_nitrogen_and_reconnected_children_are_not_split_into_amide_sites(){
 for s in ["O=C1N(C)C(=O)CC1","O=C1NCCNC(=O)CC1"]{
  assert!(english::amide_plan::plan_substituted_amide(&smiles::parse_smiles(s).unwrap()).unwrap().is_none());
 }
 for n in ["N²-methylbutanediamide","N′¹-methylbutanediamide","N¹,N¹,N¹-trimethylbutanediamide"] {
  assert!(english::organic_parser::parse_organic_name(n).is_err(),"{n}");
 }
}
#[test]
fn indexed_amide_tokens_do_not_preempt_existing_polyamine_source_ownership(){
 let g=smiles::parse_smiles("CCNCCCNC").unwrap();
 let n="N1-ethyl-N3-methylpropane-1,3-diamine";
 let parsed=english::organic_parser::parse_organic_name(n).unwrap().unwrap();
 assert!(matches!(parsed.principal_group,Some(english::organic_parser::OrganicPrincipalGroupAtoms::Polyamine {sites}) if sites.len()==2));
 assert!(parsed.graph.is_isomorphic_to(&g).unwrap());
 assert!(name_to_structure(&input(n)).unwrap().graph.is_isomorphic_to(&g).unwrap());
 assert_eq!(structure_to_name(&g,&opts()).unwrap().name,n);
}
#[test]
fn higher_characteristic_groups_cannot_disappear_with_an_n_child(){
 for s in [
  "O=C(O)CCNC(=O)CCC(=O)NC",
  "COC(=O)CCNC(=O)CCC(=O)NC",
  "O=C(Cl)CCNC(=O)CCC(=O)NC",
  "N#CC(=O)CCNC(=O)CCC(=O)NC",
  "CC(=O)OC(=O)CCNC(=O)CCC(=O)NC",
 ] {
  let g=smiles::parse_smiles(s).unwrap();
  assert!(english::amide_plan::plan_substituted_amide(&g).unwrap().is_none(),"senior actual group lost: {s}");
 }
 let name="N¹-(2-carboxyethyl)-N⁴-methylbutanediamide";
 let a=analyze_name(&input(name),&Default::default()).unwrap();
 assert!(a.parsed.graph.is_isomorphic_to(&smiles::parse_smiles("O=C(O)CCNC(=O)CCC(=O)NC").unwrap()).unwrap());
 assert_eq!(a.supplied.designation,None);assert!(a.input_requirement.is_err());
}
