//! P65.6.3.3.3/P15.3.1.2.2/P29.4.2: independent complete structures.
use chemsema_nomenclature::*;
#[test]
fn actual_compound_organyl_components_name_without_complete_molecule_tables() {
 let data:serde_json::Value=serde_json::from_str(include_str!("data/compound_polyol_targets.json")).unwrap();
 for row in data["cases"].as_array().unwrap() {
  let graph:ChemicalGraphV1=serde_json::from_value(row["graph"].clone()).unwrap();
  let n=structure_to_name_with_context(&graph,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred},NameInterpretationContext::Molecular).unwrap();
  assert_eq!(n.name,row["name"].as_str().unwrap());
 }
}
#[test]
fn compound_organyl_grammar_constructs_independent_complete_targets() {
 let data:serde_json::Value=serde_json::from_str(include_str!("data/compound_polyol_targets.json")).unwrap();
 for row in data["cases"].as_array().unwrap() {
  let gold:ChemicalGraphV1=serde_json::from_value(row["graph"].clone()).unwrap();
  let parsed=name_to_structure(&NameInput {name:row["name"].as_str().unwrap().into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();
  assert!(parsed.graph.is_isomorphic_to(&gold).unwrap());
 }
}

#[test]
fn compound_numbering_and_arm_ownership_ignore_arbitrary_storage() {
 let data:serde_json::Value=serde_json::from_str(include_str!("data/compound_polyol_targets.json")).unwrap();
 for row in data["cases"].as_array().unwrap() {for seed in 0..3 {
  let mut g:ChemicalGraphV1=serde_json::from_value(row["graph"].clone()).unwrap();
  let map=g.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("unrelated-{}",(i*17+seed)%997))).collect::<std::collections::BTreeMap<_,_>>();
  for a in &mut g.atoms {a.id=map[&a.id].clone();}for b in &mut g.bonds {b.atoms=b.atoms.clone().map(|a|map[&a].clone());b.atoms.reverse();}for c in &mut g.components {c.atoms=c.atoms.iter().map(|a|map[a].clone()).collect();c.atoms.reverse();}
  g.atoms.sort_by_key(|a|(a.id.len()+seed,a.id.clone()));let n=g.atoms.len();g.atoms.rotate_left((seed*7+3)%n);g.bonds.reverse();
  let named=structure_to_name_with_context(&g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred},NameInterpretationContext::Molecular).unwrap();assert_eq!(named.name,row["name"].as_str().unwrap());
 }}
}
#[test]
fn reversed_local_arm_locants_keep_structure_without_preferred_qualification() {
 let data:serde_json::Value=serde_json::from_str(include_str!("data/compound_polyol_targets.json")).unwrap();let gold:ChemicalGraphV1=serde_json::from_value(data["cases"][0]["graph"].clone()).unwrap();
 let word="1,2-phenylenedi(propane-1,3-diyl) diacetate";
 let p=name_to_structure(&NameInput {name:word.into(),language:NamingLanguage::English,kind:None}).unwrap();assert!(p.graph.is_isomorphic_to(&gold).unwrap());
 assert!(name_to_structure(&NameInput {name:word.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).is_err());
}
#[test]
fn asymmetric_arms_and_unimplemented_acid_allocation_do_not_borrow_pin() {
 for sm in ["CC(=O)OCCc1ccccc1CCCOC(=O)C","CC(=O)OCCCc1ccccc1CCCOC(=O)CC"] {
  let g=smiles::parse_smiles(sm).unwrap();let e=structure_to_name_with_context(&g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred},NameInterpretationContext::Molecular).unwrap_err();assert!(matches!(e,NamingFailure::Unresolved {..}|NamingFailure::Unsupported {..}));
 }
}

#[test]
fn nonterminal_arm_source_does_not_silently_become_the_terminal_chain() {
 let e=name_to_structure(&NameInput {name:"1,2-phenylenedi(propane-2,1-diyl) diacetate".into(),language:NamingLanguage::English,kind:None}).unwrap_err();assert!(matches!(e,NamingFailure::Unresolved {..}));
}
