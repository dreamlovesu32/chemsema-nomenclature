//! P65.6.3.3.4.1/P13: complete actual ester components and numerical grammar.
use chemsema_nomenclature::*;
#[test]
fn real_linear_components_have_no_fixed_c20_name_boundary() {
 let data:serde_json::Value=serde_json::from_str(include_str!("data/multiple_ester_targets.json")).unwrap();
 for row in data["cases"].as_array().unwrap(){let graph:ChemicalGraphV1=serde_json::from_value(row["graph"].clone()).unwrap();let n=structure_to_name_with_context(&graph,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred},NameInterpretationContext::Molecular).unwrap();assert_eq!(n.name,row["name"].as_str().unwrap());}
}
#[test]
fn direct_counted_components_build_independent_complete_structures() {
 let data:serde_json::Value=serde_json::from_str(include_str!("data/multiple_ester_targets.json")).unwrap();
 for row in data["cases"].as_array().unwrap(){let gold:ChemicalGraphV1=serde_json::from_value(row["graph"].clone()).unwrap();let p=name_to_structure(&NameInput {name:row["name"].as_str().unwrap().into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();assert!(p.graph.is_isomorphic_to(&gold).unwrap());}
}
#[test]
fn linear_component_qualification_cannot_drop_ring_oh_or_isotope() {
 for sm in ["COC(=O)CCC(=O)OC1CC1OC(=O)CCC(=O)OC","COC(=O)CCC(=O)OCC(O)COC(=O)CCC(=O)OC","COC(=O)CCC(=O)O[13CH2]COC(=O)CCC(=O)OC"] {
 let graph=smiles::parse_smiles(sm).unwrap();let result=structure_to_name_with_context(&graph,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred},NameInterpretationContext::Molecular);if let Ok(named)=result {let parsed=name_to_structure(&NameInput {name:named.name,language:NamingLanguage::English,kind:None}).unwrap();assert!(parsed.graph.is_isomorphic_to(&graph).unwrap(),"{sm}: claimed a name with a different complete structure");}
 }
}

#[test]
fn grouped_general_components_keep_their_own_source_designation() {
 let data:serde_json::Value=serde_json::from_str(include_str!("data/multiple_ester_targets.json")).unwrap();
 for (i,word) in ["ethane-1,2-diyl bis(methyl butanedioate)","ethane-1,2-diyl bis(methyl docosanedioate)","tetracosane-1,24-diyl bis(methyl butanedioate)"].iter().enumerate(){
 let gold:ChemicalGraphV1=serde_json::from_value(data["cases"][i]["graph"].clone()).unwrap();let input=NameInput {name:(*word).into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)};let a=analyze_name(&input,&NameAnalysisOptions {context:NameInterpretationContext::Molecular,output_request:Some(NameKind::Preferred)}).unwrap();assert!(a.parsed.graph.is_isomorphic_to(&gold).unwrap());assert_eq!(a.supplied.designation,Some(english::general::NameDesignation::GeneralSystematic));assert!(a.input_requirement.is_ok());assert_eq!(a.requested_output.unwrap().unwrap().name,data["cases"][i]["name"].as_str().unwrap());assert!(name_to_structure(&NameInput {kind:Some(NameKind::Preferred),..input}).is_err());
 }
}
#[test]
fn obsolete_multiplier_and_padded_locant_are_interpretable_without_qualification() {
 let data:serde_json::Value=serde_json::from_str(include_str!("data/multiple_ester_targets.json")).unwrap();let gold:ChemicalGraphV1=serde_json::from_value(data["cases"][0]["graph"].clone()).unwrap();
 for word in ["ethane-1,2-diyl di(methyl butanedioate)","dimethyl ethane-1,02-diyl dibutanedioate"] {
 let parsed=name_to_structure(&NameInput {name:word.into(),language:NamingLanguage::English,kind:None}).unwrap();assert!(parsed.graph.is_isomorphic_to(&gold).unwrap());for kind in [NameKind::Preferred,NameKind::Systematic]{assert!(name_to_structure(&NameInput {name:word.into(),language:NamingLanguage::English,kind:Some(kind)}).is_err());}
 }
}
#[test]
fn mapped_linear_network_is_invariant_to_storage_order() {
 let data:serde_json::Value=serde_json::from_str(include_str!("data/multiple_ester_targets.json")).unwrap();
 for row in data["cases"].as_array().unwrap(){let mut g:ChemicalGraphV1=serde_json::from_value(row["graph"].clone()).unwrap();let m=g.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("unrelated-{}",i*17%997))).collect::<std::collections::BTreeMap<_,_>>();for a in &mut g.atoms {a.id=m[&a.id].clone();}for b in &mut g.bonds {b.atoms=b.atoms.clone().map(|a|m[&a].clone());b.atoms.reverse();}for c in &mut g.components {c.atoms=c.atoms.iter().map(|a|m[a].clone()).collect();c.atoms.reverse();}g.atoms.sort_by(|a,b|b.id.cmp(&a.id));g.bonds.reverse();let n=structure_to_name_with_context(&g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred},NameInterpretationContext::Molecular).unwrap();assert_eq!(n.name,row["name"].as_str().unwrap());assert!(n.decisions.iter().any(|d|d.rule_id=="en.iupac2013.p65.ester-network-component-map"));}
}

#[test]
fn real_oxalic_component_retains_pin_and_systematic_source_is_general() {
 let data:serde_json::Value=serde_json::from_str(include_str!("data/multiple_ester_targets.json")).unwrap();let row=data["cases"].as_array().unwrap().iter().find(|r|r["name"].as_str().unwrap().ends_with("dioxalate")).unwrap();let gold:ChemicalGraphV1=serde_json::from_value(row["graph"].clone()).unwrap();let input=NameInput {name:"dimethyl ethane-1,2-diyl diethanedioate".into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)};let a=analyze_name(&input,&NameAnalysisOptions {context:NameInterpretationContext::Molecular,output_request:Some(NameKind::Preferred)}).unwrap();assert!(a.parsed.graph.is_isomorphic_to(&gold).unwrap());assert_eq!(a.supplied.designation,Some(english::general::NameDesignation::GeneralSystematic));assert!(a.input_requirement.is_ok());assert_eq!(a.requested_output.unwrap().unwrap().name,row["name"].as_str().unwrap());assert!(name_to_structure(&NameInput {kind:Some(NameKind::Preferred),..input}).is_err());
}
