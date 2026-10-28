//! P65.6.3.3.4.1/P29/P16: independent complete network targets.
use chemsema_nomenclature::*;
#[test]
fn actual_polyvalent_centres_and_complete_acid_terminal_arms_compose() {
 let data:serde_json::Value=serde_json::from_str(include_str!("data/star_ester_targets.json")).unwrap();for row in data["cases"].as_array().unwrap(){let g:ChemicalGraphV1=serde_json::from_value(row["graph"].clone()).unwrap();let n=structure_to_name_with_context(&g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred},NameInterpretationContext::Molecular).unwrap();assert_eq!(n.name,row["name"].as_str().unwrap());}
}
#[test]
fn actual_network_source_ast_builds_independent_full_graphs() {
 let data:serde_json::Value=serde_json::from_str(include_str!("data/star_ester_targets.json")).unwrap();for row in data["cases"].as_array().unwrap(){let gold:ChemicalGraphV1=serde_json::from_value(row["graph"].clone()).unwrap();let p=name_to_structure(&NameInput {name:row["name"].as_str().unwrap().into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();assert!(p.graph.is_isomorphic_to(&gold).unwrap());}
}

#[test]
fn central_and_arm_maps_ignore_arbitrary_identifiers_storage_and_labels() {
 let data:serde_json::Value=serde_json::from_str(include_str!("data/star_ester_targets.json")).unwrap();for row in data["cases"].as_array().unwrap(){for seed in 0..3 {
 let mut g:ChemicalGraphV1=serde_json::from_value(row["graph"].clone()).unwrap();let m=g.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("independent-{}",(i*19+seed)%997))).collect::<std::collections::BTreeMap<_,_>>();for a in &mut g.atoms{a.id=m[&a.id].clone();}for b in &mut g.bonds{b.atoms=b.atoms.clone().map(|a|m[&a].clone());b.atoms.reverse();}for c in &mut g.components{c.atoms=c.atoms.iter().map(|a|m[a].clone()).collect();c.atoms.reverse();}g.atoms.sort_by(|a,b|b.id.cmp(&a.id));let length=g.atoms.len();g.atoms.rotate_left((seed*5+3)%length);g.bonds.reverse();g.assumptions.push(graph::GraphAssumptionV1 {code:"unrelated-name-label".into(),detail:Some("a stored example cannot select the network".into())});let n=structure_to_name_with_context(&g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred},NameInterpretationContext::Molecular).unwrap();assert_eq!(n.name,row["name"].as_str().unwrap());assert!(n.decisions.iter().any(|d|d.rule_id=="en.iupac2013.p65.ester-network-component-map"));
 }}
}
#[test]
fn general_grouped_arms_have_their_own_source_designation() {
 let data:serde_json::Value=serde_json::from_str(include_str!("data/star_ester_targets.json")).unwrap();for (index,word) in [(0,"2-methylpropane-1,3-diyl bis(methyl butanedioate)"),(3,"propane-1,2,3-triyl tris(methyl butanedioate)"),(5,"ethane-1,2-diyl bis[(propan-2-yl) butanedioate]")] {
 let gold:ChemicalGraphV1=serde_json::from_value(data["cases"][index]["graph"].clone()).unwrap();let input=NameInput {name:word.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)};let a=analyze_name(&input,&NameAnalysisOptions {context:NameInterpretationContext::Molecular,output_request:Some(NameKind::Preferred)}).unwrap();assert!(a.parsed.graph.is_isomorphic_to(&gold).unwrap());assert_eq!(a.supplied.designation,Some(english::general::NameDesignation::GeneralSystematic));assert!(a.input_requirement.is_ok());assert_eq!(a.requested_output.unwrap().unwrap().name,data["cases"][index]["name"].as_str().unwrap());assert!(name_to_structure(&NameInput {kind:Some(NameKind::Preferred),..input}).is_err());
 }
}
#[test]
fn nonequivalent_acid_ports_and_unequal_arms_do_not_borrow_pin() {
 for sm in ["COC(=O)CCC(=O)OCCOC(=O)CCCC(=O)OC","COC(=O)CCC(=O)OCCOC(=O)CCC(=O)OCC","COC(=O)C(C)CC(=O)OCCOC(=O)CC(C)C(=O)OC"] {let g=smiles::parse_smiles(sm).unwrap();assert!(matches!(structure_to_name_with_context(&g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred},NameInterpretationContext::Molecular),Err(NamingFailure::Unresolved {..})));}
 let source=name_to_structure(&NameInput {name:"dimethyl ethane-1,2-diyl bis(2-methylbutanedioate)".into(),language:NamingLanguage::English,kind:None});assert!(matches!(source,Err(NamingFailure::Ambiguous {..})));
}
#[test]
fn pending_canonical_method_does_not_erase_a_unique_source_structure() {
 let data:serde_json::Value=serde_json::from_str(include_str!("data/star_ester_targets.json")).unwrap();let row=&data["general_only"][0];let gold:ChemicalGraphV1=serde_json::from_value(row["graph"].clone()).unwrap();let a=analyze_name(&NameInput {name:row["name"].as_str().unwrap().into(),language:NamingLanguage::English,kind:None},&NameAnalysisOptions {context:NameInterpretationContext::Molecular,output_request:Some(NameKind::Preferred)}).unwrap();assert!(a.parsed.graph.is_isomorphic_to(&gold).unwrap());let named=structure_to_name_with_context(&gold,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Systematic},NameInterpretationContext::Molecular).unwrap();assert_eq!(named.name,row["name"].as_str().unwrap());assert_eq!(named.iupac_designation(),Some(english::general::NameDesignation::GeneralSystematic));assert!(matches!(a.requested_output.unwrap(),Err(NamingFailure::Unresolved {..})));assert_eq!(a.supplied.designation,Some(english::general::NameDesignation::GeneralSystematic));let parsed=name_to_structure(&NameInput {name:row["name"].as_str().unwrap().into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)}).unwrap();assert!(parsed.graph.is_isomorphic_to(&gold).unwrap());assert!(name_to_structure(&NameInput {name:row["name"].as_str().unwrap().into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).is_err());
}

#[test]
fn retained_general_acid_cannot_borrow_permission_for_prohibited_substitution() {
 let data:serde_json::Value=serde_json::from_str(include_str!("data/star_ester_targets.json")).unwrap();let gold:ChemicalGraphV1=serde_json::from_value(data["cases"][8]["graph"].clone()).unwrap();let word="dimethyl ethane-1,2-diyl bis(3-methylglutarate)";let p=name_to_structure(&NameInput {name:word.into(),language:NamingLanguage::English,kind:None}).unwrap();assert!(p.graph.is_isomorphic_to(&gold).unwrap());for kind in [NameKind::Systematic,NameKind::Preferred]{assert!(name_to_structure(&NameInput {name:word.into(),language:NamingLanguage::English,kind:Some(kind)}).is_err());}
}

#[test]
fn general_child_prefix_is_independent_of_retained_acid_parent_policy() {
 let data:serde_json::Value=serde_json::from_str(include_str!("data/star_ester_targets.json")).unwrap();let row=&data["cases"][9];let gold:ChemicalGraphV1=serde_json::from_value(row["graph"].clone()).unwrap();let input=NameInput {name:"dimethyl ethane-1,2-diyl bis(3-isopropylpentanedioate)".into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)};let a=analyze_name(&input,&NameAnalysisOptions {context:NameInterpretationContext::Molecular,output_request:Some(NameKind::Preferred)}).unwrap();assert!(a.parsed.graph.is_isomorphic_to(&gold).unwrap());assert_eq!(a.supplied.designation,Some(english::general::NameDesignation::GeneralSystematic));assert!(a.input_requirement.is_ok());assert_eq!(a.requested_output.unwrap().unwrap().name,row["name"].as_str().unwrap());assert!(name_to_structure(&NameInput {kind:Some(NameKind::Preferred),..input}).is_err());
}
