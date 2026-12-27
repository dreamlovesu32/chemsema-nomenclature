//! Full independent structures for actual acyl consumers of parent preference.
use chemsema_nomenclature::{graph::*,*};
#[path="support/acyl_n_targets.rs"] mod literal;
use english::general::NameDesignation as D;
fn scope(e:&NamingFailure)->bool {matches!(e,NamingFailure::Unsupported {rule_area,..} if rule_area.contains("P-100"))}
fn acyl_radical()->ChemicalGraphV1 {
    let mut g=literal::target(3,false,&[(1,7)]);let n="a4";
    g.atoms.retain(|a|a.id!=n);g.bonds.retain(|b|!b.atoms.iter().any(|a|a==n));g.components[0].atoms.retain(|a|a!=n);
    g.atoms.iter_mut().find(|a|a.id=="a0").unwrap().radical=RadicalState::Doublet;g.validate().unwrap();g
}
#[test]
fn all_acyl_consumers_keep_the_actual_parent_cause_and_general_identity() {
    for (target,name) in [(acyl_radical(),"2-aminopropanoyl"),(smiles::parse_smiles("NC(C)C(=O)Cl").unwrap(),"2-aminopropanoyl chloride"),(literal::target(3,false,&[(1,7)]),"(2-aminopropanoyl)azanidyl")] {
        let opts=NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred};
        assert!(structure_to_name_with_context(&target,&opts,NameInterpretationContext::Molecular).as_ref().is_err_and(scope),"{name}");
        let named=structure_to_name_with_context(&target,&NamingOptions {kind:NameKind::Systematic,..opts},NameInterpretationContext::Molecular).unwrap();
        assert_eq!(named.name,name);assert_eq!(named.iupac_designation(),Some(D::GeneralSystematic));
        let a=analyze_name(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)},&NameAnalysisOptions {context:NameInterpretationContext::Molecular,output_request:Some(NameKind::Preferred)}).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());assert!(a.input_requirement.is_ok());assert_eq!(a.supplied.designation,Some(D::GeneralSystematic));assert_eq!(a.supplied.general_use,Some(true));
        assert!(a.supplied.qualification_issue.as_ref().is_some_and(scope));assert!(a.requested_output.unwrap().as_ref().is_err_and(scope));
    }
}

#[test]
fn review_sibling_actual_gap_is_not_hidden_by_an_earlier_known_scope() {
    let g=smiles::parse_smiles("O=C(Cl)CN(OC(=O)CN)OC(=O)C(N)CF").unwrap();
    let result=structure_to_name(&g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred});
    assert!(matches!(result,Err(NamingFailure::Unresolved {..})),"{result:?}");
}
#[test]
fn review_nested_long_acyl_source_keeps_its_actual_issue() {
    let g=smiles::parse_smiles("[NH-]C(=O)c1ccc(NOC(=O)CN)cc1").unwrap();
    let n=structure_to_name_with_context(&g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Systematic},NameInterpretationContext::Molecular).unwrap();
    assert_eq!(n.name,"(4-{[(aminoacetyl)oxy]amino}benzoyl)azanide");
    // This checks preference-cause propagation, with an independent complete
    // graph; its target is never constructed by the tested name parser.
    let a=analyze_name(&NameInput {name:n.name,language:NamingLanguage::English,kind:Some(NameKind::Systematic)},&NameAnalysisOptions {context:NameInterpretationContext::Molecular,output_request:Some(NameKind::Preferred)}).unwrap();
    assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&g).unwrap());assert!(a.input_requirement.is_ok());
    assert!(a.supplied.qualification_issue.as_ref().is_some_and(scope),"{:?}",a.supplied);
    assert!(a.requested_output.unwrap().as_ref().is_err_and(scope));
    let bad=analyze_name(&NameInput {name:"{4-{[(aminoacetyl)oxy]amino}benzoyl}azanide".into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)},&NameAnalysisOptions {context:NameInterpretationContext::Molecular,output_request:None}).unwrap();
    assert!(chemistry::same_benzene_core_representation(&bad.parsed.graph,&g).unwrap());assert!(bad.input_requirement.is_err());assert_ne!(bad.supplied.general_use,Some(true));
}

#[test]
fn retained_amino_acyls_keep_the_attachment_at_the_carbonyl_carbon(){
    use NameInterpretationContext::{Molecular,Substituent};
    for (sm,word) in [("NCC(=O)O","glycyl"),("NC(C)C(=O)O","alanyl"),("NCCC(=O)O","β-alanyl"),("OCC(N)C(=O)O","seryl")]{
        let mut target=smiles::parse_smiles(sm).unwrap();
        let oh=target.atoms.pop().unwrap();
        let c=target.atoms[target.atoms.len()-2].id.clone();
        target.components[0].atoms.retain(|id|id!=&oh.id);
        target.bonds.retain(|b|!b.atoms.contains(&oh.id));
        for context in [Substituent,Molecular]{
            let mut g=target.clone();
            if context==Substituent{
                g.set_free_valence_topology(FreeValenceTopologyV1{sites:vec![FreeValenceSiteV1{atom:c.clone(),order:FreeValenceOrderV1::Single}]}).unwrap();
            }else{g.atoms.iter_mut().find(|a|a.id==c).unwrap().radical=RadicalState::Doublet;}
            g.atoms.rotate_left(2);g.bonds.reverse();
            let n=structure_to_name_with_context(&g,&NamingOptions{kind:NameKind::Retained,language:NamingLanguage::English},context).unwrap_or_else(|e|panic!("{word} {e:?}"));
            assert_eq!(n.name,word);
            assert_eq!(n.iupac_designation(),Some(D::RetainedGeneral));
            assert!(n.decisions.iter().any(|d|d.source_section=="P-103.2.5"));
            let a=analyze_name(&NameInput{name:word.into(),language:NamingLanguage::English,kind:Some(NameKind::Retained)},&NameAnalysisOptions{context,output_request:Some(NameKind::Preferred)}).unwrap_or_else(|e|panic!("{word} {e:?}"));
            assert_eq!(a.supplied.designation,Some(D::RetainedGeneral));
            assert!(a.input_requirement.is_ok(),"{word} {:?}",a.input_requirement);
            assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap(),"{word}");
            assert!(a.requested_output.unwrap().as_ref().is_err_and(scope));
        }
    }
}
