//! P-41/P-64.3/P-68.3.1.1.1.2/.5: actual N-O-acyl under senior acids.
use chemsema_nomenclature::*;
fn permuted(g:&ChemicalGraphV1,mut seed:u64)->ChemicalGraphV1 {
    let mut p=g.clone();for i in (1..p.atoms.len()).rev(){seed=seed.wrapping_mul(6364136223846793005).wrapping_add(1);p.atoms.swap(i,seed as usize%(i+1));}
    let ids=p.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("actual-o-acyl-{}",i*37))).collect::<std::collections::BTreeMap<_,_>>();
    for a in &mut p.atoms{a.id=ids[&a.id].clone();}for b in &mut p.bonds{b.atoms=[ids[&b.atoms[1]].clone(),ids[&b.atoms[0]].clone()];}p.bonds.reverse();
    for c in &mut p.components{c.atoms=c.atoms.iter().rev().map(|a|ids[a].clone()).collect();}p
}


fn check(smiles:&str,name:&str) {
    let target=smiles::parse_smiles(smiles).unwrap();
    let named=structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap();
    assert_eq!(named.name,name);
    assert!(named.decisions.iter().any(|d|d.source_section.contains("P-68.3.1.1.1.2")));
    for seed in [13,41,89] {assert_eq!(structure_to_name(&permuted(&target,seed),&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,name);}
    let parsed=name_to_structure(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();
    assert!(chemistry::same_benzene_core_representation(&parsed.graph,&target).unwrap());
}

#[test]
fn real_o_acyl_children_compose_with_incorporated_and_external_carbonyl_ports() {
    for (smiles,name) in [
        ("O=C(O)CCC(=O)N(OC(=O)C)C(=O)CCC(=O)O","4,4′-[(acetyloxy)azanediyl]bis(4-oxobutanoic acid)"),
        ("O=C(O)c1ccc(C(=O)N(OC(=O)C)C(=O)c2ccc(C(=O)O)cc2)cc1","4,4′-{[(acetyloxy)azanediyl]bis(carbonyl)}dibenzoic acid"),
        ("O=C(O)CCC(=O)N(OC(=O)c1ccccc1)C(=O)CCC(=O)O","4,4′-[(benzoyloxy)azanediyl]bis(4-oxobutanoic acid)"),
        ("O=C(O)CCC(=O)N(OC(=O)CCl)C(=O)CCC(=O)O","4,4′-{[(chloroacetyl)oxy]azanediyl}bis(4-oxobutanoic acid)"),
        ("O=C(O)CCC(=O)N(OC=O)C(=O)CCC(=O)O","4,4′-[(formyloxy)azanediyl]bis(4-oxobutanoic acid)"),
        ("CC(=O)NOC(=O)C","N-(acetyloxy)acetamide"),
    ] {check(smiles,name);}
}

#[test]
fn acid_on_o_acyl_arm_remains_when_it_loses_mother_selection() {
    for _ in 0..4 {check("O=C(O)CCC(=O)N(OC(=O)CCC(=O)O)C(=O)CCC(=O)O",
        "4,4′-{[(3-carboxypropanoyl)oxy]azanediyl}bis(4-oxobutanoic acid)");}
}

#[test]
fn winning_o_acyl_acid_retains_original_carbonyl_and_complete_amidooxy_child() {
    check("O=C(O)CCCCC(=O)ON(C(=O)CCC(=O)O)C(=O)CCC(=O)O",
        "6-{[3-carboxy-N-(3-carboxypropanoyl)propanamido]oxy}-6-oxohexanoic acid");
}

#[test]
fn contracted_acetoxy_source_keeps_its_general_status_and_real_oxygen() {
    let target=smiles::parse_smiles("O=C(O)CCC(=O)N(OC(=O)C)C(=O)CCC(=O)O").unwrap();
    let name="4,4′-[(acetoxy)azanediyl]bis(4-oxobutanoic acid)";
    let a=analyze_name(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)},&Default::default()).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());
    assert!(a.input_requirement.is_ok());
    assert!(a.supplied.check(Some(NameKind::Preferred)).is_err());
}

#[test]
fn new_prefix_does_not_let_amine_displace_a_senior_pseudoketone() {
    let target=smiles::parse_smiles("CNOC(=O)C").unwrap();
    assert!(!matches!(structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}),Ok(n) if n.name=="N-(acetyloxy)methanamine"));
    let a=english::organic_parser::analyze_organic_name("N-(acetyloxy)methanamine").unwrap().unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());
    assert_ne!(a.input_is_preferred,Some(true));
}

#[test]
fn real_acyl_child_does_not_erase_intrinsic_amino_parent_obligations() {
    let target=smiles::parse_smiles("O=C(O)CCCC(=O)N(OC(=O)C(N)CC(=O)O)C(=O)CCCC(=O)O").unwrap();
    let name="5,5′-{[(2-amino-3-carboxypropanoyl)oxy]azanediyl}bis(5-oxopentanoic acid)";
    assert!(matches!(structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}),Err(NamingFailure::Unresolved {..})));
    assert_eq!(structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Systematic}).unwrap().name,name);
    let source=name_to_structure(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)}).unwrap();
    assert!(source.graph.is_isomorphic_to(&target).unwrap());
}

#[test]
fn glycine_o_acyl_n_child_preserves_retained_parent_and_deferred_pin_choice() {
    let target=smiles::parse_smiles("O=C(O)CNOC(=O)C").unwrap();
    let name="N-(acetyloxy)glycine";
    assert!(structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).is_err());
    let general=structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Systematic}).unwrap();
    assert_eq!(general.name,name);
    assert_eq!(general.kind,NameKind::Systematic);
    assert!(general.warnings.iter().any(|w|w.contains("P-100")));
    let source=name_to_structure(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)}).unwrap();
    assert!(source.graph.is_isomorphic_to(&target).unwrap());
}

#[test]
fn a_local_amino_acyl_issue_cannot_be_lost_at_the_amide_owner() {
    let target=smiles::parse_smiles("CC(=O)NOC(=O)CN").unwrap();
    assert!(matches!(structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}),Err(NamingFailure::Unsupported {rule_area,..}) if rule_area.contains("P-100")));
    let p=english::organic_parser::parse_organic_name("N-[(aminoacetyl)oxy]acetamide").unwrap().unwrap();
    assert!(p.graph.is_isomorphic_to(&target).unwrap());
}

#[test]
fn verified_general_acyl_children_survive_complete_amide_requests() {
    for (sm,word) in [
        ("CC(=O)NOC(=O)CN","N-[(aminoacetyl)oxy]acetamide"),
        ("O=C(NOC(=O)CN)c1ccccc1","N-[(aminoacetyl)oxy]benzamide"),
    ] {
        let target=smiles::parse_smiles(sm).unwrap();
        for graph in [target.clone(),permuted(&target,43)] {
            let general=structure_to_name(&graph,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Systematic}).unwrap();
            assert_eq!(general.name,word);assert_eq!(general.kind,NameKind::Systematic);
            assert!(!general.warnings.is_empty());
            assert!(matches!(structure_to_name(&graph,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}),Err(NamingFailure::Unsupported {rule_area,..}) if rule_area.contains("P-100")));
        }
        let general=name_to_structure(&NameInput {name:word.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)}).unwrap();
        assert!(chemistry::same_benzene_core_representation(&general.graph,&target).unwrap());
        assert!(name_to_structure(&NameInput {name:word.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).is_err());
        // The existing chapter API consumes the same complete plan/status;
        // it must neither drop the issue nor require PIN to return General.
        let chapter=english::name_p68_3_1_1_systematic(&target).unwrap();
        assert_eq!(chapter.name,word);assert_eq!(chapter.kind,NameKind::Systematic);
        assert!(english::name_p68_3_1_1_preferred(&target).is_err());
        let chapter_source=english::parse_p68_3_1_1(word).unwrap();
        assert_eq!(chapter_source.kind,NameKind::Systematic);
        assert!(chemistry::same_benzene_core_representation(&chapter_source.graph,&target).unwrap());
    }
}

#[test]
fn unresolved_acyl_preference_does_not_authorize_a_bad_source_frame() {
    let word="N-(aminoacetyloxy)acetamide";
    let target=smiles::parse_smiles("CC(=O)NOC(=O)CN").unwrap();
    let parsed=english::organic_parser::parse_organic_name(word).unwrap().unwrap();
    assert!(parsed.graph.is_isomorphic_to(&target).unwrap());
    assert!(name_to_structure(&NameInput {name:word.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)}).is_err());
}

#[test]
fn unframed_compound_acyl_source_does_not_borrow_preferred_status() {
    let target=smiles::parse_smiles("O=C(O)CCC(=O)N(OC(=O)CCl)C(=O)CCC(=O)O").unwrap();
    let a=analyze_name(&NameInput {name:"4,4′-[(chloroacetyloxy)azanediyl]bis(4-oxobutanoic acid)".into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)},&Default::default()).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());
    assert!(a.input_requirement.is_err());
}

#[test]
fn both_existing_multi_amide_n_ports_keep_the_oxygen_modifier_and_method_priority() {
    let smiles="O=C(O)CCCCN(OC(=O)C)C(=O)CCC(=O)N(OC(=O)C)CCCCC(=O)O";
    check(smiles,"5,5′-[N¹,N⁴-bis(acetyloxy)butanediamido]di(pentanoic acid)");
    let target=smiles::parse_smiles(smiles).unwrap();
    let general="5,5′-{butanedioylbis[(acetyloxy)azanediyl]}di(pentanoic acid)";
    let source=name_to_structure(&NameInput {name:general.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)}).unwrap();
    assert!(source.graph.is_isomorphic_to(&target).unwrap());
    assert!(name_to_structure(&NameInput {name:general.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).is_err());
}

#[test]
fn existing_hydroxy_and_organyl_oxygen_children_use_the_same_multi_amide_ports() {
    for (smiles,name) in [
        ("O=C(O)CCCCN(O)C(=O)CCC(=O)N(O)CCCCC(=O)O","5,5′-(N¹,N⁴-dihydroxybutanediamido)di(pentanoic acid)"),
        ("O=C(O)CCCCN(OC)C(=O)CCC(=O)N(OC)CCCCC(=O)O","5,5′-(N¹,N⁴-dimethoxybutanediamido)di(pentanoic acid)"),
    ] {
        let target=smiles::parse_smiles(smiles).unwrap();
        for seed in [13,41,89] {
            let named=structure_to_name(&permuted(&target,seed),&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap();
            assert_eq!(named.name,name);
            assert!(named.decisions.iter().any(|d|d.source_section.starts_with("P-68.3.1.1.1")));
        }
        let p=name_to_structure(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();
        assert!(p.graph.is_isomorphic_to(&target).unwrap());
    }
}

#[test]
fn acid_on_multi_amide_oxygen_child_is_compared_on_the_complete_original_graph() {
    check("O=C(O)CCCCN(OC(=O)CCC(=O)O)C(=O)CCC(=O)N(OC(=O)C)CCCCC(=O)O",
        "5,5′-{N¹-(acetyloxy)-N⁴-[(3-carboxypropanoyl)oxy]butanediamido}di(pentanoic acid)");
}

#[test]
fn longer_oxygen_child_acid_precedes_multi_amide_multiplication() {
    let target=smiles::parse_smiles("O=C(O)CCCCN(OC(=O)CCCCC(=O)O)C(=O)CCC(=O)N(OC(=O)C)CCCCC(=O)O").unwrap();
    let before=target.clone();
    assert!(english::n_parent_link::plan_n_parent_links(&target).unwrap().is_none());
    assert_eq!(target,before);
}
