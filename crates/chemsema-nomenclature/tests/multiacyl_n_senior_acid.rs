//! P-41/P-45/P-66.1.2: literal acid arms, not an amide-only fixture.
use chemsema_nomenclature::*;
fn permuted(g:&ChemicalGraphV1)->ChemicalGraphV1 {
    let mut p=g.clone();
    let ids=p.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("acid-port-{}",(i+11)*37))).collect::<std::collections::BTreeMap<_,_>>();
    for a in &mut p.atoms {a.id=ids[&a.id].clone();}
    for b in &mut p.bonds {b.atoms=[ids[&b.atoms[1]].clone(),ids[&b.atoms[0]].clone()];}
    for c in &mut p.components {for a in &mut c.atoms {*a=ids[a].clone();}c.atoms.reverse();}
    let atoms=p.atoms.clone();p.atoms=(0..atoms.len()).step_by(2).chain((1..atoms.len()).step_by(2)).map(|i|atoms[i].clone()).collect();p.bonds.reverse();p
}
#[test]
fn actual_multiacyl_n_link_keeps_complete_acid_parents() {
    for (smiles,name) in [
        ("O=C(O)CCC(=O)NC(=O)CCC(=O)O","4,4′-azanediylbis(4-oxobutanoic acid)"),
        ("O=C(O)CCC(=O)N(C)C(=O)CCC(=O)O","4,4′-(methylazanediyl)bis(4-oxobutanoic acid)"),
        ("O=C(O)CCC(=O)N(C(=O)CCC(=O)O)C(=O)CCC(=O)O","4,4′,4′′-nitrilotris(4-oxobutanoic acid)"),
        ("O=C(O)CCCC(=O)NC(=O)CCCC(=O)O","5,5′-azanediylbis(5-oxopentanoic acid)"),
        ("O=C(O)CC(Cl)C(=O)NC(=O)C(Cl)CC(=O)O","4,4′-azanediylbis(3-chloro-4-oxobutanoic acid)"),
        ("O=C(O)C=CC(=O)NC(=O)C=CC(=O)O","4,4′-azanediylbis(4-oxobut-2-enoic acid)"),
        ("O=C(O)CCC(=O)N(C(C)C)C(=O)CCC(=O)O","4,4′-[(propan-2-yl)azanediyl]bis(4-oxobutanoic acid)"),
        ("O=C(O)CCCC(=O)N(C(=O)CCC(=O)O)C(=O)CCCC(=O)O","5,5′-[(3-carboxypropanoyl)azanediyl]bis(5-oxopentanoic acid)"),
    ] {
        let target=smiles::parse_smiles(smiles).unwrap();
        let p=english::n_parent_link::plan_n_parent_links(&target).unwrap().expect("actual multiacyl-N acid ports");
        assert!(matches!(&p,english::n_parent_link::NParentLinkPlan::Azane(_)));assert!(p.graph().is_isomorphic_to(&target).unwrap());
        for graph in [&target,&permuted(&target)] {
            let named=structure_to_name(graph,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap();assert_eq!(named.name,name);
        }
        let parsed=name_to_structure(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();assert!(parsed.graph.is_isomorphic_to(&target).unwrap());
    }
}

#[test]
fn aza_source_qualification_keeps_the_graph_separate_from_spelling() {
    for (name,smiles) in [
        ("4,4′-azanediyldi(4-oxobutanoic acid)","O=C(O)CCC(=O)NC(=O)CCC(=O)O"),
        ("4,4′-[methylazanediyl]bis(4-oxobutanoic acid)","O=C(O)CCC(=O)N(C)C(=O)CCC(=O)O"),
        ("4,4′,4′′-nitrilotri(4-oxobutanoic acid)","O=C(O)CCC(=O)N(C(=O)CCC(=O)O)C(=O)CCC(=O)O"),
    ] {
        let target=smiles::parse_smiles(smiles).unwrap();
        let a=analyze_name(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)},&Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap(),"{name}");
        assert!(a.input_requirement.is_err(),"{name}: {:?}",a.supplied);
    }
}

#[test]
fn unequal_multiacyl_acid_arms_are_not_lost() {
    for (smiles,name) in [
        ("O=C(O)CCC(=O)NC(=O)CCCC(=O)O","5-(3-carboxypropanamido)-5-oxopentanoic acid"),
        ("O=C(O)CCC(=O)N(C(=O)CCC(=O)O)C(=O)CCCC(=O)O","5-[3-carboxy-N-(3-carboxypropanoyl)propanamido]-5-oxopentanoic acid"),
    ] {
        let target=smiles::parse_smiles(smiles).unwrap();
        let named=structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Systematic}).unwrap();
        assert_eq!(named.name,name);
        let parsed=name_to_structure(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)}).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&target).unwrap(),"{}",named.name);
    }
}

#[test]
fn repeated_junior_acid_parents_cannot_displace_the_senior_acid_arm() {
    let smiles="O=C(O)CCC(=O)N(C(=O)CCC(=O)O)C(=O)CCCC(=O)O";
    let target=smiles::parse_smiles(smiles).unwrap();
    assert!(english::n_parent_link::plan_n_parent_links(&target).unwrap().is_none());
    for graph in [&target,&permuted(&target)] {
        let named=structure_to_name(graph,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap();
        assert_eq!(named.name,"5-[3-carboxy-N-(3-carboxypropanoyl)propanamido]-5-oxopentanoic acid");
        let parsed=name_to_structure(&NameInput {name:named.name,language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&target).unwrap());
    }
    let source="4,4′-[(4-carboxybutanoyl)azanediyl]bis(4-oxobutanoic acid)";
    let a=analyze_name(&NameInput {name:source.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)},&Default::default()).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());
    assert!(a.input_requirement.is_err(),"a chemically real junior parent cannot borrow PIN");
}

#[test]
fn intrinsic_amino_acids_remain_qualified_on_the_complete_original_arm() {
    let target=smiles::parse_smiles("O=C(O)C(N)CC(=O)NC(=O)CC(N)C(=O)O").unwrap();
    let word="4,4′-azanediylbis(2-amino-4-oxobutanoic acid)";
    assert!(matches!(structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}),Err(NamingFailure::Unresolved {..})));
    assert_eq!(structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Systematic}).unwrap().name,word);
    let a=analyze_name(&NameInput {name:word.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)},&Default::default()).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());assert!(a.input_requirement.is_ok());assert!(a.supplied.check(Some(NameKind::Preferred)).is_err());
}

#[test]
fn senior_unsaturation_locants_precede_multiplication() {
    // P-44.4.1.10 before P-45.1: pent-2-enoic outranks pent-3-enoic.
    let target=smiles::parse_smiles("N(C(=O)C=CCC(=O)O)(C(=O)C=CCC(=O)O)C(=O)CC=CC(=O)O").unwrap();
    let observed=structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred});
    assert!(english::n_parent_link::plan_n_parent_links(&target).unwrap().is_none(),"{observed:?}");
    let name="5-[4-carboxy-N-(4-carboxybut-2-enoyl)but-2-enamido]-5-oxopent-2-enoic acid";
    assert_eq!(observed.unwrap().name,name);
    assert_eq!(structure_to_name(&permuted(&target),&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,name);
    let parsed=name_to_structure(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();
    assert!(parsed.graph.is_isomorphic_to(&target).unwrap());
}
