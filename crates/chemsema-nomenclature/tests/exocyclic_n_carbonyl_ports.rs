//! P-15.3/P-44/P-66: literal ring acids with actual external C=O ports.
use chemsema_nomenclature::*;
fn permuted(g:&ChemicalGraphV1,mut seed:u64)->ChemicalGraphV1 {
    let mut p=g.clone();for i in (1..p.atoms.len()).rev(){seed=seed.wrapping_mul(6364136223846793005).wrapping_add(1);p.atoms.swap(i,seed as usize%(i+1));}
    let ids=p.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("external-port-{}",i*37))).collect::<std::collections::BTreeMap<_,_>>();
    for a in &mut p.atoms{a.id=ids[&a.id].clone();}for b in &mut p.bonds{b.atoms=[ids[&b.atoms[1]].clone(),ids[&b.atoms[0]].clone()];}p.bonds.reverse();
    for c in &mut p.components{c.atoms=c.atoms.iter().rev().map(|a|ids[a].clone()).collect();}p
}
#[test]
fn actual_external_carbonyls_connect_the_numbered_acid_parents() {
    for (smiles,name) in [
        ("O=C(O)c1ccc(C(=O)NC(=O)c2ccc(C(=O)O)cc2)cc1","4,4′-[azanediylbis(carbonyl)]dibenzoic acid"),
        ("O=C(O)C1CCC(C(=O)NC(=O)C2CCC(C(=O)O)CC2)CC1","4,4′-[azanediylbis(carbonyl)]di(cyclohexane-1-carboxylic acid)"),
        ("O=C(O)c1ccc(C(=O)N(C)C(=O)c2ccc(C(=O)O)cc2)cc1","4,4′-[(methylazanediyl)bis(carbonyl)]dibenzoic acid"),
        ("O=C(O)c1ccc(C(=O)N(C(C)C)C(=O)c2ccc(C(=O)O)cc2)cc1","4,4′-{[(propan-2-yl)azanediyl]bis(carbonyl)}dibenzoic acid"),
        ("O=C(O)c1ccc(C(=O)N(C(=O)c2ccc(C(=O)O)cc2)C(=O)c2ccc(C(=O)O)cc2)cc1","4,4′,4′′-[nitrilotris(carbonyl)]tribenzoic acid"),
        ("O=C(O)c1ccc(C(=O)NC(=O)c2ccc(C(=O)O)c(Cl)c2)cc1Cl","4,4′-[azanediylbis(carbonyl)]bis(2-chlorobenzoic acid)"),
        ("O=C(O)c1ccc(C(=O)N(C(=O)CCC(=O)O)C(=O)c2ccc(C(=O)O)cc2)cc1","4,4′-{[(3-carboxypropanoyl)azanediyl]bis(carbonyl)}dibenzoic acid"),
    ] {
        let target=smiles::parse_smiles(smiles).unwrap();
        let plan=english::n_parent_link::plan_n_parent_links(&target).unwrap().expect("actual external-carbonyl centre");
        if let english::n_parent_link::NParentLinkPlan::Azane(p)=&plan {
            assert_eq!(p.centre_ports().len(),p.parents.len());
            assert!(p.centre_ports().iter().all(|id|target.atoms.iter().any(|a|a.id==*id&&a.atomic_number==6)));
        }else{panic!("wrong actual centre owner");}
        assert!(plan.graph().is_isomorphic_to(&target).unwrap());
        assert_eq!(structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,name);
        for seed in [23,37,71]{assert_eq!(structure_to_name(&permuted(&target,seed),&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,name);}
        let parsed=name_to_structure(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();
        assert!(chemistry::same_benzene_core_representation(&parsed.graph,&target).unwrap());
    }
}

#[test]
fn aromatic_parent_seniority_is_not_erased_by_aromatic_bond_encoding() {
    // P-44.4.1.1/.2 before P-45.1: benzene outranks cyclohexane.
    let target=smiles::parse_smiles("N(C(=O)C1CCC(C(=O)O)CC1)(C(=O)C1CCC(C(=O)O)CC1)C(=O)c1ccc(C(=O)O)cc1").unwrap();
    let observed=structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred});
    assert!(english::n_parent_link::plan_n_parent_links(&target).unwrap().is_none(),"{observed:?}");
    let name="4-[bis(4-carboxycyclohexane-1-carbonyl)carbamoyl]benzoic acid";
    assert_eq!(observed.unwrap().name,name);
    let kekule=smiles::parse_smiles("N(C(=O)C1CCC(C(=O)O)CC1)(C(=O)C1CCC(C(=O)O)CC1)C(=O)C1=CC=C(C(=O)O)C=C1").unwrap();
    for graph in [&kekule,&permuted(&target,83)] {assert_eq!(structure_to_name(graph,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,name);}
    let parsed=name_to_structure(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();
    assert!(chemistry::same_benzene_core_representation(&parsed.graph,&target).unwrap());
    let wrong="4-[di(4-carboxycyclohexane-1-carbonyl)carbamoyl]benzoic acid";
    let a=analyze_name(&NameInput {name:wrong.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)},&Default::default()).unwrap();
    assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&target).unwrap());assert!(a.input_requirement.is_err());
}

#[test]
fn unequal_external_acyl_arms_retain_substitutive_parent_selection() {
    for (smiles,name) in [
        ("O=C(O)c1ccc(C(=O)NC(=O)C2CCC(C(=O)O)CC2)cc1","4-[(4-carboxycyclohexane-1-carbonyl)carbamoyl]benzoic acid"),
        ("O=C(O)c1ccccc1C(=O)NC(=O)c1ccc(C(=O)O)cc1","2-[(4-carboxybenzoyl)carbamoyl]benzoic acid"),
    ] {
        let target=smiles::parse_smiles(smiles).unwrap();
        for graph in [&target,&permuted(&target,101)] {assert_eq!(structure_to_name(graph,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,name);}
        let parsed=name_to_structure(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();
        assert!(chemistry::same_benzene_core_representation(&parsed.graph,&target).unwrap());
    }
    let target=smiles::parse_smiles("O=C(O)c1ccccc1C(=O)NC(=O)c1ccc(C(=O)O)cc1").unwrap();
    let name="2,4′-[azanediylbis(carbonyl)]dibenzoic acid";
    let a=analyze_name(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)},&Default::default()).unwrap();
    assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&target).unwrap());assert!(a.input_requirement.is_ok());assert!(a.supplied.check(Some(NameKind::Preferred)).is_err());
}

#[test]
fn external_centre_count_and_frames_do_not_borrow_pin() {
    for (smiles,name) in [
        ("O=C(O)c1ccc(C(=O)NC(=O)c2ccc(C(=O)O)cc2)cc1","4,4′-[azanediyldi(carbonyl)]dibenzoic acid"),
        ("O=C(O)c1ccc(C(=O)N(C)C(=O)c2ccc(C(=O)O)cc2)cc1","4,4′-[methylazanediylbis(carbonyl)]dibenzoic acid"),
        ("O=C(O)c1ccc(C(=O)N(C)C(=O)c2ccc(C(=O)O)cc2)cc1","4,4′-((methylazanediyl)bis(carbonyl))dibenzoic acid"),
        ("O=C(O)c1ccc(C(=O)N(C(=O)c2ccc(C(=O)O)cc2)C(=O)c2ccc(C(=O)O)cc2)cc1","4,4′,4′′-[nitrilotri(carbonyl)]tribenzoic acid"),
    ] {
        let target=smiles::parse_smiles(smiles).unwrap();
        let a=analyze_name(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)},&Default::default()).unwrap();
        assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&target).unwrap());assert!(a.input_requirement.is_err(),"{name}");
    }
}
