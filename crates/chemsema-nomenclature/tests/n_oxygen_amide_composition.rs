//! P-65.1.3.4/P-68.3.1.1.1: independent complete N-O targets.
use chemsema_nomenclature::*;
fn pair(s:&str,n:&str) {
    let g=smiles::parse_smiles(s).unwrap();
    let o=NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred};
    assert_eq!(structure_to_name(&g,&o).unwrap_or_else(|e|panic!("{n}: {e:?}")).name,n);
    let p=english::organic_parser::parse_organic_name(n).unwrap_or_else(|e|panic!("{n}: {e:?}")).unwrap_or_else(||panic!("no direct AST: {n}"));
    assert!(chemistry::same_benzene_core_representation(&g,&p.graph).unwrap(),"{n}");
    let i=NameInput {name:n.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
    let a=analyze_name(&i,&Default::default()).unwrap_or_else(|e|panic!("{n}: {e:?}"));
    assert!(a.input_requirement.is_ok(),"{n}: {:?}",a.supplied);
    assert!(chemistry::same_benzene_core_representation(&g,&name_to_structure(&i).unwrap().graph).unwrap());
}
#[test]
fn actual_n_oxygen_children_compose_with_chain_ring_and_multiple_amide_sites() {
    for (s,n) in [
        ("CC(=O)NO","N-hydroxyacetamide"),
        ("CCC(=O)NO","N-hydroxypropanamide"),
        ("CC(=O)N(O)C","N-hydroxy-N-methylacetamide"),
        ("CC(=O)NOC","N-methoxyacetamide"),
        ("CC(=O)N(OC)C","N-methoxy-N-methylacetamide"),
        ("CC(=O)N(OCC)OCC","N,N-diethoxyacetamide"),
        ("CC(=O)NOc1ccccc1","N-phenoxyacetamide"),
        ("ONC(=O)c1ccccc1","N-hydroxybenzamide"),
        ("ONC(=O)CC(=O)NO","N¹,N³-dihydroxypropanediamide"),
        ("CC(=O)NOCCCl","N-(2-chloroethoxy)acetamide"),
        ("CC(=O)NOCCO","N-(2-hydroxyethoxy)acetamide"),
        ("CC(=O)NOC1CCC(C)CC1","N-[(4-methylcyclohexyl)oxy]acetamide"),
    ] {pair(s,n);}
}
#[test]
fn the_same_n_oxygen_operation_is_used_below_a_senior_acid_or_ester() {
    for (s,n) in [
        ("O=C(O)CC(=O)NO","3-(hydroxyamino)-3-oxopropanoic acid"),
        ("O=C(O)CC(=O)NOC","3-(methoxyamino)-3-oxopropanoic acid"),
        ("COC(=O)CCC(=O)NO","methyl 4-(hydroxyamino)-4-oxobutanoate"),
        ("O=C(O)c1ccccc1C(=O)NO","2-(hydroxycarbamoyl)benzoic acid"),
        ("ONC(=O)C(=O)O","N-hydroxyoxamic acid"),
        ("ONc1ccc(O)cc1","4-(hydroxyamino)phenol"),
        ("CC(=O)CCNO","4-(hydroxyamino)butan-2-one"),
    ] {pair(s,n);}
}
#[test]
fn hydroxamic_general_suffix_builds_the_real_n_hydroxy_amide_without_pin_promotion() {
    for (s,n) in [("CC(=O)NO","acetohydroxamic acid"),("CCC(=O)NO","propanohydroxamic acid"),("CCC(=O)NO","propionohydroxamic acid"),("ONC(=O)C1CCCCC1","cyclohexanecarbohydroxamic acid"),("CC(=O)N(O)CC","N-ethylacetohydroxamic acid"),("ClCC(=O)NO","2-chloroacetohydroxamic acid")] {
        let g=smiles::parse_smiles(s).unwrap();
        let i=NameInput {name:n.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
        let a=analyze_name(&i,&Default::default()).unwrap_or_else(|e|panic!("{n}: {e:?}"));
        assert!(chemistry::same_benzene_core_representation(&g,&a.parsed.graph).unwrap(),"{n}");
        assert_eq!(a.supplied.designation,Some(english::general::NameDesignation::GeneralSystematic),"{n}");
        assert!(a.input_requirement.is_err());
        assert!(name_to_structure(&NameInput {kind:Some(NameKind::Systematic),..i}).is_ok(),"{n}");
    }
}

#[test]
fn two_n_oh_groups_cannot_borrow_the_single_hydroxamic_amide_qualification() {
    // P-41 Table4.1/P-67.1.1.1-.2: HN(OH)2 is azonous acid;
    // its central H can be substituted by an organyl, including acyl.
    // P-65.1.3.4 explicitly covers RCO-NH-OH, not a blanket exemption
    // allowing the second N-OH to erase the higher acid parent.
    let target=smiles::parse_smiles("CC(=O)N(O)O").unwrap();
    for source in ["N,N-dihydroxyacetamide","N-hydroxyacetohydroxamic acid"] {
        for kind in [NameKind::Preferred,NameKind::Systematic] {
            let input=NameInput {name:source.into(),language:NamingLanguage::English,kind:Some(kind)};
            let a=analyze_name(&input,&Default::default()).unwrap();
            assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());
            assert!(a.supplied.designation.is_none(),"unproved source cannot inherit a hydroxamic suffix permission: {source}: {:?}",a.supplied);
            assert!(a.input_requirement.is_err());
        }
    }
    // The valid acid-parent naming operation remains an implementation
    // obligation; unsupported is not acceptance of this chemical domain.
    assert!(structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).is_err());
}
#[test]
fn real_amine_consumers_keep_the_same_oxygen_operation_and_carbon_parent_comparison() {
    for (s,n) in [("CNO","N-hydroxymethanamine"),("CCNO","N-hydroxyethanamine"),("CN(C)O","N-hydroxy-N-methylmethanamine"),("CCN(C)O","N-hydroxy-N-methylethanamine"),("CCCCCNO","N-hydroxypentan-1-amine"),("CNOC","N-methoxymethanamine"),("CCONc1ccccc1","N-ethoxyaniline")] {pair(s,n);}
}
#[test]
fn the_oxygen_carrier_survives_storage_permutations_and_valence_limits() {
    let g=smiles::parse_smiles("CC(=O)NOC1CCC(C)CC1").unwrap();let mut seed=913u64;
    for _ in 0..12 {
        let mut p=g.clone();for i in (1..p.atoms.len()).rev() {seed=seed.wrapping_mul(6364136223846793005).wrapping_add(1);p.atoms.swap(i,seed as usize%(i+1));}
        let ids=p.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("n-oxygen-{i}"))).collect::<std::collections::BTreeMap<_,_>>();
        for a in &mut p.atoms {a.id=ids[&a.id].clone();}for b in &mut p.bonds {b.atoms=b.atoms.clone().map(|a|ids[&a].clone());b.atoms.swap(0,1);}p.bonds.reverse();for c in &mut p.components {c.atoms=c.atoms.iter().rev().map(|a|ids[a].clone()).collect();}
        assert_eq!(structure_to_name(&p,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,"N-[(4-methylcyclohexyl)oxy]acetamide");
    }
    assert!(matches!(english::organic_parser::parse_organic_name("N,N,N-trihydroxyacetamide"),Err(NamingFailure::InvalidInput {..})));
}
#[test]
fn n_oxygen_decoration_cannot_hide_a_senior_group_or_a_cyclic_reconnection() {
    for s in ["CNOC(=O)C","CNOCC(=O)O","CN1OCC1"] {
        let g=smiles::parse_smiles(s).unwrap();let before=g.clone();
        assert!(english::amine_plan::plan_neutral_amine_graph(&g).unwrap().is_none(),"{s}");assert_eq!(g,before);
    }
    for s in ["CC(=O)N[18OH]","CC(=O)N[O-]"] {
        let g=smiles::parse_smiles(s).unwrap();assert!(english::amide_plan::plan_substituted_amide(&g).unwrap().is_none(),"{s}");
    }
}
#[test]
fn real_connectivity_does_not_grant_bad_n_order_or_nested_marks_pin_status() {
    for (s,n) in [("CC(=O)N(O)C","N-methyl-N-hydroxyacetamide"),("CC(=O)NOC1CCC(C)CC1","N-((4-methylcyclohexyl)oxy)acetamide")] {
        let a=analyze_name(&NameInput {name:n.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)},&Default::default()).unwrap();
        assert!(chemistry::same_benzene_core_representation(&smiles::parse_smiles(s).unwrap(),&a.parsed.graph).unwrap());
        assert_eq!(a.supplied.designation,None,"{n}");assert!(a.input_requirement.is_err());
    }
}
