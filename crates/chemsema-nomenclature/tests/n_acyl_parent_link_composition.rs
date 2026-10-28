//! P-66.1.1.4.4/P-15.3: independent whole structures, not self-roundtrips.
use chemsema_nomenclature::*;
use english::general::NameDesignation as D;
const CASES:&[(&str,&str)]=&[
    ("CC(=O)N(c1ccc(C(=O)O)cc1)c1ccc(C(=O)O)cc1","4,4′-(acetylazanediyl)dibenzoic acid"),
    ("CCC(=O)N(c1ccccc1C(=O)O)c1ccccc1C(=O)O","2,2′-(propanoylazanediyl)dibenzoic acid"),
    ("O=C(CCl)N(c1cccc(C(=O)O)c1)c1cccc(C(=O)O)c1","3,3′-[(chloroacetyl)azanediyl]dibenzoic acid"),
    ("CC(=O)N(C1CCC(C(=O)O)CC1)C1CCC(C(=O)O)CC1","4,4′-(acetylazanediyl)di(cyclohexane-1-carboxylic acid)"),
    ("CC(=O)N(c1ccc(C(=O)O)c(Cl)c1)c1ccc(C(=O)O)c(Cl)c1","4,4′-(acetylazanediyl)bis(2-chlorobenzoic acid)"),
];
#[test]
fn successful_multiplication_cannot_skip_unimplemented_phane_competition() {
    // P-51.3.2: four rings, terminal parent units and a seven-node
    // linking system require phane applicability before asserting PIN.
    let target=smiles::parse_smiles("O=C(C(c1ccccc1)c1ccccc1)N(c1ccc(C(=O)O)cc1)c1ccc(C(=O)O)cc1").unwrap();
    let result=structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred});
    assert!(result.is_err(),"a constructed multiplicative name cannot prove the missing competing method: {result:?}");
}
#[test]
fn basic_multiplication_disambiguates_dec_and_numerical_parent_stems() {
    for (s,n,wrong) in [
        ("CC(=O)N(CCCCCCCCCC(=O)O)CCCCCCCCCC(=O)O","10,10′-(acetylazanediyl)di(decanoic acid)","10,10′-(acetylazanediyl)didecanoic acid"),
        ("CC(=O)N(CCCCCCCCCCCCC(=O)O)CCCCCCCCCCCCC(=O)O","13,13′-(acetylazanediyl)di(tridecanoic acid)","13,13′-(acetylazanediyl)ditridecanoic acid"),
    ] {
        let target=smiles::parse_smiles(s).unwrap();
        assert_eq!(structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Systematic}).unwrap().name,n);
        let input=NameInput {name:n.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)};
        let a=analyze_name(&input,&Default::default()).unwrap();assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());assert!(a.input_requirement.is_ok());
        let a=analyze_name(&NameInput {name:wrong.into(),..input},&Default::default()).unwrap();assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());assert!(a.input_requirement.is_err());
    }
}
#[test]
fn mixed_benzene_encodings_are_the_same_actual_parent_units() {
    let g=smiles::parse_smiles("CC(=O)N(c1ccc(C(=O)O)cc1)C1=CC=C(C(=O)O)C=C1").unwrap();
    let plan=english::n_parent_link::plan_n_acyl_parent_links(&g).unwrap().expect("aromatic and Kekule parents are chemically identical");
    assert!(plan.graph().is_isomorphic_to(&g).unwrap());
    assert_eq!(plan.render(NameKind::Preferred).unwrap().name,CASES[0].1);
}
#[test]
fn actual_equivalent_acid_parents_share_the_n_acyl_link() {
    for &(s,n) in CASES {
        let g=smiles::parse_smiles(s).unwrap();
        let plan=english::n_parent_link::plan_n_acyl_parent_links(&g).unwrap_or_else(|e|panic!("{n}: {e:?}")).unwrap_or_else(||panic!("no actual plan {n}"));
        assert!(plan.graph().is_isomorphic_to(&g).unwrap());assert_eq!(plan.parents.len(),2);
        assert_eq!(plan.render(NameKind::Preferred).unwrap().name,n);
        assert_eq!(structure_to_name(&g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,n);
        let input=NameInput {name:n.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
        let a=analyze_name(&input,&Default::default()).unwrap_or_else(|e|panic!("{n}: {e:?}"));
        assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&g).unwrap(),"{n}");
        assert_eq!(a.supplied.designation,Some(D::Preferred),"{n}");assert!(a.input_requirement.is_ok(),"{n}");
        assert!(chemistry::same_benzene_core_representation(&name_to_structure(&input).unwrap().graph,&g).unwrap());
    }
}
#[test]
fn chain_multiplication_preserves_general_use_without_inventing_pin() {
    for (i,(s,n,pin)) in [
        ("CC(=O)N(CC(=O)O)CC(=O)O","2,2′-(acetylazanediyl)diacetic acid",false),
        ("CC(=O)N(CCC(=O)O)CCC(=O)O","3,3′-(acetylazanediyl)dipropanoic acid",false),
        ("CC(=O)N(C(C)C(=O)O)C(C)C(=O)O","2,2′-(acetylazanediyl)dipropanoic acid",false),
        ("CC(=O)N(CCCC(=O)O)CCCC(=O)O","4,4′-(acetylazanediyl)dibutanoic acid",true),
    ].into_iter().enumerate() {
        let target=smiles::parse_smiles(s).unwrap();
        let named=structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Systematic}).unwrap_or_else(|e|panic!("{n}: {e:?}"));
        assert_eq!(named.name,n);assert_eq!(named.iupac_designation(),pin.then_some(D::Preferred));
        let preferred=structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred});
        if pin {assert_eq!(preferred.unwrap().name,n);}
        else if i==1 {assert!(matches!(preferred,Err(NamingFailure::Unsupported {rule_area,..}) if rule_area.contains("P-100")));}
        else {assert!(matches!(preferred,Err(NamingFailure::Unresolved {..})));}
        let input=NameInput {name:n.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)};
        let a=analyze_name(&input,&Default::default()).unwrap_or_else(|e|panic!("{n}: {e:?}"));
        assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());assert!(a.input_requirement.is_ok(),"{n}: {:?}",a.supplied);
        assert_eq!(a.supplied.designation,pin.then_some(D::Preferred));assert!(name_to_structure(&input).is_ok());
    }
}
#[test]
fn nonidentical_junction_general_source_has_its_own_full_graph() {
    let target=smiles::parse_smiles("CC(=O)N(c1ccccc1C(=O)O)c1ccc(C(=O)O)cc1").unwrap();
    let input=NameInput {name:"2,4′-(acetylazanediyl)dibenzoic acid".into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)};
    let a=analyze_name(&input,&Default::default()).unwrap();
    assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&target).unwrap());
    assert_eq!(a.supplied.designation,Some(D::GeneralSystematic));assert!(a.input_requirement.is_ok());
    assert!(name_to_structure(&input).is_ok());
    assert!(name_to_structure(&NameInput {kind:Some(NameKind::Preferred),..input}).is_err());
    for name in ["6,4′-(acetylazanediyl)dibenzoic acid","4,2′-(acetylazanediyl)dibenzoic acid"] {
        let input=NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)};
        let a=analyze_name(&input,&Default::default()).unwrap();
        assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&target).unwrap());
        assert_eq!(a.supplied.designation,None,"{name}");assert!(a.input_requirement.is_err(),"{name}");
    }
}
#[test]
fn source_writing_and_equivalent_ring_numbering_do_not_borrow_pin() {
    for (name,target) in [
        ("6,6′-(propanoylazanediyl)dibenzoic acid",CASES[1].0),
        ("04,04′-(acetylazanediyl)dibenzoic acid",CASES[0].0),
        ("4,4′-(acetylazanediyl)bis(benzoic acid)",CASES[0].0),
    ] {
        let input=NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
        let a=analyze_name(&input,&Default::default()).unwrap_or_else(|e|panic!("{name}: {e:?}"));
        assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&smiles::parse_smiles(target).unwrap()).unwrap());
        assert_eq!(a.supplied.designation,None,"{name}");assert!(a.input_requirement.is_err(),"{name}");
    }
}
#[test]
fn complete_maps_survive_arbitrary_atom_bond_and_identifier_storage() {
    let original=smiles::parse_smiles(CASES[4].0).unwrap();
    for seed in 0..24usize {
        let mut g=original.clone();let ids=g.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("parent-{seed}-{}",i*17+13))).collect::<std::collections::BTreeMap<_,_>>();
        for a in &mut g.atoms {a.id=ids[&a.id].clone();}
        for b in &mut g.bonds {b.atoms=[ids[&b.atoms[0]].clone(),ids[&b.atoms[1]].clone()];b.atoms.reverse();}
        for c in &mut g.components {c.atoms=c.atoms.iter().map(|a|ids[a].clone()).collect();c.atoms.reverse();}
        let mut state=seed as u64+123;
        for i in (1..g.atoms.len()).rev(){state=state.wrapping_mul(6364136223846793005).wrapping_add(1);g.atoms.swap(i,(state as usize)%(i+1));}
        g.bonds.rotate_left(seed%original.bonds.len());if seed%2==0{g.bonds.reverse();}
        g.validate().unwrap();assert!(original.is_isomorphic_to(&g).unwrap());
        let p=english::n_parent_link::plan_n_acyl_parent_links(&g).unwrap().unwrap();
        assert!(p.graph().is_isomorphic_to(&original).unwrap());assert_eq!(p.render(NameKind::Preferred).unwrap().name,CASES[4].1);
    }
}
#[test]
fn direct_carbamic_sites_do_not_become_multiplied_formic_acid() {
    let target=smiles::parse_smiles("CC(=O)N(C(=O)O)C(=O)O").unwrap();
    assert!(english::n_parent_link::plan_n_acyl_parent_links(&target).unwrap().is_none());
    let input=NameInput {name:"1,1′-(acetylazanediyl)diformic acid".into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)};
    let a=analyze_name(&input,&Default::default()).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());assert_eq!(a.supplied.designation,None);assert!(a.input_requirement.is_err());
}
