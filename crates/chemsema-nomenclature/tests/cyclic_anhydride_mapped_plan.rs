//! P-64.3.1/P-65.7.7: actual ring carbonyls and source qualification.
use chemsema_nomenclature::{*,english::general::NameDesignation as D};
const TARGETS:&[(&str,&str)]=&[
    ("O=C1OC(=O)C1","oxetane-2,4-dione"),
    ("O=C1OC(=O)CC1","oxolane-2,5-dione"),
    ("O=C1OC(=O)CCC1","oxane-2,6-dione"),
    ("O=C1OC(=O)C(C)C1","3-methyloxolane-2,5-dione"),
    ("O=C1OC(=O)C(Cl)C1","3-chlorooxolane-2,5-dione"),
    ("O=C1OC(=O)C(O)C1","3-hydroxyoxolane-2,5-dione"),
    ("O=C1OC(=O)C(CCO)C1","3-(2-hydroxyethyl)oxolane-2,5-dione"),
    ("O=C1OC(=O)C(N(C)C)C1","3-(dimethylamino)oxolane-2,5-dione"),
    ("O=C1OC(=O)C(Cl)C1Br","3-bromo-4-chlorooxolane-2,5-dione"),
    ("O=C1OC(=O)CCCCCCCC1","1-oxacycloundecane-2,11-dione"),
];
fn input(name:&str,kind:NameKind)->NameInput {NameInput{name:name.into(),kind:Some(kind),language:NamingLanguage::English}}
#[test]
fn actual_multiple_carbonyls_and_complete_children_use_the_public_plan() {
    let options=NamingOptions{kind:NameKind::Preferred,language:NamingLanguage::English};
    for &(smiles,name) in TARGETS {
        let target=smiles::parse_smiles(smiles).unwrap();
        let n=structure_to_name(&target,&options).unwrap();assert_eq!(n.name,name,"{smiles}");
        assert!(n.decisions.iter().any(|d|d.source_section.contains("P-65.7.7")));
        let a=analyze_name(&input(name,NameKind::Preferred),&Default::default()).unwrap_or_else(|err|panic!("{name}: {err:?}"));
        assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());
        assert_eq!(a.supplied.designation,Some(D::Preferred));assert!(a.input_requirement.is_ok());
        assert!(name_to_structure(&input(name,NameKind::Preferred)).unwrap().graph.is_isomorphic_to(&target).unwrap());
        assert!(name_to_structure_v2(&input(name,NameKind::Preferred)).unwrap().graph.is_isomorphic_to(&ChemicalGraphV2::from_v1(&target)).unwrap());
    }
}
#[test]
fn ordinary_diester_cannot_recount_a_cyclic_acid_backbone_as_two_alcohols() {
    let target=smiles::parse_smiles("O=C1OC(=O)C(O)C1").unwrap();
    let options=NamingOptions{kind:NameKind::Preferred,language:NamingLanguage::English};
    if let Ok(n)=structure_to_name(&target,&options) {
        assert_ne!(n.name,"dibutyl butanedioate");
        assert_eq!(n.name,"3-hydroxyoxolane-2,5-dione");
    }
    for smiles in ["COC(=O)CCC(=O)OC","CCOC(=O)CC(=O)OC"] {
        let target=smiles::parse_smiles(smiles).unwrap();
        let n=structure_to_name(&target,&options).unwrap();
        assert!(name_to_structure(&input(&n.name,NameKind::Preferred)).unwrap().graph.is_isomorphic_to(&target).unwrap());
    }
}

#[test]
fn cyclic_source_roles_and_writing_are_independent_of_generated_names() {
    for (name,smiles,designation) in [
        ("butanedioic anhydride","O=C1OC(=O)CC1",Some(D::GeneralSystematic)),
        ("methylsuccinic anhydride","CC1CC(=O)OC1=O",Some(D::GeneralSystematic)),
        ("ethylsuccinic anhydride","CCC1CC(=O)OC1=O",Some(D::GeneralSystematic)),
        ("bromosuccinic anhydride","BrC1CC(=O)OC1=O",Some(D::GeneralSystematic)),
        ("3-methylbutanedioic anhydride","CC1CC(=O)OC1=O",None),
        ("02-methylbutanedioic anhydride","CC1CC(=O)OC1=O",None),
        ("4-methylpentanedioic anhydride","CC1CCC(=O)OC1=O",None),
        ("succinic anhydride","O=C1OC(=O)CC1",Some(D::GeneralSystematic)),
        ("propanedioic anhydride","O=C1OC(=O)C1",Some(D::GeneralSystematic)),
        ("4-methyloxolane-2,5-dione","O=C1OC(=O)C(C)C1",None),
        ("4-bromo-3-chlorooxolane-2,5-dione","O=C1OC(=O)C(Cl)C1Br",None),
        ("3-methyl-oxolane-2,5-dione","O=C1OC(=O)C(C)C1",None),
        ("oxolane-02,5-dione","O=C1OC(=O)CC1",None),
        ("oxolane-5,2-dione","O=C1OC(=O)CC1",None),
        ("oxolane-2,4-dione","O=C1OCC(=O)C1",None),
    ] {
        let target=smiles::parse_smiles(smiles).unwrap();
        let a=analyze_name(&input(name,NameKind::Preferred),&Default::default()).unwrap_or_else(|err|panic!("{name}: {err:?}"));
        assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap(),"{name}");
        assert_eq!(a.supplied.designation,designation,"{name}");assert!(a.input_requirement.is_err(),"{name}");
        assert_eq!(name_to_structure(&input(name,NameKind::Systematic)).is_ok(),designation.is_some(),"{name}");
    }
}

#[test]
fn physical_ring_numbering_uses_complete_prefixes_and_chemical_symmetry() {
    let options=NamingOptions{kind:NameKind::Preferred,language:NamingLanguage::English};
    for &(smiles,name) in TARGETS {
        let target=smiles::parse_smiles(smiles).unwrap();
        for seed in 1..=6u64 {
            let mut g=target.clone();let mut state=seed;
            for i in (1..g.atoms.len()).rev() {state=state.wrapping_mul(6364136223846793005).wrapping_add(1);g.atoms.swap(i,state as usize%(i+1));}
            let ids=g.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("renamed-{seed}-{}",97-i))).collect::<std::collections::HashMap<_,_>>();
            for a in &mut g.atoms {a.id=ids[&a.id].clone();}
            g.bonds.reverse();for (i,b) in g.bonds.iter_mut().enumerate() {b.id=format!("edge-{seed}-{i}");for id in &mut b.atoms {*id=ids[id].clone();}b.atoms.swap(0,1);}
            for c in &mut g.components {c.id=format!("component-{seed}");for id in &mut c.atoms {*id=ids[id].clone();}}
            assert!(g.is_isomorphic_to(&target).unwrap());
            assert_eq!(structure_to_name(&g,&options).unwrap().name,name);
            assert_eq!(EnglishIupac2013GraphV2Engine.name_graph_v2(&ChemicalGraphV2::from_v1(&g),&options).unwrap().name,name);
        }
    }
    for smiles in ["O=C1OC(=O)C(C(=O)O)C1","O=C1OC(=O)CC1=O"] {
        let g=smiles::parse_smiles(smiles).unwrap();assert!(english::ester_owner::plan_cyclic(&g).unwrap().is_none());
    }
}
