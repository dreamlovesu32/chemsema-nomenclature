//! P-63.1.2/.4/P-44.1.1: complete real OH roles and source grammar.
use chemsema_nomenclature::{*,english::general::NameDesignation as D};
const TARGETS:&[(&str,&str)]=&[
    ("CCO","ethanol"),
    ("OCCCl","2-chloroethan-1-ol"),
    ("CC(O)C(=O)O","2-hydroxypropanoic acid"),
    ("O=C(O)c1ccc(Cl)cc1","4-chlorobenzoic acid"),
    ("CCOC(=O)c1ccc(Cl)cc1","ethyl 4-chlorobenzoate"),
    ("OCC(O)CCl","3-chloropropane-1,2-diol"),
    ("OCC(O)Cl","1-chloroethane-1,2-diol"),
    ("OCC(O)CO","propane-1,2,3-triol"),
    ("OCC=CCO","but-2-ene-1,4-diol"),
    ("OC1CCCCC1O","cyclohexane-1,2-diol"),
    ("Oc1c(O)c(Cl)ccc1","3-chlorobenzene-1,2-diol"),
    ("OC(O)C","ethane-1,1-diol"),
    ("OC(CO)(CO)CO","2-(hydroxymethyl)propane-1,2,3-triol"),
    ("OCCC(CCCCCl)C(O)C","3-(4-chlorobutyl)pentane-1,4-diol"),
    ("OCC(N)CO","2-aminopropane-1,3-diol"),
    ("OCC(OC)CO","2-methoxypropane-1,3-diol"),
    ("OCC(O)C(=O)O","2,3-dihydroxypropanoic acid"),
    ("OCC(CO)(CO)CO","2,2-bis(hydroxymethyl)propane-1,3-diol"),
    ("Oc1c(O)c(O)c(O)c(O)c1O","benzenehexol"),
    ("OC(O)(O)O","methanetetrol"),
    ("OC=C","ethenol"),
    ("OC#C","ethynol"),
    ("OC(O)=C(O)O","ethenetetrol"),
    ("OC#CC=CCO","pent-3-en-1-yne-1,5-diol"),
    ("OC#CC(O)(O)O","propynetetrol"),
    ("OC(O)=C(O)C(O)(O)O","propenehexol"),
    ("OC(O)(O)C(O)=C(O)C(O)(O)O","but-2-eneoctol"),
    ("OC(O)=C(O)C(O)(O)C(O)(O)O","but-3-eneoctol"),
    ("OC#CC(O)(O)C(O)(O)O","but-3-ynehexol"),
    ("OC(O)=C(O)C(O)(O)C(O)(O)C(O)(O)O","pent-4-enedecol"),
    ("OC(O)=C(O)C#CC(O)(O)O","pent-4-en-2-ynehexol"),
 ];
fn input(name:&str,kind:NameKind)->NameInput {NameInput{name:name.into(),language:NamingLanguage::English,kind:Some(kind)}}
#[test]
fn actual_hydroxy_multiplicity_and_complete_children_share_public_forward_plan() {
    for &(smiles,name) in TARGETS {
        let g=smiles::parse_smiles(smiles).unwrap();
        let n=structure_to_name(&g,&NamingOptions{kind:NameKind::Preferred,language:NamingLanguage::English}).unwrap_or_else(|e|panic!("{smiles}: {e:?}"));
        assert_eq!(n.name,name,"{smiles}");
        if name.ends_with("ol") {let p=english::plan::plan_organic_graph(&g).unwrap().unwrap();assert_eq!(p.structure.as_ref().unwrap().render().unwrap().name,name);}
    }
}
#[test]
fn direct_suffix_sites_preserve_independent_complete_targets_and_source_qualification() {
    for &(smiles,name) in TARGETS {
        let g=smiles::parse_smiles(smiles).unwrap();let a=analyze_name(&input(name,NameKind::Preferred),&Default::default()).unwrap_or_else(|e|panic!("{name}: {e:?}"));
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap(),"{name}");
        assert!(matches!(a.supplied.designation,Some(D::Preferred|D::RetainedPreferred)),"{name}: {:?}",a.supplied);
        assert!(a.input_requirement.is_ok(),"{name}: {:?}",a.input_requirement);
        assert!(name_to_structure(&input(name,NameKind::Preferred)).unwrap().graph.is_isomorphic_to(&g).unwrap());
        assert!(name_to_structure_v2(&input(name,NameKind::Preferred)).unwrap().graph.is_isomorphic_to(&ChemicalGraphV2::from_v1(&g)).unwrap());
    }
}
#[test]
fn inferior_written_polyol_positions_preserve_their_graph_without_pin() {
    for (name,smiles) in [
        ("1-chloropropane-2,3-diol","OCC(O)CCl"),
        ("but-02-ene-1,4-diol","OCC=CCO"),
        ("buta-2-ene-1,4-diol","OCC=CCO"),
        ("pent-1-yne-3-ene-1,5-diol","OC#CC=CCO"),
        ("hexa-4,2-diene-1,6-diol","OCC=CC=CCO"),
        ("but-+2-ene-1,4-diol","OCC=CCO"),
        ("eth-1-enol","OC=C"),
        ("eth-1-ynol","OC#C"),
        ("eth-1-enetetrol","OC(O)=C(O)O"),
        ("prop-2-ynetetrol","OC#CC(O)(O)O"),
        ("prop-1-enehexol","OC(O)=C(O)C(O)(O)O"),
        ("3-(4-chlorobutyl)pentane-2,5-diol","OCCC(CCCCCl)C(O)C"),
        ("7-chloro-3-(1-hydroxyethyl)heptan-1-ol","OCCC(CCCCCl)C(O)C"),
        ("3-chloropropane-01,2-diol","OCC(O)CCl"),
        ("3-chloropropane-2,1-diol","OCC(O)CCl"),
        ("6-chlorobenzene-1,2-diol","Oc1c(O)c(Cl)ccc1"),
        ("cyclohexane-1,6-diol","OC1CCCCC1O"),
        ("methane-1,1,1,1-tetrol","OC(O)(O)O"),
        ("methanetetraol","OC(O)(O)O"),
        ("ethene-1,1,2,2-tetrol","OC(O)=C(O)O"),
        ("ethen-1-ol","OC=C"),
    ] {
        let g=smiles::parse_smiles(smiles).unwrap();let a=analyze_name(&input(name,NameKind::Preferred),&Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap(),"{name}");assert_eq!(a.supplied.designation,None,"{name}");assert!(a.input_requirement.is_err());
    }
    for name in ["propane-1,2-triol","ethane-1,1,1,1,1,1-hexol","cyclohexane-0,2-diol","eth-1,1,1,1,1,1-hexaene-1,2-diol"] {assert!(name_to_structure(&input(name,NameKind::Preferred)).is_err(),"{name}");}
}
#[test]
fn suffix_count_precedes_length_and_oh_on_every_child_survives_atom_ids_and_storage() {
    for &(smiles,name) in &TARGETS[5..] {
        let g=smiles::parse_smiles(smiles).unwrap();
        for seed in 1..=4u64 {
            let mut p=g.clone();let mut state=seed;
            for i in (1..p.atoms.len()).rev(){state=state.wrapping_mul(6364136223846793005).wrapping_add(1);p.atoms.swap(i,state as usize%(i+1));}
            let ids=p.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("other-{seed}-{i}"))).collect::<std::collections::HashMap<_,_>>();
            for a in &mut p.atoms {a.id=ids[&a.id].clone();}p.bonds.reverse();
            for b in &mut p.bonds {for id in &mut b.atoms {*id=ids[id].clone();}b.atoms.swap(0,1);}
            for c in &mut p.components {for id in &mut c.atoms {*id=ids[id].clone();}}
            assert!(p.is_isomorphic_to(&g).unwrap());
            assert_eq!(structure_to_name(&p,&NamingOptions{kind:NameKind::Preferred,language:NamingLanguage::English}).unwrap().name,name,"{smiles}");
        }
    }
}

#[test]
fn general_alcohol_class_uses_real_organyl_and_never_borrows_pin() {
    for (name,smiles) in [("methyl alcohol","CO"),("ethyl alcohol","CCO"),("tert-butyl alcohol","CC(C)(C)O"),("isopropyl alcohol","CC(O)C")] {
        let target=smiles::parse_smiles(smiles).unwrap();let a=analyze_name(&input(name,NameKind::Preferred),&Default::default()).unwrap();
        let general=structure_to_name(&target,&NamingOptions {kind:NameKind::Systematic,language:NamingLanguage::English}).unwrap();
        assert_eq!(general.kind,NameKind::Systematic);assert_eq!(general.iupac_designation(),Some(D::GeneralSystematic));
        assert!(name_to_structure(&input(&general.name,NameKind::Systematic)).unwrap().graph.is_isomorphic_to(&target).unwrap());
        assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());assert_eq!(a.supplied.designation,Some(D::GeneralSystematic));assert!(a.input_requirement.is_err());
        assert!(name_to_structure(&input(name,NameKind::Systematic)).unwrap().graph.is_isomorphic_to(&target).unwrap());
    }
    for name in ["but-02-en-1-yl alcohol","buta-2-en-1-yl alcohol","but-2-en-01-yl alcohol"] {
        let a=analyze_name(&input(name,NameKind::Systematic),&Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&smiles::parse_smiles("OCC=CC").unwrap()).unwrap());assert_eq!(a.supplied.designation,None,"{name}");assert!(a.input_requirement.is_err());
    }
    let a=analyze_name(&input("2-hydroxyethyl alcohol",NameKind::Preferred),&Default::default()).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&smiles::parse_smiles("OCCO").unwrap()).unwrap());assert_eq!(a.supplied.designation,None);
}

#[test]
fn full_occupation_omits_written_sites_after_suffix_first_numbering() {
    // P-14.4(c)/(e): written unsaturation must retain the direction
    // selected by real OH groups, even though their locants are omitted.
    for (name,smiles) in [
        ("but-1-eneoctol","OC(O)=C(O)C(O)(O)C(O)(O)O"),
        ("but-1-ynehexol","OC#CC(O)(O)C(O)(O)O"),
        ("pent-1-enedecol","OC(O)=C(O)C(O)(O)C(O)(O)C(O)(O)O"),
        ("pent-1-en-3-ynehexol","OC(O)=C(O)C#CC(O)(O)O"),
    ] {
        let target=smiles::parse_smiles(smiles).unwrap();
        let a=analyze_name(&input(name,NameKind::Preferred),&Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());
        assert_eq!(a.supplied.designation,None,"{name}");assert!(a.input_requirement.is_err());
        assert!(a.canonical.qualification_issue.is_none(),"the real graph has a preferred construction");
    }
}

#[test]
fn private_alkoxide_reference_preserves_real_word_qualification_and_raw_prefixes() {
    for (name,smiles) in [("methoxide","C[O-]"),("ethoxide","CC[O-]"),("2-chloroethoxide","ClCC[O-]")] {
        let a=analyze_name(&input(name,NameKind::Preferred),&Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&smiles::parse_smiles(smiles).unwrap()).unwrap());assert!(a.input_requirement.is_ok(),"{name}: {:?}",a.supplied);
    }
    let a=analyze_name(&input("02-chloroethoxide",NameKind::Preferred),&Default::default()).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&smiles::parse_smiles("ClCC[O-]").unwrap()).unwrap());assert_eq!(a.supplied.designation,None);
    let a=analyze_name(&input("methan-1-ol",NameKind::Preferred),&Default::default()).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&smiles::parse_smiles("CO").unwrap()).unwrap());assert_eq!(a.supplied.designation,None);
    let a=analyze_name(&input("2-bromophenol",NameKind::Preferred),&Default::default()).unwrap();assert_eq!(a.supplied.designation,Some(D::Preferred));
    let a=analyze_name(&input("phenol",NameKind::Preferred),&Default::default()).unwrap();assert_eq!(a.supplied.designation,Some(D::RetainedPreferred));
}
