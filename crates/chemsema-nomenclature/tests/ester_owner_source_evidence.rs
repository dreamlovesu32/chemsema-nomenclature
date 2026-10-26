//! P-65.2/P-65.6.3.3.7.2/.5: independent owner targets, shared source proof.
use chemsema_nomenclature::{*,english::{ester_owner as owner,general::NameDesignation as D}};
fn input(name:&str,kind:NameKind)->NameInput {NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(kind)}}
fn options()->NamingOptions {NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}}
#[test]
fn real_carbonic_and_cyclic_targets_use_owner_construction_in_both_interfaces() {
    for (smiles,name) in [
        ("COC(=S)SC","O,S-dimethyl carbonodithioate"),
        ("CCOC(=O)OCC","diethyl carbonate"),
        ("CCOC(=O)OC","ethyl methyl carbonate"),
        ("CCSC(=S)OC","S-ethyl O-methyl carbonodithioate"),
        ("OCCOC(=S)SCCO","O,S-bis(2-hydroxyethyl) carbonodithioate"),
        ("CC(C)OC(=S)SC(C)C","O,S-di(propan-2-yl) carbonodithioate"),
        ("S=C1OCCC1","oxolane-2-thione"),
        ("O=C1OCCC1","oxolan-2-one"),
        ("[Se]=C1OCCCC1","oxane-2-selone"),
    ] {
        let target=smiles::parse_smiles(smiles).unwrap();
        let source=owner::analyze_source(name).unwrap().unwrap();assert!(source.graph.is_isomorphic_to(&target).unwrap(),"{name}");
        assert_eq!(source.designation,Some(D::Preferred));
        let n=structure_to_name(&target,&options()).unwrap();assert_eq!(n.name,name);assert_eq!(n.iupac_designation(),Some(D::Preferred));
        let a=analyze_name(&input(name,NameKind::Preferred),&Default::default()).unwrap();assert!(a.input_requirement.is_ok(),"{name}: {:?}",a.supplied);
        assert_eq!(a.supplied.designation,Some(D::Preferred));assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());
        assert!(name_to_structure(&input(name,NameKind::Preferred)).unwrap().graph.is_isomorphic_to(&target).unwrap());
        assert!(name_to_structure_v2(&input(name,NameKind::Preferred)).unwrap().graph.is_isomorphic_to(&ChemicalGraphV2::from_v1(&target)).unwrap());
    }
}
#[test]
fn general_source_and_invalid_writing_keep_graphs_without_borrowed_preferred_status() {
    for (name,smiles,designation) in [
        ("butano-4-lactone","O=C1OCCC1",Some(D::GeneralSystematic)),
        ("tetrahydrofuran-2-one","O=C1OCCC1",Some(D::GeneralSystematic)),
        ("O,S-diisopropyl carbonodithioate","CC(C)OC(=S)SC(C)C",Some(D::GeneralSystematic)),
        ("S,O-dimethyl carbonodithioate","COC(=S)SC",None),
        ("O,S-di(2-hydroxyethyl) carbonodithioate","OCCOC(=S)SCCO",None),
        ("O,S-bis(propan-2-yl) carbonodithioate","CC(C)OC(=S)SC(C)C",None),
        ("O,S-bis2-hydroxyethyl carbonodithioate","OCCOC(=S)SCCO",Some(D::GeneralSystematic)),
        ("O,S-di(propan-3-yl) carbonodithioate","CCCOC(=S)SCCC",None),
        ("O,O-dimethyl carbonate","COC(=O)OC",None),
        ("oxolane-2-one","O=C1OCCC1",None),
        ("oxolane-5-thione","S=C1OCCC1",None),
    ] {
        let target=smiles::parse_smiles(smiles).unwrap();
        let a=analyze_name(&input(name,NameKind::Preferred),&Default::default()).unwrap();assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap(),"{name}");
        assert_eq!(a.supplied.designation,designation,"{name}");assert!(a.input_requirement.is_err());assert!(name_to_structure(&input(name,NameKind::Preferred)).is_err());
        assert_eq!(name_to_structure(&input(name,NameKind::Systematic)).is_ok(),designation.is_some(),"{name}");
        if designation.is_none() {assert!(a.supplied.qualification_issue.is_some());}
    }
}
#[test]
fn interpreted_nonlactone_pseudoketone_keeps_its_owning_boundary_and_structure() {
    let a=analyze_name(&input("oxolane-3-thione",NameKind::Preferred),&Default::default()).unwrap();
    let target=smiles::parse_smiles("S=C1COCC1").unwrap();assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());
    assert_eq!(a.supplied.designation,None);assert!(a.input_requirement.is_err());
    assert!(a.supplied.qualification_issue.as_ref().is_some_and(|e|format!("{e:?}").contains("P-65")));
}

#[test]
fn complete_owner_maps_and_evidence_survive_arbitrary_storage_and_ids() {
    for (smiles,name) in [
        ("COC(=S)SC","O,S-dimethyl carbonodithioate"),
        ("CCSC(=S)OC","S-ethyl O-methyl carbonodithioate"),
        ("OCCOC(=S)SCCO","O,S-bis(2-hydroxyethyl) carbonodithioate"),
        ("S=C1OCCC1","oxolane-2-thione"),
        ("O=C1OCCCCCCCCCC1","1-oxacyclododecan-2-one"),
    ] {
        let target=smiles::parse_smiles(smiles).unwrap();
        for seed in 1..=12usize {
            let mut g=target.clone();let ids=g.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("key{}",i*47+seed*17))).collect::<std::collections::HashMap<_,_>>();
            for a in &mut g.atoms {a.id=ids[&a.id].clone();}
            for b in &mut g.bonds {b.atoms=b.atoms.clone().map(|a|ids[&a].clone());if seed%2==1 {b.atoms.swap(0,1);}}
            for c in &mut g.components {c.atoms=c.atoms.iter().map(|a|ids[a].clone()).collect();c.atoms.reverse();}
            let mut state=seed as u64;for i in (1..g.atoms.len()).rev() {state=state.wrapping_mul(6364136223846793005).wrapping_add(1);g.atoms.swap(i,state as usize%(i+1));}g.bonds.reverse();
            if seed%2==0 {g.assumptions.push(graph::GraphAssumptionV1 {code:"source-name".into(),detail:Some("irrelevant source label".into())});}
            assert!(g.is_isomorphic_to(&target).unwrap());assert_eq!(structure_to_name(&g,&options()).unwrap().name,name);
            assert_eq!(EnglishIupac2013GraphV2Engine.name_graph_v2(&ChemicalGraphV2::from_v1(&g),&options()).unwrap().name,name);
        }
        let a=analyze_name(&input(name,NameKind::Preferred),&Default::default()).unwrap();
        assert!(a.supplied.evidence.iter().any(|e|e.summary.contains("mapped")));
        assert_eq!(owner::analyze_source(name).unwrap().unwrap().construction.unwrap().graph(),&a.parsed.graph);
    }
}

#[test]
fn malformed_carrier_count_cannot_recover_a_legacy_preferred_hint() {
    let name="O,S,S-trimethyl carbonodithioate";
    assert_eq!(english::general::qualified_public_name_designation(name,NameKind::Preferred),None);
    assert!(name_to_structure(&input(name,NameKind::Preferred)).is_err());
    assert!(name_to_structure(&input(name,NameKind::Systematic)).is_err());
}

#[test]
fn noncanonical_numeric_source_tokens_keep_structure_without_name_qualification() {
    // P-14.3.1/P-65.6.3.5.1: converting a numeric token is not proof
    // that its written locant qualifies as either Preferred or General.
    for (stem,suffix,smiles) in [("oxolane","thione","S=C1OCCC1"),("oxolan","one","O=C1OCCC1"),("tetrahydrofuran","one","O=C1OCCC1")] {
        let target=smiles::parse_smiles(smiles).unwrap();
        for number in ["02","+2","0002"] {
            let name=format!("{stem}-{number}-{suffix}");
            let source=owner::analyze_source(&name).unwrap().unwrap();
            assert!(source.graph.is_isomorphic_to(&target).unwrap());
            assert_eq!(source.designation,None,"{name}");
            for kind in [NameKind::Preferred,NameKind::Systematic] {
                let a=analyze_name(&input(&name,kind),&Default::default()).unwrap();
                assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());
                assert_eq!(a.supplied.designation,None,"{name}");
                assert!(a.input_requirement.is_err());assert!(a.supplied.qualification_issue.is_some());
                assert!(name_to_structure(&input(&name,kind)).is_err());
                assert!(name_to_structure_v2(&input(&name,kind)).is_err());
            }
        }
    }
}
