//! P-68.3.1.1.1.2/P-29/P-56/P-57: independent full molecular targets.
use chemsema_nomenclature::*;
fn pair(s:&str,n:&str) {
    let g=smiles::parse_smiles(s).unwrap();
    let p=english::functional_link::plan_hydroxylamine_links(&g).unwrap_or_else(|e|panic!("{n}: {e:?}")).unwrap();
    assert_eq!(p.graph(),&g);assert_eq!(p.render().unwrap().name,n);
    assert_eq!(structure_to_name(&g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,n);
    let i=NameInput {name:n.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
    let a=analyze_name(&i,&Default::default()).unwrap_or_else(|e|panic!("{n}: {e:?}"));
    assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&g).unwrap(),"{n}");
    assert_eq!(a.supplied.designation,Some(english::general::NameDesignation::Preferred),"{n}");assert!(a.input_requirement.is_ok());
    assert!(chemistry::same_benzene_core_representation(&name_to_structure(&i).unwrap().graph,&g).unwrap());
}
#[test]
fn monovalent_functional_parents_reuse_actual_carbon_residues() {
    for(s,n) in [("NOC","O-methylhydroxylamine"),("NOCCCCC","O-pentylhydroxylamine"),("NOc1ccccc1","O-phenylhydroxylamine"),("NOCCCl","O-(2-chloroethyl)hydroxylamine"),("NOC(C)C","O-(propan-2-yl)hydroxylamine"),("NOC=C","O-ethenylhydroxylamine")] {pair(s,n);}
}
#[test]
fn identical_functional_parents_reuse_one_complete_numbered_carbon_link() {
    for(s,n) in [
        ("NOCCON","O,O′-(ethane-1,2-diyl)bis(hydroxylamine)"),
        ("NOCCCON","O,O′-(propane-1,3-diyl)bis(hydroxylamine)"),
        ("CC(ON)CON","O,O′-(propane-1,2-diyl)bis(hydroxylamine)"),
        ("NOC(ON)C","O,O′-(ethane-1,1-diyl)bis(hydroxylamine)"),
        ("NOCON","O,O′-methylenebis(hydroxylamine)"),
        ("NOCC(ON)CON","O,O′,O′′-(propane-1,2,3-triyl)tris(hydroxylamine)"),
        ("C(ON)(ON)(ON)ON","O,O′,O′′,O′′′-methanetetrayltetrakis(hydroxylamine)"),
        ("NOC1CCC(ON)CC1","O,O′-(cyclohexane-1,4-diyl)bis(hydroxylamine)"),
        ("NOc1ccc(ON)cc1","O,O′-(1,4-phenylene)bis(hydroxylamine)"),
        ("NOc1c(C)cc(ON)cc1","O,O′-(2-methyl-1,4-phenylene)bis(hydroxylamine)"),
    ] {pair(s,n);}
    pair(&format!("NO{}ON","C".repeat(21)),"O,O′-(henicosane-1,21-diyl)bis(hydroxylamine)");
}
#[test]
fn genuine_general_linkers_and_wrong_numbering_preserve_full_graphs() {
    for(s,n,d) in [
        ("NOC(C)C","O-isopropylhydroxylamine",Some(english::general::NameDesignation::GeneralSystematic)),
        ("NOCCON","O,O′-ethylenebis(hydroxylamine)",Some(english::general::NameDesignation::GeneralSystematic)),
        ("NOCON","O,O′-methanediylbis(hydroxylamine)",Some(english::general::NameDesignation::GeneralSystematic)),
        ("NOc1ccc(ON)cc1","O,O′-(benzene-1,4-diyl)bis(hydroxylamine)",Some(english::general::NameDesignation::GeneralSystematic)),
        ("CC(ON)CON","O,O′-(propane-2,3-diyl)bis(hydroxylamine)",None),
    ] {
        let i=NameInput {name:n.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
        let a=analyze_name(&i,&Default::default()).unwrap_or_else(|e|panic!("{n}: {e:?}"));
        assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&smiles::parse_smiles(s).unwrap()).unwrap(),"{n}");
        assert_eq!(a.supplied.designation,d,"{n}");assert!(a.input_requirement.is_err());
        assert_eq!(name_to_structure(&NameInput {kind:Some(NameKind::Systematic),..i}).is_ok(),d.is_some(),"{n}");
    }
}
#[test]
fn single_oxygen_port_cannot_silently_reduce_carbon_free_valence_order() {
    for n in ["O-methylidenehydroxylamine","O-ethylidynehydroxylamine"] {
        assert!(matches!(analyze_name(&NameInput {name:n.into(),language:NamingLanguage::English,kind:None},&Default::default()),Err(NamingFailure::InvalidInput {..})),"{n}");
    }
    assert!(matches!(analyze_name(&NameInput {name:"O,O′-(ethane-1,2-diyl)tris(hydroxylamine)".into(),language:NamingLanguage::English,kind:None},&Default::default()),Err(NamingFailure::InvalidInput {..})));
}
#[test]
fn physical_ports_and_parent_maps_ignore_storage_and_survive_v2() {
    let g=smiles::parse_smiles("NOc1c(Cl)cc(ON)cc1").unwrap();let n="O,O′-(2-chloro-1,4-phenylene)bis(hydroxylamine)";
    let options=NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred};let mut seed=444u64;
    for _ in 0..12 {
        let mut p=g.clone();for i in (1..p.atoms.len()).rev(){seed=seed.wrapping_mul(6364136223846793005).wrapping_add(1);p.atoms.swap(i,seed as usize%(i+1));}
        let ids=p.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("functional-port-{i}"))).collect::<std::collections::BTreeMap<_,_>>();
        for a in &mut p.atoms {a.id=ids[&a.id].clone();}for (i,b) in p.bonds.iter_mut().enumerate(){b.id=format!("port-bond-{i}");b.atoms=b.atoms.clone().map(|a|ids[&a].clone());b.atoms.swap(0,1);}p.bonds.reverse();for c in &mut p.components {c.atoms=c.atoms.iter().rev().map(|a|ids[a].clone()).collect();}
        p.assumptions.push(graph::GraphAssumptionV1 {code:"fixture-name".into(),detail:Some("methane".into())});assert_eq!(structure_to_name(&p,&options).unwrap().name,n);
    }
    let v2=ChemicalGraphV2::from_v1(&g);assert_eq!(EnglishIupac2013GraphV2Engine.name_graph_v2(&v2,&options).unwrap().name,n);
    assert!(name_to_structure_v2(&NameInput {name:n.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap().graph.is_isomorphic_to(&v2).unwrap());
}
#[test]
fn functional_link_owner_keeps_other_functions_and_semantic_limits_visible() {
    for s in ["NOCCO","NOC(=O)C","[18NH2]OCCON","[NH3+]OCCON"] {
        let g=smiles::parse_smiles(s).unwrap();assert!(english::functional_link::plan_hydroxylamine_links(&g).unwrap().is_none(),"{s}");
    }
    let mut g=smiles::parse_smiles("NOCCON").unwrap();
    g.assumptions.push(graph::GraphAssumptionV1 {code:"iupac-p8-isotope-label".into(),detail:None});
    assert!(matches!(english::functional_link::plan_hydroxylamine_links(&g),Err(NamingFailure::Unsupported {..})));
}
