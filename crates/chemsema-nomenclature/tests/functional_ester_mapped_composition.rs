//! P-65.6.3.3.7.1: actual double element and actual organyl carrier compose.
use chemsema_nomenclature::{*,english::{self,plan::{GroupRole,SubstituentStructure}},chemistry::FunctionalOccurrence};
fn options()->NamingOptions {NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}}
fn input(s:&str)->NameInput {NameInput {name:s.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}}

#[test]
fn principal_functional_esters_use_the_common_actual_site_and_direct_ast() {
    for (smiles,name,double,carrier) in [
        ("CCCCCC(=O)SCC","S-ethyl hexanethioate",8,16),
        ("CC(=O)SCC","S-ethyl ethanethioate",8,16),
        ("CC(=S)OCC","O-ethyl ethanethioate",16,8),
        ("CCCCCC(=[Se])OCC","O-ethyl hexaneselenoate",34,8),
        ("CC(=S)SCC","S-ethyl ethane(dithioate)",16,16),
        ("CC(=[Se])SCC","S-ethyl ethaneselenothioate",34,16),
        ("CC(=S)[Se]CC","Se-ethyl ethaneselenothioate",16,34),
        ("CC(=S)OCCO","O-(2-hydroxyethyl) ethanethioate",16,8),
        ("CC(=S)OCCN(C)C","O-[2-(dimethylamino)ethyl] ethanethioate",16,8),
        ("CC(=S)OC(C)(C)C","O-tert-butyl ethanethioate",16,8),
        ("C=CC(=S)OCC","O-ethyl prop-2-enethioate",16,8),
        ("CC(C)C(=S)OCC","O-ethyl 2-methylpropanethioate",16,8),
        ("CCOC(=S)c1ccccc1","O-ethyl benzenecarbothioate",16,8),
    ] {
        // Literal structural input is independent of the name parser.
        let g=smiles::parse_smiles(smiles).unwrap();
        let p=english::plan::plan_organic_graph(&g).unwrap().unwrap().structure.unwrap();
        assert_eq!(p.graph(),&g);
        assert!(p.groups().iter().any(|g|g.role==GroupRole::PrincipalEster&&matches!(g.occurrence,FunctionalOccurrence::ChalcogenEster {..})));
        assert_eq!(p.render().unwrap().name,name);
        let ast=english::organic_parser::parse_organic_name(name).unwrap().unwrap().ast;
        assert!(matches!(ast.principal,english::organic_parser::OrganicPrincipalAst::Ester {double_chalcogen,carrier:c,..} if double_chalcogen==double&&c==carrier));
        let n=structure_to_name(&g,&options()).unwrap();assert_eq!(n.name,name);
        assert!(name_to_structure(&input(name)).unwrap().graph.is_isomorphic_to(&g).unwrap(),"{name}");
        let a=analyze_name(&input(name),&Default::default()).unwrap();assert!(a.input_requirement.is_ok(),"{name}: {:?}",a.supplied);
        assert_eq!(n.iupac_designation(),a.supplied.designation);
    }
}

#[test]
fn element_attachment_and_source_properties_cannot_be_borrowed_from_the_parent() {
    let a=name_to_structure(&input("S-ethyl ethanethioate")).unwrap().graph;
    let b=name_to_structure(&input("O-ethyl ethanethioate")).unwrap().graph;
    assert!(!a.is_isomorphic_to(&b).unwrap());
    let cases=[
        ("O-isopropyl ethanethioate","CC(=S)OC(C)C",Some(english::general::NameDesignation::GeneralSystematic)),
        ("O-(2-(dimethylamino)ethyl) ethanethioate","CC(=S)OCCN(C)C",None),
    ];
    for (source,smiles,designation) in cases {
        let target=smiles::parse_smiles(smiles).unwrap();
        let a=analyze_name(&input(source),&Default::default()).unwrap();assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());
        assert_eq!(a.supplied.designation,designation);assert!(a.input_requirement.is_err());
        assert!(name_to_structure(&input(source)).is_err());
        let general=NameInput {kind:Some(NameKind::Systematic),..input(source)};
        assert_eq!(name_to_structure(&general).is_ok(),designation.is_some());
    }
    assert!(name_to_structure(&input("Se-ethyl ethanethioate")).is_err());
    assert!(name_to_structure(&input("ethyl ethanethioate")).is_err());
}

#[test]
fn arbitrary_storage_and_ids_preserve_actual_ester_elements_in_v1_and_v2() {
    for (smiles,name) in [
        ("CC(=[Se])SCC","S-ethyl ethaneselenothioate"),
        ("CC(=S)OCCN(C)C","O-[2-(dimethylamino)ethyl] ethanethioate"),
        ("O=C(O)CCC(=S)SCC","4-(ethylsulfanyl)-4-sulfanylidenebutanoic acid"),
        ("[Li+].[O-]C(=O)CCC(=S)OCC","lithium 4-ethoxy-4-sulfanylidenebutanoate"),
    ] {
        let original=smiles::parse_smiles(smiles).unwrap();
        for seed in 1..=12usize {
            let mut g=original.clone();let ids=g.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("key{}",i*47+seed*17))).collect::<std::collections::HashMap<_,_>>();
            for a in &mut g.atoms {a.id=ids[&a.id].clone();}
            for b in &mut g.bonds {b.atoms=b.atoms.clone().map(|a|ids[&a].clone());if seed%2==1 {b.atoms.swap(0,1);}}
            for c in &mut g.components {c.atoms=c.atoms.iter().map(|a|ids[a].clone()).collect();c.atoms.reverse();}g.components.reverse();
            if seed%2==0 {g.assumptions.push(graph::GraphAssumptionV1 {code:"source-name".into(),detail:Some("O-ethyl ethanethioate".into())});}
            let mut state=seed as u64;for i in (1..g.atoms.len()).rev() {state=state.wrapping_mul(6364136223846793005).wrapping_add(1);g.atoms.swap(i,state as usize%(i+1));}g.bonds.reverse();
            assert!(g.is_isomorphic_to(&original).unwrap());
            assert_eq!(structure_to_name(&g,&options()).unwrap().name,name);
            assert_eq!(EnglishIupac2013GraphV2Engine.name_graph_v2(&ChemicalGraphV2::from_v1(&g),&options()).unwrap().name,name);
        }
    }
}

#[test]
fn local_facts_do_not_flatten_carbonic_peroxy_or_cyclic_ester_owners() {
    for smiles in ["COC(=S)SC","CC(=S)OOC","S=C1OCCC1"] {
        let g=smiles::parse_smiles(smiles).unwrap();
        assert!(english::plan::plan_organic_graph(&g).unwrap().is_none(),"{smiles}");
    }
}

#[test]
fn actual_double_chalcogen_and_carrier_remain_subordinate_to_free_acid_and_actual_anion() {
    for (smiles,name) in [
        ("O=C(O)CCC(=S)OCC","4-ethoxy-4-sulfanylidenebutanoic acid"),
        ("O=C(O)CCC(=S)SCC","4-(ethylsulfanyl)-4-sulfanylidenebutanoic acid"),
        ("O=C(O)CCC(=[Se])OCC","4-ethoxy-4-selanylidenebutanoic acid"),
        ("[Li+].[O-]C(=O)CCC(=S)OCC","lithium 4-ethoxy-4-sulfanylidenebutanoate"),
    ] {
        let g=smiles::parse_smiles(smiles).unwrap();
        if g.components.len()==1 {
            let p=english::plan::plan_organic_graph(&g).unwrap().unwrap().structure.unwrap();assert_eq!(p.graph(),&g);
            assert!(p.groups().iter().any(|g|g.role==GroupRole::EsterPrefix));
            assert!(p.substituents().iter().any(|s|matches!(s.structure,SubstituentStructure::Chalcogenylidene {..})));
        }
        assert_eq!(structure_to_name(&g,&options()).unwrap().name,name);
        let parsed=name_to_structure(&input(name)).unwrap();assert!(parsed.graph.is_isomorphic_to(&g).unwrap(),"{name}");
        assert!(name_to_structure_v2(&input(name)).unwrap().graph.is_isomorphic_to(&ChemicalGraphV2::from_v1(&g)).unwrap());
    }
}
