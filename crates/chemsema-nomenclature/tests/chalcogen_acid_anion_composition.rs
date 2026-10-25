//! Literal atom/edge targets, independent of the name interpreter under test.
use chemsema_nomenclature::{graph::*,*};

// An independently specified n-carbon acid chain with actual Ch= / Ch(-1)
// sites, optional terminal C(=O)-S-CH2-CH2-OH and a separate sodium ion.
fn target(n:usize,double:u8,single:u8,ester:bool,hydroxy_child:bool,hydroxy_parent:bool)->ChemicalGraphV1 {
    let mut z=vec![6;n];let mut edges=(0..n-1).map(|i|(i,i+1,1u8)).collect::<Vec<_>>();
    z.extend([double,single]);edges.extend([(0,n,2),(0,n+1,1)]);
    if ester {let j=z.len();z.extend([8,16,6,6]);edges.extend([(n-1,j,2),(n-1,j+1,1),(j+1,j+2,1),(j+2,j+3,1)]);
        if hydroxy_child {let k=z.len();z.push(8);edges.push((j+3,k,1));}}
    if hydroxy_parent {let k=z.len();z.push(8);edges.push((1,k,1));}
    let sodium=z.len();z.push(11);
    let atoms=z.into_iter().enumerate().map(|(i,atomic_number)|AtomV1 {
        id:format!("literal{i}"),atomic_number,isotope:None,formal_charge:if i==n+1 {-1}else if i==sodium {1}else{0},radical:RadicalState::None,
        implicit_hydrogens:if i==n+1||i==sodium {0}else {let v=if atomic_number==6 {4}else{2};v-edges.iter().filter(|(a,b,_)|*a==i||*b==i).map(|(_,_,k)|*k).sum::<u8>()},
    }).collect::<Vec<_>>();
    ChemicalGraphV1 {schema:CHEMICAL_GRAPH_V1_SCHEMA.into(),components:vec![
        ComponentV1 {id:"anion".into(),atoms:atoms[..sodium].iter().map(|a|a.id.clone()).collect(),count:1},
        ComponentV1 {id:"cation".into(),atoms:vec![atoms[sodium].id.clone()],count:1}],
        bonds:edges.into_iter().enumerate().map(|(i,(a,b,k))|BondV1 {id:format!("edge{i}"),atoms:[atoms[a].id.clone(),atoms[b].id.clone()],kind:if k==1 {BondKind::Single}else{BondKind::Double},dative_direction:None}).collect(),atoms,stereo:vec![],assumptions:vec![]}
}
fn options()->NamingOptions {NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}}
fn input(name:&str)->NameInput {NameInput {language:NamingLanguage::English,name:name.into(),kind:Some(NameKind::Preferred)}}

#[test]
fn actual_chalcogens_and_both_localized_contributors_share_the_source_name_without_graph_mutation() {
    for (a,b,suffix) in [(8,16,"thioate"),(16,16,"(dithioate)"),(8,34,"selenoate"),(34,34,"(diselenoate)"),(16,34,"selenothioate"),(8,52,"telluroate"),(52,52,"(ditelluroate)"),(16,52,"tellurothioate"),(34,52,"selenotelluroate")] {
        let canonical=target(3,a,b,false,false,false);
        let name=format!("sodium propane{suffix}");
        for (double,single) in if a==b {vec![(a,b)]}else{vec![(a,b),(b,a)]} {
            let g=target(3,double,single,false,false,false);let before=g.clone();
            let p=english::ionic_plan::plan_ionic_graph(&g).unwrap().expect("real mapped plan");assert_eq!(p.graph(),&before);
            let component=p.components().iter().find(|c|c.charge()<0).unwrap();
            let site=component.chalcogen_acid_site().unwrap();assert_eq!(site.double_atomic_number,double);assert_eq!(site.single_atomic_number,single);
            assert_eq!(component.ionic_site(),Some(site.single_chalcogen.as_str()));
            assert_eq!(g.atoms.iter().find(|x|x.id==site.single_chalcogen).unwrap().formal_charge,-1);
            let actual=structure_to_name(&g,&options()).unwrap();assert_eq!(actual.name,name);assert_eq!(g,before);
            assert_eq!(EnglishIupac2013GraphV2Engine.name_graph_v2(&ChemicalGraphV2::from_v1(&g),&options()).unwrap().name,name);
            assert_eq!(actual.warnings.iter().any(|w|w.contains("localized representative")),a!=b);
        }
        let analysis=analyze_name(&input(&name),&NameAnalysisOptions::default()).unwrap();
        assert!(analysis.input_requirement.is_ok(),"{name}: {:?}",analysis.supplied);
        assert_eq!(analysis.supplied.designation,Some(english::general::NameDesignation::Preferred));
        assert!(analysis.parsed.graph.is_isomorphic_to(&canonical).unwrap(),"complete localized representative: {name}");
        assert_eq!(analysis.parsed.warnings.iter().any(|w|w.contains("localized representative")),a!=b);
        let strict=name_to_structure(&input(&name)).unwrap();assert!(strict.graph.is_isomorphic_to(&canonical).unwrap());
        assert!(name_to_structure_v2(&input(&name)).unwrap().graph.is_isomorphic_to(&ChemicalGraphV2::from_v1(&canonical)).unwrap());
    }
}

#[test]
fn real_thioester_carrier_and_complete_functionalized_children_compose_with_anion_parent() {
    for (n,child,parent,name) in [
        (4,false,false,"sodium 4-(ethylsulfanyl)-4-oxobutanethioate"),
        (5,true,false,"sodium 5-[(2-hydroxyethyl)sulfanyl]-5-oxopentanethioate"),
        (5,true,true,"sodium 2-hydroxy-5-[(2-hydroxyethyl)sulfanyl]-5-oxopentanethioate"),
    ] {
        let g=target(n,8,16,true,child,parent);
        let n=structure_to_name(&g,&options()).unwrap_or_else(|e|panic!("{name}: {e:?}; ionic {:?}",english::ionic_plan::plan_ionic_graph(&g)));assert_eq!(n.name,name);
        let p=english::ionic_plan::plan_ionic_graph(&g).unwrap().unwrap();
        let reference=p.components().iter().find_map(|c|c.chalcogen_acid_site().and(c.organic_plan())).unwrap();
        assert!(reference.groups().iter().any(|g|g.role==english::plan::GroupRole::EsterPrefix&&matches!(g.occurrence,chemistry::FunctionalOccurrence::ChalcogenEster {..})));
        assert!(reference.substituents().iter().any(|s|matches!(&s.structure,english::plan::SubstituentStructure::ChalcogenEther {atomic_number:16,chalcogen,root,child,..} if child.attachment_atom==*root&&child.parent_atom==*chalcogen)));
        let parsed=analyze_name(&input(name),&NameAnalysisOptions::default()).unwrap();assert!(parsed.input_requirement.is_ok(),"{:?}",parsed.supplied);assert!(parsed.parsed.graph.is_isomorphic_to(&g).unwrap());
    }
}

#[test]
fn retained_reference_does_not_leak_and_nonpreferred_child_keeps_its_general_status() {
    for (n,name) in [(1,"sodium methanethioate"),(2,"sodium ethanethioate")] {
        let g=target(n,8,16,false,false,false);assert_eq!(structure_to_name(&g,&options()).unwrap().name,name);
        let a=analyze_name(&input(name),&NameAnalysisOptions::default()).unwrap();assert!(a.input_requirement.is_ok());
        assert_eq!(a.supplied.is_retained,Some(false));assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
    }
    let name="sodium 4-[(ethan-1-yl)sulfanyl]-4-oxobutanethioate";
    let a=analyze_name(&input(name),&NameAnalysisOptions::default()).unwrap();assert!(a.input_requirement.is_err());
    assert!(a.parsed.graph.is_isomorphic_to(&target(4,8,16,true,false,false)).unwrap());
    assert_eq!(a.supplied.designation,Some(english::general::NameDesignation::GeneralSystematic));
    let mut general=input(name);general.kind=Some(NameKind::Systematic);assert!(name_to_structure(&general).is_ok());
    let wrong="sodium 4-[(ethan-2-yl)sulfanyl]-4-oxobutanethioate";
    let a=analyze_name(&input(wrong),&NameAnalysisOptions::default()).unwrap();assert!(a.input_requirement.is_err());
    assert!(a.parsed.graph.is_isomorphic_to(&target(4,8,16,true,false,false)).unwrap());assert_eq!(a.supplied.designation,None);
}

#[test]
fn wrong_sites_descriptors_and_missing_suffix_enclosures_cannot_borrow_pin() {
    let g=target(3,8,16,false,false,false);
    let mut isotopic=g.clone();isotopic.atoms[3].isotope=Some(18);
    assert!(english::ionic_plan::plan_ionic_graph(&isotopic).unwrap().is_none());
    let mut wrong=g;wrong.atoms[3].formal_charge=-1;wrong.atoms[4].formal_charge=0;wrong.atoms[4].implicit_hydrogens=1;
    assert!(english::ionic_plan::plan_ionic_graph(&wrong).unwrap().is_none());
    let a=analyze_name(&input("sodium propanedithioate"),&NameAnalysisOptions::default()).unwrap();
    assert!(a.input_requirement.is_err());assert!(a.parsed.graph.is_isomorphic_to(&target(3,16,16,false,false,false)).unwrap());
}

#[test]
fn standalone_and_actual_complete_component_counts_are_preserved() {
    let mut standalone=target(3,8,16,false,false,false);standalone.atoms.pop();standalone.components.pop();
    let name="propanethioate";assert_eq!(structure_to_name(&standalone,&options()).unwrap().name,name);
    let a=analyze_name(&input(name),&NameAnalysisOptions::default()).unwrap();assert!(a.input_requirement.is_ok());assert!(a.parsed.graph.is_isomorphic_to(&standalone).unwrap());
    let mut calcium=target(3,8,16,false,false,false);
    calcium.components[0].count=2;let c=calcium.atoms.last_mut().unwrap();c.atomic_number=20;c.formal_charge=2;
    let name="calcium dipropanethioate";assert_eq!(structure_to_name(&calcium,&options()).unwrap().name,name);
    let a=analyze_name(&input(name),&NameAnalysisOptions::default()).unwrap();assert!(a.input_requirement.is_ok());assert!(a.parsed.graph.is_isomorphic_to(&calcium).unwrap());
    // The two represented anions are not expanded or silently reduced.
    assert!(a.parsed.graph.components.iter().any(|c|c.count==2));
    let mut wrong=calcium;wrong.components[0].count=1;
    assert!(english::ionic_plan::plan_ionic_graph(&wrong).unwrap().is_none());
    let mut repeated=target(3,8,16,false,false,false);for c in &mut repeated.components {c.count=2;}
    let mut general=options();general.kind=NameKind::Systematic;
    let name=structure_to_name(&repeated,&general).unwrap().name;
    let mut supplied=input(&name);supplied.kind=Some(NameKind::Systematic);
    let a=analyze_name(&supplied,&NameAnalysisOptions::default()).unwrap();assert!(a.input_requirement.is_ok());
    assert_eq!(a.supplied.designation,Some(english::general::NameDesignation::GeneralSystematic));
    assert!(a.parsed.graph.is_isomorphic_to(&repeated).unwrap());
    assert!(structure_to_name(&repeated,&options()).is_err());
}

#[test]
fn existing_unsaturated_branched_and_aromatic_parents_consume_the_typed_suffix() {
    for (smiles,name) in [
        ("[Na+].CC=CC(=O)[S-]","sodium but-2-enethioate"),
        ("[Na+].CCCC(C)C(=O)[S-]","sodium 2-methylpentanethioate"),
        ("[Na+].O=C([S-])c1ccccc1","sodium benzenecarbothioate"),
        ("[Na+].O=C([S-])c1cccc(Cl)c1","sodium 3-chlorobenzenecarbothioate"),
        ("O=C(O)CCC(=O)SCC","4-(ethylsulfanyl)-4-oxobutanoic acid"),
    ] {
        // Literal independently supplied structure, not the name parser.
        let g=chemsema_nomenclature::smiles::parse_smiles(smiles).unwrap();
        let n=structure_to_name(&g,&options()).unwrap_or_else(|e|panic!("{name}: {e:?}; ionic {:?}",english::ionic_plan::plan_ionic_graph(&g)));assert_eq!(n.name,name);
        let a=analyze_name(&input(name),&NameAnalysisOptions::default()).unwrap();assert!(a.input_requirement.is_ok(),"{name}: {:?}",a.supplied);
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
        assert!(name_to_structure_v2(&input(name)).unwrap().graph.is_isomorphic_to(&ChemicalGraphV2::from_v1(&g)).unwrap());
    }
}

#[test]
fn arbitrary_storage_ids_and_component_order_keep_the_actual_charged_site() {
    for g in [target(4,8,16,true,false,false),target(4,16,8,true,false,false),target(5,8,16,true,true,true)] {
        let name=structure_to_name(&g,&options()).unwrap().name;
        for seed in 1..=10usize {
            let mut p=g.clone();let ids=p.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("key{}",i*37+seed*13))).collect::<std::collections::HashMap<_,_>>();
            for a in &mut p.atoms {a.id=ids[&a.id].clone();}
            for b in &mut p.bonds {b.atoms=b.atoms.clone().map(|a|ids[&a].clone());if seed%2==1 {b.atoms.swap(0,1);}}
            for c in &mut p.components {c.atoms=c.atoms.iter().map(|a|ids[a].clone()).collect();c.atoms.reverse();}
            p.components.reverse();let mut state=seed as u64;
            for i in (1..p.atoms.len()).rev() {state=state.wrapping_mul(6364136223846793005).wrapping_add(1);p.atoms.swap(i,state as usize%(i+1));}
            p.bonds.reverse();
            if seed%2==0 {p.assumptions.push(GraphAssumptionV1 {code:"source-name".into(),detail:Some("sodium acetate".into())});}
            let plan=english::ionic_plan::plan_ionic_graph(&p).unwrap().unwrap();assert_eq!(plan.graph(),&p);
            assert_eq!(structure_to_name(&p,&options()).unwrap().name,name);
            assert_eq!(EnglishIupac2013GraphV2Engine.name_graph_v2(&ChemicalGraphV2::from_v1(&p),&options()).unwrap().name,name);
        }
    }
}
