//! P-63.2.2/P-57.4: independent carrier, root and complete child inventories.
use chemsema_nomenclature::{graph::*, *};

// kind1 acid,2 amide,3 nitrile,4 ester,5 N-substituted amide.
// side0 ethyl,1 hydroxyethyl,2 chloroethyl,3 2-methylpropyl,
// 4 allyl,5 methoxyethyl,6 oxoethyl,7 aminoethyl.
fn target(kind:u8,carrier:u8,side:u8,repeat:bool)->ChemicalGraphV1 {
    let n=if kind>=4 {2}else{4};let mut z=vec![6;n];
    let mut e=(0..n-1).map(|i|(i,i+1,BondKind::Single)).collect::<Vec<_>>();
    let a=z.len();z.push(if kind==3 {7}else{8});e.push((0,a,if kind==3 {BondKind::Triple}else{BondKind::Double}));
    let mut roots=vec![n-1];
    if kind!=3 {let a=z.len();z.push(if kind==2||kind==5 {7}else{8});e.push((0,a,BondKind::Single));
        if kind>=4 {let c=z.len();z.push(6);e.push((a,c,BondKind::Single));let d=z.len();z.push(6);e.push((c,d,BondKind::Single));roots=vec![d];}
    }
    if repeat {roots.push(n-2);}
    for c in roots {
        let ch=z.len();z.push(carrier);e.push((c,ch,BondKind::Single));
        let r=z.len();z.push(6);e.push((ch,r,BondKind::Single));
        let q=z.len();z.push(6);e.push((r,q,BondKind::Single));
        match side {
            0=>{},
            1|2|6|7=>{let a=z.len();z.push(match side {2=>17,7=>7,_=>8});e.push((q,a,if side==6 {BondKind::Double}else{BondKind::Single}));},
            3=>{for _ in 0..2 {let a=z.len();z.push(6);e.push((q,a,BondKind::Single));}},
            4=>{let a=z.len();z.push(6);e.push((q,a,BondKind::Double));},
            8|9=>{let a=z.len();z.push(6);e.push((r,a,BondKind::Single));if side==9 {let b=z.len();z.push(6);e.push((q,b,BondKind::Single));}},
            5=>{let a=z.len();z.push(8);e.push((q,a,BondKind::Single));let b=z.len();z.push(6);e.push((a,b,BondKind::Single));},
            _=>unreachable!(),
        }
    }
    let atoms=z.iter().enumerate().map(|(i,&atomic_number)| {
        let used=e.iter().filter(|(a,b,_)|*a==i||*b==i).map(|(_,_,k)|match k {BondKind::Single=>1,BondKind::Double=>2,BondKind::Triple=>3,_=>unreachable!()}).sum::<u8>();
        let normal=match atomic_number {6=>4,7=>3,8|16|34|52=>2,17=>1,_=>unreachable!()};
        AtomV1 {id:format!("literal{i}"),atomic_number,implicit_hydrogens:normal-used,formal_charge:0,isotope:None,radical:RadicalState::None}
    }).collect::<Vec<_>>();
    let g=ChemicalGraphV1 {schema:CHEMICAL_GRAPH_V1_SCHEMA.into(),components:vec![ComponentV1 {id:"whole".into(),atoms:atoms.iter().map(|a|a.id.clone()).collect(),count:1}],bonds:e.iter().enumerate().map(|(i,(a,b,k))|BondV1 {id:format!("edge{i}"),atoms:[atoms[*a].id.clone(),atoms[*b].id.clone()],kind:*k,dative_direction:None}).collect(),atoms,stereo:vec![],assumptions:vec![]};g.validate().unwrap();g
}
fn cases()->Vec<(u8,ChemicalGraphV1,&'static str)> {vec![
    (1,target(1,8,0,false),"4-ethoxybutanoic acid"),
    (1,target(1,8,8,false),"4-[(propan-2-yl)oxy]butanoic acid"),
    (1,target(1,8,9,false),"4-[(butan-2-yl)oxy]butanoic acid"),
    (1,target(1,8,1,false),"4-(2-hydroxyethoxy)butanoic acid"),
    (2,target(2,16,1,false),"4-[(2-hydroxyethyl)sulfanyl]butanamide"),
    (2,target(2,34,1,false),"4-[(2-hydroxyethyl)selanyl]butanamide"),
    (2,target(2,52,1,false),"4-[(2-hydroxyethyl)tellanyl]butanamide"),
    (2,target(2,8,2,false),"4-(2-chloroethoxy)butanamide"),
    (1,target(1,8,3,false),"4-(2-methylpropoxy)butanoic acid"),
    (2,target(2,8,4,false),"4-[(prop-2-en-1-yl)oxy]butanamide"),
    (1,target(1,8,5,false),"4-(2-methoxyethoxy)butanoic acid"),
    (4,target(4,8,1,false),"2-(2-hydroxyethoxy)ethyl acetate"),
    (5,target(5,8,1,false),"N-[2-(2-hydroxyethoxy)ethyl]acetamide"),
    (3,target(3,8,1,false),"4-(2-hydroxyethoxy)butanenitrile"),
    (1,target(1,8,1,true),"3,4-bis(2-hydroxyethoxy)butanoic acid"),
    (2,target(2,8,6,false),"4-(2-oxoethoxy)butanamide"),
    (1,target(1,8,7,false),"4-(2-aminoethoxy)butanoic acid"),
]}
#[test]
fn complete_functional_children_compose_under_real_carriers_and_mothers() {
    let mut failures=Vec::new();
    for (kind,g,name) in cases() {
        let named=structure_to_name(&g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred});
        eprintln!("{name}: {}",named.as_ref().map(|n|n.name.as_str()).unwrap_or("failure"));
        if named.as_ref().map(|n|n.name.as_str())!=Ok(name) {failures.push(format!("{name}: {named:?}"));}
        if kind!=5 {match english::plan::plan_organic_graph(&g) {
            Ok(Some(p))=>{let p=p.structure.unwrap();assert_eq!(p.graph(),&g);if p.render().map(|n|n.name).as_deref()!=Ok(name) {failures.push(format!("shared render {name}"));}},
            _=>failures.push(format!("missing shared plan {name}")),
        }}
    }
    assert!(failures.is_empty(),"{}",failures.join("\n"));
}
#[test]
fn direct_carrier_ast_constructs_complete_independent_targets() {
    let mut missing=Vec::new();
    for (_,g,name) in cases() {
        match english::organic_parser::parse_organic_name(name) {
            Ok(Some(p))=>assert!(p.graph.is_isomorphic_to(&g).unwrap(),"direct {name}"),
            x=>{missing.push(format!("{name}: {x:?}"));continue;}
        }
        let p=name_to_structure(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap_or_else(|e|panic!("{name}: {e:?}"));assert!(p.graph.is_isomorphic_to(&g).unwrap(),"public {name}");
    }
    assert!(missing.is_empty(),"{}",missing.join("\n"));
}

#[test]
fn arbitrary_storage_and_ids_and_v2_preserve_carrier_children() {
    let options=NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred};
    for (_,g,name) in cases() {
        for seed in 1..=12usize {
            let mut p=g.clone();let ids=p.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("id_{}",(i*37+seed*13)%1009))).collect::<std::collections::HashMap<_,_>>();
            for a in &mut p.atoms {a.id=ids[&a.id].clone();}
            for b in &mut p.bonds {b.atoms=b.atoms.clone().map(|a|ids[&a].clone());if seed%2==0 {b.atoms.swap(0,1);}}
            for c in &mut p.components {c.atoms=c.atoms.iter().map(|a|ids[a].clone()).collect();c.atoms.reverse();}
            // Deterministic Fisher–Yates permutations, rather than only reversal.
            let mut state=(seed*991) as u64;
            for i in (1..p.atoms.len()).rev() {state=state.wrapping_mul(6364136223846793005).wrapping_add(1);p.atoms.swap(i,(state as usize)%(i+1));}
            let len=p.bonds.len();p.bonds.rotate_left(seed%len);
            assert_eq!(structure_to_name(&p,&options).unwrap().name,name);
            assert_eq!(EnglishIupac2013GraphV2Engine.name_graph_v2(&ChemicalGraphV2::from_v1(&p),&options).unwrap().name,name);
        }
        let parsed=name_to_structure_v2(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&ChemicalGraphV2::from_v1(&g)).unwrap());
    }
}

#[test]
fn shared_bridge_fact_keeps_ester_overlap_and_original_atoms() {
    use chemistry::{functional_occurrences,FunctionalOccurrence as F};
    let g=target(4,8,1,false);let facts=functional_occurrences(&g).unwrap();
    let bridges=facts.iter().filter_map(|f|match f {F::DivalentChalcogenBridge {chalcogen,carbons}=>Some((chalcogen,carbons)),_=>None}).collect::<Vec<_>>();
    assert_eq!(bridges.len(),2); // actual ester O and actual ether O
    let oxygen=facts.iter().find_map(|f|match f {F::Ester {oxygen,..}=>Some(oxygen),_=>None}).unwrap();
    assert!(bridges.iter().any(|(ch,_)|*ch==oxygen));
    for (ch,cs) in bridges {for c in cs {assert!(g.bonds.iter().any(|b|b.kind==BondKind::Single&&b.atoms.contains(ch)&&b.atoms.contains(c)));}}
}

#[test]
fn unrepresented_isotope_and_cyclic_reconnection_cannot_be_flattened() {
    let ordinary="4-(2-hydroxyethoxy)butanoic acid";
    let options=NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred};
    let mut isotope=target(1,8,1,false);
    isotope.atoms.iter_mut().find(|a|a.id=="literal7").unwrap().isotope=Some(13);
    // This migrated ordinary plan has no isotope owner. It must decline the
    // whole graph rather than silently discard isotope information.
    assert!(english::plan::plan_organic_graph(&isotope).unwrap().is_none());
    if let Ok(n)=structure_to_name(&isotope,&options) {assert_ne!(n.name,ordinary);}
    let mut ring=target(1,8,1,false);
    let last=ring.atoms.last_mut().unwrap();assert_eq!(last.atomic_number,8);last.implicit_hydrogens-=1;let oxygen=last.id.clone();
    ring.atoms[2].implicit_hydrogens-=1;
    ring.bonds.push(BondV1 {id:"real_closure".into(),atoms:[oxygen,ring.atoms[2].id.clone()],kind:BondKind::Single,dative_direction:None});
    ring.validate().unwrap();
    assert!(english::plan::plan_organic_graph(&ring).unwrap().is_none());
    if let Ok(n)=structure_to_name(&ring,&options) {assert_ne!(n.name,ordinary);}
}

#[test]
fn expanded_alkoxy_and_bad_child_root_keep_structure_separate_from_qualification() {
    use english::general::NameDesignation;
    for (name,qualified) in [
        ("4-[(2-hydroxyethyl)oxy]butanoic acid",true),
        ("4-[(1-hydroxyethan-2-yl)oxy]butanoic acid",false),
    ] {
        let g=target(1,8,1,false);
        let p=english::organic_parser::parse_organic_name(name).unwrap().unwrap();
        assert!(p.graph.is_isomorphic_to(&g).unwrap(),"{name}");
        let analysis=analyze_name(&NameInput {name:name.into(),language:NamingLanguage::English,kind:None},&NameAnalysisOptions {context:NameInterpretationContext::Molecular,output_request:Some(NameKind::Preferred)}).unwrap();
        assert!(analysis.parsed.graph.is_isomorphic_to(&g).unwrap());
        assert_eq!(analysis.supplied.designation,if qualified {Some(NameDesignation::GeneralSystematic)}else{None},"{name}");
    }
}

#[test]
fn substitutable_retained_alkoxy_source_parent_is_general_without_borrowing_pin() {
    use english::general::NameDesignation;
    for (name,side) in [("4-(1-methylethoxy)butanoic acid",8),("4-(1-methylpropoxy)butanoic acid",9),("4-isopropoxybutanoic acid",8)] {
        let g=target(1,8,side,false);
        let p=english::organic_parser::parse_organic_name(name).unwrap().unwrap();
        assert!(p.graph.is_isomorphic_to(&g).unwrap(),"{name}");
        for kind in [NameKind::Systematic,NameKind::Preferred] {
            let analysis=analyze_name(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(kind)},&NameAnalysisOptions {context:NameInterpretationContext::Molecular,output_request:Some(NameKind::Preferred)}).unwrap();
            assert!(analysis.parsed.graph.is_isomorphic_to(&g).unwrap());
            assert_eq!(analysis.supplied.designation,Some(NameDesignation::GeneralSystematic),"{name}");
            assert_eq!(analysis.input_requirement.is_ok(),kind==NameKind::Systematic,"{name}");
        }
    }
    // The retained parent does not license a forbidden explicit mono-carbon
    // child locant. The independently constructed isopropyl graph survives.
    let name="4-[1-(methan-1-yl)ethoxy]butanoic acid";
    let analysis=analyze_name(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)},&NameAnalysisOptions {context:NameInterpretationContext::Molecular,output_request:None}).unwrap();
    assert!(analysis.parsed.graph.is_isomorphic_to(&target(1,8,8,false)).unwrap());
    assert_eq!(analysis.supplied.designation,None);
    assert!(analysis.input_requirement.is_err());
}
