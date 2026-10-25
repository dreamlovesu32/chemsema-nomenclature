//! P-58.1/P-63.2.2.2: child source designation belongs to the supplied name.
use chemsema_nomenclature::{graph::*,*};

// Independent literal ketone, with either C3-C2-O-isopropyl or
// C6-O-C2-O-isopropyl. It never uses the nomenclature parser for a target.
fn ketone(outer_oxygen:bool)->ChemicalGraphV1 {
    let mut z=vec![6;6];z.push(8);
    let mut e=vec![(0,1,1),(1,2,1),(2,3,1),(3,4,1),(4,5,1),(1,6,2)];
    let mut parent=if outer_oxygen {5}else{2};
    if outer_oxygen {let a=z.len();z.push(8);e.push((parent,a,1));parent=a;}
    for _ in 0..2 {let a=z.len();z.push(6);e.push((parent,a,1));parent=a;}
    let o=z.len();z.push(8);e.push((parent,o,1));let root=z.len();z.push(6);e.push((o,root,1));
    for _ in 0..2 {let a=z.len();z.push(6);e.push((root,a,1));}
    let atoms=z.iter().enumerate().map(|(i,&atomic_number)|AtomV1 {id:format!("independent{i}"),atomic_number,isotope:None,formal_charge:0,radical:RadicalState::None,implicit_hydrogens:if atomic_number==6 {4}else{2}-e.iter().filter(|(a,b,_)|*a==i||*b==i).map(|(_,_,k)|*k).sum::<u8>()}).collect::<Vec<_>>();
    let g=ChemicalGraphV1 {schema:CHEMICAL_GRAPH_V1_SCHEMA.into(),components:vec![ComponentV1 {id:"independent".into(),atoms:atoms.iter().map(|a|a.id.clone()).collect(),count:1}],bonds:e.iter().enumerate().map(|(i,(a,b,k))|BondV1 {id:format!("e{i}"),atoms:[atoms[*a].id.clone(),atoms[*b].id.clone()],kind:if *k==1 {BondKind::Single}else{BondKind::Double},dative_direction:None}).collect(),atoms,stereo:vec![],assumptions:vec![]};g.validate().unwrap();g
}
#[test]
fn nested_general_oxygen_source_never_becomes_unknown_or_preferred() {
    for (name,outer) in [("6-(2-isopropoxyethoxy)hexan-2-one",true),("3-(2-isopropoxyethyl)hexan-2-one",false)] {
        let p=english::organic_parser::parse_organic_name(name).unwrap().unwrap();
        assert!(p.ast.general_form && !p.ast.unqualified_syntax);
        assert!(p.graph.is_isomorphic_to(&ketone(outer)).unwrap());
        check_source(name,&ketone(outer),true);
        let target=ketone(outer);let expected=if outer {"6-{2-[(propan-2-yl)oxy]ethoxy}hexan-2-one"}else{"3-{2-[(propan-2-yl)oxy]ethyl}hexan-2-one"};
        let options=NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred};
        for seed in 1..=12 {
            let mut p=target.clone();let ids=p.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("key_{}",i*53+seed*17))).collect::<std::collections::HashMap<_,_>>();
            for a in &mut p.atoms {a.id=ids[&a.id].clone();}
            for b in &mut p.bonds {b.atoms=b.atoms.clone().map(|a|ids[&a].clone());b.atoms.swap(0,1);}
            for c in &mut p.components {c.atoms=c.atoms.iter().map(|a|ids[a].clone()).collect();}
            let mut state=seed as u64;
            for i in (1..p.atoms.len()).rev() {state=state.wrapping_mul(6364136223846793005).wrapping_add(1);p.atoms.swap(i,state as usize%(i+1));}
            p.bonds.reverse();
            assert_eq!(structure_to_name(&p,&options).unwrap().name,expected);
            assert_eq!(EnglishIupac2013GraphV2Engine.name_graph_v2(&ChemicalGraphV2::from_v1(&p),&options).unwrap().name,expected);
        }
    }
}

fn check_source(name:&str,target:&ChemicalGraphV1,qualified:bool) {
    for kind in [NameKind::Systematic,NameKind::Preferred] {
        let input=NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(kind)};
        let a=analyze_name(&input,&NameAnalysisOptions {context:NameInterpretationContext::Molecular,output_request:Some(NameKind::Preferred)}).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(target).unwrap(),"{name}");
        assert_eq!(a.supplied.designation,if qualified {Some(english::general::NameDesignation::GeneralSystematic)}else{None},"{name}");
        assert_eq!(a.input_requirement.is_ok(),qualified&&kind==NameKind::Systematic,"{name}");
        if qualified {
            let output=a.requested_output.unwrap().unwrap();assert_ne!(output.name,name,"General-only input cannot be the preferred output");
            let inverse=name_to_structure(&NameInput {name:output.name,language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();
            assert!(inverse.graph.is_isomorphic_to(target).unwrap());
        }
        if qualified&&kind==NameKind::Systematic {assert!(name_to_structure_v2(&input).unwrap().graph.is_isomorphic_to(&ChemicalGraphV2::from_v1(target)).unwrap());}
        else {assert!(name_to_structure_v2(&input).is_err());}
    }
}

#[test]
fn source_properties_propagate_across_existing_consumers_and_multiple_wrappers() {
    // These are independently supplied literal structures, not targets made
    // by the name parser. Native validation additionally compares full graphs.
    for (name,smiles) in [
        ("6-(2-isopropoxyethoxy)hexanoic acid","O=C(O)CCCCCOCCOC(C)C"),
        ("6-(2-isopropoxyethoxy)hexanamide","NC(=O)CCCCCOCCOC(C)C"),
        ("6-(2-isopropoxyethoxy)hexanenitrile","N#CCCCCCOCCOC(C)C"),
        ("ethyl 6-(2-isopropoxyethoxy)hexanoate","CCOC(=O)CCCCCOCCOC(C)C"),
        ("N-(2-isopropoxyethyl)hexanamide","CCCCCC(=O)NCCOC(C)C"),
        ("chloro(2-isopropoxyethyl)silane","Cl[SiH2]CCOC(C)C"),
        ("chloro[2-(1-methylethoxy)ethyl]silane","Cl[SiH2]CCOC(C)C"),
        ("4-[(2-isopropoxyethyl)sulfanyl]butanamide","NC(=O)CCCSCCOC(C)C"),
        ("6-[2-(1-methylethoxy)ethoxy]hexan-2-one","CC(=O)CCCCOCCOC(C)C"),
        ("3-[2-(1-methylethoxy)ethyl]hexan-2-one","CC(=O)C(CCOC(C)C)CCC"),
        ("N-[2-(isopropylamino)ethyl]hexanamide","CCCCCC(=O)NCCNC(C)C"),
    ] {check_source(name,&chemsema_nomenclature::smiles::parse_smiles(smiles).unwrap(),true);}
}

#[test]
fn general_components_cannot_mask_wrong_root_or_enclosure() {
    for name in [
        "6-[(1-isopropoxyethan-2-yl)oxy]hexan-2-one",
        "6-[2-isopropoxyethoxy]hexan-2-one",
        "6-{2-[1-(methan-1-yl)ethoxy]ethoxy}hexan-2-one",
    ] {check_source(name,&ketone(true),false);}
    for (name,smiles) in [
        ("chloro(2-hydroxy-2-isopropoxyethyl)silane","Cl[SiH2]CC(O)OC(C)C"),
        ("chloro[2-(isopropylamino)ethyl]silane","Cl[SiH2]CCNC(C)C"),
    ] {check_source(name,&chemsema_nomenclature::smiles::parse_smiles(smiles).unwrap(),false);}
}

#[test]
fn carrier_child_reconnection_cannot_be_consumed_as_a_detached_prefix() {
    let mut g=ketone(false);
    // Reconnect the isopropyl root to a different main-chain carbon while
    // retaining all original bonds and the divalent O carrier.
    g.atoms[10].implicit_hydrogens-=1;g.atoms[4].implicit_hydrogens-=1;
    g.bonds.push(BondV1 {id:"actual_reconnection".into(),atoms:[g.atoms[10].id.clone(),g.atoms[4].id.clone()],kind:BondKind::Single,dative_direction:None});
    g.validate().unwrap();
    assert!(matches!(structure_to_name(&g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}),Err(NamingFailure::Unsupported {..}|NamingFailure::Unresolved {..})));
}
