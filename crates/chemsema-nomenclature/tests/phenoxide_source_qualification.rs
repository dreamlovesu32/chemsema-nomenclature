//! P-63.8.1/P-72.2.2.2.2: literal independent ring/charge targets.
use chemsema_nomenclature::{graph::*,*};
fn target(halo:&[(usize,u8)],extra:u8,kekule:bool,cation:Option<(u8,i16,u32)>)->ChemicalGraphV1 {
    let mut z=vec![6;6];z.push(8);let mut e=(0..6).map(|i|(i,(i+1)%6,if kekule {if i%2==0 {2}else{1}}else{4})).collect::<Vec<_>>();e.push((0,6,1));
    for &(p,element) in halo {let a=z.len();z.push(element);e.push((p,a,1));}
    if extra!=0 {let a=z.len();match extra {
        1=>{z.push(7);e.push((3,a,1));},
        2=>{z.push(6);e.push((1,a,1));},
        3=>{z.extend([8,6,6]);e.extend([(1,a,1),(a,a+1,1),(a+1,a+2,1)]);},
        4=>{z.push(8);e.push((1,a,1));},_=>unreachable!(),
    }}
    let count=cation.map(|c|c.2).unwrap_or(1);let organic=z.len();if let Some((element,_,_))=cation {z.push(element);}
    let atoms=z.into_iter().enumerate().map(|(i,atomic_number)|AtomV1 {id:format!("literal{i}"),atomic_number,isotope:None,formal_charge:if i==6 {-1}else if i==organic {cation.unwrap().1}else{0},radical:RadicalState::None,
        implicit_hydrogens:if i==6||i==organic {0}else {
            let capacity=match atomic_number {6=>8,7=>6,8=>4,_=>2};let used=e.iter().filter(|(a,b,_)|*a==i||*b==i).map(|(_,_,k)|if *k==4 {3}else{2*k}).sum::<u8>();assert!(used<=capacity);(capacity-used)/2},
    }).collect::<Vec<_>>();
    let mut components=vec![ComponentV1 {id:"anion".into(),atoms:atoms[..organic].iter().map(|a|a.id.clone()).collect(),count}];
    if cation.is_some() {components.push(ComponentV1 {id:"cation".into(),atoms:vec![atoms[organic].id.clone()],count:1});}
    ChemicalGraphV1 {schema:CHEMICAL_GRAPH_V1_SCHEMA.into(),atoms,bonds:e.into_iter().enumerate().map(|(i,(a,b,k))|BondV1 {id:format!("edge{i}"),atoms:[format!("literal{a}"),format!("literal{b}")],kind:match k {1=>BondKind::Single,2=>BondKind::Double,4=>BondKind::Aromatic,_=>unreachable!()},dative_direction:None}).collect(),components,stereo:vec![],assumptions:vec![]}
}
fn options(kind:NameKind)->NamingOptions {NamingOptions {language:NamingLanguage::English,kind}}
fn input(name:&str,kind:NameKind)->NameInput {NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(kind)}}
// The literal inventory proves this C6 ring and its alternating encoding.
// Inverse names use the explicit aromatic representation of that independent
// target. Only its six ring edges change; H/charge/other bonds/counts do not.
fn inverse_target(g:&ChemicalGraphV1)->ChemicalGraphV1 {
    let ring=(0..6).map(|i|format!("literal{i}")).collect::<std::collections::BTreeSet<_>>();
    let mut expected=g.clone();let mut count=0;
    for b in &mut expected.bonds {if b.atoms.iter().all(|id|ring.contains(id)) {b.kind=BondKind::Aromatic;count+=1;}}
    assert_eq!(count,6);expected
}
fn cases()->Vec<(ChemicalGraphV1,&'static str,&'static str)> {vec![
    (target(&[],0,false,Some((3,1,1))),"lithium phenoxide","lithium phenolate"),
    (target(&[(1,17)],0,false,Some((11,1,1))),"sodium 2-chlorophenoxide","sodium 2-chlorophenolate"),
    (target(&[(2,35)],0,true,Some((19,1,1))),"potassium 3-bromophenoxide","potassium 3-bromophenolate"),
    (target(&[],1,false,Some((11,1,1))),"sodium 4-aminophenoxide","sodium 4-aminophenolate"),
    (target(&[],2,true,Some((3,1,1))),"lithium 2-methylphenoxide","lithium 2-methylphenolate"),
    (target(&[],3,false,Some((19,1,1))),"potassium 2-ethoxyphenoxide","potassium 2-ethoxyphenolate"),
]}

#[test]
fn neutral_phenol_reference_keeps_the_same_carbon_child_without_a_ring_string_workaround() {
    let mut g=target(&[],2,false,Some((3,1,1)));g.atoms.pop();g.components.pop();g.atoms[6].formal_charge=0;g.atoms[6].implicit_hydrogens=1;
    let parsed=english::organic_parser::parse_organic_name("2-methylphenol").expect("direct neutral AST").expect("neutral phenol reference");
    assert!(parsed.graph.is_isomorphic_to(&g).unwrap());assert!(!parsed.ast.unqualified_syntax);
}

#[test]
fn real_parent_selects_retained_pin_and_general_source_keeps_the_same_complete_graph() {
    for (g,pin,general) in cases() {
        let p=english::ionic_plan::plan_ionic_graph(&g).unwrap().unwrap();assert_eq!(p.graph(),&g);
        assert_eq!(structure_to_name(&g,&options(NameKind::Preferred)).unwrap().name,pin);
        assert_eq!(structure_to_name(&g,&options(NameKind::Systematic)).unwrap().name,general);
        let component=p.components().iter().find(|c|c.charge()<0).unwrap();assert_eq!(component.ionic_site(),Some("literal6"));
        for (name,designation) in [(pin,english::general::NameDesignation::Preferred),(general,english::general::NameDesignation::GeneralSystematic)] {
            let a=analyze_name(&input(name,NameKind::Preferred),&NameAnalysisOptions::default()).unwrap();
            assert_eq!(a.supplied.designation,Some(designation));assert_eq!(a.input_requirement.is_ok(),name==pin);
            assert_eq!(a.supplied.is_retained,Some(false));assert!(a.parsed.graph.is_isomorphic_to(&inverse_target(&g)).unwrap(),"{name}");
            let source=name_to_structure(&input(name,NameKind::Systematic)).unwrap();assert!(source.graph.is_isomorphic_to(&inverse_target(&g)).unwrap());
            assert_eq!(name_to_structure(&input(name,NameKind::Preferred)).is_ok(),name==pin);
        }
        assert!(name_to_structure_v2(&input(pin,NameKind::Preferred)).unwrap().graph.is_isomorphic_to(&ChemicalGraphV2::from_v1(&inverse_target(&g))).unwrap());
    }
}

#[test]
fn component_retention_standalone_and_coefficients_remain_distinct() {
    let g=target(&[],0,false,None);
    let a=analyze_name(&input("phenoxide",NameKind::Retained),&Default::default()).unwrap();assert!(a.input_requirement.is_ok());
    assert_eq!(a.supplied.designation,Some(english::general::NameDesignation::RetainedPreferred));assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
    assert_eq!(structure_to_name(&g,&options(NameKind::Retained)).unwrap().name,"phenoxide");
    assert!(name_to_structure(&input("lithium phenoxide",NameKind::Retained)).is_err());
    let calcium=target(&[],0,false,Some((20,2,2)));let name="calcium diphenoxide";
    assert_eq!(structure_to_name(&calcium,&options(NameKind::Preferred)).unwrap().name,name);
    assert!(name_to_structure(&input(name,NameKind::Preferred)).unwrap().graph.is_isomorphic_to(&calcium).unwrap());
    let mut unbalanced=calcium;unbalanced.components[0].count=1;assert!(english::ionic_plan::plan_ionic_graph(&unbalanced).unwrap().is_none());
}

#[test]
fn child_general_status_or_wrong_root_does_not_borrow_retained_parent_qualification() {
    let g=target(&[],3,false,Some((19,1,1)));
    for (name,designation) in [
        ("potassium 2-[(ethan-1-yl)oxy]phenoxide",Some(english::general::NameDesignation::GeneralSystematic)),
        ("potassium 2-[(ethan-2-yl)oxy]phenoxide",None),
    ] {
        let a=analyze_name(&input(name,NameKind::Preferred),&Default::default()).unwrap();assert_eq!(a.supplied.designation,designation);assert!(a.input_requirement.is_err());assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
    }
}

#[test]
fn complete_carbon_children_keep_their_own_ether_nitrogen_and_attachment_roles() {
    for (smiles,name) in [
        ("[Li+].[O-]c1ccccc1CCOC","lithium 2-(2-methoxyethyl)phenoxide"),
        ("[Li+].[O-]c1ccccc1CCN(C)C","lithium 2-[2-(dimethylamino)ethyl]phenoxide"),
        ("[Li+].[O-]c1ccccc1C(C)C","lithium 2-(propan-2-yl)phenoxide"),
        ("[Li+].[O-]c1c(C)ccc(N(c2ccccc2)C)c1","lithium 2-methyl-5-(N-methylanilino)phenoxide"),
    ] {
        let g=chemsema_nomenclature::smiles::parse_smiles(smiles).unwrap();
        let n=structure_to_name(&g,&options(NameKind::Preferred)).unwrap();assert_eq!(n.name,name);
        let a=analyze_name(&input(name,NameKind::Preferred),&Default::default()).unwrap();assert!(a.input_requirement.is_ok(),"{name}: {:?}",a.supplied);assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
    }
    // P-14.4: inferior source numbering does not destroy a real structure.
    let g=inverse_target(&target(&[],2,false,Some((3,1,1))));
    let a=analyze_name(&input("lithium 6-methylphenoxide",NameKind::Preferred),&Default::default()).unwrap();
    assert_eq!(a.supplied.designation,None);assert!(a.input_requirement.is_err());assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
    // PDF514/P62.2.3: the expanded methyl(phenyl)amino form is General;
    // the independent cyclic side-group target is retained unchanged.
    let g=chemsema_nomenclature::smiles::parse_smiles("[Li+].[O-]c1c(C)ccc(N(c2ccccc2)C)c1").unwrap();
    let a=analyze_name(&input("lithium 2-methyl-5-[methyl(phenyl)amino]phenoxide",NameKind::Preferred),&Default::default()).unwrap();
    assert_eq!(a.supplied.designation,Some(english::general::NameDesignation::GeneralSystematic));assert!(a.input_requirement.is_err());assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
    let g=chemsema_nomenclature::smiles::parse_smiles("[Li+].[O-]c1ccccc1CCN(C)C").unwrap();
    let a=analyze_name(&input("lithium 2-(2-(dimethylamino)ethyl)phenoxide",NameKind::Preferred),&Default::default()).unwrap();
    assert_eq!(a.supplied.designation,None);assert!(a.input_requirement.is_err());assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
}

#[test]
fn ionic_side_chain_hydroxy_uses_the_mapped_anion_parent_context() {
    // P-63.8.1/.3/P-72.2.2.2.2/P-77.2.2: these structures are supplied
    // independently of the name interpreter; the charged O remains on the ring.
    for (smiles,name,neutral,inferior) in [
        ("[Li+].[O-]c1ccccc1CO","lithium 2-(hydroxymethyl)phenoxide","2-(hydroxymethyl)phenol","lithium 6-(hydroxymethyl)phenoxide"),
        ("[Li+].[O-]c1ccccc1CCO","lithium 2-(2-hydroxyethyl)phenoxide","2-(2-hydroxyethyl)phenol","lithium 6-(2-hydroxyethyl)phenoxide"),
    ] {
        let g=chemsema_nomenclature::smiles::parse_smiles(smiles).unwrap();
        let reference=english::organic_parser::parse_organic_name(neutral).unwrap().unwrap();
        // P-44.1.1/P-52.2.8: equal neutral OH counts now independently
        // select the ring. The ionic operation must still prove its own O site.
        let neutral_target=chemsema_nomenclature::smiles::parse_smiles(&smiles.replace("[Li+].","").replace("[O-]","O")).unwrap();
        assert!(reference.graph.is_isomorphic_to(&neutral_target).unwrap());
        assert!(!reference.ast.unqualified_syntax,"{neutral}");
        assert_eq!(structure_to_name(&neutral_target,&options(NameKind::Preferred)).unwrap().name,neutral);
        let a=analyze_name(&input(name,NameKind::Preferred),&Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
        assert!(a.input_requirement.is_ok(),"{name}: {:?}",a.supplied);
        assert_eq!(a.supplied.designation,Some(english::general::NameDesignation::Preferred));
        let n=structure_to_name(&g,&options(NameKind::Preferred)).unwrap();
        assert_eq!(n.name,name);assert_eq!(n.iupac_designation(),a.supplied.designation);
        assert!(name_to_structure(&input(name,NameKind::Preferred)).unwrap().graph.is_isomorphic_to(&g).unwrap());
        assert!(name_to_structure_v2(&input(name,NameKind::Preferred)).unwrap().graph.is_isomorphic_to(&ChemicalGraphV2::from_v1(&g)).unwrap());
        // P-14.4: changing the operation context does not excuse an inferior
        // source numbering; its graph survives while qualification stays Unknown.
        let wrong=analyze_name(&input(inferior,NameKind::Preferred),&Default::default()).unwrap();
        assert!(wrong.parsed.graph.is_isomorphic_to(&g).unwrap());
        assert_eq!(wrong.supplied.designation,None);assert!(wrong.input_requirement.is_err());
        assert!(name_to_structure(&input(inferior,NameKind::Preferred)).is_err());
    }
}

#[test]
fn partial_aromatic_polyol_keeps_actual_site_and_general_graph_without_invented_pin() {
    let g=target(&[],4,false,Some((3,1,1)));
    let failure=structure_to_name(&g,&options(NameKind::Preferred)).unwrap_err();assert!(matches!(failure,NamingFailure::Unresolved {..}));
    let name="lithium 2-hydroxyphenolate";assert_eq!(structure_to_name(&g,&options(NameKind::Systematic)).unwrap().name,name);
    let a=analyze_name(&input(name,NameKind::Systematic),&NameAnalysisOptions {output_request:Some(NameKind::Preferred),..Default::default()}).unwrap();
    assert!(a.input_requirement.is_ok());assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());assert!(a.requested_output.unwrap().is_err());
    assert!(name_to_structure(&input(name,NameKind::Preferred)).is_err());
    let a=analyze_name(&input("lithium 2-hydroxyphenoxide",NameKind::Preferred),&Default::default()).unwrap();assert!(a.input_requirement.is_err());assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
}

#[test]
fn ring_storage_component_order_and_nonchemical_notes_do_not_change_retained_selection() {
    let mut targets=cases().into_iter().map(|(g,pin,_)|(g,pin)).collect::<Vec<_>>();
    for (smiles,pin) in [
        ("[Li+].[O-]c1ccccc1CCOC","lithium 2-(2-methoxyethyl)phenoxide"),
        ("[Li+].[O-]c1ccccc1CCN(C)C","lithium 2-[2-(dimethylamino)ethyl]phenoxide"),
        ("[Li+].[O-]c1ccccc1C(C)C","lithium 2-(propan-2-yl)phenoxide"),
        ("[Li+].[O-]c1c(C)ccc(N(c2ccccc2)C)c1","lithium 2-methyl-5-(N-methylanilino)phenoxide"),
    ] {targets.push((chemsema_nomenclature::smiles::parse_smiles(smiles).unwrap(),pin));}
    for (g,pin) in targets {for seed in 1..=12usize {
        let mut p=g.clone();let ids=p.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("key{}",i*47+seed*17))).collect::<std::collections::HashMap<_,_>>();
        for a in &mut p.atoms {a.id=ids[&a.id].clone();}
        for b in &mut p.bonds {b.atoms=b.atoms.clone().map(|a|ids[&a].clone());if seed%2==1 {b.atoms.swap(0,1);}}
        for c in &mut p.components {c.atoms=c.atoms.iter().map(|a|ids[a].clone()).collect();c.atoms.reverse();}p.components.reverse();
        let mut state=seed as u64;for i in (1..p.atoms.len()).rev() {state=state.wrapping_mul(6364136223846793005).wrapping_add(1);p.atoms.swap(i,state as usize%(i+1));}p.bonds.reverse();
        if seed%2==0 {p.assumptions.push(GraphAssumptionV1 {code:"source-name".into(),detail:Some("lithium phenolate".into())});}
        assert_eq!(structure_to_name(&p,&options(NameKind::Preferred)).unwrap_or_else(|e|panic!("{pin},seed {seed}: {e:?}; ionic {:?}",english::ionic_plan::plan_ionic_graph(&p))).name,pin);
        assert_eq!(EnglishIupac2013GraphV2Engine.name_graph_v2(&ChemicalGraphV2::from_v1(&p),&options(NameKind::Preferred)).unwrap().name,pin);
    }}
    let mut isotope=target(&[],0,false,Some((3,1,1)));isotope.atoms[6].isotope=Some(18);
    if let Ok(n)=structure_to_name(&isotope,&options(NameKind::Preferred)) {assert_ne!(n.name,"lithium phenoxide");assert!(n.name.contains("18"));}
}
