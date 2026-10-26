//! P-65.6.3.2.3/.3.5: literal complete targets; acid and ester stay distinct.
use chemsema_nomenclature::{graph::*,*};
fn target(organyl:u8,extra:u8,unsaturated:bool)->ChemicalGraphV1 {
    let mut z=vec![6;6];let mut edges=(0..5).map(|i|(i,i+1,if unsaturated&&i==2 {2}else{1})).collect::<Vec<_>>();
    let ox=z.len();z.extend([8,8]);edges.extend([(0,ox,2),(0,ox+1,1)]);
    let eo=z.len();z.extend([8,8]);edges.extend([(5,eo,2),(5,eo+1,1)]);
    let root=z.len();z.push(6);edges.push((eo+1,root,1));
    if organyl==4 {for _ in 0..2 {let a=z.len();z.push(6);edges.push((root,a,1));}}
    else if organyl!=3 {
        let c=z.len();z.push(6);edges.push((root,c,1));
        match organyl {
            1|2=>{let a=z.len();z.push(if organyl==1 {8}else{17});edges.push((c,a,1));},
            5=>{let a=z.len();z.extend([8,6,6,8]);edges.extend([(c,a,1),(a,a+1,1),(a+1,a+2,1),(a+2,a+3,1)]);},_=>(),
        }
    }
    if extra!=0 {let a=z.len();z.push(match extra {1|4=>8,2=>6,3=>7,_=>unreachable!()});edges.push((if extra==4 {2}else{1},a,if extra==4 {2}else{1}));}
    let atoms=z.iter().enumerate().map(|(i,&atomic_number)|AtomV1 {id:format!("literal{i}"),atomic_number,isotope:None,formal_charge:0,radical:RadicalState::None,implicit_hydrogens:match atomic_number {6=>4,7=>3,8=>2,17=>1,_=>unreachable!()}-edges.iter().filter(|(a,b,_)|*a==i||*b==i).map(|(_,_,k)|*k).sum::<u8>()}).collect::<Vec<_>>();
    let g=ChemicalGraphV1 {schema:CHEMICAL_GRAPH_V1_SCHEMA.into(),components:vec![ComponentV1 {id:"literal".into(),atoms:atoms.iter().map(|a|a.id.clone()).collect(),count:1}],bonds:edges.iter().enumerate().map(|(i,(a,b,k))|BondV1 {id:format!("bond{i}"),atoms:[atoms[*a].id.clone(),atoms[*b].id.clone()],kind:if *k==1 {BondKind::Single}else{BondKind::Double},dative_direction:None}).collect(),atoms,stereo:vec![],assumptions:vec![]};g.validate().unwrap();g
}
fn cases()->Vec<(ChemicalGraphV1,&'static str)> {vec![
    (target(0,0,false),"6-ethoxy-6-oxohexanoic acid"),
    (target(1,0,false),"6-(2-hydroxyethoxy)-6-oxohexanoic acid"),
    (target(2,0,false),"6-(2-chloroethoxy)-6-oxohexanoic acid"),
    (target(0,1,false),"6-ethoxy-2-hydroxy-6-oxohexanoic acid"),
    (target(3,2,false),"6-methoxy-2-methyl-6-oxohexanoic acid"),
    (target(0,0,true),"6-ethoxy-6-oxohex-3-enoic acid"),
    (target(4,0,false),"6-oxo-6-[(propan-2-yl)oxy]hexanoic acid"),
    (target(5,0,false),"6-[2-(2-hydroxyethoxy)ethoxy]-6-oxohexanoic acid"),
    (target(2,1,false),"6-(2-chloroethoxy)-2-hydroxy-6-oxohexanoic acid"),
    (target(0,3,false),"2-amino-6-ethoxy-6-oxohexanoic acid"),
    (target(0,4,false),"6-ethoxy-3,6-dioxohexanoic acid"),
    (chemsema_nomenclature::smiles::parse_smiles("O=C(O)CCCCCC(=O)OCCC").unwrap(),"7-oxo-7-propoxyheptanoic acid"),
]}
#[test]
fn real_free_acid_and_ester_compose_in_the_shared_plan_and_public_api() {
    let mut failures=Vec::new();
    for (g,name) in cases() {
        let p=english::plan::plan_organic_graph(&g).unwrap();
        if let Some(p)=p {
            let p=p.structure.unwrap();assert_eq!(p.graph(),&g);
            assert_eq!(p.groups().iter().filter(|g|g.role==english::plan::GroupRole::PrincipalAcid).count(),1);
            let ester=p.groups().iter().find(|g|g.role==english::plan::GroupRole::EsterPrefix).unwrap();
            let chemistry::FunctionalOccurrence::Ester {carbon,oxo,oxygen,organyl}=&ester.occurrence else {panic!("actual ester occurrence required")};
            assert!(p.substituents().iter().any(|s|&s.parent_atom==carbon&&matches!(&s.structure,english::plan::SubstituentStructure::Oxo {oxygen:o} if o==oxo)));
            assert!(p.substituents().iter().any(|s|&s.parent_atom==carbon&&matches!(&s.structure,english::plan::SubstituentStructure::ChalcogenEther {chalcogen,root,child,..} if chalcogen==oxygen&&root==organyl&&child.parent_atom==*oxygen&&child.attachment_atom==*organyl)));
            if p.render().map(|n|n.name).as_deref()!=Ok(name) {failures.push(format!("shared {name}"));}
        }
        else {failures.push(format!("missing shared {name}"));}
        let n=structure_to_name(&g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred});
        if n.as_ref().map(|n|n.name.as_str())!=Ok(name) {failures.push(format!("{name}: {n:?}"));}
    }
    assert!(failures.is_empty(),"{}",failures.join("\n"));
}

#[test]
fn arbitrary_ids_and_storage_keep_senior_acid_and_ester_numbering_in_v1_v2() {
    let options=NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred};
    for (g,name) in cases() {
        for seed in 1..=12usize {
            let mut p=g.clone();let ids=p.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("key{}",i*47+seed*19))).collect::<std::collections::HashMap<_,_>>();
            for a in &mut p.atoms {a.id=ids[&a.id].clone();}
            for b in &mut p.bonds {b.atoms=b.atoms.clone().map(|a|ids[&a].clone());if seed%2==1 {b.atoms.swap(0,1);}}
            for c in &mut p.components {c.atoms=c.atoms.iter().map(|a|ids[a].clone()).collect();c.atoms.reverse();}
            let mut state=(seed*773) as u64;
            for i in (1..p.atoms.len()).rev() {state=state.wrapping_mul(6364136223846793005).wrapping_add(1);p.atoms.swap(i,state as usize%(i+1));}
            p.bonds.reverse();
            if seed%2==0 {p.assumptions.push(GraphAssumptionV1 {code:"source-name".into(),detail:Some("ethyl hexanedioate".into())});}
            assert_eq!(structure_to_name(&p,&options).unwrap().name,name);
            assert_eq!(EnglishIupac2013GraphV2Engine.name_graph_v2(&ChemicalGraphV2::from_v1(&p),&options).unwrap().name,name);
        }
        let parsed=name_to_structure_v2(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();assert!(parsed.graph.is_isomorphic_to(&ChemicalGraphV2::from_v1(&g)).unwrap());
    }
}

#[test]
fn partial_ester_source_properties_do_not_borrow_qualification_from_the_mother() {
    for (name,valid) in [("6-[(ethan-1-yl)oxy]-6-oxohexanoic acid",true),("6-[(ethan-2-yl)oxy]-6-oxohexanoic acid",false)] {
        for kind in [NameKind::Systematic,NameKind::Preferred] {
            let input=NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(kind)};
            let a=analyze_name(&input,&NameAnalysisOptions {context:NameInterpretationContext::Molecular,output_request:Some(NameKind::Preferred)}).unwrap();
            assert!(a.parsed.graph.is_isomorphic_to(&target(0,0,false)).unwrap());
            assert_eq!(a.supplied.designation,if valid {Some(english::general::NameDesignation::GeneralSystematic)}else{None});
            assert_eq!(a.input_requirement.is_ok(),valid&&kind==NameKind::Systematic);
            assert_eq!(a.requested_output.unwrap().unwrap().name,"6-ethoxy-6-oxohexanoic acid");
            if valid&&kind==NameKind::Systematic {assert!(name_to_structure_v2(&input).unwrap().graph.is_isomorphic_to(&ChemicalGraphV2::from_v1(&target(0,0,false))).unwrap());}
            else {assert!(name_to_structure_v2(&input).is_err());}
        }
    }
}

#[test]
fn overlapping_carbonic_roles_and_isotopes_stay_protected_as_multiple_esters_compose() {
    let carbonate=chemsema_nomenclature::smiles::parse_smiles("CCOC(=O)O").unwrap();
    assert!(english::plan::plan_organic_graph(&carbonate).unwrap().is_none());
    if let Ok(n)=structure_to_name(&carbonate,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}) {assert_ne!(n.name,"1-ethoxy-1-oxomethanoic acid");}
    let two=chemsema_nomenclature::smiles::parse_smiles("O=C(O)CC(C(=O)OC)CCC(=O)OCC").unwrap();
    // P-65.6.3.2.3/.3.5: the former unrepresented ester branch is
    // now a complete methoxycarbonyl child, not a reason to keep rejecting it.
    let name="6-ethoxy-3-(methoxycarbonyl)-6-oxohexanoic acid";
    assert_eq!(structure_to_name(&two,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,name);
    let parsed=name_to_structure(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();
    assert!(two.is_isomorphic_to(&parsed.graph).unwrap());
    let mut isotope=target(1,0,false);isotope.atoms[2].isotope=Some(13);
    assert!(english::plan::plan_organic_graph(&isotope).unwrap().is_none());
    if let Ok(n)=structure_to_name(&isotope,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}) {assert_ne!(n.name,"6-(2-hydroxyethoxy)-6-oxohexanoic acid");}
}

#[test]
fn former_linear_prefix_order_keeps_the_graph_without_preferred_qualification() {
    let name="7-propoxy-7-oxoheptanoic acid";
    let target=chemsema_nomenclature::smiles::parse_smiles("O=C(O)CCCCCC(=O)OCCC").unwrap();
    for kind in [NameKind::Systematic,NameKind::Preferred] {
        let a=analyze_name(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(kind)},&NameAnalysisOptions {context:NameInterpretationContext::Molecular,output_request:Some(NameKind::Preferred)}).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());assert_eq!(a.supplied.designation,None);assert!(a.input_requirement.is_err());
        assert_eq!(a.requested_output.unwrap().unwrap().name,"7-oxo-7-propoxyheptanoic acid");
    }
}

#[test]
fn one_actual_anionic_acid_site_uses_the_same_ester_roles_without_charge_migration() {
    for (name,smiles) in [
        ("sodium 4-ethoxy-4-oxobutanoate","[Na+].CCOC(=O)CCC(=O)[O-]"),
        ("potassium 6-(2-hydroxyethoxy)-6-oxohexanoate","[K+].[O-]C(=O)CCCCC(=O)OCCO"),
    ] {
        let target=chemsema_nomenclature::smiles::parse_smiles(smiles).unwrap();let options=NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred};
        for seed in 0..=5usize {
            let mut p=target.clone();let ids=p.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("salt_{}",i*31+seed*17))).collect::<std::collections::HashMap<_,_>>();
            for a in &mut p.atoms {a.id=ids[&a.id].clone();}
            for b in &mut p.bonds {b.atoms=b.atoms.clone().map(|a|ids[&a].clone());}
            for c in &mut p.components {c.atoms=c.atoms.iter().map(|a|ids[a].clone()).collect();}
            if seed!=0 {
                let mut state=(seed*313) as u64;
                for i in (1..p.atoms.len()).rev() {state=state.wrapping_mul(6364136223846793005).wrapping_add(1);p.atoms.swap(i,state as usize%(i+1));}
                p.bonds.reverse();p.components.reverse();
            }
            assert_eq!(structure_to_name(&p,&options).unwrap().name,name);
            assert_eq!(EnglishIupac2013GraphV2Engine.name_graph_v2(&ChemicalGraphV2::from_v1(&p),&options).unwrap().name,name);
        }
        let input=NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
        assert!(name_to_structure(&input).unwrap().graph.is_isomorphic_to(&target).unwrap());
        assert!(name_to_structure_v2(&input).unwrap().graph.is_isomorphic_to(&ChemicalGraphV2::from_v1(&target)).unwrap());
    }
    // An alkoxide charge cannot be silently transferred onto the free acid
    // merely because a neutral reference would have an acid suffix.
    let wrong_site=chemsema_nomenclature::smiles::parse_smiles("[Na+].O=C(O)CCCCC(=O)OCC[O-]").unwrap();
    match structure_to_name(&wrong_site,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}) {
        Ok(n)=>{let parsed=name_to_structure(&NameInput {name:n.name,language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();assert!(parsed.graph.is_isomorphic_to(&wrong_site).unwrap());},
        Err(NamingFailure::Unsupported {..}|NamingFailure::Unresolved {..})=>(),
        x=>panic!("valid charge placement must survive: {x:?}"),
    }
}
#[test]
fn direct_ast_and_public_inverse_keep_all_carboxy_and_organyl_atoms() {
    for (g,name) in cases() {
        let p=english::organic_parser::parse_organic_name(name).unwrap().unwrap();assert!(p.graph.is_isomorphic_to(&g).unwrap(),"direct {name}");
        let p=name_to_structure(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap_or_else(|e|panic!("{name}: {e:?}"));assert!(p.graph.is_isomorphic_to(&g).unwrap());
    }
}
