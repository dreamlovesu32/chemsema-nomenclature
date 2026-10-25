//! P-65.1.2.1/P-65.1.7.4.1: literal unsaturated carbon trees, not name-parser targets.
use chemsema_nomenclature::{graph::*, *};
fn target(n:usize, edges:&[(usize,usize,BondKind)], acids:&[usize], ketones:&[usize])->ChemicalGraphV1 {
    let mut bonds=edges.to_vec();let mut z=vec![6;n];let mut oh=Vec::new();
    for &c in acids {let o=z.len();z.extend([8,8]);bonds.extend([(c,o,BondKind::Double),(c,o+1,BondKind::Single)]);oh.push(o+1);}
    for &c in ketones {let o=z.len();z.push(8);bonds.push((c,o,BondKind::Double));}
    let atoms=z.iter().enumerate().map(|(i,&atomic_number)| {
        let valence=bonds.iter().filter(|(a,b,_)|*a==i||*b==i).map(|(_,_,k)|match k {BondKind::Single=>1,BondKind::Double=>2,BondKind::Triple=>3,_=>unreachable!()}).sum::<u8>();
        AtomV1 {id:format!("literal{i}"),atomic_number,implicit_hydrogens:if atomic_number==6 {4-valence}else{u8::from(oh.contains(&i))},formal_charge:0,isotope:None,radical:RadicalState::None}
    }).collect::<Vec<_>>();
    ChemicalGraphV1 {schema:CHEMICAL_GRAPH_V1_SCHEMA.into(),components:vec![ComponentV1 {id:"whole".into(),atoms:atoms.iter().map(|a|a.id.clone()).collect(),count:1}],
        bonds:bonds.iter().enumerate().map(|(i,(a,b,k))|BondV1 {id:format!("edge{i}"),atoms:[atoms[*a].id.clone(),atoms[*b].id.clone()],kind:*k,dative_direction:None}).collect(),atoms,stereo:vec![],assumptions:vec![]}
}
fn cases()->Vec<(ChemicalGraphV1,&'static str)> {
    use BondKind::{Single as S,Double as D,Triple as T};
    vec![
        (target(3,&[(0,1,S),(1,2,D)],&[0],&[]),"prop-2-enoic acid"),
        (target(3,&[(0,1,S),(1,2,T)],&[0],&[]),"prop-2-ynoic acid"),
        (target(4,&[(0,1,S),(1,2,D),(1,3,S)],&[0],&[]),"2-methylprop-2-enoic acid"),
        (target(4,&[(0,1,S),(1,2,D),(2,3,S)],&[0,3],&[]),"but-2-enedioic acid"),
        (target(12,&[(0,1,S),(1,2,S),(2,3,S),(3,4,S),(0,5,S),(5,6,S),(6,7,S),(7,8,S),(0,9,S),(9,10,S),(10,11,D)],&[],&[1,5,9]),"5-(prop-2-enoyl)nonane-4,6-dione"),
        (target(12,&[(0,1,S),(1,2,S),(2,3,S),(3,4,S),(0,5,S),(5,6,S),(6,7,S),(7,8,S),(0,9,S),(9,10,S),(10,11,T)],&[],&[1,5,9]),"5-(prop-2-ynoyl)nonane-4,6-dione"),
        (target(13,&[(0,1,S),(1,2,S),(2,3,S),(3,4,S),(0,5,S),(5,6,S),(6,7,S),(7,8,S),(0,9,S),(9,10,S),(10,11,D),(10,12,S)],&[],&[1,5,9]),"5-(2-methylprop-2-enoyl)nonane-4,6-dione"),
    ]
}
#[test]
fn shared_unsaturated_acid_reference_and_recursive_acyl_use_actual_bonds() {
    for (g,name) in cases() {
        g.validate().unwrap();
        let p=english::plan::plan_organic_graph(&g).unwrap().expect(name).structure.unwrap();
        assert_eq!(p.graph(),&g);assert_eq!(p.render().unwrap().name,name);
        let options=NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred};
        assert_eq!(structure_to_name(&g,&options).unwrap().name,name);
        assert_eq!(EnglishIupac2013GraphV2Engine.name_graph_v2(&ChemicalGraphV2::from_v1(&g),&options).unwrap().name,name);
        let direct=english::organic_parser::parse_organic_name(name).unwrap().expect(name);
        assert!(direct.graph.is_isomorphic_to(&g).unwrap(),"direct {name}");
        let parsed=name_to_structure(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&g).unwrap(),"{name}");
    }
}

#[test]
fn retained_general_unsaturated_acyl_word_keeps_its_source_properties() {
    for (word,index) in [("acryloyl",4),("methacryloyl",6)] {
        let (g,expected)=cases().remove(index);
        let input=NameInput {name:format!("5-{word}nonane-4,6-dione"),language:NamingLanguage::English,kind:Some(NameKind::Systematic)};
        let a=analyze_name(&input,&NameAnalysisOptions {context:NameInterpretationContext::Molecular,output_request:Some(NameKind::Preferred)}).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());assert!(a.input_requirement.is_ok());
        assert_eq!(a.supplied.designation,Some(english::general::NameDesignation::GeneralSystematic));
        assert_eq!(a.requested_output.unwrap().unwrap().name,expected);
        assert!(name_to_structure(&NameInput {kind:Some(NameKind::Preferred),..input}).is_err());
    }
}

#[test]
fn storage_permutation_preserves_unsaturated_parent_and_recursive_child() {
    for (original,name) in cases() {
        for seed in 1..=6u64 {
            let mut g=original.clone();let mut state=seed;
            for i in (1..g.atoms.len()).rev() {state=state.wrapping_mul(6364136223846793005).wrapping_add(1);g.atoms.swap(i,state as usize%(i+1));}
            let ids=g.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("perm{seed}_{i}"))).collect::<std::collections::HashMap<_,_>>();
            for a in &mut g.atoms {a.id=ids[&a.id].clone();}
            for b in &mut g.bonds {for a in &mut b.atoms {*a=ids[a].clone();}b.atoms.reverse();}g.bonds.reverse();
            for c in &mut g.components {for a in &mut c.atoms {*a=ids[a].clone();}c.atoms.reverse();}
            assert!(g.is_isomorphic_to(&original).unwrap());
            assert_eq!(structure_to_name(&g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,name);
        }
    }
}

#[test]
fn unjoined_unsaturated_diacyl_is_typed_unsupported_without_losing_its_graph() {
    let mut g=cases().remove(3).0;
    let hydroxyl=g.atoms.iter().filter(|a|a.atomic_number==8&&a.implicit_hydrogens==1).map(|a|a.id.clone()).collect::<Vec<_>>();
    let sites=hydroxyl.iter().map(|o|FreeValenceSiteV1 {atom:g.bonds.iter().find(|b|b.atoms.contains(o)).unwrap().atoms.iter().find(|a|*a!=o).unwrap().clone(),order:FreeValenceOrderV1::Single}).collect();
    g.atoms.retain(|a|!hydroxyl.contains(&a.id));g.bonds.retain(|b|!b.atoms.iter().any(|a|hydroxyl.contains(a)));g.components[0].atoms.retain(|a|!hydroxyl.contains(a));
    g.set_free_valence_topology(FreeValenceTopologyV1 {sites}).unwrap();g.validate().unwrap();
    let direct=english::functional_acyl::parse_functional_acyl_structure("but-2-enedioyl").unwrap().unwrap();
    assert!(direct.graph().is_isomorphic_to(&g).unwrap());
    assert!(matches!(structure_to_name_with_context(&g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred},NameInterpretationContext::Substituent),Err(NamingFailure::Unsupported {..})));
}
