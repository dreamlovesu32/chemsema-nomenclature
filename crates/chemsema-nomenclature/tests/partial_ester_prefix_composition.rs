//! P-65.6.3.2.3/.3.5/.3.6: complete independent ester-prefix targets.
use chemsema_nomenclature::*;
use english::general::NameDesignation as D;
fn input(n:&str)->NameInput {NameInput {name:n.into(),kind:Some(NameKind::Preferred),language:NamingLanguage::English}}
fn options()->NamingOptions {NamingOptions {kind:NameKind::Preferred,language:NamingLanguage::English}}
fn pair(s:&str,n:&str) {
    let g=smiles::parse_smiles(s).unwrap();
    let p=english::plan::plan_organic_graph(&g).unwrap_or_else(|e|panic!("{n}: {e:?}")).unwrap_or_else(||panic!("no common plan: {n}"));
    let p=p.structure.unwrap();assert_eq!(p.graph(),&g);assert_eq!(p.render().unwrap().name,n);
    assert_eq!(structure_to_name(&g,&options()).unwrap().name,n);
    let source=english::organic_parser::parse_organic_name(n).unwrap_or_else(|e|panic!("{n}: {e:?}")).unwrap_or_else(||panic!("no direct grammar {n}"));
    assert!(chemistry::same_benzene_core_representation(&g,&source.graph).unwrap(),"{n}");
    assert!(!source.ast.unqualified_syntax,"{n}: {:?}",source.ast);
    let a=analyze_name(&input(n),&Default::default()).unwrap_or_else(|e|panic!("{n}: {e:?}"));
    assert!(chemistry::same_benzene_core_representation(&g,&a.parsed.graph).unwrap(),"{n}");
    assert_eq!(a.supplied.designation,Some(D::Preferred),"{n}");assert!(a.input_requirement.is_ok());
    assert!(chemistry::same_benzene_core_representation(&g,&name_to_structure(&input(n)).unwrap().graph).unwrap());
}
#[test]
fn physical_ring_and_benzene_partial_esters_keep_complete_exterior_carbonyls() {
    for (s,n) in [
        ("O=C(O)c1c(C(=O)OCC)c(Cl)ccc1","3-chloro-2-(ethoxycarbonyl)benzoic acid"),
        ("O=C(O)c1c(Cl)cccc1C(=O)OCC","2-chloro-6-(ethoxycarbonyl)benzoic acid"),
        ("O=C(O)C1CCC(C(=O)OC)CC1","4-(methoxycarbonyl)cyclohexane-1-carboxylic acid"),
    ] {pair(s,n);}
}
#[test]
fn acyloxy_and_incorporated_oxo_alkoxy_preserve_actual_attachment_direction() {
    for (s,n) in [
        ("O=C(O)CCOC(=O)c1ccccc1","3-(benzoyloxy)propanoic acid"),
        ("O=C(O)c1ccc(OC(C)=O)cc1","4-(acetyloxy)benzoic acid"),
        ("O=C(O)C(C)CCC(=O)OCCCC","5-butoxy-2-methyl-5-oxopentanoic acid"),
        ("O=C(O)C(C)(OC(C)=O)CCC(=O)OCCCC","2-(acetyloxy)-5-butoxy-2-methyl-5-oxopentanoic acid"),
        ("O=C(O)CC(C(=O)OC)CCC(=O)OCC","6-ethoxy-3-(methoxycarbonyl)-6-oxohexanoic acid"),
    ] {pair(s,n);}
}
#[test]
fn partial_ester_source_general_word_and_bad_numbering_keep_complete_graphs() {
    for (s,n,d) in [
        ("O=C(O)c1ccc(OC(C)=O)cc1","4-acetoxybenzoic acid",Some(D::GeneralSystematic)),
        ("O=C(O)c1c(C(=O)OCC)c(Cl)ccc1","5-chloro-6-(ethoxycarbonyl)benzoic acid",None),
        ("O=C(O)c1c(C(=O)OCC)c(Cl)ccc1","03-chloro-2-(ethoxycarbonyl)benzoic acid",None),
        ("O=C(O)CC(CC(C(=O)OC)C)CCCC(=O)O","3-[2-(methoxycarbonyl)propyl]heptanedioic acid",None),
    ] {
        let a=analyze_name(&input(n),&Default::default()).unwrap_or_else(|e|panic!("{n}: {e:?}"));
        assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&smiles::parse_smiles(s).unwrap()).unwrap(),"{n}");
        assert_eq!(a.supplied.designation,d,"{n}");assert!(a.input_requirement.is_err());
    }
}
#[test]
fn complete_modified_organyls_and_recursive_carbon_children_are_consumers() {
    for (s,n) in [
        ("O=C(O)c1ccc(C(=O)OCCCl)cc1","4-[(2-chloroethoxy)carbonyl]benzoic acid"),
        ("O=C(O)c1ccc(C(=O)Oc2ccc(Cl)cc2)cc1","4-[(4-chlorophenoxy)carbonyl]benzoic acid"),
        ("O=C(O)c1ccc(C(=O)OC2CC2)cc1","4-(cyclopropyloxycarbonyl)benzoic acid"),
        ("O=C(O)c1ccc(OC(=O)CCl)cc1","4-[(chloroacetyl)oxy]benzoic acid"),
        // P-46.1(k)/P-65.6.3.2.3: equal three-carbon child chains
        // prefer the one with more prefixes, retaining the ester carbon.
        ("O=C(O)CC(CC(C(=O)OC)C)CCCC(=O)O","3-(3-methoxy-2-methyl-3-oxopropyl)heptanedioic acid"),
        ("O=C(O)CC(CCOC(=O)C)CCCC(=O)O","3-[2-(acetyloxy)ethyl]heptanedioic acid"),
        ("O=C(O)CC(C(=O)OC)CC(=O)O","3-(methoxycarbonyl)pentanedioic acid"),
        ("O=C(O)c1cc(C(=O)O)cc(C(=O)OC)c1","5-(methoxycarbonyl)benzene-1,3-dicarboxylic acid"),
    ] {pair(s,n);}
    pair(&format!("O=C(O){}OC(C)=O","C".repeat(20)),"21-(acetyloxy)henicosanoic acid");
}
#[test]
fn lower_principal_source_cannot_borrow_pin_from_a_new_ester_prefix() {
    // P-41/P-65.6.3.3.1: rejecting a lower suffix must not prevent
    // the same complete molecule from using its actual ester parent.
    pair("CC(=O)CCOC(C)=O","3-oxobutyl acetate");
    pair("NCCCCOC(C)=O","4-aminobutyl acetate");
    for (s,n) in [("CC(=O)CCOC(C)=O","4-(acetyloxy)butan-2-one"),("NCCCCOC(C)=O","4-(acetyloxy)butan-1-amine")] {
        let a=analyze_name(&input(n),&Default::default()).unwrap_or_else(|e|panic!("{n}: {e:?}"));
        assert!(a.parsed.graph.is_isomorphic_to(&smiles::parse_smiles(s).unwrap()).unwrap());
        assert_eq!(a.supplied.designation,None,"{n}");assert!(a.input_requirement.is_err());
    }
}
#[test]
fn partial_ester_numbering_and_complete_prefixes_ignore_storage_and_ids() {
    let g=smiles::parse_smiles("O=C(O)c1c(Cl)cccc1C(=O)OCC").unwrap();let name="2-chloro-6-(ethoxycarbonyl)benzoic acid";let mut seed=7311u64;
    for _ in 0..12 {
        let mut p=g.clone();for i in (1..p.atoms.len()).rev(){seed=seed.wrapping_mul(6364136223846793005).wrapping_add(1);p.atoms.swap(i,seed as usize%(i+1));}
        let ids=p.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("ester-prefix-{i}"))).collect::<std::collections::BTreeMap<_,_>>();
        for a in &mut p.atoms {a.id=ids[&a.id].clone();}for b in &mut p.bonds {b.atoms=b.atoms.clone().map(|a|ids[&a].clone());b.atoms.swap(0,1);}p.bonds.reverse();
        for c in &mut p.components {c.atoms=c.atoms.iter().rev().map(|a|ids[a].clone()).collect();}
        p.assumptions.push(graph::GraphAssumptionV1 {code:"fixture-name".into(),detail:Some("methane".into())});
        assert_eq!(structure_to_name(&p,&options()).unwrap().name,name);
    }
    let v2=ChemicalGraphV2::from_v1(&g);assert_eq!(EnglishIupac2013GraphV2Engine.name_graph_v2(&v2,&options()).unwrap().name,name);
    assert!(name_to_structure_v2(&input(name)).unwrap().graph.is_isomorphic_to(&v2).unwrap());
}
#[test]
fn one_carbonyl_cannot_silently_discard_an_inner_alkoxy_multiplier() {
    for n in ["4-(dimethoxycarbonyl)benzoic acid","4-(trimethoxycarbonyl)benzoic acid"] {
        assert!(matches!(analyze_name(&input(n),&Default::default()),Err(NamingFailure::InvalidInput {..})),"{n}");
    }
}
#[test]
fn outer_multiplication_counts_complete_ester_groups_independently() {
    pair("O=C(O)c1cc(C(=O)OC)cc(C(=O)OC)c1","3,5-bis(methoxycarbonyl)benzoic acid");
    pair("O=C(O)c1cc(OC(C)=O)cc(OC(C)=O)c1","3,5-bis(acetyloxy)benzoic acid");
    let a=analyze_name(&input("3,5-di(methoxycarbonyl)benzoic acid"),&Default::default()).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&smiles::parse_smiles("O=C(O)c1cc(C(=O)OC)cc(C(=O)OC)c1").unwrap()).unwrap());
    assert_eq!(a.supplied.designation,None);assert!(a.input_requirement.is_err());
}
