//! P-66.1.1.4.1.1: independent original molecules, not parser-built targets.
use chemsema_nomenclature::*;
#[test]
fn senior_acid_and_ester_choose_incorporated_amino_oxo_or_exterior_carbamoyl() {
    for (s,n) in [
        ("O=C(O)CC(=O)N","3-amino-3-oxopropanoic acid"),
        ("O=C(O)CC(=O)NC","3-(methylamino)-3-oxopropanoic acid"),
        ("O=C(O)CC(=O)N(C)C","3-(dimethylamino)-3-oxopropanoic acid"),
        ("COC(=O)CCC(N)=O","methyl 4-amino-4-oxobutanoate"),
        ("O=C(O)c1ccccc1C(N)=O","2-carbamoylbenzoic acid"),
        ("O=C(O)CC(C(=O)N(C)C)CC(=O)O","3-(dimethylcarbamoyl)pentanedioic acid"),
        ("O=C(O)c1c(C(=O)N(C)c2ccccc2)ccc(C)c1","5-methyl-2-[methyl(phenyl)carbamoyl]benzoic acid"),
        ("O=C(O)CC(=O)NCCO","3-[(2-hydroxyethyl)amino]-3-oxopropanoic acid"),
        ("O=C(O)CC(=O)NCC(=O)OC","3-[(2-methoxy-2-oxoethyl)amino]-3-oxopropanoic acid"),
        ("O=C(O)CC(CC(N)=O)CCCC(=O)O","3-(2-amino-2-oxoethyl)heptanedioic acid"),
    ] {
        let g=smiles::parse_smiles(s).unwrap();
        let p=english::plan::plan_organic_graph(&g).unwrap_or_else(|e|panic!("{n}: {e:?}")).unwrap_or_else(||panic!("no shared plan: {n}"));
        assert_eq!(p.structure.unwrap().render().unwrap().name,n);
        assert_eq!(structure_to_name(&g,&NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,n);
        let direct=english::organic_parser::parse_organic_name(n).unwrap_or_else(|e|panic!("{n}: {e:?}")).unwrap_or_else(||panic!("no direct AST: {n}"));
        assert!(chemistry::same_benzene_core_representation(&g,&direct.graph).unwrap(),"{n}");
        assert!(!direct.ast.unqualified_syntax,"{n}: {:?}",direct.ast);
        let input=NameInput {name:n.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
        let a=analyze_name(&input,&Default::default()).unwrap_or_else(|e|panic!("{n}: {e:?}"));
        assert_eq!(a.supplied.designation,Some(english::general::NameDesignation::Preferred),"{n}");
        assert!(a.input_requirement.is_ok());assert!(chemistry::same_benzene_core_representation(&name_to_structure(&input).unwrap().graph,&g).unwrap());
    }
}
#[test]
fn retained_oxamic_parent_and_its_real_n_and_organyl_derivatives_are_selected() {
    for (s,n) in [
        ("NC(=O)C(=O)O","oxamic acid"),
        ("CNC(=O)C(=O)O","N-methyloxamic acid"),
        ("CN(C)C(=O)C(=O)O","N,N-dimethyloxamic acid"),
        ("CN(CC)C(=O)C(=O)O","N-ethyl-N-methyloxamic acid"),
        ("COC(=O)C(N)=O","methyl oxamate"),
        ("COC(=O)C(=O)NC","methyl N-methyloxamate"),
    ] {
        let g=smiles::parse_smiles(s).unwrap();
        assert_eq!(structure_to_name(&g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,n);
        let input=NameInput {name:n.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
        let p=english::organic_parser::parse_organic_name(n).unwrap_or_else(|e|panic!("{n}: {e:?}")).unwrap();assert!(!p.ast.unqualified_syntax,"{n}");
        assert!(p.graph.is_isomorphic_to(&g).unwrap(),"{n}");
        let a=analyze_name(&input,&Default::default()).unwrap_or_else(|e|panic!("{n}: {e:?}"));
        assert!(a.input_requirement.is_ok(),"{n}: {:?}",a.supplied);
        assert!(name_to_structure(&input).unwrap().graph.is_isomorphic_to(&g).unwrap());
    }
}
#[test]
fn general_carbamoyl_and_aminocarbonyl_methods_preserve_independent_targets() {
    use english::general::NameDesignation as D;
    for (s,n) in [
        ("O=C(O)CC(N)=O","carbamoylacetic acid"),
        ("O=C(O)CC(N)=O","(aminocarbonyl)acetic acid"),
        ("O=C(O)CC(C(=O)N(C)C)CC(=O)O","3-[(dimethylamino)carbonyl]pentanedioic acid"),
        ("NC(=O)C(=O)O","amino(oxo)acetic acid"),
        ("O=C(O)CC(CC(N)=O)CCCC(=O)O","3-(carbamoylmethyl)heptanedioic acid"),
        ("O=C(O)CC(CC(N)=O)CCCC(=O)O","3-[(aminocarbonyl)methyl]heptanedioic acid"),
    ] {
        let input=NameInput {name:n.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
        let a=analyze_name(&input,&Default::default()).unwrap_or_else(|e|panic!("{n}: {e:?}"));
        assert!(a.parsed.graph.is_isomorphic_to(&smiles::parse_smiles(s).unwrap()).unwrap(),"{n}");
        assert_eq!(a.supplied.designation,Some(D::GeneralSystematic),"{n}");assert!(a.input_requirement.is_err());
        assert!(name_to_structure(&NameInput {kind:Some(NameKind::Systematic),..input}).is_ok(),"{n}");
    }
}

#[test]
fn mapped_carbamoyl_numbering_survives_arbitrary_storage_and_v2_ingress() {
    let name="5-methyl-2-[methyl(phenyl)carbamoyl]benzoic acid";
    let g=smiles::parse_smiles("O=C(O)c1c(C(=O)N(C)c2ccccc2)ccc(C)c1").unwrap();
    let options=NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred};
    let mut seed=8131u64;
    for _ in 0..12 {
        let mut p=g.clone();
        for i in (1..p.atoms.len()).rev() {seed=seed.wrapping_mul(6364136223846793005).wrapping_add(1);p.atoms.swap(i,seed as usize%(i+1));}
        let ids=p.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("amide-{i}"))).collect::<std::collections::BTreeMap<_,_>>();
        for a in &mut p.atoms {a.id=ids[&a.id].clone();}
        for (i,b) in p.bonds.iter_mut().enumerate() {b.id=format!("amide-bond-{i}");b.atoms=b.atoms.clone().map(|a|ids[&a].clone());b.atoms.swap(0,1);}
        p.bonds.reverse();for c in &mut p.components {c.atoms=c.atoms.iter().rev().map(|a|ids[a].clone()).collect();}
        p.assumptions.push(graph::GraphAssumptionV1 {code:"fixture-name".into(),detail:Some("methane".into())});
        assert_eq!(structure_to_name(&p,&options).unwrap().name,name);
    }
    let v2=ChemicalGraphV2::from_v1(&g);
    assert_eq!(EnglishIupac2013GraphV2Engine.name_graph_v2(&v2,&options).unwrap().name,name);
    assert!(name_to_structure_v2(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap().graph.is_isomorphic_to(&v2).unwrap());
}

#[test]
fn long_chain_and_outer_multiplicity_use_the_same_complete_amide_operation() {
    for (s,n) in [
        (format!("O=C(O){}C(=O)NC","C".repeat(19)),"21-(methylamino)-21-oxohenicosanoic acid"),
        ("O=C(O)c1cc(C(N)=O)cc(C(N)=O)c1".into(),"3,5-dicarbamoylbenzoic acid"),
        ("O=C(O)c1cc(C(=O)N(C)C)cc(C(=O)N(C)C)c1".into(),"3,5-bis(dimethylcarbamoyl)benzoic acid"),
    ] {
        let g=smiles::parse_smiles(&s).unwrap();
        let o=NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred};
        assert_eq!(structure_to_name(&g,&o).unwrap().name,n);
        let p=name_to_structure(&NameInput {name:n.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();
        assert!(chemistry::same_benzene_core_representation(&g,&p.graph).unwrap(),"{n}");
    }
}

#[test]
fn oxamate_ionic_context_preserves_the_actual_charge_and_counterion() {
    let g=smiles::parse_smiles("[Na+].[O-]C(=O)C(N)=O").unwrap();
    let n="sodium oxamate";
    assert_eq!(structure_to_name(&g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,n);
    let p=name_to_structure(&NameInput {name:n.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();
    assert!(g.is_isomorphic_to(&p.graph).unwrap());
}

#[test]
fn neutral_amide_operation_does_not_erase_isotopes_or_n_cycles() {
    // P-12.4/P-8/P-66: these require additional semantic owners; a
    // refusal is an interim boundary, never acceptance of their full naming.
    for s in ["O=C(O)C[13C](=O)N","O=C(O)CC(=O)N1CC1","O=C(O)CC(=O)N[O-]"] {
        let g=smiles::parse_smiles(s).unwrap();let before=g.clone();
        assert!(english::plan::plan_organic_graph(&g).unwrap().is_none(),"{s}");
        assert_eq!(g,before);
    }
}
#[test]
fn retained_parent_n_order_and_repeated_units_cannot_borrow_pin_from_structure() {
    for (s,n) in [
        ("CN(CC)C(=O)C(=O)O","N-methyl-N-ethyloxamic acid"),
        ("CN(C)C(=O)C(=O)O","N-methyl-N-methyloxamic acid"),
        ("O=C(O)c1ccccc1C(=O)N(C)C","2-[methyl(methyl)carbamoyl]benzoic acid"),
    ] {
        let a=analyze_name(&NameInput {name:n.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)},&Default::default()).unwrap();
        assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&smiles::parse_smiles(s).unwrap()).unwrap());
        assert_eq!(a.supplied.designation,None,"{n}");assert!(a.input_requirement.is_err());
    }
}
