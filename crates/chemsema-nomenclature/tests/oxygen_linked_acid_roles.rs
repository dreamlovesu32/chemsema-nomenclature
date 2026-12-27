//! P-41/P-44/P-68/P-103: actual acid role across an N-O-C interface.
use chemsema_nomenclature::*;
fn permuted(g:&ChemicalGraphV1,mut seed:u64)->ChemicalGraphV1 {
    let mut p=g.clone();for i in (1..p.atoms.len()).rev(){seed=seed.wrapping_mul(6364136223846793005).wrapping_add(1);p.atoms.swap(i,seed as usize%(i+1));}
    let ids=p.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("oxygen-acid-role-{}",i*37))).collect::<std::collections::BTreeMap<_,_>>();
    for a in &mut p.atoms{a.id=ids[&a.id].clone();}for b in &mut p.bonds{b.atoms=[ids[&b.atoms[1]].clone(),ids[&b.atoms[0]].clone()];}p.bonds.reverse();
    for c in &mut p.components{c.atoms=c.atoms.iter().rev().map(|a|ids[a].clone()).collect();}p
}

#[test]
fn existing_aminooxy_amine_source_keeps_its_structural_qualification() {
    let a=english::organic_parser::analyze_organic_name("2-(aminooxy)ethan-1-amine").unwrap().unwrap();
    let target=smiles::parse_smiles("NCCON").unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());assert_eq!(a.input_is_preferred,Some(true));
    let parsed=name_to_structure(&NameInput {name:"2-(aminooxy)ethan-1-amine".into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();
    assert!(parsed.graph.is_isomorphic_to(&target).unwrap());
}
#[test]
fn actual_oxygen_child_acid_remains_in_complete_parent_comparison() {
    for (smiles,name) in [
        ("O=C(O)CCC(=O)N(OCC(=O)O)C(=O)CCC(=O)O","4,4′-[(carboxymethoxy)azanediyl]bis(4-oxobutanoic acid)"),
        ("O=C(O)c1ccc(C(=O)N(OCC(=O)O)C(=O)c2ccc(C(=O)O)cc2)cc1","4,4′-{[(carboxymethoxy)azanediyl]bis(carbonyl)}dibenzoic acid"),
    ] {
        let target=smiles::parse_smiles(smiles).unwrap();
        assert_eq!(structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,name);
        for seed in [13,41,89] {
            assert_eq!(structure_to_name(&permuted(&target,seed),&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,name);
        }
        let parsed=name_to_structure(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();
        assert!(chemistry::same_benzene_core_representation(&parsed.graph,&target).unwrap());
    }
}

#[test]
fn oxygen_linked_acid_can_win_without_losing_the_complete_amidooxy_child() {
    for (smiles,name) in [
        ("O=C(O)CCCCON(C(=O)CCC(=O)O)C(=O)CCC(=O)O","5-{[3-carboxy-N-(3-carboxypropanoyl)propanamido]oxy}pentanoic acid"),
        ("O=C(O)c1ccc(ON(C(=O)CCC(=O)O)C(=O)CCC(=O)O)cc1","4-{[3-carboxy-N-(3-carboxypropanoyl)propanamido]oxy}benzoic acid"),
        ("O=C(O)C(ON(C(=O)CCC(=O)O)C(=O)CCC(=O)O)C(=O)O","{[3-carboxy-N-(3-carboxypropanoyl)propanamido]oxy}propanedioic acid"),
    ] {
        let target=smiles::parse_smiles(smiles).unwrap();
        let named=structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap();assert_eq!(named.name,name);
        assert!(named.decisions.iter().any(|d|d.source_section.starts_with("P-68.3.1.1.1")));
        for seed in [13,41,89] {
            assert_eq!(structure_to_name(&permuted(&target,seed),&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,name);
        }
        let parsed=name_to_structure(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();
        assert!(chemistry::same_benzene_core_representation(&parsed.graph,&target).unwrap());
    }
}

#[test]
fn explicit_unique_parent_locant_preserves_structure_without_preferred_qualification() {
    // P-14.3.4.6: all substitutable carbon hydrogens are at C2.
    let name="2-{[3-carboxy-N-(3-carboxypropanoyl)propanamido]oxy}propanedioic acid";
    let target=smiles::parse_smiles("O=C(O)C(ON(C(=O)CCC(=O)O)C(=O)CCC(=O)O)C(=O)O").unwrap();
    let analysis=english::organic_parser::analyze_organic_name(name).unwrap().unwrap();
    assert!(analysis.parsed.graph.is_isomorphic_to(&target).unwrap());
    assert_eq!(analysis.input_is_preferred,Some(false));
    let parsed=name_to_structure(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)}).unwrap();
    assert!(parsed.graph.is_isomorphic_to(&target).unwrap());
    assert!(name_to_structure(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).is_err());
}

#[test]
fn trailing_amidooxy_separator_does_not_grant_preferred_source_status() {
    let name="5-{[3-carboxy-N-(3-carboxypropanoyl)propanamido]oxy}-pentanoic acid";
    let target=smiles::parse_smiles("O=C(O)CCCCON(C(=O)CCC(=O)O)C(=O)CCC(=O)O").unwrap();
    let a=english::organic_parser::analyze_organic_name(name).unwrap().unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());
    assert_eq!(a.input_is_preferred,Some(false));
    assert!(name_to_structure(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).is_err());
}

#[test]
fn missing_separator_before_next_locant_keeps_graph_without_preferred_status() {
    let name="5-{[3-carboxy-N-(3-carboxypropanoyl)propanamido]oxy}4-methylpentanoic acid";
    let target=smiles::parse_smiles("O=C(O)CCC(C)CON(C(=O)CCC(=O)O)C(=O)CCC(=O)O").unwrap();
    let a=english::organic_parser::analyze_organic_name(name).unwrap().unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());
    assert_eq!(a.input_is_preferred,Some(false));
    assert!(name_to_structure(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).is_err());
}

#[test]
fn oxygen_interface_caps_do_not_remove_intrinsic_amino_parent_obligations() {
    let target=smiles::parse_smiles("O=C(O)CCC(=O)N(OCC(N)C(=O)O)C(=O)CCC(=O)O").unwrap();
    let name="4,4′-[(2-amino-2-carboxyethoxy)azanediyl]bis(4-oxobutanoic acid)";
    // P-103.2.3: the O port belongs to the terminal hydroxyl of serine.
    let opts=NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred};
    let scope=|e:&NamingFailure|matches!(e,NamingFailure::Unsupported {rule_area,..} if rule_area.contains("P-100"));
    let pin=structure_to_name(&target,&opts);
    assert!(pin.as_ref().is_err_and(scope),"{pin:?}");
    let a=analyze_name(&NameInput{name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)},&Default::default()).unwrap();
    assert!(a.input_requirement.as_ref().is_err_and(scope),"{:?}",a.supplied);
    assert_eq!(a.supplied.general_use,Some(true));
    assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());
    let other=smiles::parse_smiles("O=C(O)CCC(=O)N(OC(CN)C(=O)O)C(=O)CCC(=O)O").unwrap();
    assert!(matches!(structure_to_name(&other,&opts),Err(NamingFailure::Unresolved {..})));
    assert_eq!(structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Systematic}).unwrap().name,name);
    let parsed=name_to_structure(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)}).unwrap();
    assert!(parsed.graph.is_isomorphic_to(&target).unwrap());
}

#[test]
fn aminooxy_suffix_carbonyls_keep_their_oxygen_and_nitrogen_children() {
    for (sm,name) in [
        ("NOC(=O)c1ccccc1","aminooxy(phenyl)methanone"),
        ("CN(C)OC(=O)C","1-[(dimethylamino)oxy]ethan-1-one"),
        ("CCN(CC)OC(=O)CC","1-[(diethylamino)oxy]propan-1-one"),
        ("CCN(C)OC(=O)CCC","1-{[ethyl(methyl)amino]oxy}butan-1-one"),
        ("CN(C)OC(=O)CCCl","3-chloro-1-[(dimethylamino)oxy]propan-1-one"),
        ("CN(C)OC(=O)CC(=O)C","1-[(dimethylamino)oxy]butane-1,3-dione"),
        ("CN(C)OC(=O)CO","1-[(dimethylamino)oxy]-2-hydroxyethan-1-one"),
        ("CN(C)OC(=O)CC(=O)O","3-[(dimethylamino)oxy]-3-oxopropanoic acid"),
    ] {
        let target=smiles::parse_smiles(sm).unwrap();
        let named=structure_to_name(&permuted(&target,73),&NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap_or_else(|err|panic!("{sm}: {err:?}"));
        assert_eq!(named.name,name);
        if !name.ends_with("acid") {
            assert!(named.decisions.iter().any(|d|d.source_section=="P-64.3.2"),"{name}");
            if !name.ends_with("dione") {assert!(!named.decisions.iter().any(|d|d.source_section=="P-64.1.1"));}
        }
        let interpreted=english::organic_parser::analyze_organic_name(name).unwrap().unwrap_or_else(||panic!("missing organic AST {name}"));
        assert!(interpreted.parsed.graph.is_isomorphic_to(&target).unwrap());
        let parsed=name_to_structure(&NameInput{name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap_or_else(|err|panic!("{name}: {err:?}"));
        assert!(parsed.graph.is_isomorphic_to(&target).unwrap());
    }
}

#[test]
fn o_acyl_general_source_binds_each_element_locant() {
    for (name,sm,pin) in [
        ("O-benzoylhydroxylamine","NOC(=O)c1ccccc1","aminooxy(phenyl)methanone"),
        ("O-acetyl-N,N-dimethylhydroxylamine","CC(=O)ON(C)C","1-[(dimethylamino)oxy]ethan-1-one"),
        ("O-acetyl-N,N-diethylhydroxylamine","CC(=O)ON(CC)CC","1-[(diethylamino)oxy]ethan-1-one"),
        ("O-butanoyl-N,N-dimethylhydroxylamine","CCCC(=O)ON(C)C","1-[(dimethylamino)oxy]butan-1-one"),
    ] {
        let mut source=NameInput{name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)};
        let parsed=name_to_structure(&source).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&smiles::parse_smiles(sm).unwrap()).unwrap());
        assert_eq!(parsed.canonical_name,pin);
        source.kind=Some(NameKind::Preferred);
        assert!(name_to_structure(&source).is_err());
    }
    // P-14.5: the acyl component cannot jump a senior prefix.
    let mut source=NameInput{name:"O-propanoyl-N,N-dimethylhydroxylamine".into(),language:NamingLanguage::English,kind:None};
    assert!(name_to_structure(&source).unwrap().graph.is_isomorphic_to(&smiles::parse_smiles("CCC(=O)ON(C)C").unwrap()).unwrap());
    source.kind=Some(NameKind::Systematic);
    assert!(name_to_structure(&source).is_err());
    for name in ["1-methoxyethan-1-one","2-[(dimethylamino)oxy]ethan-1-one","1-[(dimethylamino)oxy]ethanal","ethan-1-one"] {
        assert!(name_to_structure(&NameInput{name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).is_err(),"{name}");
    }
}

#[test]
fn benzoyl_aminooxy_binds_the_single_methanone_position() {
    let target=smiles::parse_smiles("NOC(=O)c1ccccc1").unwrap();
    for name in ["O-benzoylhydroxylamine","aminooxy(phenyl)methanone"] {
        let parsed=english::parse_p68_3_1_1(name).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&target).unwrap());
        assert_eq!(parsed.canonical_name,"aminooxy(phenyl)methanone");
    }
    assert_eq!(english::name_p68_3_1_1_preferred(&target).unwrap().name,"aminooxy(phenyl)methanone");
}
