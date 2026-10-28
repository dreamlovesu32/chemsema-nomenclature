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
    assert!(matches!(structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}),Err(NamingFailure::Unresolved {..})));
    assert_eq!(structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Systematic}).unwrap().name,name);
    let parsed=name_to_structure(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)}).unwrap();
    assert!(parsed.graph.is_isomorphic_to(&target).unwrap());
}
