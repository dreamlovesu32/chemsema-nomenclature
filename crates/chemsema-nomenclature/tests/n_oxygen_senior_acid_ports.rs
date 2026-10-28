//! P-68/P-66/P-41: independent complete N–O/acyl/acid combinations.
use chemsema_nomenclature::*;
fn permuted(g:&ChemicalGraphV1,mut seed:u64)->ChemicalGraphV1 {
    let mut p=g.clone();for i in (1..p.atoms.len()).rev(){seed=seed.wrapping_mul(6364136223846793005).wrapping_add(1);p.atoms.swap(i,seed as usize%(i+1));}
    let ids=p.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("oxygen-port-{}",i*37))).collect::<std::collections::BTreeMap<_,_>>();
    for a in &mut p.atoms{a.id=ids[&a.id].clone();}for b in &mut p.bonds{b.atoms=[ids[&b.atoms[1]].clone(),ids[&b.atoms[0]].clone()];}p.bonds.reverse();
    for c in &mut p.components{c.atoms=c.atoms.iter().rev().map(|a|ids[a].clone()).collect();}p
}
#[test]
fn actual_n_oxygen_child_composes_with_both_carbonyl_port_consumers() {
    for (smiles,name) in [
        ("O=C(O)CCC(=O)N(O)C(=O)CCC(=O)O","4,4′-(hydroxyazanediyl)bis(4-oxobutanoic acid)"),
        ("O=C(O)CCC(=O)N(OC)C(=O)CCC(=O)O","4,4′-(methoxyazanediyl)bis(4-oxobutanoic acid)"),
        ("O=C(O)c1ccc(C(=O)N(O)C(=O)c2ccc(C(=O)O)cc2)cc1","4,4′-[(hydroxyazanediyl)bis(carbonyl)]dibenzoic acid"),
        ("O=C(O)c1ccc(C(=O)N(OC)C(=O)c2ccc(C(=O)O)cc2)cc1","4,4′-[(methoxyazanediyl)bis(carbonyl)]dibenzoic acid"),
        ("O=C(O)c1ccc(C(=O)N(Oc2ccccc2)C(=O)c2ccc(C(=O)O)cc2)cc1","4,4′-[(phenoxyazanediyl)bis(carbonyl)]dibenzoic acid"),
        ("O=C(O)CCC(=O)N(OCCCl)C(=O)CCC(=O)O","4,4′-[(2-chloroethoxy)azanediyl]bis(4-oxobutanoic acid)"),
        ("O=C(O)c1ccc(C(=O)N(OCCCl)C(=O)c2ccc(C(=O)O)cc2)cc1","4,4′-{[(2-chloroethoxy)azanediyl]bis(carbonyl)}dibenzoic acid"),
    ] {
        let target=smiles::parse_smiles(smiles).unwrap();
        let plan=english::n_parent_link::plan_n_parent_links(&target).unwrap().expect("complete actual N-O modifier");
        assert!(plan.graph().is_isomorphic_to(&target).unwrap());
        let named=structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap();assert_eq!(named.name,name);
        assert!(named.decisions.iter().any(|d|d.source_section.starts_with("P-68.3.1.1.1")));
        for seed in [13,41,89]{assert_eq!(structure_to_name(&permuted(&target,seed),&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,name);}
        let source=name_to_structure(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();
        assert!(chemistry::same_benzene_core_representation(&source.graph,&target).unwrap());
    }
}

#[test]
fn n_oxygen_modifier_does_not_erase_original_amino_parent_obligations() {
    let target=smiles::parse_smiles("O=C(O)C(N)CC(=O)N(O)C(=O)CC(N)C(=O)O").unwrap();
    let word="4,4′-(hydroxyazanediyl)bis(2-amino-4-oxobutanoic acid)";
    assert!(matches!(structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}),Err(NamingFailure::Unresolved {..})));
    assert_eq!(structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Systematic}).unwrap().name,word);
    let a=analyze_name(&NameInput {name:word.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)},&Default::default()).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());assert!(a.input_requirement.is_ok());assert!(a.supplied.check(Some(NameKind::Preferred)).is_err());
}

#[test]
fn oxygen_child_and_centre_enclosures_keep_their_separate_qualifications() {
    let target=smiles::parse_smiles("O=C(O)c1ccc(C(=O)N(OCCCl)C(=O)c2ccc(C(=O)O)cc2)cc1").unwrap();
    for name in [
        "4,4′-[(2-chloroethoxyazanediyl)bis(carbonyl)]dibenzoic acid",
        "4,4′-{[(2-chloroethoxy)azanediyl]di(carbonyl)}dibenzoic acid",
    ] {
        let a=analyze_name(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)},&Default::default()).unwrap();
        assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&target).unwrap());assert!(a.input_requirement.is_err(),"{name}");
    }
}

#[test]
fn actual_n_oxygen_child_remains_when_unequal_acid_parents_compete() {
    for (smiles,name) in [
        ("O=C(O)CCC(=O)N(O)C(=O)CCCC(=O)O","5-(3-carboxy-N-hydroxypropanamido)-5-oxopentanoic acid"),
        ("O=C(O)c1ccc(C(=O)N(OC)C(=O)C2CCC(C(=O)O)CC2)cc1","4-[(4-carboxycyclohexane-1-carbonyl)(methoxy)carbamoyl]benzoic acid"),
    ] {
        let target=smiles::parse_smiles(smiles).unwrap();
        assert_eq!(structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,name);
        let source=name_to_structure(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();
        assert!(chemistry::same_benzene_core_representation(&source.graph,&target).unwrap());
    }
}
