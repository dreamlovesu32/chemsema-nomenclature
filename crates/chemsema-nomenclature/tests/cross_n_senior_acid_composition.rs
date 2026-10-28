//! P-44/P-45/P-66.1.1.4.3: independent whole-graph N-linked acid targets.
use chemsema_nomenclature::*;
const UNEQUAL:&str="CC(=O)N(c1ccccc1C(=O)O)c1ccc(C(=O)O)cc1";
const NAME:&str="2-[N-(4-carboxyphenyl)acetamido]benzoic acid";
#[test]
fn shared_parent_selection_retains_the_other_n_acid_child() {
    let g=smiles::parse_smiles(UNEQUAL).unwrap();
    let p=english::plan::plan_organic_graph(&g).unwrap_or_else(|e|panic!("{e:?}")).expect("actual cross-N acid plan").structure.unwrap();
    assert!(p.graph().is_isomorphic_to(&g).unwrap());assert_eq!(p.render().unwrap().name,NAME);
    let named=structure_to_name(&g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap();assert_eq!(named.name,NAME);
    let input=NameInput {name:NAME.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
    let a=analyze_name(&input,&Default::default()).unwrap();assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&g).unwrap());
    assert!(a.input_requirement.is_ok(),"{:?}",a.supplied);
}

#[test]
fn principal_acid_count_and_prefix_count_precede_a_junior_locant_advantage() {
    for (structure,name) in [
        ("CC(=O)N(c1ccccc1C(=O)O)c1ccc(C(=O)O)c(Cl)c1","4-[N-(2-carboxyphenyl)acetamido]-2-chlorobenzoic acid"),
        ("CC(=O)N(c1ccccc1C(=O)O)c1cc(C(=O)O)cc(C(=O)O)c1","5-[N-(2-carboxyphenyl)acetamido]benzene-1,3-dicarboxylic acid"),
    ] {
        let target=smiles::parse_smiles(structure).unwrap();
        let named=structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap();
        assert_eq!(named.name,name);
        let a=analyze_name(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)},&Default::default()).unwrap();
        assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&target).unwrap());assert!(a.input_requirement.is_ok(),"{:?}",a.supplied);
    }
}

#[test]
fn substitutive_source_does_not_borrow_the_multiplicative_pin() {
    for (structure,source,preferred) in [
        ("CC(=O)N(c1ccc(C(=O)O)cc1)c1ccc(C(=O)O)cc1","4-[N-(4-carboxyphenyl)acetamido]benzoic acid","4,4′-(acetylazanediyl)dibenzoic acid"),
        ("CCC(=O)N(c1ccccc1C(=O)O)c1ccccc1C(=O)O","2-[N-(2-carboxyphenyl)propanamido]benzoic acid","2,2′-(propanoylazanediyl)dibenzoic acid"),
        ("CC(=O)N(C1CCC(C(=O)O)CC1)C1CCC(C(=O)O)CC1","4-[N-(4-carboxycyclohexyl)acetamido]cyclohexane-1-carboxylic acid","4,4′-(acetylazanediyl)di(cyclohexane-1-carboxylic acid)"),
    ] {
    let target=smiles::parse_smiles(structure).unwrap();
    let input=NameInput {name:source.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
    let a=analyze_name(&input,&Default::default()).unwrap();
    assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&target).unwrap());
    assert!(a.input_requirement.is_err(),"inferior substitutive source was granted PIN: {:?}",a.supplied);
    assert_eq!(a.supplied.general_use,Some(true));
    assert_eq!(english::general::qualified_public_name_designation(source,NameKind::Systematic),Some(english::general::NameDesignation::GeneralSystematic));
    assert_eq!(a.parsed.canonical_name,preferred);
    assert_eq!(a.canonical.designation,Some(english::general::NameDesignation::Preferred));
    assert!(name_to_structure(&input).is_err());
    let general=NameInput {kind:Some(NameKind::Systematic),..input};
    assert!(analyze_name(&general,&Default::default()).unwrap().input_requirement.is_ok());
    // This property belongs to the returned canonical spelling; the exact
    // supplied General spelling is checked independently above.
    let parsed=name_to_structure(&general).unwrap();
    assert_eq!(parsed.canonical_name,preferred);
    assert_eq!(parsed.iupac_designation(),Some(english::general::NameDesignation::Preferred));
    }
}

#[test]
fn unequal_multiplicative_general_source_keeps_graph_and_selects_substitutive_pin() {
    let input=NameInput {name:"2,4′-(acetylazanediyl)dibenzoic acid".into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)};
    let a=analyze_name(&input,&Default::default()).unwrap();
    let target=smiles::parse_smiles(UNEQUAL).unwrap();
    assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&target).unwrap());
    assert!(a.input_requirement.is_ok(),"{:?}",a.supplied);
    assert_eq!(a.parsed.canonical_name,NAME);
    assert_eq!(a.canonical.designation,Some(english::general::NameDesignation::Preferred));
}

#[test]
fn acid_parent_choice_is_independent_of_atom_ids_and_arbitrary_storage() {
    let original=smiles::parse_smiles(UNEQUAL).unwrap();
    for step in [5,7] {
        let mut g=original.clone();
        let ids=g.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("node-{}",i*37+11))).collect::<std::collections::BTreeMap<_,_>>();
        for atom in &mut g.atoms {atom.id=ids[&atom.id].clone();}
        for bond in &mut g.bonds {for atom in &mut bond.atoms {*atom=ids[atom].clone();}}
        for component in &mut g.components {for atom in &mut component.atoms {*atom=ids[atom].clone();}}
        // Both steps are coprime to this independent target's atom count.
        let n=g.atoms.len();assert_eq!((0..n).map(|i|i*step%n).collect::<std::collections::BTreeSet<_>>().len(),n);
        let atoms=g.atoms.clone();g.atoms=(0..n).map(|i|atoms[i*step%n].clone()).collect();g.bonds.reverse();
        let result=structure_to_name(&g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap();
        assert_eq!(result.name,NAME);
        assert!(g.is_isomorphic_to(&original).unwrap());
    }
}

#[test]
fn unselected_amino_acid_arms_keep_their_retained_parent_obligation() {
    for (structure,source) in [
        ("CC(=O)N(CC(=O)O)c1ccc(C(=O)O)cc1","4-[N-(carboxymethyl)acetamido]benzoic acid"),
        ("CC(=O)N(C(C)C(=O)O)c1ccc(C(=O)O)cc1","4-[N-(1-carboxyethyl)acetamido]benzoic acid"),
        ("CC(=O)N(CCC(=O)O)c1ccc(C(=O)O)cc1","4-[N-(2-carboxyethyl)acetamido]benzoic acid"),
        ("CC(=O)N(C(CO)C(=O)O)c1ccc(C(=O)O)cc1","4-[N-(1-carboxy-2-hydroxyethyl)acetamido]benzoic acid"),
        ("CC(=O)N(CC(O)C(=O)O)c1ccc(C(=O)O)cc1","4-[N-(2-carboxy-2-hydroxyethyl)acetamido]benzoic acid"),
    ] {
        let target=smiles::parse_smiles(structure).unwrap();
        let preferred=structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred});
        assert!(matches!(preferred,Err(NamingFailure::Unresolved {..})),"selected aromatic mother erased an amino-acid arm: {source}: {preferred:?}");
        let general=structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Systematic}).unwrap();
        assert_eq!(general.name,source);
        let input=NameInput {name:source.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
        let a=analyze_name(&input,&NameAnalysisOptions {output_request:Some(NameKind::Preferred),..Default::default()}).unwrap();
        assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&target).unwrap());
        assert!(a.input_requirement.is_err(),"{source}: {:?}",a.supplied);
        assert_eq!(a.supplied.general_use,Some(true),"{source}: {:?}",a.supplied);
        assert!(matches!(a.supplied.qualification_issue,Some(NamingFailure::Unresolved {..})));
        assert_eq!(english::general::qualified_public_name_designation(source,NameKind::Systematic),Some(english::general::NameDesignation::GeneralSystematic));
        assert!(a.requested_output.unwrap().is_err());
        let g=name_to_structure(&NameInput {kind:Some(NameKind::Systematic),..input}).unwrap();
        assert!(chemistry::same_benzene_core_representation(&g.graph,&target).unwrap());
    }
}

#[test]
fn retained_amino_sources_do_not_have_to_choose_the_systematic_ring_parent() {
    for (structure,source) in [
        ("CC(=O)N(CC(=O)O)c1ccc(C(=O)O)cc1","N-acetyl-N-(4-carboxyphenyl)glycine"),
        ("CC(=O)N(C(C)C(=O)O)c1ccc(C(=O)O)cc1","N-acetyl-N-(4-carboxyphenyl)alanine"),
        ("CC(=O)N(CCC(=O)O)c1ccc(C(=O)O)cc1","N-acetyl-N-(4-carboxyphenyl)β-alanine"),
    ] {
        let target=smiles::parse_smiles(structure).unwrap();
        let a=analyze_name(&NameInput {name:source.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)},&Default::default()).unwrap();
        assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&target).unwrap(),"{source}");
        assert_eq!(a.supplied.designation,Some(english::general::NameDesignation::RetainedGeneral),"{source}: {:?}",a.supplied);
        assert_eq!(a.supplied.is_retained,Some(true),"{source}: {:?}",a.supplied);
        assert_ne!(a.canonical.is_retained,Some(false),"unresolved PIN cannot prove a known retained fallback nonretained: {source}");
        assert!(a.supplied.check(Some(NameKind::Retained)).is_ok());
        assert!(a.input_requirement.is_ok(),"{source}: {:?}",a.supplied);
        assert!(a.supplied.check(Some(NameKind::Preferred)).is_err());
    }
}

#[test]
fn retained_functional_parent_still_obeys_complete_graph_functional_seniority() {
    for (structure,source) in [
        ("COC(=O)CN(C(C)=O)c1ccc(C(=O)O)cc1","methyl N-acetyl-N-(4-carboxyphenyl)glycinate"),
        ("COC(=O)CN(O)O","methyl N,N-dihydroxyglycinate"),
    ] {
        let target=smiles::parse_smiles(structure).unwrap();
        let a=analyze_name(&NameInput {name:source.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)},&Default::default()).unwrap();
        assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&target).unwrap());
        assert!(a.input_requirement.is_err(),"retained ester source erased a senior acid: {source}: {:?}",a.supplied);
    }
    // P-103.2.3 (PDF1040) explicitly permits N,N-dihydroxyglycine:
    // the carbon acid remains the source suffix; two N-OH groups do not
    // by themselves invalidate a retained amino-acid source.
    let input=NameInput {name:"N,N-dihydroxyglycine".into(),language:NamingLanguage::English,kind:Some(NameKind::Retained)};
    let a=analyze_name(&input,&Default::default()).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&smiles::parse_smiles("ON(O)CC(=O)O").unwrap()).unwrap());
    assert_eq!(a.supplied.is_retained,Some(true));assert!(a.input_requirement.is_ok(),"{:?}",a.supplied);
}

#[test]
fn retained_parent_context_cannot_erase_incorrect_child_writing() {
    let target=smiles::parse_smiles("CC(=O)N(CC(=O)O)c1ccc(C(=O)O)cc1").unwrap();
    for source in ["N-(4-carboxyphenyl)-N-acetylglycine","N-acetyl-N-(04-carboxyphenyl)glycine"] {
        let a=analyze_name(&NameInput {name:source.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)},&Default::default()).unwrap();
        assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&target).unwrap());
        assert!(a.input_requirement.is_err(),"retained functional parent erased child syntax: {source}: {:?}",a.supplied);
    }
}
