//! P-44/P-45/P-66.1.1.4.3: independent whole-graph N-linked acid targets.
use chemsema_nomenclature::*;
const UNEQUAL:&str="CC(=O)N(c1ccccc1C(=O)O)c1ccc(C(=O)O)cc1";
const NAME:&str="2-[N-(4-carboxyphenyl)acetamido]benzoic acid";
#[test]
fn complete_name_order_resolves_a_real_equal_parent_tie_after_earlier_criteria() {
    // P-45.5, PDF417: the complete letter stream carboxybenzamido
    // precedes carboxyphenylcarbamoyl after acid count/parent/locants tie.
    let target=smiles::parse_smiles("O=C(O)c1ccc(C(=O)Nc2ccc(C(=O)O)cc2)cc1").unwrap();
    let source="4-(4-carboxybenzamido)benzoic acid";
    for graph in [target.clone(),interleaved(&target)] {
        let named=structure_to_name(&graph,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap_or_else(|e|panic!("{e:?}"));
        assert_eq!(named.name,source);
        assert!(named.decisions.iter().any(|d|d.rule_id=="en.iupac2013.p45.5"),"missing actual decision: {:?}",named.decisions);
    }
    let parsed=name_to_structure(&NameInput {name:source.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();
    assert!(chemistry::same_benzene_core_representation(&parsed.graph,&target).unwrap());
    let general="4-[(4-carboxyphenyl)carbamoyl]benzoic acid";
    let a=analyze_name(&NameInput {name:general.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)},&Default::default()).unwrap();
    assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&target).unwrap());
    assert!(a.input_requirement.is_ok(),"{:?}",a.supplied);
    assert_eq!(a.supplied.general_use,Some(true));assert!(a.supplied.check(Some(NameKind::Preferred)).is_err());
    let malformed="4-[(04-carboxyphenyl)carbamoyl]benzoic acid";
    let bad=analyze_name(&NameInput {name:malformed.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)},&Default::default()).unwrap();
    assert!(chemistry::same_benzene_core_representation(&bad.parsed.graph,&target).unwrap());
    assert!(bad.input_requirement.is_err(),"a General parent map cannot erase child syntax: {:?}",bad.supplied);
}
fn interleaved(g:&ChemicalGraphV1)->ChemicalGraphV1 {
    let mut p=g.clone();
    let ids=p.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("bridge-{}",i*19+3))).collect::<std::collections::BTreeMap<_,_>>();
    for a in &mut p.atoms {a.id=ids[&a.id].clone();}
    for b in &mut p.bonds {for a in &mut b.atoms {*a=ids[a].clone();}}
    for c in &mut p.components {for a in &mut c.atoms {*a=ids[a].clone();}c.atoms.reverse();}
    let atoms=p.atoms.clone();let n=atoms.len();
    p.atoms=(0..n).step_by(2).chain((1..n).step_by(2)).map(|i|atoms[i].clone()).collect();p.bonds.reverse();p
}
#[test]
fn a_winning_nonacyl_acid_parent_keeps_the_complete_partial_acyl() {
    // P-65.1.2.2.3/P-65.1.7.1/P-66.1.1.4.3: carboxy remains
    // an actual COOH in the source-bound acyl/amido operation. It does
    // not force the whole molecule to use the shorter acyl-side mother.
    for (structure,source) in [
        ("O=C(O)CCC(=O)Nc1ccc(C(=O)O)cc1","4-(3-carboxypropanamido)benzoic acid"),
        ("O=C(O)CC(=O)NCCCCCC(=O)O","6-(2-carboxyacetamido)hexanoic acid"),
        ("O=C(O)C(=O)Nc1ccc(C(=O)O)cc1","4-(oxaloamino)benzoic acid"),
    ] {
        let target=smiles::parse_smiles(structure).unwrap();
        let named=structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap_or_else(|e|panic!("{structure}: {e:?}"));
        assert_eq!(named.name,source);
        let a=analyze_name(&NameInput {name:source.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)},&Default::default()).unwrap_or_else(|e|panic!("{source}: {e:?}"));
        assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&target).unwrap());
        assert!(a.input_requirement.is_ok(),"{source}: {:?}",a.supplied);
        let permuted=interleaved(&target);assert!(permuted.is_isomorphic_to(&target).unwrap());
        assert_eq!(structure_to_name(&permuted,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,source);
    }
}
#[test]
fn partial_acylamino_source_is_general_and_retains_its_free_acid() {
    let target=smiles::parse_smiles("O=C(O)CCC(=O)Nc1ccc(C(=O)O)cc1").unwrap();
    let source="4-[(3-carboxypropanoyl)amino]benzoic acid";
    let a=analyze_name(&NameInput {name:source.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)},&Default::default()).unwrap();
    assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&target).unwrap());
    assert!(a.input_requirement.is_ok(),"{:?}",a.supplied);
    assert_eq!(a.supplied.general_use,Some(true));assert!(a.supplied.check(Some(NameKind::Preferred)).is_err());
    // P-65.1.2.2.3/P-65.1.7.2.1: a legitimate compound General
    // synonym must remain distinct from the prohibited formyl spelling.
    let target=smiles::parse_smiles("O=C(O)C(=O)Nc1ccc(C(=O)O)cc1").unwrap();
    for (source,allowed) in [
        ("4-[(carboxycarbonyl)amino]benzoic acid",true),
        ("4-[(carboxyformyl)amino]benzoic acid",false),
    ] {
        let a=analyze_name(&NameInput {name:source.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)},&Default::default()).unwrap_or_else(|e|panic!("{source}: {e:?}"));
        assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&target).unwrap());
        assert_eq!(a.input_requirement.is_ok(),allowed,"{source}: {:?}",a.supplied);
        assert!(a.supplied.check(Some(NameKind::Preferred)).is_err());
    }
}
#[test]
fn acid_on_the_acyl_arm_competes_without_erasing_the_other_acid() {
    // Literal structures are independent of the name parser. P-66.1.1.4.1.1
    // uses amino+oxo on the terminal chain, carbamoyl on the ring.
    for (structure,source) in [
        ("O=C(O)CCC(=O)NCC(=O)O","4-[(carboxymethyl)amino]-4-oxobutanoic acid"),
        ("O=C(O)c1ccc(C(=O)NCC(=O)O)cc1","4-[(carboxymethyl)carbamoyl]benzoic acid"),
        ("O=C(O)CCC(=O)N(C)CC(=O)O","4-[(carboxymethyl)(methyl)amino]-4-oxobutanoic acid"),
        ("O=C(O)c1ccc(C(=O)N(C)CC(=O)O)cc1","4-[(carboxymethyl)(methyl)carbamoyl]benzoic acid"),
        ("O=C(O)c1ccc(C(=O)N(CC(=O)O)CC(=O)O)cc1","4-[bis(carboxymethyl)carbamoyl]benzoic acid"),
    ] {
        let target=smiles::parse_smiles(structure).unwrap();
        let p=english::plan::plan_organic_graph(&target).unwrap_or_else(|e|panic!("{structure}: {e:?}")).expect("actual acid/acyl N bridge").structure.unwrap();
        assert!(p.graph().is_isomorphic_to(&target).unwrap());
        let general=structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Systematic}).unwrap_or_else(|e|panic!("{structure}: {e:?}"));
        assert_eq!(general.name,source);
        assert!(matches!(structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}),Err(NamingFailure::Unsupported {rule_area,..}) if rule_area.contains("P-100")),"glycine-arm PIN obligation must remain");
        let a=analyze_name(&NameInput {name:source.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)},&Default::default()).unwrap_or_else(|e|panic!("{source}: {e:?}"));
        assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&target).unwrap(),"{source}");
        assert!(a.input_requirement.is_ok(),"{source}: {:?}",a.supplied);
        assert_eq!(a.supplied.general_use,Some(true));
        assert!(a.supplied.check(Some(NameKind::Preferred)).is_err());
        // P-44/P-45: arbitrary storage permutations and changed IDs cannot
        // change which original acid component owns the suffix.
        let permuted=interleaved(&target);
        assert!(permuted.is_isomorphic_to(&target).unwrap());
        assert_eq!(structure_to_name(&permuted,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Systematic}).unwrap().name,source);
    }
}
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
    for (i,(structure,source)) in [
        ("CC(=O)N(CC(=O)O)c1ccc(C(=O)O)cc1","4-[N-(carboxymethyl)acetamido]benzoic acid"),
        ("CC(=O)N(C(C)C(=O)O)c1ccc(C(=O)O)cc1","4-[N-(1-carboxyethyl)acetamido]benzoic acid"),
        ("CC(=O)N(CCC(=O)O)c1ccc(C(=O)O)cc1","4-[N-(2-carboxyethyl)acetamido]benzoic acid"),
        ("CC(=O)N(C(CO)C(=O)O)c1ccc(C(=O)O)cc1","4-[N-(1-carboxy-2-hydroxyethyl)acetamido]benzoic acid"),
        ("CC(=O)N(CC(O)C(=O)O)c1ccc(C(=O)O)cc1","4-[N-(2-carboxy-2-hydroxyethyl)acetamido]benzoic acid"),
    ].into_iter().enumerate() {
        let target=smiles::parse_smiles(structure).unwrap();
        let preferred=structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred});
        // P-100: the complete glycine/alanine/beta/serine parents have a known
        // edition-scope issue here; other C-substituted rules stay unresolved.
        let expected_issue=|e:&NamingFailure|if i<4 {matches!(e,NamingFailure::Unsupported {rule_area,..} if rule_area.contains("P-100"))}else{matches!(e,NamingFailure::Unresolved {..})};
        assert!(preferred.as_ref().is_err_and(expected_issue),"selected aromatic mother erased an amino-acid arm: {source}: {preferred:?}");
        let general=structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Systematic}).unwrap();
        assert_eq!(general.name,source);
        let input=NameInput {name:source.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
        let a=analyze_name(&input,&NameAnalysisOptions {output_request:Some(NameKind::Preferred),..Default::default()}).unwrap();
        assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&target).unwrap());
        assert!(a.input_requirement.is_err(),"{source}: {:?}",a.supplied);
        assert_eq!(a.supplied.general_use,Some(true),"{source}: {:?}",a.supplied);
        assert!(a.supplied.qualification_issue.as_ref().is_some_and(expected_issue));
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
        ("CC(=O)N(CCC(=O)O)c1ccc(C(=O)O)cc1","N-acetyl-N-(4-carboxyphenyl)-β-alanine"),
        ("CC(=O)N(C(CO)C(=O)O)c1ccc(C(=O)O)cc1","N-acetyl-N-(4-carboxyphenyl)serine"),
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

#[test]
fn two_actual_n_ports_keep_remote_acids_in_parent_selection() {
    for (smiles,name) in [
        ("O=C(O)c1ccccc1NC(=O)CCC(=O)Nc2ccc(C(=O)O)cc2","2-[4-(4-carboxyanilino)-4-oxobutanamido]benzoic acid"),
        ("O=C(O)c1ccccc1NC(=O)CC(=O)Nc2cccc(C(=O)O)c2","2-[3-(3-carboxyanilino)-3-oxopropanamido]benzoic acid"),
    ] {
        let target=smiles::parse_smiles(smiles).unwrap();
        let p=english::plan::plan_organic_graph(&target).unwrap().expect("actual composite acid role domain").structure.unwrap();
        assert!(p.graph().is_isomorphic_to(&target).unwrap());
        for g in [&target,&interleaved(&target)] {
            let named=structure_to_name(g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap();
            assert_eq!(named.name,name,"P45 lower acid-parent junction must win");
        }
        let parsed=name_to_structure(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();
        assert!(chemistry::same_benzene_core_representation(&parsed.graph,&target).unwrap());
    }
}
#[test]
fn remote_amino_parent_obligations_survive_both_n_ports() {
    for (i,smiles) in ["O=C(O)c1ccc(NC(=O)CCC(=O)NCC(=O)O)cc1","O=C(O)c1ccc(NC(=O)CCC(=O)NCCCC(N)C(=O)O)cc1","O=C(O)c1ccc(NC(=O)CCC(N)C(=O)O)cc1"].into_iter().enumerate() {
    let target=smiles::parse_smiles(smiles).unwrap();
    let p=english::plan::plan_organic_graph(&target).unwrap().expect("remote glycine acid candidate").structure.unwrap();
    assert!(p.graph().is_isomorphic_to(&target).unwrap());
    let preferred=structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred});
    if i==0 {assert!(matches!(&preferred,Err(NamingFailure::Unsupported {rule_area,..}) if rule_area.contains("P-100")),"{preferred:?}");}
    else {assert!(matches!(&preferred,Err(NamingFailure::Unresolved {..})),"{smiles}: {preferred:?}");}
    let named=structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Systematic}).unwrap();
    eprintln!("remote General: {}",named.name);
    let parsed=name_to_structure(&NameInput {name:named.name,language:NamingLanguage::English,kind:Some(NameKind::Systematic)}).unwrap();
    assert!(chemistry::same_benzene_core_representation(&parsed.graph,&target).unwrap());
}
}

#[test]
fn multi_n_general_parent_sources_do_not_require_the_preferred_mother() {
    let target=smiles::parse_smiles("O=C(O)c1ccccc1NC(=O)CCC(=O)Nc2ccc(C(=O)O)cc2").unwrap();
    for name in ["4-[4-(2-carboxyanilino)-4-oxobutanamido]benzoic acid","2-{4-[(4-carboxyphenyl)amino]-4-oxobutanamido}benzoic acid"] {
        let a=analyze_name(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)},&Default::default()).unwrap();
        assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&target).unwrap());
        assert!(a.input_requirement.is_ok(),"{name}: {:?}",a.supplied);
        assert!(a.supplied.check(Some(NameKind::Preferred)).is_err(),"{name} cannot borrow the selected PIN");
    }
    for name in ["6-[4-(4-carboxyanilino)-4-oxobutanamido]benzoic acid","4-[4-(02-carboxyanilino)-4-oxobutanamido]benzoic acid"] {
        let a=analyze_name(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)},&Default::default()).unwrap();
        assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&target).unwrap());
        assert!(a.input_requirement.is_err(),"{name} is not a locally correct General source: {:?}",a.supplied);
    }
}
