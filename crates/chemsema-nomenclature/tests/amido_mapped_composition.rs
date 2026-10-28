//! P-66.1.1.4.3: independent source structures for the shared N-acyl operation.
use chemsema_nomenclature::*;
#[test]
fn hidden_amide_precursor_cannot_hide_a_senior_nitrile() {
    let target=smiles::parse_smiles("O=C(N1CC1)CCC#N").unwrap();
    let input=NameInput {name:"1-(aziridin-1-yl)-3-cyanopropan-1-one".into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
    let a=analyze_name(&input,&Default::default()).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());
    assert_eq!(a.supplied.designation,None,"the actual hidden-amide pseudoketone cannot outrank a nitrile");
    assert!(a.input_requirement.is_err());
    assert!(name_to_structure(&input).is_err());
    // P-41/P-64.7: generation must not return the same incorrect ketone
    // PIN through another compatibility route. A nitrile owner may succeed.
    if let Ok(n)=structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}) {assert!(n.name.ends_with("nitrile"),"{n:?}");}
}
#[test]
fn simple_lactam_source_evidence_agrees_with_strict_parse() {
    use english::general::NameDesignation as D;
    for (s,pin,general) in [
        ("N1C(=O)C1","aziridin-2-one","ethano-2-lactam"),
        ("N1C(=O)CC1","azetidin-2-one","propano-3-lactam"),
        ("N1C(=O)CCC1","pyrrolidin-2-one","butano-4-lactam"),
        ("N1C(=O)CCCC1","piperidin-2-one","pentano-5-lactam"),
        ("N1C(=O)CCCCC1","azepan-2-one","hexano-6-lactam"),
        ("N1C(=O)CCCCCC1","azocan-2-one","heptano-7-lactam"),
    ] {
        let target=smiles::parse_smiles(s).unwrap();
        for (name,d) in [(pin,D::Preferred),(general,D::GeneralSystematic)] {
            let input=NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
            let a=analyze_name(&input,&Default::default()).unwrap_or_else(|e|panic!("{name}: {e:?}"));
            assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap(),"{name}");
            assert_eq!(a.supplied.designation,Some(d),"{name}");
            assert_eq!(a.input_requirement.is_ok(),d==D::Preferred,"{name}");
            assert_eq!(name_to_structure(&input).is_ok(),a.input_requirement.is_ok(),"{name}");
            assert!(name_to_structure(&NameInput {kind:Some(NameKind::Systematic),..input}).unwrap().graph.is_isomorphic_to(&target).unwrap());
        }
    }
}

#[test]
fn exterior_ring_n_acyl_source_properties_are_independent_of_selected_name() {
    use english::general::NameDesignation as D;
    for (s,pin,general) in [
        ("CC(=O)N1CC1","1-(aziridin-1-yl)ethan-1-one","1-acetylaziridine"),
        ("CCC(=O)N1CCCC1","1-(pyrrolidin-1-yl)propan-1-one","1-propanoylpyrrolidine"),
        ("CC(=O)N1CCCCC1","1-(piperidin-1-yl)ethan-1-one","1-acetylpiperidine"),
    ] {
        let target=smiles::parse_smiles(s).unwrap();
        for (name,d) in [(pin,D::Preferred),(general,D::GeneralSystematic)] {
            let input=NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
            let a=analyze_name(&input,&Default::default()).unwrap_or_else(|e|panic!("{name}: {e:?}"));
            assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap(),"{name}");
            assert_eq!(a.supplied.designation,Some(d),"{name}");
            assert_eq!(a.input_requirement.is_ok(),d==D::Preferred,"{name}");
            assert_eq!(name_to_structure(&input).is_ok(),a.input_requirement.is_ok(),"{name}");
            assert!(name_to_structure(&NameInput {kind:Some(NameKind::Systematic),..input}).is_ok(),"{name}");
        }
    }
    // P-16.5: the extra hyphen is interpretable, never source-qualified by
    // the different selected spelling. Preserve the independent target graph.
    let input=NameInput {name:"1-(aziridin-1-yl)-ethan-1-one".into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
    let a=analyze_name(&input,&Default::default()).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&smiles::parse_smiles("CC(=O)N1CC1").unwrap()).unwrap());
    assert_eq!(a.supplied.designation,None);assert!(a.input_requirement.is_err());
}
// P-100/P-103: these complete beta-alanine parent operations have
// General constructions but no selected overall PIN in the frozen edition.
fn target_kind(name:&str)->NameKind {
    if name.starts_with("3-")&&name.ends_with("propanoic acid")||name=="methyl 3-benzamidopropanoate" {NameKind::Systematic}else{NameKind::Preferred}
}
#[test]
fn senior_acid_and_ester_retain_the_complete_n_acyl_operation() {
    for (s,n) in [
        ("CC(=O)NCCC(=O)O","3-acetamidopropanoic acid"),
        ("O=CNc1ccc(C(=O)O)cc1","4-formamidobenzoic acid"),
        ("COC(=O)CCNC(=O)c1ccccc1","methyl 3-benzamidopropanoate"),
        ("CCC(=O)N(C)CCC(=O)O","3-(N-methylpropanamido)propanoic acid"),
        ("O=C(O)CCNC(=O)CCl","3-(2-chloroacetamido)propanoic acid"),
        ("O=C(O)CCNC(=O)C1CCCCC1","3-cyclohexanecarboxamidopropanoic acid"),
    ] {
        let g=smiles::parse_smiles(s).unwrap();
        let plan=english::plan::plan_organic_graph(&g).unwrap_or_else(|e|panic!("{s}: {e:?}")).unwrap_or_else(||panic!("no shared plan {s}"));
        let mapped=plan.structure.unwrap();assert!(mapped.graph().is_isomorphic_to(&g).unwrap());
        let kind=target_kind(n);
        if kind==NameKind::Preferred {assert_eq!(mapped.render().unwrap().name,n);}else {assert!(matches!(mapped.render(),Err(NamingFailure::Unsupported {rule_area,..}) if rule_area.contains("P-100")));}
        assert_eq!(structure_to_name(&g,&NamingOptions {language:NamingLanguage::English,kind}).unwrap().name,n);
        let parsed=english::organic_parser::parse_organic_name(n).unwrap_or_else(|e|panic!("{n}: {e:?}")).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&g).unwrap(),"{n}");
        assert!(!parsed.ast.unqualified_syntax,"{n}: {:?}",parsed.ast);
        let input=NameInput {name:n.into(),language:NamingLanguage::English,kind:Some(kind)};
        let analysis=analyze_name(&input,&Default::default()).unwrap_or_else(|e|panic!("{n}: {e:?}"));
        assert!(analysis.input_requirement.is_ok(),"{n}: {:?}",analysis.supplied);
    }
}

#[test]
fn acylamino_general_sources_keep_the_same_independent_graph() {
    use english::general::NameDesignation as D;
    for (s,n) in [
        ("CC(=O)NCCC(=O)O","3-(acetylamino)propanoic acid"),
        ("O=CNc1ccc(C(=O)O)cc1","4-(formylamino)benzoic acid"),
        ("COC(=O)CCNC(=O)c1ccccc1","methyl 3-(benzoylamino)propanoate"),
        ("CCC(=O)N(C)CCC(=O)O","3-[methyl(propanoyl)amino]propanoic acid"),
    ] {
        let input=NameInput {name:n.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
        let parsed=english::organic_parser::parse_organic_name(n).unwrap_or_else(|e|panic!("{n}: {e:?}")).unwrap();
        assert!(parsed.ast.general_form,"{n}");
        let a=analyze_name(&input,&Default::default()).unwrap_or_else(|e|panic!("{n}: {e:?}"));
        assert!(a.parsed.graph.is_isomorphic_to(&smiles::parse_smiles(s).unwrap()).unwrap(),"{n}");
        assert_eq!(a.supplied.designation,Some(D::GeneralSystematic),"{n}");assert!(a.input_requirement.is_err());
        assert!(name_to_structure(&NameInput {kind:Some(NameKind::Systematic),..input}).is_ok(),"{n}");
    }
}

#[test]
fn glycine_retained_parent_composes_without_inventing_a_pin() {
    use english::general::NameDesignation as D;
    for (s,n,alternative) in [
        ("CC(=O)NCC(=O)O","N-acetylglycine","acetamidoacetic acid"),
        ("CCC(=O)N(C)CC(=O)O","N-methyl-N-propanoylglycine","(N-methylpropanamido)acetic acid"),
        ("COC(=O)CNC(=O)c1ccccc1","methyl N-benzoylglycinate","methyl benzamidoacetate"),
        ("NCC(=O)O","glycine","aminoacetic acid"),
        ("CNCC(=O)O","N-methylglycine","(methylamino)acetic acid"),
        ("CC(=O)NC(C)C(=O)O","N-acetylalanine","2-acetamidopropanoic acid"),
        ("COC(=O)C(C)NC(C)=O","methyl N-acetylalaninate","methyl 2-acetamidopropanoate"),
        ("NC(C)C(=O)O","alanine","2-aminopropanoic acid"),
    ] {
        let g=smiles::parse_smiles(s).unwrap();
        assert_eq!(structure_to_name(&g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Systematic}).unwrap().name,n);
        for (name,d) in [(n,D::RetainedGeneral),(alternative,D::GeneralSystematic)] {
            let input=NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
            let a=analyze_name(&input,&Default::default()).unwrap_or_else(|e|panic!("{name}: {e:?}"));
            assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap(),"{name}");
            assert_eq!(a.supplied.designation,Some(d),"{name}");assert!(a.input_requirement.is_err(),"{name}");
            assert!(name_to_structure(&NameInput {kind:Some(NameKind::Systematic),..input}).is_ok(),"{name}");
        }
        assert!(structure_to_name(&g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).is_err(),"P100 {n}");
    }
}

#[test]
fn shared_amido_maps_survive_arbitrary_storage_and_multiplication() {
    let g=smiles::parse_smiles("O=C(O)c1c(N(C)C(=O)CCCl)ccc(C)c1").unwrap();
    let options=NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred};
    // P-14.4/P-16: the complete original graph fixes all C/N locants.
    let canonical=structure_to_name(&g,&options).unwrap().name;
    let mut seed=815671u64;
    for _ in 0..12 {
        let mut p=g.clone();
        for i in (1..p.atoms.len()).rev(){seed=seed.wrapping_mul(6364136223846793005).wrapping_add(1);p.atoms.swap(i,seed as usize%(i+1));}
        let ids=p.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("amido-{i}"))).collect::<std::collections::BTreeMap<_,_>>();
        for a in &mut p.atoms {a.id=ids[&a.id].clone();}
        for (i,b) in p.bonds.iter_mut().enumerate(){b.id=format!("amido-bond-{i}");b.atoms=b.atoms.clone().map(|a|ids[&a].clone());b.atoms.swap(0,1);}
        p.bonds.reverse();for c in &mut p.components {c.atoms=c.atoms.iter().rev().map(|a|ids[a].clone()).collect();}
        p.assumptions.push(graph::GraphAssumptionV1 {code:"fixture-name".into(),detail:Some("methane".into())});
        assert_eq!(structure_to_name(&p,&options).unwrap().name,canonical);
    }
    for (s,n) in [
        ("O=C(O)CC(NC(C)=O)C(NC(C)=O)C","3,4-diacetamidopentanoic acid"),
        ("O=C(O)CCNC(=O)CCCCCCCCCCCCCCCCCCCC","3-henicosanamidopropanoic acid"),
    ] {
        let g=smiles::parse_smiles(s).unwrap();let options=NamingOptions {kind:target_kind(n),..options.clone()};assert_eq!(structure_to_name(&g,&options).unwrap().name,n);
        let input=NameInput {name:n.into(),language:NamingLanguage::English,kind:Some(target_kind(n))};
        assert!(name_to_structure(&input).unwrap().graph.is_isomorphic_to(&g).unwrap(),"{n}");
    }
}
#[test]
fn original_amide_seniority_and_closed_n_links_are_not_erased() {
    let g=smiles::parse_smiles("CC(=O)NCCC(C)=O").unwrap();
    let o=NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred};
    assert_eq!(structure_to_name(&g,&o).unwrap().name,"N-(3-oxobutyl)acetamide");
    // P-41/P-44/P-66: the cross-N role certificate now retains both
    // original acid domains. Replace the former unsupported expectation
    // with a full independent target and a source qualification check.
    let acid=smiles::parse_smiles("O=C(O)CCNC(=O)CCC(=O)O").unwrap();
    let source="4-[(2-carboxyethyl)amino]-4-oxobutanoic acid";
    assert_eq!(structure_to_name(&acid,&NamingOptions {kind:NameKind::Systematic,..o.clone()}).unwrap().name,source);
    // P-100/P-103: the complete original beta-amino acid arm remains
    // present even when the other acid supplies the systematic parent.
    assert!(matches!(structure_to_name(&acid,&o),Err(NamingFailure::Unsupported {rule_area,..}) if rule_area.contains("P-100")));
    let a=analyze_name(&NameInput {name:source.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)},&Default::default()).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&acid).unwrap());assert!(a.input_requirement.is_ok());
    for s in ["O=C(O)C1CCN(C(C)=O)C1"] {
        let g=smiles::parse_smiles(s).unwrap();
        // P-29/P-66: an N ring cannot be cut into independent N arms.
        assert!(english::plan::plan_organic_graph(&g).unwrap().is_none(),"{s}");
    }
}

#[test]
fn regression_short_acyl_parent_keeps_structure_without_borrowing_pin() {
    let g=smiles::parse_smiles("O=C(NCCC(=O)O)C(C)CCC").unwrap();
    let n="3-(2-propylpropanamido)propanoic acid";
    let a=analyze_name(&NameInput {name:n.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)},&Default::default()).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
    assert!(a.input_requirement.is_err(),"short N-acyl parent incorrectly qualified: {:?}",a.supplied);
    let n="3-(2-methylpentanamido)propanoic acid";
    let parsed=name_to_structure(&NameInput {name:n.into(),language:NamingLanguage::English,kind:Some(target_kind(n))}).unwrap();
    assert!(parsed.graph.is_isomorphic_to(&g).unwrap());
}
#[test]
fn regression_amido_lexer_leaves_preceding_halogen_units_to_their_owner() {
    let g=smiles::parse_smiles("O=C(O)CC(Br)C(NC=O)C").unwrap();
    let n="3-bromo-4-formamidopentanoic acid";
    let input=NameInput {name:n.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
    let p=name_to_structure(&input).unwrap();assert!(p.graph.is_isomorphic_to(&g).unwrap());
    assert_eq!(structure_to_name(&g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,n);
}

#[test]
fn actual_multiacyl_n_uses_the_same_primary_parent_and_source_map() {
    for (s,n) in [
        ("C(=O)NC=O","N-formylformamide"),
        ("CCCC(=O)NC(=O)CC","N-propanoylbutanamide"),
        ("CCCC(=O)N(C(=O)CC)C(=O)C","N-acetyl-N-propanoylbutanamide"),
        ("CCCC(=O)N(CC)C(=O)CC","N-ethyl-N-propanoylbutanamide"),
        ("CC(=O)N(C(=O)CCCl)C(=O)c1ccccc1","N-acetyl-N-(3-chloropropanoyl)benzamide"),
        ("CC(=O)N(C(C)=O)CCC(=O)O","3-(N-acetylacetamido)propanoic acid"),
        ("CCCCCC(=O)N(C(=O)CCCCC)C(=O)CCCCC","N,N-di(hexanoyl)hexanamide"),
        ("CCC(=O)N(c1ccccc1)C(C)=O","N-acetyl-N-phenylpropanamide"),
    ] {
        let g=smiles::parse_smiles(s).unwrap();let o=NamingOptions {language:NamingLanguage::English,kind:target_kind(n)};
        assert_eq!(structure_to_name(&g,&o).unwrap_or_else(|e|panic!("{n}: {e:?}")).name,n);
        let input=NameInput {name:n.into(),language:NamingLanguage::English,kind:Some(target_kind(n))};
        let a=analyze_name(&input,&Default::default()).unwrap_or_else(|e|panic!("{n}: {e:?}"));
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap(),"{n}");assert!(a.input_requirement.is_ok(),"{n}: {:?}",a.supplied);
    }
    let input=NameInput {name:"N-butanoylpropanamide".into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
    let a=analyze_name(&input,&Default::default()).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&smiles::parse_smiles("CCCC(=O)NC(=O)CC").unwrap()).unwrap());
    assert!(a.input_requirement.is_err());
}
#[test]
fn lactam_requires_a_real_carbonyl_ring_not_just_equal_edge_and_atom_counts() {
    for (s,n) in [("N1C(=O)C1","aziridin-2-one"),("CC(=O)N1CC1","1-(aziridin-1-yl)ethan-1-one")] {
        let g=smiles::parse_smiles(s).unwrap();
        let o=NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred};
        assert_eq!(structure_to_name(&g,&o).unwrap().name,n);
        let p=name_to_structure(&NameInput {name:n.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();
        assert!(p.graph.is_isomorphic_to(&g).unwrap(),"{n}");
    }
}

#[test]
fn beta_acyl_source_keeps_general_use_separate_from_unselected_edition_pin() {
    for (smiles,name) in [("CC(=O)NCCC(=O)O","3-acetamidopropanoic acid"),("COC(=O)CCNC(=O)c1ccccc1","methyl 3-benzamidopropanoate")] {
        let g=smiles::parse_smiles(smiles).unwrap();let input=NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
        let a=analyze_name(&input,&Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
        assert_eq!(a.supplied.designation,Some(english::general::NameDesignation::GeneralSystematic));assert_eq!(a.supplied.general_use,Some(true));assert!(a.input_requirement.is_err());
        assert!(matches!(&a.supplied.qualification_issue,Some(NamingFailure::Unsupported {rule_area,..}) if rule_area.contains("P-100")));
        assert!(matches!(structure_to_name(&g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}),Err(NamingFailure::Unsupported {rule_area,..}) if rule_area.contains("P-100")));
        assert!(name_to_structure(&NameInput {kind:Some(NameKind::Systematic),..input}).unwrap().graph.is_isomorphic_to(&g).unwrap());
    }
}
