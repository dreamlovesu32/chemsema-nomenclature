//! P-100/P-103: a frozen edition's unassigned PIN is distinct from
//! missing implementation; real General constructions remain available.
use chemsema_nomenclature::*;
use english::general::NameDesignation as D;
fn is_scope_issue(e:&NamingFailure)->bool {matches!(e,NamingFailure::Unsupported {rule_area,..} if rule_area.contains("P-100"))}
#[test]
fn explicit_free_beta_pin_does_not_relabel_retained_or_azanyl_sources() {
    let mut g=smiles::parse_smiles("NCCC(=O)O").unwrap();
    g.atoms.swap(0,4);
    g.bonds.reverse();
    for (word,designation,kind) in [
        ("3-aminopropanoic acid",D::Preferred,NameKind::Preferred),
        ("β-alanine",D::RetainedGeneral,NameKind::Retained),
        ("3-azanylpropanoic acid",D::GeneralSystematic,NameKind::Systematic),
    ] {
        let input=NameInput{name:word.into(),language:NamingLanguage::English,kind:Some(kind)};
        let a=analyze_name(&input,&Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
        assert_eq!(a.supplied.designation,Some(designation),"{word}");
        assert!(a.input_requirement.is_ok());
        assert_eq!(a.supplied.check(Some(NameKind::Preferred)).is_ok(),kind==NameKind::Preferred);
        if kind!=NameKind::Systematic {
            let named=structure_to_name(&g,&NamingOptions{language:NamingLanguage::English,kind}).unwrap();
            assert_eq!(named.name,word);
            assert_eq!(named.iupac_designation(),Some(designation));
            assert!(named.warnings.is_empty());
        }
    }
}
#[test]
fn beta_amino_parent_scope_is_known_without_inventing_a_pin() {
    for (sm,word) in [
        ("CNCCC(=O)O","3-(methylamino)propanoic acid"),
        ("COC(=O)CCN","methyl 3-aminopropanoate"),
        ("CC(=O)NCCC(=O)O","3-acetamidopropanoic acid"),
        ("COC(=O)CCNC(=O)c1ccccc1","methyl 3-benzamidopropanoate"),
    ] {
        let target=smiles::parse_smiles(sm).unwrap();
        let a=analyze_name(&NameInput {name:word.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)},&Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());
        assert_eq!(a.supplied.designation,Some(D::GeneralSystematic));
        assert_eq!(a.supplied.general_use,Some(true));
        assert!(a.supplied.qualification_issue.as_ref().is_some_and(is_scope_issue));
        assert!(a.input_requirement.as_ref().is_err_and(is_scope_issue));
        assert!(structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).as_ref().is_err_and(is_scope_issue));
        let n=structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Systematic}).unwrap();
        assert_eq!(n.name,word);assert_eq!(n.kind,NameKind::Systematic);
        assert!(n.warnings.iter().any(|w|w.contains("P-100")));
    }
}
#[test]
fn explicit_chapter_six_pin_and_nonamino_acid_are_not_demoted() {
    for (sm,word) in [("CS(=O)(=O)NCCC(=O)O","3-(methanesulfonamido)propanoic acid"),("CCC(=O)O","propanoic acid")] {
        let target=smiles::parse_smiles(sm).unwrap();
        assert_eq!(structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,word);
    }
}
#[test]
fn retained_beta_names_keep_their_identity_and_complete_graph() {
    for (sm,word) in [("COC(=O)CCN","methyl β-alaninate"),("CC(=O)NCCC(=O)O","N-acetyl-β-alanine"),("COC(=O)CCNC(=O)c1ccccc1","methyl N-benzoyl-β-alaninate")] {
        let target=smiles::parse_smiles(sm).unwrap();
        let a=analyze_name(&NameInput {name:word.into(),language:NamingLanguage::English,kind:Some(NameKind::Retained)},&Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());
        assert_eq!(a.supplied.designation,Some(D::RetainedGeneral));assert_eq!(a.supplied.is_retained,Some(true));
        assert!(a.input_requirement.is_ok());assert!(a.supplied.qualification_issue.as_ref().is_some_and(is_scope_issue));
        assert!(a.supplied.check(Some(NameKind::Preferred)).as_ref().is_err_and(is_scope_issue));
        let n=structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Retained}).unwrap();
        assert_eq!(n.name,word);assert_eq!(n.iupac_designation(),Some(D::RetainedGeneral));
    }
}
#[test]
fn edition_scope_does_not_authorize_bad_source_n_substitution() {
    let word="3-(acetylmethylamino)propanoic acid";
    let target=smiles::parse_smiles("CC(=O)N(C)CCC(=O)O").unwrap();
    let a=analyze_name(&NameInput {name:word.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)},&Default::default()).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());assert!(a.input_requirement.is_err());assert_ne!(a.supplied.general_use,Some(true));
}

#[test]
fn beta_scope_and_retained_construction_survive_arbitrary_storage() {
    // Independent SMILES target; odd/even interleaving is neither a
    // reversal nor a chemically chosen traversal. All references follow IDs.
    let target=smiles::parse_smiles("COC(=O)CCNC(=O)c1ccccc1").unwrap();
    let mut g=target.clone();
    let ids=g.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("beta-{}",i*37+9))).collect::<std::collections::BTreeMap<_,_>>();
    for a in &mut g.atoms {a.id=ids[&a.id].clone();}
    for b in &mut g.bonds {for a in &mut b.atoms {*a=ids[a].clone();}b.atoms.swap(0,1);}
    for c in &mut g.components {for a in &mut c.atoms {*a=ids[a].clone();}c.atoms.reverse();}
    let n=g.atoms.len();let atoms=g.atoms.clone();g.atoms=(0..n).step_by(2).chain((1..n).step_by(2)).map(|i|atoms[i].clone()).collect();g.bonds.reverse();
    g.assumptions.push(graph::GraphAssumptionV1 {code:"fixture-name".into(),detail:Some("methane".into())});
    assert!(g.is_isomorphic_to(&target).unwrap());
    for (kind,word) in [(NameKind::Systematic,"methyl 3-benzamidopropanoate"),(NameKind::Retained,"methyl N-benzoyl-β-alaninate")] {
        assert_eq!(structure_to_name(&g,&NamingOptions {language:NamingLanguage::English,kind}).unwrap().name,word);
    }
    assert!(structure_to_name(&g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).as_ref().is_err_and(is_scope_issue));
}
#[test]
fn greek_parent_boundary_does_not_erase_bad_source_writing() {
    let target=smiles::parse_smiles("CC(=O)NCCC(=O)O").unwrap();
    let a=analyze_name(&NameInput {name:"N-acetylβ-alanine".into(),language:NamingLanguage::English,kind:Some(NameKind::Retained)},&Default::default()).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());
    assert!(a.input_requirement.is_err());assert_ne!(a.supplied.general_use,Some(true));
}

#[test]
fn ordinary_retained_amino_parents_share_the_same_frozen_edition_scope() {
    for (sm,retained,systematic) in [
        ("NCC(=O)O","glycine","aminoacetic acid"),
        ("CC(=O)NCC(=O)O","N-acetylglycine","acetamidoacetic acid"),
        ("NC(C)C(=O)O","alanine","2-aminopropanoic acid"),
        ("COC(=O)C(C)NC(C)=O","methyl N-acetylalaninate","methyl 2-acetamidopropanoate"),
    ] {
        let target=smiles::parse_smiles(sm).unwrap();
        for (source,d) in [(retained,D::RetainedGeneral),(systematic,D::GeneralSystematic)] {
            let a=analyze_name(&NameInput {name:source.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)},&Default::default()).unwrap();
            assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());assert_eq!(a.supplied.designation,Some(d));
            assert_eq!(a.supplied.general_use,Some(true));
            assert!(a.supplied.qualification_issue.as_ref().is_some_and(is_scope_issue),"{source}: {:?}",a.supplied);
            assert!(a.input_requirement.as_ref().is_err_and(is_scope_issue));
        }
        assert!(structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).as_ref().is_err_and(is_scope_issue));
        let n=structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Retained}).unwrap();
        assert_eq!(n.name,retained);assert_eq!(n.iupac_designation(),Some(D::RetainedGeneral));
    }
}

#[test]
fn recursive_oxygen_acyl_keeps_the_original_typed_parent_issue() {
    for (sm,word) in [("CC(=O)NOC(=O)CN","N-[(aminoacetyl)oxy]acetamide"),("O=C(NOC(=O)CN)c1ccccc1","N-[(aminoacetyl)oxy]benzamide")] {
        let target=smiles::parse_smiles(sm).unwrap();
        assert!(structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).as_ref().is_err_and(is_scope_issue));
        let n=structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Systematic}).unwrap();assert_eq!(n.name,word);
        let a=analyze_name(&NameInput {name:word.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)},&Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());assert!(a.input_requirement.is_ok());
        assert!(a.supplied.check(Some(NameKind::Preferred)).is_err());
    }
}

#[test]
fn unassigned_parent_scope_cannot_hide_a_real_subordinate_gap() {
    // 3-fluoroalanine still needs C-substitution analysis.
    let target=smiles::parse_smiles("O=C(O)CNOC(=O)C(N)CF").unwrap();
    assert!(matches!(structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}),Err(NamingFailure::Unresolved {..})));
}

#[test]
fn serine_acid_ester_and_acyl_operations_share_the_actual_c3_oxygen() {
    let opts=NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred};
    for (sm,retained,systematic) in [
        ("OCC(N)C(=O)O","serine","2-amino-3-hydroxypropanoic acid"),
        ("COC(=O)C(N)CO","methyl serinate","methyl 2-amino-3-hydroxypropanoate"),
        ("CC(=O)NC(CO)C(=O)O","N-acetylserine","2-acetamido-3-hydroxypropanoic acid"),
        ("CCOC(=O)C(CO)NC(C)=O","ethyl N-acetylserinate","ethyl 2-acetamido-3-hydroxypropanoate"),
    ]{
        let mut g=smiles::parse_smiles(sm).unwrap();
        g.atoms.swap(1,4);g.bonds.reverse();
        let pin=structure_to_name(&g,&opts);
        assert!(pin.as_ref().is_err_and(is_scope_issue),"{sm} {pin:?}");
        let n=structure_to_name(&g,&NamingOptions{kind:NameKind::Retained,..opts.clone()}).unwrap_or_else(|e|panic!("{sm} {e:?}"));
        assert_eq!(n.name,retained);
        for (word,d) in [(retained,D::RetainedGeneral),(systematic,D::GeneralSystematic)]{
            let a=analyze_name(&NameInput{name:word.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)},&Default::default()).unwrap_or_else(|e|panic!("{word} {e:?}"));
            assert!(a.input_requirement.is_ok(),"{word} {:?}",a.input_requirement);
            assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap(),"{word}");
            assert_eq!(a.supplied.designation,Some(d),"{word}");
            assert!(a.supplied.qualification_issue.as_ref().is_some_and(is_scope_issue),"{word} {:?}",a.supplied);
        }
    }
    for (sm,word) in [
        ("O=C(O)CNOC(=O)C(N)CO","N-[(2-amino-3-hydroxypropanoyl)oxy]glycine"),
        ("O=C(Cl)CN(OC(=O)CN)OC(=O)C(N)CO","{[(aminoacetyl)oxy][(2-amino-3-hydroxypropanoyl)oxy]amino}acetyl chloride"),
    ]{
        let target=smiles::parse_smiles(sm).unwrap();
        let pin=structure_to_name(&target,&opts);
        assert!(pin.as_ref().is_err_and(is_scope_issue),"{sm} {pin:?}");
        let n=structure_to_name(&target,&NamingOptions{kind:NameKind::Systematic,..opts.clone()}).unwrap();
        assert_eq!(n.name,word);
        let input=NameInput{name:word.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)};
        let got=name_to_structure(&input).unwrap();
        assert!(got.graph.is_isomorphic_to(&target).unwrap());
        assert!(name_to_structure(&NameInput{kind:Some(NameKind::Preferred),..input}).is_err());
    }
}

// P-65.6.3.3.4.2/P-100/P-103.2.6. Cutting the senior ester ports
// must leave the junior acyl and its actual N substitution intact.
fn general_ester(sm:&str,word:&str) {
    let mut g=smiles::parse_smiles(sm).unwrap();
    g.atoms.rotate_left(3);
    g.bonds.reverse();
    let opts=NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred};
    assert!(structure_to_name(&g,&opts).as_ref().is_err_and(is_scope_issue),"{word}");
    let n=structure_to_name(&g,&NamingOptions {kind:NameKind::Systematic,..opts}).unwrap();
    assert_eq!(n.name,word);
    assert_eq!(n.iupac_designation(),Some(D::GeneralSystematic));
    let input=NameInput {name:word.into(),language:opts.language,kind:Some(NameKind::Systematic)};
    let a=analyze_name(&input,&Default::default()).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap(),"{word}");
    assert!(a.input_requirement.is_ok(),"{word}");
    assert_eq!(a.supplied.designation,Some(D::GeneralSystematic));
    assert!(name_to_structure(&NameInput {kind:Some(NameKind::Preferred),..input}).is_err());
}
#[test]
fn junior_acyloxy_keeps_its_own_amino_parent_and_general_name() {
    for (sm,word) in [
        ("CC(=O)OCC(OC(C)=O)CCOCC(OC(C)=O)COC(=O)CN","4-{2-(acetyloxy)-3-[(aminoacetyl)oxy]propoxy}butane-1,2-diyl diacetate"),
        ("CC(=O)OCC(OC(C)=O)CCOCC(OC(C)=O)COC(=O)CCN","4-{2-(acetyloxy)-3-[(3-aminopropanoyl)oxy]propoxy}butane-1,2-diyl diacetate"),
        ("CC(=O)OCC(OC(C)=O)CCOCC(OC(C)=O)COC(=O)C(C)N","4-{2-(acetyloxy)-3-[(2-aminopropanoyl)oxy]propoxy}butane-1,2-diyl diacetate"),
        ("CC(=O)OCC(OC(C)=O)CCOCC(OC(C)=O)COC(=O)CNC","4-(2-(acetyloxy)-3-{[(methylamino)acetyl]oxy}propoxy)butane-1,2-diyl diacetate"),
        ("CC(=O)OCC(OC(C)=O)COCCOC(=O)CN","3-{2-[(aminoacetyl)oxy]ethoxy}propane-1,2-diyl diacetate"),
        ("O=C(O)CCOC(=O)CN","3-hydroxypropanoic acid glycinate"),
        ("O=C(O)CCOC(=O)CCN","3-hydroxypropanoic acid β-alaninate"),
        ("O=C(O)C(COC(=O)CN)CCC","2-{[(aminoacetyl)oxy]methyl}pentanoic acid"),
    ] { general_ester(sm,word); }
}

#[test]
fn monoacid_cuts_can_place_the_amino_component_on_either_side() {
    general_ester("COC(=O)CCOC(=O)CN","methyl 3-[(aminoacetyl)oxy]propanoate");
    general_ester("COC(=O)CCCOC(=O)CCN","methyl 4-[(3-aminopropanoyl)oxy]butanoate");
    let opts=NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred};
    for (sm,word) in [
        ("COC(=O)CCOC(=O)C(C)N","3-methoxy-3-oxopropyl alaninate"),
        ("COC(=O)COC(=O)C(C)NC(C)=O","2-methoxy-2-oxoethyl N-acetylalaninate")
    ] {
        let mut g=smiles::parse_smiles(sm).unwrap();
        g.atoms.swap(1,5);
        g.bonds.reverse();
        assert!(structure_to_name(&g,&opts).as_ref().is_err_and(is_scope_issue));
        for kind in [NameKind::Systematic,NameKind::Retained] {
            let n=structure_to_name(&g,&NamingOptions{kind,..opts}).unwrap();
            assert_eq!(n.name,word);
            assert_eq!(n.iupac_designation(),Some(D::RetainedGeneral));
            let a=analyze_name(&NameInput {name:word.into(),language:opts.language,kind:Some(kind)},&Default::default()).unwrap();
            assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
            assert!(a.input_requirement.is_ok());
            assert_eq!(a.supplied.designation,Some(D::RetainedGeneral));
            assert!(a.supplied.check(Some(NameKind::Preferred)).is_err());
        }
    }
    for (sm,word,alternative) in [
        ("COC(=O)COC(=O)CN","methyl [(aminoacetyl)oxy]acetate","2-methoxy-2-oxoethyl glycinate"),
        ("COC(=O)CCOC(=O)CCN","methyl 3-[(3-aminopropanoyl)oxy]propanoate","3-methoxy-3-oxopropyl β-alaninate")
    ] {
        let g=smiles::parse_smiles(sm).unwrap();
        let a=analyze_name(&NameInput {name:word.into(),language:opts.language,kind:Some(NameKind::Preferred)},&Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
        assert!(a.input_requirement.is_err());
        assert!(structure_to_name(&g,&opts).as_ref().is_err_and(is_scope_issue));
        let systematic=NameInput {name:word.into(),language:opts.language,kind:Some(NameKind::Systematic)};
        assert!(name_to_structure(&systematic).unwrap().graph.is_isomorphic_to(&g).unwrap());
        let mut shuffled=g.clone();
        shuffled.atoms.rotate_right(3);
        shuffled.bonds.reverse();
        let n=structure_to_name(&shuffled,&NamingOptions{kind:NameKind::Systematic,..opts}).unwrap();
        // P-14.5 ordering of the available General constructions
        // compares methoxy... before methyl... without assigning a PIN.
        assert_eq!(n.name,alternative);
        assert_eq!(n.name,structure_to_name(&g,&NamingOptions{kind:NameKind::Systematic,..opts}).unwrap().name);
        assert_eq!(n.iupac_designation(),Some(D::RetainedGeneral));
        let retained=NameInput {name:alternative.into(),language:opts.language,kind:Some(NameKind::Retained)};
        let b=analyze_name(&retained,&Default::default()).unwrap();
        assert!(b.parsed.graph.is_isomorphic_to(&g).unwrap());
        assert!(b.input_requirement.is_ok());
        assert_eq!(b.supplied.designation,Some(D::RetainedGeneral));
        assert!(b.supplied.check(Some(NameKind::Preferred)).is_err());
    }
    let g=smiles::parse_smiles("COC(=O)CCCOC(=O)C(N)CF").unwrap();
    assert!(matches!(structure_to_name(&g,&opts),Err(NamingFailure::Unresolved {..})));
}
