//! Independent whole graphs for P-66.1.1.4.3/.5.2 two-N link operations.
use chemsema_nomenclature::*;
use chemsema_nomenclature::graph::BondKind;
fn permuted(g:&ChemicalGraphV1)->ChemicalGraphV1 {
    let mut p=g.clone();let ids=p.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("port-{}",(i+7)*31))).collect::<std::collections::BTreeMap<_,_>>();
    for a in &mut p.atoms {a.id=ids[&a.id].clone();}for b in &mut p.bonds {b.atoms=[ids[&b.atoms[1]].clone(),ids[&b.atoms[0]].clone()];}
    for c in &mut p.components {for a in &mut c.atoms {*a=ids[a].clone();}c.atoms.reverse();}
    let atoms=p.atoms.clone();p.atoms=(0..atoms.len()).step_by(2).chain((1..atoms.len()).step_by(2)).map(|i|atoms[i].clone()).collect();p.bonds.reverse();p
}

#[test]
fn actual_two_parent_arms_per_n_use_counted_nitrilo_units() {
    for (sm,word,count) in [
        ("O=C(O)CCCCN(CCCCC(=O)O)C(=O)CCC(=O)N(CCCCC(=O)O)CCCCC(=O)O","5,5′,5′′,5′′′-(butanedioyldinitrilo)tetra(pentanoic acid)",4),
        ("O=C(O)CCCCN(CCCCC(=O)O)C(=O)C(=O)N(CCCCC(=O)O)CCCCC(=O)O","5,5′,5′′,5′′′-(oxalyldinitrilo)tetra(pentanoic acid)",4),
        ("O=C(O)c1ccc(N(c2ccc(C(=O)O)cc2)C(=O)CCC(=O)N(c2ccc(C(=O)O)cc2)c2ccc(C(=O)O)cc2)cc1","4,4′,4′′,4′′′-(butanedioyldinitrilo)tetrabenzoic acid",4),
        ("O=C(O)CCCCN(CCCCC(=O)O)C(=O)C=CC(=O)N(CCCCC(=O)O)CCCCC(=O)O","5,5′,5′′,5′′′-[(but-2-enedioyl)dinitrilo]tetra(pentanoic acid)",4),
        ("O=C(O)CCCCN(CCCCC(=O)O)C(=O)c1cc(C(=O)N(CCCCC(=O)O)CCCCC(=O)O)cc(C(=O)N(CCCCC(=O)O)CCCCC(=O)O)c1","5,5′,5′′,5′′′,5′′′ ′,5′′′ ′′-[(benzene-1,3,5-tricarbonyl)trinitrilo]hexa(pentanoic acid)",6),
    ] {
        let target=smiles::parse_smiles(sm).unwrap();
        for graph in [target.clone(),permuted(&target)] {
            let named=structure_to_name(&graph,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap();
            assert_eq!(named.name,word);
            let plan=english::n_parent_link::plan_n_parent_links(&graph).unwrap().unwrap();
            let english::n_parent_link::NParentLinkPlan::Diamide(plan)=plan else{panic!("actual multi-N centre")};
            assert_eq!(plan.ports.len(),count);assert_eq!(plan.parents.len(),count);
            assert_eq!(plan.ports.iter().map(|p|&p.nitrogen).collect::<std::collections::BTreeSet<_>>().len(),count/2);
        }
        let source=name_to_structure(&NameInput {name:word.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();
        assert!(chemistry::same_benzene_core_representation(&source.graph,&target).unwrap());
    }
}

#[test]
fn unlike_n_arities_keep_the_other_acid_inside_the_complete_acyl() {
    let target=smiles::parse_smiles("O=C(O)CCCCN(CCCCC(=O)O)C(=O)CCC(=O)NCCCCC(=O)O").unwrap();
    // P-16.5.4: the fourth enclosing level returns to parentheses.
    let word="5,5′-({4-[(4-carboxybutyl)amino]-4-oxobutanoyl}azanediyl)di(pentanoic acid)";
    for graph in [target.clone(),permuted(&target)] {
        let result=structure_to_name(&graph,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred});
        let named=result.unwrap();assert_eq!(named.name,word);
    }
    let parsed=name_to_structure(&NameInput {name:word.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();
    assert!(parsed.graph.is_isomorphic_to(&target).unwrap());
}

#[test]
fn nitrilo_source_count_and_preference_do_not_change_the_graph() {
    let target=smiles::parse_smiles("O=C(O)CCCCN(CCCCC(=O)O)C(=O)C(=O)N(CCCCC(=O)O)CCCCC(=O)O").unwrap();
    let general="5,5′,5′′,5′′′-(ethanedioyldinitrilo)tetra(pentanoic acid)";
    let parsed=name_to_structure(&NameInput {name:general.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)}).unwrap();
    assert!(parsed.graph.is_isomorphic_to(&target).unwrap());
    assert!(name_to_structure(&NameInput {name:general.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).is_err());
    let unqualified="5,5′,5′′,5′′′-[oxalylbis(nitrilo)]tetra(pentanoic acid)";
    let parsed=name_to_structure(&NameInput {name:unqualified.into(),language:NamingLanguage::English,kind:None}).unwrap();
    assert!(parsed.graph.is_isomorphic_to(&target).unwrap());
    assert!(name_to_structure(&NameInput {name:unqualified.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)}).is_err());
    // P-65.1.7/P-15.3: the existing compound acyl source has the
    // same two carbonyl sites and four actual outgoing N valences.
    let target=smiles::parse_smiles("O=C(O)CCCCN(CCCCC(=O)O)C(=O)CCC(=O)N(CCCCC(=O)O)CCCCC(=O)O").unwrap();
    let general="5,5′,5′′,5′′′-(1,4-dioxobutane-1,4-diyldinitrilo)tetra(pentanoic acid)";
    let parsed=name_to_structure(&NameInput {name:general.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)}).unwrap();
    assert!(parsed.graph.is_isomorphic_to(&target).unwrap());
    assert!(name_to_structure(&NameInput {name:general.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).is_err());
}

#[test]
fn a_longer_central_acid_is_not_hidden_by_the_two_n_parent_pair() {
    let target=smiles::parse_smiles("O=C(O)CCCCN(CCCCC(=O)O)C(=O)CCC(=O)NCCCCCC(=O)O").unwrap();
    assert!(english::n_parent_link::plan_n_acyl_parent_links(&target).unwrap().is_none());
}

#[test]
fn unlike_arity_site_stays_inside_the_larger_four_parent_centre() {
    let sm="O=C(O)CCCCN(CCCCC(=O)O)C(=O)c1cc(C(=O)N(CCCCC(=O)O)CCCCC(=O)O)cc(C(=O)NCCCCC(=O)O)c1";
    let word="5,5′,5′′,5′′′-({5-[(4-carboxybutyl)carbamoyl]benzene-1,3-dicarbonyl}dinitrilo)tetra(pentanoic acid)";
    let target=smiles::parse_smiles(sm).unwrap();
    for graph in [target.clone(),permuted(&target)] {
        let named=structure_to_name(&graph,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap();
        assert_eq!(named.name,word);
        let plan=english::n_parent_link::plan_n_parent_links(&graph).unwrap().unwrap();
        let english::n_parent_link::NParentLinkPlan::Diamide(p)=plan else{panic!("four-parent actual N candidate")};
        assert_eq!(p.parents.len(),4);
    }
    let source=name_to_structure(&NameInput {name:word.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();
    assert!(chemistry::same_benzene_core_representation(&source.graph,&target).unwrap());
}

#[test]
fn remote_amide_does_not_turn_an_ordinary_n_into_an_acyl_bridge() {
    let target=smiles::parse_smiles("O=C(O)CCCCN(CCCCC(=O)O)CCN(C)C(=O)C").unwrap();
    assert!(english::n_parent_link::plan_n_acyl_parent_links(&target).unwrap().is_none());
}
#[test]
fn variable_primary_diamide_cores_keep_both_original_n_ports() {
    for (structure,preferred,general) in [
        ("O=C(O)c1ccc(NC(=O)CCC(=O)Nc2ccc(C(=O)O)cc2)cc1","4,4′-butanediamidodibenzoic acid","4,4′-[butanedioylbis(azanediyl)]dibenzoic acid"),
        ("O=C(O)c1ccc(NC(=O)CC(=O)Nc2ccc(C(=O)O)cc2)cc1","4,4′-propanediamidodibenzoic acid","4,4′-[propanedioylbis(azanediyl)]dibenzoic acid"),
        ("O=C(O)c1ccc(NC(=O)CCCC(=O)Nc2ccc(C(=O)O)cc2)cc1","4,4′-pentanediamidodibenzoic acid","4,4′-[pentanedioylbis(azanediyl)]dibenzoic acid"),
        ("O=C(O)c1ccc(NC(=O)C(=O)Nc2ccc(C(=O)O)cc2)cc1","4,4′-[oxalylbis(azanediyl)]dibenzoic acid","4,4′-[ethanedioylbis(azanediyl)]dibenzoic acid"),
        ("O=C(O)C1CCC(NC(=O)CCC(=O)NC2CCC(C(=O)O)CC2)CC1","4,4′-butanediamidodi(cyclohexane-1-carboxylic acid)","4,4′-[butanedioylbis(azanediyl)]di(cyclohexane-1-carboxylic acid)"),
        ("O=C(O)CCCCNC(=O)CCC(=O)NCCCCC(=O)O","5,5′-butanediamidodi(pentanoic acid)","5,5′-[butanedioylbis(azanediyl)]di(pentanoic acid)"),
        ("O=C(O)c1ccc(NC(=O)C=CC(=O)Nc2ccc(C(=O)O)cc2)cc1","4,4′-(but-2-enediamido)dibenzoic acid","4,4′-[(but-2-enedioyl)bis(azanediyl)]dibenzoic acid"),
        ("O=C(O)c1ccc(NC(=O)C#CC(=O)Nc2ccc(C(=O)O)cc2)cc1","4,4′-(but-2-ynediamido)dibenzoic acid","4,4′-[(but-2-ynedioyl)bis(azanediyl)]dibenzoic acid"),
        ("O=C(O)c1ccc(NC(=O)C(Cl)C(Cl)C(=O)Nc2ccc(C(=O)O)cc2)cc1","4,4′-(2,3-dichlorobutanediamido)dibenzoic acid","4,4′-[(2,3-dichlorobutanedioyl)bis(azanediyl)]dibenzoic acid"),
        ("O=C(O)c1ccc(NC(=O)C(Cl)CC(=O)Nc2ccc(C(=O)O)cc2)cc1","4,4′-(2-chlorobutanediamido)dibenzoic acid","4,4′-[(2-chlorobutanedioyl)bis(azanediyl)]dibenzoic acid"),
        ("O=C(O)c1ccc(NC(=O)C=CCC(=O)Nc2ccc(C(=O)O)cc2)cc1","4,4′-(pent-2-enediamido)dibenzoic acid","4,4′-[(pent-2-enedioyl)bis(azanediyl)]dibenzoic acid"),
        ("O=C(O)c1ccc(N(C)C(=O)CCC(=O)N(C)c2ccc(C(=O)O)cc2)cc1","4,4′-(N¹,N⁴-dimethylbutanediamido)dibenzoic acid","4,4′-[butanedioylbis(methylazanediyl)]dibenzoic acid"),
        ("O=C(O)c1ccc(N(C)C(=O)C(=O)N(C)c2ccc(C(=O)O)cc2)cc1","4,4′-[oxalylbis(methylazanediyl)]dibenzoic acid","4,4′-[ethanedioylbis(methylazanediyl)]dibenzoic acid"),
        ("O=C(O)c1ccc(N(C(C)C)C(=O)C(=O)N(C(C)C)c2ccc(C(=O)O)cc2)cc1","4,4′-{oxalylbis[(propan-2-yl)azanediyl]}dibenzoic acid","4,4′-{ethanedioylbis[(propan-2-yl)azanediyl]}dibenzoic acid"),
    ] {
        let target=smiles::parse_smiles(structure).unwrap();
        let plan=english::n_parent_link::plan_n_parent_links(&target).unwrap_or_else(|e|panic!("{preferred}: {e:?}")).expect("actual two-N link");
        assert!(matches!(&plan,english::n_parent_link::NParentLinkPlan::Diamide(_)));
        assert!(plan.graph().is_isomorphic_to(&target).unwrap());
        assert_eq!(plan.graph().atoms.iter().filter(|a|a.atomic_number==7).count(),2);
        assert_eq!(structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,preferred);
        let reordered=permuted(&target);assert!(reordered.is_isomorphic_to(&target).unwrap());
        assert_eq!(structure_to_name(&reordered,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,preferred);
        if let english::n_parent_link::NParentLinkPlan::Diamide(p)=&plan {
            assert_eq!(p.ports.iter().map(|p|&p.nitrogen).collect::<std::collections::BTreeSet<_>>().len(),2);
            for port in &p.ports {assert!(target.bonds.iter().any(|b|b.kind==BondKind::Single&&b.atoms.contains(&port.nitrogen)&&b.atoms.contains(&port.carbonyl)));assert!(target.bonds.iter().any(|b|b.kind==BondKind::Single&&b.atoms.contains(&port.nitrogen)&&b.atoms.contains(&port.parent_root)));}
        }
        for (source,kind,pin) in [(preferred,NameKind::Preferred,true),(general,NameKind::Systematic,false)] {
            let a=analyze_name(&NameInput {name:source.into(),language:NamingLanguage::English,kind:Some(kind)},&Default::default()).unwrap_or_else(|e|panic!("{source}: {e:?}"));
            assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&target).unwrap(),"{source}");
            assert!(a.input_requirement.is_ok(),"{source}: {:?}",a.supplied);
            assert_eq!(a.supplied.check(Some(NameKind::Preferred)).is_ok(),pin,"{source}: {:?}",a.supplied);
        }
    }
}
#[test]
fn real_amide_seniority_and_known_amino_parent_competition_are_preserved() {
    // P-41/P-66.1.1.4.5.2: CN is junior to the real oxamide;
    // an acid-parent link owner cannot choose multiplied nitriles.
    let target=smiles::parse_smiles("N#CCNC(=O)C(=O)NCC#N").unwrap();
    assert!(english::n_parent_link::plan_n_parent_links(&target).unwrap().is_none());
    let p=english::amide_plan::plan_substituted_amide(&target).unwrap().expect("actual complete oxamide");
    assert!(p.graph().is_isomorphic_to(&target).unwrap());
    assert_eq!(p.render().unwrap().name,"N¹,N²-bis(cyanomethyl)oxamide");
    // P-103.2.3: the actual beta-alanine arm can be C-substituted.
    // A root atC3 is not the certified C4+ nonretained chain domain.
    for (i,structure) in [
        "O=C(O)CCNC(=O)CCC(=O)NCCC(=O)O",
        "O=C(O)CC(C)NC(=O)CCC(=O)NC(C)CC(=O)O",
    ].into_iter().enumerate() {
        let g=smiles::parse_smiles(structure).unwrap();
        let p=english::n_parent_link::plan_n_parent_links(&g).unwrap().expect("complete amino-chain link");
        assert!(p.graph().is_isomorphic_to(&g).unwrap());
        let preferred=p.render(NameKind::Preferred);
        // P-100/P-103: complete plain beta vs still-unimplemented C substitution.
        if i==0 {assert!(matches!(preferred,Err(NamingFailure::Unsupported {rule_area,..}) if rule_area.contains("P-100")));}
        else {assert!(matches!(preferred,Err(NamingFailure::Unresolved {..})));}
        assert!(p.render(NameKind::Systematic).is_ok());
        let named=structure_to_name(&g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Systematic}).unwrap();
        let source=name_to_structure(&NameInput {name:named.name,language:NamingLanguage::English,kind:Some(NameKind::Systematic)}).unwrap();
        assert!(source.graph.is_isomorphic_to(&g).unwrap());
    }
}
#[test]
fn source_graph_survives_bad_marks_and_nonidentical_general_junctions() {
    let target=smiles::parse_smiles("O=C(O)c1ccc(NC(=O)CCC(=O)Nc2ccc(C(=O)O)cc2)cc1").unwrap();
    let general="4,4′-[1,4-dioxobutane-1,4-diylbis(azanediyl)]dibenzoic acid";
    let a=analyze_name(&NameInput {name:general.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)},&Default::default()).unwrap();
    assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&target).unwrap());assert!(a.input_requirement.is_ok(),"{:?}",a.supplied);assert!(a.supplied.check(Some(NameKind::Preferred)).is_err());
    for source in ["04,04′-butanediamidodibenzoic acid","4,4′-(butanediamido)dibenzoic acid","4,4′-(butanedioylbis(azanediyl))dibenzoic acid"] {
        let a=analyze_name(&NameInput {name:source.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)},&Default::default()).unwrap();
        assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&target).unwrap());assert!(a.input_requirement.is_err(),"{source}: {:?}",a.supplied);
    }
    let target=smiles::parse_smiles("O=C(O)c1ccccc1NC(=O)CCC(=O)Nc2ccc(C(=O)O)cc2").unwrap();
    for (source,allowed) in [("2,4′-butanediamidodibenzoic acid",true),("4,2′-butanediamidodibenzoic acid",false)] {
        let a=analyze_name(&NameInput {name:source.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)},&Default::default()).unwrap();
        assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&target).unwrap());assert_eq!(a.input_requirement.is_ok(),allowed,"{source}: {:?}",a.supplied);assert!(a.supplied.check(Some(NameKind::Preferred)).is_err());
    }
}

#[test]
fn unsaturated_general_component_keeps_unambiguous_omission_and_asymmetric_central_group() {
    let target=smiles::parse_smiles("O=C(O)c1ccc(NC(=O)C=CC(=O)Nc2ccc(C(=O)O)cc2)cc1").unwrap();
    for source in ["4,4′-[but-2-enedioylbis(azanediyl)]dibenzoic acid","4,4′-[(but-2-enedioyl)bis(azanediyl)]dibenzoic acid"] {
        let a=analyze_name(&NameInput {name:source.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)},&Default::default()).unwrap();
        assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&target).unwrap());assert!(a.input_requirement.is_ok());assert!(a.supplied.check(Some(NameKind::Preferred)).is_err());
    }
    let asymmetric=smiles::parse_smiles("O=C(O)c1ccc(NC(=O)C(Cl)CC(=O)Nc2ccc(C(=O)O)cc2)cc1").unwrap();
    let named=structure_to_name(&asymmetric,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap();
    assert_eq!(named.name,"4,4′-(2-chlorobutanediamido)dibenzoic acid");
    let source=name_to_structure(&NameInput {name:named.name,language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();
    assert!(chemistry::same_benzene_core_representation(&source.graph,&asymmetric).unwrap());
}

#[test]
fn actual_n_children_do_not_become_identical_successive_components() {
    let ordinary=smiles::parse_smiles("O=C(O)c1ccc(N(C)C(=O)CCC(=O)Nc2ccc(C(=O)O)cc2)cc1").unwrap();
    let name="4,4′-(N¹-methylbutanediamido)dibenzoic acid";
    assert_eq!(structure_to_name(&ordinary,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,name);
    let p=name_to_structure(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();
    assert!(chemistry::same_benzene_core_representation(&p.graph,&ordinary).unwrap());
    let oxamide=smiles::parse_smiles("O=C(O)c1ccc(N(C)C(=O)C(=O)Nc2ccc(C(=O)O)cc2)cc1").unwrap();
    // P-15.3.4/P-66.1.1.4.5: unlike branches cannot borrow an
    // oxalylbis witness; the complete alternative method is now selected.
    assert_eq!(structure_to_name(&oxamide,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,"4-{[(4-carboxyphenyl)(methyl)oxamoyl]amino}benzoic acid");
    let named=structure_to_name(&oxamide,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Systematic}).unwrap();
    assert_eq!(named.name,"4,4′-(N¹-methyloxamido)dibenzoic acid");
    let a=analyze_name(&NameInput {name:named.name,language:NamingLanguage::English,kind:Some(NameKind::Systematic)},&Default::default()).unwrap();
    assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&oxamide).unwrap());assert!(a.input_requirement.is_ok());assert!(a.supplied.check(Some(NameKind::Preferred)).is_err());
}

#[test]
fn counted_external_amide_ports_keep_three_acid_mothers_and_prime_indices() {
    for (smiles,centre) in [
        ("O=C(O)c1ccc(NC(=O)c2cc(C(=O)Nc3ccc(C(=O)O)cc3)cc(C(=O)Nc3ccc(C(=O)O)cc3)c2)cc1","1,3,5"),
        ("O=C(O)c1ccc(NC(=O)c2c(C(=O)Nc3ccc(C(=O)O)cc3)cc(C(=O)Nc3ccc(C(=O)O)cc3)cc2)cc1","1,2,4"),
    ] {
        let target=smiles::parse_smiles(smiles).unwrap();
        let preferred=format!("4,4′,4′′-(benzene-{centre}-tricarboxamido)tribenzoic acid");
        let general=format!("4,4′,4′′-[benzene-{centre}-tricarbonyltris(azanediyl)]tribenzoic acid");
        let plan=english::n_parent_link::plan_n_parent_links(&target).unwrap().expect("three actual amide ports");
        if let english::n_parent_link::NParentLinkPlan::Diamide(p)=&plan {assert_eq!(p.ports.len(),3);assert_eq!(p.parents.len(),3);}else{panic!("not one shared N");}
        assert!(plan.graph().is_isomorphic_to(&target).unwrap());
        for g in [&target,&permuted(&target)] {assert_eq!(structure_to_name(g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,preferred);}
        for (name,pin) in [(preferred,true),(general,false)] {
            let a=analyze_name(&NameInput {name,language:NamingLanguage::English,kind:Some(if pin {NameKind::Preferred}else{NameKind::Systematic})},&Default::default()).unwrap();
            assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&target).unwrap());assert!(a.input_requirement.is_ok(),"{:?}",a.supplied);assert_eq!(a.supplied.check(Some(NameKind::Preferred)).is_ok(),pin);
        }
    }
}

#[test]
fn multiplied_n_component_spelling_and_brackets_cannot_borrow_pin() {
    for (source,smiles) in [
        ("4,4′-[oxalyldi(azanediyl)]dibenzoic acid","O=C(O)c1ccc(NC(=O)C(=O)Nc2ccc(C(=O)O)cc2)cc1"),
        ("4,4′-{oxalylbis[methylazanediyl]}dibenzoic acid","O=C(O)c1ccc(N(C)C(=O)C(=O)N(C)c2ccc(C(=O)O)cc2)cc1"),
    ] {
        let target=smiles::parse_smiles(smiles).unwrap();
        let a=analyze_name(&NameInput {name:source.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)},&Default::default()).unwrap();
        assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&target).unwrap());
        assert!(a.input_requirement.is_err(),"{source}: {:?}",a.supplied);
    }
}
