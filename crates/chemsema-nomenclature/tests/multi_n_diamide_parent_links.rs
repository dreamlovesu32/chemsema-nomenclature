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
    for structure in [
        "O=C(O)CCNC(=O)CCC(=O)NCCC(=O)O",
        "O=C(O)CC(C)NC(=O)CCC(=O)NC(C)CC(=O)O",
    ] {
        let g=smiles::parse_smiles(structure).unwrap();
        let p=english::n_parent_link::plan_n_parent_links(&g).unwrap().expect("complete amino-chain link");
        assert!(p.graph().is_isomorphic_to(&g).unwrap());
        assert!(matches!(p.render(NameKind::Preferred),Err(NamingFailure::Unresolved {..})));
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
fn unsaturated_general_component_keeps_unambiguous_omission_and_core_symmetry_boundary() {
    let target=smiles::parse_smiles("O=C(O)c1ccc(NC(=O)C=CC(=O)Nc2ccc(C(=O)O)cc2)cc1").unwrap();
    for source in ["4,4′-[but-2-enedioylbis(azanediyl)]dibenzoic acid","4,4′-[(but-2-enedioyl)bis(azanediyl)]dibenzoic acid"] {
        let a=analyze_name(&NameInput {name:source.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)},&Default::default()).unwrap();
        assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&target).unwrap());assert!(a.input_requirement.is_ok());assert!(a.supplied.check(Some(NameKind::Preferred)).is_err());
    }
    let asymmetric=smiles::parse_smiles("O=C(O)c1ccc(NC(=O)C(Cl)CC(=O)Nc2ccc(C(=O)O)cc2)cc1").unwrap();
    assert!(english::n_parent_link::plan_n_parent_links(&asymmetric).unwrap().is_none(),"single halo breaks the equivalent central attachment sites; cannot borrow a multiplicative PIN");
}
