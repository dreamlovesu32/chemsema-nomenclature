use chemsema_nomenclature::english::advanced::{
    FreeValence, HydrogenationOperation, P30StructuralNamingConcept, P3116PhaneLocantClass,
    P3116PhaneUnsaturationLocantMode, P3117RingAssemblyLinkingDoubleBondLocantMode,
    P3117RingAssemblyLocantPriority, P3121PrefixCitationLayer, P3122HydroLocantPriority,
    P31167UnsaturationEndingPlacement, P31233RetainedMancudeStatus, ParentHydrideModification,
    PrimeLocant, RetainedSubstituentPrefixStatus, RingAssemblyName, SubstituentPrefix,
    SubstituentPrefixClass, SubstituentPrefixParentClass, SubstituentSourceParentClass,
    UnsaturatedParentHydrideClass, bracketed_parent_substituent_prefix,
    choose_substituent_prefix_formation_method, classify_parent_hydride_modification,
    classify_substituent_prefix, classify_substituent_prefix_parent,
    classify_unsaturated_parent_hydride, hydrogenation_prefix, modify_hydrogenation_graph,
    p30_structural_naming_concept, p31_1_6_phane_unsaturation_ending_placement,
    p31_1_6_phane_unsaturation_locant_mode, p31_1_7_linking_double_bond_locant_mode,
    p31_1_7_ring_assembly_locant_priority_order,
    p31_1_7_ring_assembly_unsaturation_ending_placement,
    p31_2_1_hydro_dehydro_prefix_citation_order, p31_2_2_hydro_locant_priority_order,
    p31_2_3_3_1_retained_mancude_name_status, parse_hydrogenation_prefix,
    retained_substituent_prefix_status, unsaturation_ending,
    validate_retained_substituent_prefix_use,
};
use chemsema_nomenclature::graph::BondKind;
use chemsema_nomenclature::rules::{RuleDirection, RuleStatus, rule_record};
use chemsema_nomenclature::smiles::parse_smiles;
use chemsema_nomenclature::{
    NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure, structure_to_name,
};

fn verified(section: &str, symbol: &str) {
    let rule_id = format!(
        "en.iupac2013.{}",
        section.to_ascii_lowercase().replace("p-", "p")
    );
    let record = rule_record(&rule_id).expect("rule exists");
    assert_eq!(record.status, RuleStatus::Verified);
    assert_eq!(record.direction, RuleDirection::Both);
    assert!(record.rule_id.contains(symbol));
}

fn locant(value: usize) -> PrimeLocant {
    PrimeLocant::new(value, 0).unwrap()
}

fn prefix(parent: &str, free_valence: FreeValence) -> SubstituentPrefix {
    SubstituentPrefix {
        parent: parent.into(),
        free_valence_locants: vec![locant(1)],
        free_valence,
        substituents: Vec::new(),
    }
}

fn assert_public_graph_invariants() {
    let graph = parse_smiles("CCCCCC").unwrap();
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    let named = structure_to_name(&graph, &options).unwrap();
    assert_eq!(named.name, "hexane");
    let parsed = name_to_structure(&NameInput {
        name: named.name.clone(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
    assert_eq!(
        structure_to_name(&parsed.graph, &options).unwrap().name,
        named.name
    );
    let mut reordered = graph.clone();
    reordered.atoms.reverse();
    reordered.bonds.reverse();
    reordered.components[0].atoms.reverse();
    assert_eq!(
        structure_to_name(&reordered, &options).unwrap().name,
        named.name
    );
}

#[test]
fn evidence_v2_p_29_3_4() {
    // P-29.3.4 mancude parent hydrides can be the source parent of detachable prefixes.
    verified("P-29.3.4", "p29.3.4");
    assert_eq!(
        classify_substituent_prefix_parent("benzene"),
        SubstituentPrefixParentClass::MancudeParentHydride
    );
    assert_eq!(
        SubstituentPrefix::render(&prefix("benzen", FreeValence::Yl)).unwrap(),
        "benzenyl"
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_29_3_5() {
    // P-29.3.5 ring assemblies can be the source parent of substituent prefixes.
    verified("P-29.3.5", "p29.3.5");
    assert_eq!(
        choose_substituent_prefix_formation_method(
            SubstituentSourceParentClass::RingAssembly,
            FreeValence::Yl,
            &[locant(4)]
        ) as u8,
        choose_substituent_prefix_formation_method(
            SubstituentSourceParentClass::MancudeParentHydride,
            FreeValence::Yl,
            &[locant(4)]
        ) as u8
    );
    assert_eq!(
        classify_substituent_prefix_parent("biphenyl"),
        SubstituentPrefixParentClass::RingAssembly
    );
    assert_eq!(
        bracketed_parent_substituent_prefix("1,1′-biphenyl", &[locant(4)], FreeValence::Yl)
            .unwrap(),
        "[1,1′-biphenyl]-4-yl"
    );
    assert_eq!(
        RingAssemblyName::parse("biphenyl").unwrap().component_name,
        "phenyl"
    );
    assert_eq!(
        SubstituentPrefix::render(&prefix("biphenyl", FreeValence::Yl)).unwrap(),
        "biphenylyl"
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_29_3_6() {
    // P-29.3.6 phane systems remain a distinct source class for substituent prefixes.
    verified("P-29.3.6", "p29.3.6");
    assert_eq!(
        bracketed_parent_substituent_prefix(
            "1,3,5,7(2,6)-tetrapyridinacyclooctaphane",
            &[PrimeLocant::new(14, 0).unwrap()],
            FreeValence::Ylidene
        )
        .unwrap(),
        "[1,3,5,7(2,6)-tetrapyridinacyclooctaphane]-14-ylidene"
    );
    assert_eq!(
        classify_substituent_prefix_parent("cyclophane"),
        SubstituentPrefixParentClass::PhaneSystem
    );
    assert_eq!(
        SubstituentPrefix::render(&prefix("cyclophan", FreeValence::Yl)).unwrap(),
        "cyclophanyl"
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_29_4_1() {
    // P-29.4.1 a substituted substituent group is classified as a compound prefix.
    verified("P-29.4.1", "p29.4.1");
    let mut group = prefix("ethan", FreeValence::Yl);
    group.substituents.push((locant(2), "chloro".into()));
    assert_eq!(
        classify_substituent_prefix(&group),
        SubstituentPrefixClass::Compound
    );
    assert_eq!(
        SubstituentPrefix::render(&group).unwrap(),
        "2-chloroethanyl"
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_29_4_2() {
    // P-29.4.2 catenated compound prefixes preserve their nested prefix text.
    verified("P-29.4.2", "p29.4.2");
    let mut group = prefix("ethan", FreeValence::Yl);
    group.substituents.push((locant(1), "methyl".into()));
    assert_eq!(
        SubstituentPrefix::render(&group).unwrap(),
        "1-methylethanyl"
    );
    assert_eq!(
        classify_substituent_prefix(&group),
        SubstituentPrefixClass::Compound
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_29_5_1() {
    // P-29.5.1 multiply substituted substituent groups are complex prefixes.
    verified("P-29.5.1", "p29.5.1");
    let mut group = prefix("propan", FreeValence::Yl);
    group.substituents.push((locant(2), "chloro".into()));
    group.substituents.push((locant(3), "methyl".into()));
    assert_eq!(
        classify_substituent_prefix(&group),
        SubstituentPrefixClass::Complex
    );
    assert!(
        SubstituentPrefix::render(&group)
            .unwrap()
            .contains("3-methyl")
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_29_5_2() {
    // P-29.5.2 concatenated complex groups preserve all nested prefix components.
    verified("P-29.5.2", "p29.5.2");
    let mut group = prefix("butan", FreeValence::Yl);
    group.substituents.push((locant(1), "ethyl".into()));
    group.substituents.push((locant(2), "methyl".into()));
    assert_eq!(
        SubstituentPrefix::render(&group).unwrap(),
        "1-ethyl-2-methylbutanyl"
    );
    assert_eq!(
        classify_substituent_prefix(&group),
        SubstituentPrefixClass::Complex
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_29_6_1() {
    // P-29.6.1 retained prefixes such as phenyl are preferred prefixes.
    verified("P-29.6.1", "p29.6.1");
    assert_eq!(
        retained_substituent_prefix_status("phenyl").unwrap(),
        RetainedSubstituentPrefixStatus::Preferred
    );
    assert!(validate_retained_substituent_prefix_use("benzyl", true, false).is_ok());
    assert!(validate_retained_substituent_prefix_use("benzyl", true, true).is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_29_6_2() {
    // P-29.6.2 some retained prefixes are available in general nomenclature but not as preferred prefixes.
    verified("P-29.6.2", "p29.6.2");
    assert_eq!(
        retained_substituent_prefix_status("isopropyl").unwrap(),
        RetainedSubstituentPrefixStatus::GeneralOnly
    );
    assert!(validate_retained_substituent_prefix_use("isopropyl", true, false).is_err());
    assert!(validate_retained_substituent_prefix_use("isopropyl", false, true).is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_32_3_retained_unsaturated_prefixes_are_not_preferred() {
    // P-32.3 keeps vinyl/allyl-type retained names for general nomenclature; preferred names use
    // systematic ethenyl/prop-2-en-1-yl-style prefixes.
    assert_eq!(
        retained_substituent_prefix_status("vinyl").unwrap(),
        RetainedSubstituentPrefixStatus::UnsaturatedGeneralOnly
    );
    assert_eq!(
        retained_substituent_prefix_status("allyl").unwrap(),
        RetainedSubstituentPrefixStatus::UnsaturatedGeneralOnly
    );
    assert!(validate_retained_substituent_prefix_use("vinyl", true, false).is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_29_6_3() {
    // P-29.6.3 no-longer-recommended retained prefixes are explicitly separated.
    verified("P-29.6.3", "p29.6.3");
    assert_eq!(
        retained_substituent_prefix_status("phenethyl").unwrap(),
        RetainedSubstituentPrefixStatus::NotRecommended
    );
    assert!(validate_retained_substituent_prefix_use("phenethyl", false, false).is_err());
    assert!(retained_substituent_prefix_status("madeupyl").is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_30() {
    // P-30 introduces parent-hydride modification rather than parent selection itself.
    verified("P-30", "p30");
    assert_eq!(
        classify_parent_hydride_modification(HydrogenationOperation::Hydro),
        ParentHydrideModification::HydroPrefix
    );
    assert_eq!(
        unsaturation_ending("cyclohex", &[1], &[]).unwrap(),
        "cyclohex-1-ene"
    );
    assert_eq!(
        ParentHydrideModification::UnsaturationEnding,
        ParentHydrideModification::UnsaturationEnding
    );
    assert_eq!(
        p30_structural_naming_concept("carbon-carbon-unsaturation").unwrap(),
        P30StructuralNamingConcept::CarbonCarbonUnsaturationAsSpecialFunctionality
    );
    assert_eq!(
        p30_structural_naming_concept("functional-parent").unwrap(),
        P30StructuralNamingConcept::FunctionalParentCompound
    );
    assert_eq!(
        p30_structural_naming_concept("functionalized-parent-hydride").unwrap(),
        P30StructuralNamingConcept::FunctionalizedParentHydride
    );
    assert_eq!(
        p30_structural_naming_concept("ion-radical").unwrap(),
        P30StructuralNamingConcept::IonOrRadicalSuffixPrefixTreatment
    );
    // P-30 is consumed by the real graph naming path: an acyclic C=C name
    // carries the Chapter P-3 special-functionality decision.
    let ethene = structure_to_name(
        &parse_smiles("C=C").unwrap(),
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(ethene.name, "ethene");
    assert!(
        ethene
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-30")
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_31_0() {
    // P-31.0 records both unsaturation endings and hydro/dehydro prefixes as hydrogenation-degree changes.
    verified("P-31.0", "p31.0");
    assert_eq!(
        classify_parent_hydride_modification(HydrogenationOperation::Dehydro),
        ParentHydrideModification::DehydroPrefix
    );
    assert!(unsaturation_ending("", &[1], &[]).is_err());
    let ethene = structure_to_name(
        &parse_smiles("C=C").unwrap(),
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert!(
        ethene
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-31.0")
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_31_1_5() {
    // P-31.1.5 unsaturated spiro compounds keep the spiro parent class and receive ene/yne locants.
    verified("P-31.1.5", "p31.1.5");
    assert_eq!(
        classify_unsaturated_parent_hydride("spiro[4.5]dec"),
        UnsaturatedParentHydrideClass::Spiro
    );
    assert_eq!(
        unsaturation_ending("spiro[4.5]dec", &[6], &[]).unwrap(),
        "spiro[4.5]dec-6-ene"
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_31_1_6() {
    // P-31.1.6 phane parent hydrides can carry ene/yne unsaturation endings.
    verified("P-31.1.6", "p31.1.6");
    assert_eq!(
        classify_unsaturated_parent_hydride("cyclophane"),
        UnsaturatedParentHydrideClass::Phane
    );
    assert_eq!(
        unsaturation_ending("cyclophan", &[2], &[]).unwrap(),
        "cyclophan-2-ene"
    );
    assert_eq!(
        p31_1_6_phane_unsaturation_locant_mode(
            P3116PhaneLocantClass::Primary,
            P3116PhaneLocantClass::Primary,
            true,
        ),
        P3116PhaneUnsaturationLocantMode::LowestLocantOfConsecutivePrimaryOrCompositePair
    );
    assert_eq!(
        p31_1_6_phane_unsaturation_locant_mode(
            P3116PhaneLocantClass::Primary,
            P3116PhaneLocantClass::Composite,
            true,
        ),
        P3116PhaneUnsaturationLocantMode::CompoundLocant
    );
    assert_eq!(
        p31_1_6_phane_unsaturation_ending_placement(),
        P31167UnsaturationEndingPlacement::AfterLastBracketOfParentName
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_31_1_7() {
    // P-31.1.7 ring assemblies of unsaturated components are kept distinct from spiro and phane parents.
    verified("P-31.1.7", "p31.1.7");
    assert_eq!(
        classify_unsaturated_parent_hydride("biphenyl"),
        UnsaturatedParentHydrideClass::RingAssembly
    );
    assert_eq!(
        unsaturation_ending("biphenyl", &[2], &[4]).unwrap(),
        "biphenyl-2-en-4-yne"
    );
    assert_eq!(
        p31_1_7_ring_assembly_unsaturation_ending_placement(),
        P31167UnsaturationEndingPlacement::AfterLastBracketOfParentName
    );
    assert_eq!(
        p31_1_7_ring_assembly_locant_priority_order(),
        [
            P3117RingAssemblyLocantPriority::RingAssemblyJunction,
            P3117RingAssemblyLocantPriority::Heteroatom,
            P3117RingAssemblyLocantPriority::MultipleBond,
        ]
    );
    assert_eq!(
        p31_1_7_linking_double_bond_locant_mode(),
        P3117RingAssemblyLinkingDoubleBondLocantMode::CompoundTerminalLocant
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_31_2_1() {
    // P-31.2.1 hydro/dehydro prefixes are typed operations with matching locants.
    verified("P-31.2.1", "p31.2.1");
    let locants = vec![locant(1), locant(2)];
    let name = hydrogenation_prefix(
        "naphthalene",
        HydrogenationOperation::Hydro,
        &locants,
        false,
    )
    .unwrap();
    assert_eq!(name, "1,2-dihydronaphthalene");
    assert_eq!(parse_hydrogenation_prefix(&name).unwrap().0, locants);
    assert_eq!(
        p31_2_1_hydro_dehydro_prefix_citation_order(),
        [
            P3121PrefixCitationLayer::AlphabetizedDetachablePrefix,
            P3121PrefixCitationLayer::Dehydro,
            P3121PrefixCitationLayer::Hydro,
            P3121PrefixCitationLayer::NondetachableParentPrefix,
            P3121PrefixCitationLayer::ParentHydride,
        ]
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_31_2_2() {
    // P-31.2.2 hydrogenation multipliers must match the locant count.
    verified("P-31.2.2", "p31.2.2");
    assert!(parse_hydrogenation_prefix("1,2-trihydronaphthalene").is_err());
    assert_eq!(
        hydrogenation_prefix(
            "benzene",
            HydrogenationOperation::Hydro,
            &[locant(1), locant(2), locant(3), locant(4)],
            false
        )
        .unwrap(),
        "1,2,3,4-tetrahydrobenzene"
    );
    assert_eq!(
        p31_2_2_hydro_locant_priority_order(),
        [
            P3122HydroLocantPriority::FixedPolycyclicNumbering,
            P3122HydroLocantPriority::Heteroatom,
            P3122HydroLocantPriority::IndicatedHydrogen,
            P3122HydroLocantPriority::HydroPrefix,
        ]
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_31_2_3_1() {
    // P-31.2.3.1 hydro saturation changes a monocyclic mancude double bond to a single bond.
    verified("P-31.2.3.1", "p31.2.3.1");
    let graph = parse_smiles("C1=CC=CC=C1").unwrap();
    let changed = modify_hydrogenation_graph(
        &graph,
        &[["a1".into(), "a2".into()]],
        HydrogenationOperation::Hydro,
    )
    .unwrap();
    assert_eq!(changed.bonds[0].kind, BondKind::Single);
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_31_2_3_2() {
    // P-31.2.3.2 saturated heteromonocyclic names can be represented as total hydro variants.
    verified("P-31.2.3.2", "p31.2.3.2");
    let locants = vec![
        locant(1),
        locant(2),
        locant(3),
        locant(4),
        locant(5),
        locant(6),
    ];
    assert_eq!(
        hydrogenation_prefix("pyridine", HydrogenationOperation::Hydro, &locants, true).unwrap(),
        "hexahydropyridine"
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_31_2_3_3_1() {
    // P-31.2.3.3.1 Table 3.1 retained names are general-only, not PINs or phane/fusion parents.
    verified("P-31.2.3.3.1", "p31.2.3.3.1");
    let indane = p31_2_3_3_1_retained_mancude_name_status("indane").unwrap();
    assert_eq!(
        indane.status,
        P31233RetainedMancudeStatus::GeneralOnlyNotPin
    );
    assert_eq!(indane.preferred_pin, "2,3-dihydro-1H-indene");
    assert!(indane.full_substitution_allowed);
    assert!(!indane.fusion_component_allowed);
    assert!(!indane.phane_amplificant_allowed);
    assert!(p31_2_3_3_1_retained_mancude_name_status("naphthalene").is_err());

    let parsed = name_to_structure(&NameInput {
        name: indane.retained_name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Retained),
    })
    .unwrap();
    assert_eq!(parsed.canonical_name, indane.retained_name);
    assert_eq!(parsed.kind, NameKind::Retained);
    let preferred = structure_to_name(
        &parsed.graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(preferred.name, indane.preferred_pin);
    let retained = structure_to_name(
        &parsed.graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Retained,
        },
    )
    .unwrap();
    assert_eq!(retained.name, indane.retained_name);
    assert!(retained
        .decisions
        .iter()
        .any(|decision| decision.source_section == "P-31.2.3.3.1"));
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_31_2_3_3_2() {
    // P-31.2.3.3.2 total hydrogenation uses a total hydro multiplier and omits locants.
    verified("P-31.2.3.3.2", "p31.2.3.3.2");
    let locants = vec![locant(9), locant(10)];
    let name =
        hydrogenation_prefix("anthracene", HydrogenationOperation::Hydro, &locants, false).unwrap();
    assert_eq!(name, "9,10-dihydroanthracene");
    assert_eq!(parse_hydrogenation_prefix(&name).unwrap().2, "anthracene");
    let total = vec![
        locant(1),
        locant(2),
        locant(3),
        locant(4),
        locant(5),
        locant(6),
        locant(7),
        locant(8),
        locant(9),
        locant(10),
    ];
    assert_eq!(
        hydrogenation_prefix("naphthalene", HydrogenationOperation::Hydro, &total, true).unwrap(),
        "decahydronaphthalene"
    );
    assert_public_graph_invariants();
}
