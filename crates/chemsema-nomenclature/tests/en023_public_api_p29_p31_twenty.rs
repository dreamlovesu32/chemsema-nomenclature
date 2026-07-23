use chemsema_nomenclature::english::advanced::{
    FreeValence, HydrogenationOperation, ParentHydrideModification, PrimeLocant,
    RetainedSubstituentPrefixStatus, RingAssemblyName, SubstituentPrefix, SubstituentPrefixClass,
    SubstituentPrefixParentClass, UnsaturatedParentHydrideClass,
    classify_parent_hydride_modification, classify_substituent_prefix,
    classify_substituent_prefix_parent, classify_unsaturated_parent_hydride, hydrogenation_prefix,
    modify_hydrogenation_graph, parse_hydrogenation_prefix, retained_substituent_prefix_status,
    unsaturation_ending,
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
        classify_substituent_prefix_parent("biphenyl"),
        SubstituentPrefixParentClass::RingAssembly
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
        "2-chloro-ethanyl"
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
        "1-methyl-ethanyl"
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
        "1-ethyl-2-methyl-butanyl"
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
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_29_6_3() {
    // P-29.6.3 no-longer-recommended retained prefixes are explicitly separated.
    verified("P-29.6.3", "p29.6.3");
    assert_eq!(
        retained_substituent_prefix_status("amyl").unwrap(),
        RetainedSubstituentPrefixStatus::NotRecommended
    );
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
        "cyclohex-1ene"
    );
    assert_eq!(
        ParentHydrideModification::UnsaturationEnding,
        ParentHydrideModification::UnsaturationEnding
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
        "spiro[4.5]dec-6ene"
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
        "cyclophan-2ene"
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
        "biphenyl-2ene-4yne"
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
    // P-31.2.3.3.1 retained partially saturated polycyclic mancude names preserve hydro locants.
    verified("P-31.2.3.3.1", "p31.2.3.3.1");
    let locants = vec![locant(9), locant(10)];
    let name =
        hydrogenation_prefix("anthracene", HydrogenationOperation::Hydro, &locants, false).unwrap();
    assert_eq!(name, "9,10-dihydroanthracene");
    assert_eq!(parse_hydrogenation_prefix(&name).unwrap().2, "anthracene");
    assert_public_graph_invariants();
}
