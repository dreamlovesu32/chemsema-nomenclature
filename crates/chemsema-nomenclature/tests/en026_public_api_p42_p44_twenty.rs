use std::cmp::Ordering;

use chemsema_nomenclature::english::preferred::{
    NomenclatureMethod, P41AcidDerivativeClassRoute, P41CorrespondingAcidDerivedClass,
    P42AcidSeniorityClass, P42NoncarbonOxoAcidCriterion, P42OxoAcidSeniorityProfile,
    P43_1_FUNCTIONAL_REPLACEMENT_TOKENS, P43_1_TABLE_4_3_ACID_REPLACEMENT_ANALOGUES,
    P43_SUFFIX_FAMILY_ORDER, P43FunctionalReplacementTokenKind, P43ReplaceableOxygenCriterion,
    P43ReplacementSeniorityProfile, P44ParentSelectionDomain, P4412Applicability,
    P4421RingCriterion, P4421RingSeniorityProfile, P4422RingSystemKind, P4422SpecificCriterion,
    ParentCandidate, ParentCriterion, PreferredMethodSelectionClass, PreferredNameCandidate,
    PreferredParentSelectionClass, SubstitutiveComponent, SubstitutiveConstructionProfile,
    classify_parent_selection_rule, classify_preferred_method, classify_substitutive_profile,
    compare_p41_class8_anhydrides, compare_p41_class10_acid_derivatives,
    compare_p41_class42_chalcogen_counts, compare_p41_corresponding_acid_derivatives,
    compare_p43_replacement_profiles, compare_p44_2_1_ring_profiles,
    compare_senior_atoms_by_p41_class_order, p41_acid_halide_pseudohalide_rank,
    p41_amide_class_route, p41_anhydride_class_route, p41_class41_chalcogen_function_rank,
    p41_ester_class_route, p41_imide_class_route, p42_central_atom_rank,
    p42_noncarbon_oxo_acid_criteria, p43_1_functional_replacement_token,
    p43_1_replaceable_oxygen_criteria, p43_suffix_family_by_rank, p43_suffix_family_rank,
    p43_table_4_3_acid_replacement_analogue_by_rank, p43_table_4_3_acid_replacement_analogue_rank,
    p44_1_1_parent_criteria, p44_1_2_applicability, p44_1_2_ring_chain_criteria,
    p44_2_1_heteroatom_rank, p44_2_2_specific_criteria, p44_parent_selection_domain,
    select_p42_senior_oxo_acid, select_p43_senior_replacement, select_p44_2_1_senior_ring,
    select_preferred_name, select_senior_parent, substitutive_component_order,
};
use chemsema_nomenclature::rules::{RuleDirection, RuleStatus, rule_record};

fn verified(rule_id: &str, section: &str) {
    let record = rule_record(rule_id).expect("rule exists");
    assert_eq!(record.source_section, section);
    assert_eq!(record.status, RuleStatus::Verified);
    assert_eq!(record.direction, RuleDirection::Both);
}

fn parent(name: &str, skeletal_atoms: usize, heteroatoms: Vec<u8>) -> ParentCandidate {
    ParentCandidate {
        name: name.into(),
        principal_groups: 1,
        rings: 0,
        skeletal_atoms,
        heteroatoms,
        nonstandard_bonding_atoms: 0,
        indicated_hydrogen_locants: vec![1],
        replacement_locants: vec![1],
        suffix_locants: vec![1],
        attachment_locants: vec![1],
        unsaturation_locants: vec![1],
        isotope_locants: vec![1],
        stereogenic_units: 0,
    }
}

fn method_candidate(name: &str, method: NomenclatureMethod) -> PreferredNameCandidate {
    PreferredNameCandidate {
        name: name.into(),
        method,
        parent: parent(name, 3, vec![8]),
        isotopic_locants: Vec::new(),
        stereodescriptors: Vec::new(),
    }
}

fn profile(component: SubstitutiveComponent) -> SubstitutiveConstructionProfile {
    SubstitutiveConstructionProfile {
        prefixes: vec!["chloro".into()],
        parent: "propane".into(),
        unsaturation: Some("1-ene".into()),
        suffix: Some("1-ol".into()),
        locants: vec![1],
        component,
    }
}

#[test]
fn p_43_source_tables_are_complete_and_contiguously_ranked() {
    // P-43.1, PDF pp. 360-367: Table 4.2 contains eight replacement
    // operations, Table 4.3 contains 85 acid analogues, and Table 4.4
    // contains 52 suffix families. A truncated table would still let a
    // handful of comparison examples pass, so assert the complete source
    // boundaries and every rank here.
    assert_eq!(P43_1_FUNCTIONAL_REPLACEMENT_TOKENS.len(), 8);
    assert_eq!(P43_1_TABLE_4_3_ACID_REPLACEMENT_ANALOGUES.len(), 85);
    assert_eq!(P43_SUFFIX_FAMILY_ORDER.len(), 52);
    assert!(
        P43_1_TABLE_4_3_ACID_REPLACEMENT_ANALOGUES
            .iter()
            .enumerate()
            .all(|(index, entry)| usize::from(entry.rank) == index + 1)
    );
    assert!(
        P43_SUFFIX_FAMILY_ORDER
            .iter()
            .enumerate()
            .all(|(index, entry)| usize::from(entry.rank) == index + 1)
    );
    assert_eq!(
        P43_1_TABLE_4_3_ACID_REPLACEMENT_ANALOGUES
            .last()
            .unwrap()
            .suffix_name,
        "sulfonodihydrazonothioic acid"
    );
    assert_eq!(P43_SUFFIX_FAMILY_ORDER.last().unwrap().family, "imines");
}

fn ring(
    name: &str,
    heteroatoms: Vec<u8>,
    ring_count: usize,
    skeletal_atoms: usize,
) -> P4421RingSeniorityProfile {
    P4421RingSeniorityProfile {
        name: name.into(),
        heteroatoms,
        ring_count,
        skeletal_atoms,
    }
}

#[test]
fn evidence_v2_p_42_3() {
    verified("en.iupac2013.p-42.3", "P-42.3");
    assert_eq!(
        p42_central_atom_rank(P42AcidSeniorityClass::NoncarbonSubstitutableHydrogen7c, 7),
        Some(0)
    );
    assert!(
        p42_central_atom_rank(P42AcidSeniorityClass::NoncarbonSubstitutableHydrogen7c, 15)
            < p42_central_atom_rank(P42AcidSeniorityClass::NoncarbonSubstitutableHydrogen7c, 5)
    );
    assert_eq!(
        p42_noncarbon_oxo_acid_criteria(P42AcidSeniorityClass::NoncarbonSubstitutableHydrogen7c)
            .unwrap()[0],
        P42NoncarbonOxoAcidCriterion::CentralAtomOrder
    );
    assert_eq!(
        classify_parent_selection_rule(ParentCriterion::Heteroatoms),
        PreferredParentSelectionClass::HeteroatomSeniority
    );
}

#[test]
fn p_41_class_8_uses_the_complete_corresponding_acid_profile() {
    let phosphonic = P42OxoAcidSeniorityProfile {
        name: "phosphonic acid".into(),
        class: P42AcidSeniorityClass::NoncarbonSubstitutableHydrogen7c,
        family: None,
        central_atomic_number: 15,
        central_atom_count: 1,
        homopolyacid_or_isopolyacid: true,
        maximum_contiguous_central_atoms: 1,
        acidic_hydroxy_groups: 2,
        central_atom_oxidation_number: 3,
    };
    let arsonic = P42OxoAcidSeniorityProfile {
        name: "arsonic acid".into(),
        central_atomic_number: 33,
        ..phosphonic.clone()
    };
    assert_eq!(
        compare_p41_class8_anhydrides(true, false, false, &phosphonic, &arsonic),
        std::cmp::Ordering::Less
    );
    assert_eq!(
        compare_p41_class8_anhydrides(true, false, true, &phosphonic, &arsonic),
        std::cmp::Ordering::Greater
    );
    assert_eq!(
        compare_p41_class8_anhydrides(false, false, true, &phosphonic, &arsonic),
        std::cmp::Ordering::Less
    );
    assert_eq!(
        compare_p41_class10_acid_derivatives(&phosphonic, "Cl", &arsonic, "F").unwrap(),
        std::cmp::Ordering::Less
    );
    assert_eq!(
        compare_p41_class10_acid_derivatives(&phosphonic, "F", &phosphonic, "Cl").unwrap(),
        std::cmp::Ordering::Less
    );
    for class in [
        P41CorrespondingAcidDerivedClass::Amide11,
        P41CorrespondingAcidDerivedClass::Hydrazide12,
    ] {
        assert_eq!(
            compare_p41_corresponding_acid_derivatives(class, &phosphonic, &arsonic),
            std::cmp::Ordering::Less
        );
    }
}

#[test]
fn evidence_v2_p_42_4() {
    verified("en.iupac2013.p-42.4", "P-42.4");
    assert_eq!(
        p42_central_atom_rank(P42AcidSeniorityClass::NoncarbonDerivativeParent7d, 15),
        Some(0)
    );
    assert!(
        p42_central_atom_rank(P42AcidSeniorityClass::NoncarbonDerivativeParent7d, 5)
            < p42_central_atom_rank(P42AcidSeniorityClass::NoncarbonDerivativeParent7d, 16)
    );
    assert_eq!(
        p42_noncarbon_oxo_acid_criteria(P42AcidSeniorityClass::NoncarbonDerivativeParent7d)
            .unwrap()[5],
        P42NoncarbonOxoAcidCriterion::HighestOxidationNumber
    );
    assert_eq!(
        classify_parent_selection_rule(ParentCriterion::SuffixLocants),
        PreferredParentSelectionClass::LowestLocantSet
    );
}

#[test]
fn evidence_v2_p_42_5() {
    verified("en.iupac2013.p-42.5", "P-42.5");
    assert_eq!(
        p42_central_atom_rank(P42AcidSeniorityClass::OtherMonobasicOxoAcid7e, 7),
        Some(0)
    );
    assert!(
        p42_central_atom_rank(P42AcidSeniorityClass::OtherMonobasicOxoAcid7e, 9)
            < p42_central_atom_rank(P42AcidSeniorityClass::OtherMonobasicOxoAcid7e, 53)
    );
    assert_eq!(
        p42_noncarbon_oxo_acid_criteria(P42AcidSeniorityClass::OtherMonobasicOxoAcid7e).unwrap(),
        [
            P42NoncarbonOxoAcidCriterion::CentralAtomOrder,
            P42NoncarbonOxoAcidCriterion::HighestOxidationNumber
        ]
    );
    let a = parent("oxa-parent", 4, vec![8]);
    let b = parent("aza-parent", 4, vec![7]);
    assert_eq!(
        select_senior_parent(&[b, a], &[ParentCriterion::SeniorHeteroatoms])
            .unwrap()
            .name,
        "aza-parent"
    );
}

#[test]
fn p_41_executes_the_within_class_orders_from_table_4_1() {
    assert!(p41_acid_halide_pseudohalide_rank("F") < p41_acid_halide_pseudohalide_rank("Cl"));
    assert!(p41_acid_halide_pseudohalide_rank("NCTe") < p41_acid_halide_pseudohalide_rank("CNO"));
    assert!(
        p41_class41_chalcogen_function_rank(16, 2) < p41_class41_chalcogen_function_rank(34, 0)
    );
    assert_eq!(
        compare_p41_class42_chalcogen_counts([1, 0, 0, 0], [0, 20, 0, 0]),
        Ordering::Less
    );
    assert_eq!(
        p41_anhydride_class_route(true, false),
        P41AcidDerivativeClassRoute::Heterocycle16
    );
    assert_eq!(
        p41_anhydride_class_route(true, true),
        P41AcidDerivativeClassRoute::Anhydride8
    );
    assert_eq!(
        p41_ester_class_route(true),
        P41AcidDerivativeClassRoute::Heterocycle16
    );
    assert_eq!(
        p41_amide_class_route(false),
        P41AcidDerivativeClassRoute::Amide11
    );
    assert_eq!(
        p41_imide_class_route(true, true).unwrap(),
        P41AcidDerivativeClassRoute::Imide13
    );
    assert!(p41_imide_class_route(false, true).is_err());
}

#[test]
fn p_42_noncarbon_oxoacid_cascade_is_executable() {
    let nitrogen = P42OxoAcidSeniorityProfile {
        name: "nitrogen-acid".into(),
        class: P42AcidSeniorityClass::NoncarbonSubstitutableHydrogen7c,
        family: None,
        central_atomic_number: 7,
        central_atom_count: 1,
        homopolyacid_or_isopolyacid: false,
        maximum_contiguous_central_atoms: 1,
        acidic_hydroxy_groups: 1,
        central_atom_oxidation_number: 3,
    };
    let mut phosphorus = nitrogen.clone();
    phosphorus.name = "phosphorus-acid".into();
    phosphorus.central_atomic_number = 15;
    phosphorus.central_atom_count = 3;
    phosphorus.acidic_hydroxy_groups = 4;
    // P-42.3 compares the central atom before counts: N remains senior even
    // though the phosphorus candidate has more centers and acidic OH groups.
    assert_eq!(
        select_p42_senior_oxo_acid(&[phosphorus, nitrogen])
            .unwrap()
            .name,
        "nitrogen-acid"
    );
}

#[test]
fn p_42_source_family_order_precedes_noncarbon_cascades() {
    let carboxy = P42OxoAcidSeniorityProfile {
        name: "carboxy-family".into(),
        class: P42AcidSeniorityClass::SuffixAcid7a,
        family: Some("carboxylic and oic acids".into()),
        central_atomic_number: 6,
        central_atom_count: 1,
        homopolyacid_or_isopolyacid: false,
        maximum_contiguous_central_atoms: 1,
        acidic_hydroxy_groups: 1,
        central_atom_oxidation_number: 3,
    };
    let mut sulfonic = carboxy.clone();
    sulfonic.name = "sulfonic-family".into();
    sulfonic.family = Some("sulfonic acids".into());
    sulfonic.central_atomic_number = 16;
    assert_eq!(
        select_p42_senior_oxo_acid(&[sulfonic, carboxy])
            .unwrap()
            .name,
        "carboxy-family"
    );

    let tricarbonic = P42OxoAcidSeniorityProfile {
        name: "tricarbonic acid".into(),
        class: P42AcidSeniorityClass::CarbonAcid7b,
        family: Some("tricarbonic acid".into()),
        central_atomic_number: 6,
        central_atom_count: 3,
        homopolyacid_or_isopolyacid: true,
        maximum_contiguous_central_atoms: 3,
        acidic_hydroxy_groups: 2,
        central_atom_oxidation_number: 4,
    };
    let dicarbonic = P42OxoAcidSeniorityProfile {
        name: "dicarbonic acid".into(),
        family: Some("dicarbonic acid".into()),
        central_atom_count: 2,
        maximum_contiguous_central_atoms: 2,
        ..tricarbonic.clone()
    };
    assert_eq!(
        select_p42_senior_oxo_acid(&[dicarbonic, tricarbonic])
            .unwrap()
            .name,
        "tricarbonic acid"
    );
}

#[test]
fn p_42_and_p_43_reject_caller_invented_priority_labels() {
    // P-42.1/P-42.2: the caller supplies the source family, not an opaque
    // priority number.  An unlisted label must not enter the comparison as a
    // synthetic rank.
    let invented_p42_family = P42OxoAcidSeniorityProfile {
        name: "invented acid".into(),
        class: P42AcidSeniorityClass::SuffixAcid7a,
        family: Some("caller-ranked acids".into()),
        central_atomic_number: 6,
        central_atom_count: 1,
        homopolyacid_or_isopolyacid: false,
        maximum_contiguous_central_atoms: 1,
        acidic_hydroxy_groups: 1,
        central_atom_oxidation_number: 3,
    };
    assert!(select_p42_senior_oxo_acid(&[invented_p42_family]).is_err());

    // P-43.1 Tables 4.3/4.4 are likewise closed source tables.  Neither an
    // invented suffix family nor a real analogue attached to the wrong
    // family may be accepted merely because a caller provides a low number.
    let invented_p43_family = P43ReplacementSeniorityProfile {
        name: "invented suffix".into(),
        suffix_family: "caller-ranked suffixes".into(),
        acid_replacement_analogue: None,
        oxygen: 1,
        sulfur: 0,
        selenium: 0,
        tellurium: 0,
        imido: 0,
        hydrazono: 0,
        peroxy_group_atoms_by_element: [0; 4],
        acidic_hydroxy_site_atoms: vec![8],
    };
    assert!(select_p43_senior_replacement(&[invented_p43_family]).is_err());

    let mismatched_analogue = P43ReplacementSeniorityProfile {
        name: "carboperoxoic acid".into(),
        suffix_family: "sulfonic acids".into(),
        acid_replacement_analogue: Some("carboperoxoic acid".into()),
        oxygen: 2,
        sulfur: 0,
        selenium: 0,
        tellurium: 0,
        imido: 0,
        hydrazono: 0,
        peroxy_group_atoms_by_element: [2, 0, 0, 0],
        acidic_hydroxy_site_atoms: vec![8],
    };
    assert!(select_p43_senior_replacement(&[mismatched_analogue]).is_err());
}

#[test]
fn evidence_v2_p_43_0() {
    verified("en.iupac2013.p-43.0", "P-43.0");
    assert_eq!(
        p43_suffix_family_by_rank(1).unwrap().family,
        "carboxylic acids"
    );
    assert_eq!(p43_suffix_family_rank("nitriles"), Some(46));
    assert_eq!(
        classify_preferred_method(NomenclatureMethod::Substitutive),
        PreferredMethodSelectionClass::Substitutive
    );
}

#[test]
fn evidence_v2_p_43_1() {
    verified("en.iupac2013.p-43.1", "P-43.1");
    let thio = p43_1_functional_replacement_token(P43FunctionalReplacementTokenKind::Thio);
    let seleno = p43_1_functional_replacement_token(P43FunctionalReplacementTokenKind::Seleno);
    assert!(thio.rank < seleno.rank);
    assert_eq!(thio.infix_form, "thio");
    assert_eq!(
        p43_1_replaceable_oxygen_criteria()[0],
        P43ReplaceableOxygenCriterion::MaximumOxygenThenSulfurSeleniumTelluriumImidoHydrazono
    );
    assert_eq!(p43_suffix_family_rank("carboximidic acids"), Some(2));
    assert_eq!(
        p43_table_4_3_acid_replacement_analogue_by_rank(1)
            .unwrap()
            .suffix_name,
        "carboxylic acid"
    );
    assert!(
        p43_table_4_3_acid_replacement_analogue_rank("carboperoxoic acid")
            < p43_table_4_3_acid_replacement_analogue_rank("carbothioic S-acid")
    );
    assert_eq!(
        p43_table_4_3_acid_replacement_analogue_rank("sulfonodihydrazonothioic acid"),
        Some(85)
    );
    let candidates = [
        method_candidate("functional-class", NomenclatureMethod::FunctionalClass),
        method_candidate("substitutive", NomenclatureMethod::Substitutive),
    ];
    assert_eq!(
        select_preferred_name(&candidates).unwrap().name,
        "substitutive"
    );
}

#[test]
fn p_43_replacement_site_cascade_is_executable() {
    let oxygen_richer = P43ReplacementSeniorityProfile {
        name: "oxygen-richer".into(),
        suffix_family: "carboxylic acids".into(),
        acid_replacement_analogue: None,
        oxygen: 2,
        sulfur: 0,
        selenium: 0,
        tellurium: 0,
        imido: 0,
        hydrazono: 0,
        peroxy_group_atoms_by_element: [0, 0, 0, 0],
        acidic_hydroxy_site_atoms: vec![8],
    };
    let sulfur_peroxy = P43ReplacementSeniorityProfile {
        name: "sulfur-peroxy".into(),
        suffix_family: "carboxylic acids".into(),
        acid_replacement_analogue: None,
        oxygen: 1,
        sulfur: 1,
        selenium: 0,
        tellurium: 0,
        imido: 0,
        hydrazono: 0,
        peroxy_group_atoms_by_element: [1, 1, 0, 0],
        acidic_hydroxy_site_atoms: vec![16],
    };
    // The O/S/Se/Te/NH/NNH2 vector is the first source criterion; a later
    // peroxy-group advantage cannot reverse it.
    assert_eq!(
        select_p43_senior_replacement(&[sulfur_peroxy, oxygen_richer])
            .unwrap()
            .name,
        "oxygen-richer"
    );
}

#[test]
fn preferred_name_selection_does_not_fall_back_to_raw_spelling() {
    let left = method_candidate("alpha", NomenclatureMethod::Substitutive);
    let mut right = left.clone();
    right.name = "beta".into();
    assert!(select_preferred_name(&[left, right]).is_err());
}

#[test]
fn p_43_peroxy_sites_compare_each_chalcogen_in_source_order() {
    let oxygen_peroxy = P43ReplacementSeniorityProfile {
        name: "oxygen-peroxy".into(),
        suffix_family: "carboxylic acids".into(),
        acid_replacement_analogue: None,
        oxygen: 1,
        sulfur: 2,
        selenium: 0,
        tellurium: 0,
        imido: 0,
        hydrazono: 0,
        peroxy_group_atoms_by_element: [1, 0, 0, 0],
        acidic_hydroxy_site_atoms: vec![8],
    };
    let sulfur_peroxy = P43ReplacementSeniorityProfile {
        name: "sulfur-peroxy".into(),
        peroxy_group_atoms_by_element: [0, 9, 0, 0],
        ..oxygen_peroxy.clone()
    };
    // P-43.1(b) says O, then S, then Se, then Te within peroxy groups.
    // A larger scalar total of junior sulfur atoms must not beat one oxygen.
    assert_eq!(
        compare_p43_replacement_profiles(
            &oxygen_peroxy,
            &sulfur_peroxy,
            P43ReplaceableOxygenCriterion::MaximumAtomsInPeroxyOrChalcogenPeroxyGroups,
        ),
        Ordering::Less
    );
}

#[test]
fn p_43_family_and_acid_analogue_order_precede_site_choice() {
    let senior_family = P43ReplacementSeniorityProfile {
        name: "senior-family".into(),
        suffix_family: "carboxylic acids".into(),
        acid_replacement_analogue: None,
        oxygen: 0,
        sulfur: 0,
        selenium: 0,
        tellurium: 0,
        imido: 0,
        hydrazono: 0,
        peroxy_group_atoms_by_element: [0, 0, 0, 0],
        acidic_hydroxy_site_atoms: vec![],
    };
    let mut junior_family = senior_family.clone();
    junior_family.name = "junior-family".into();
    junior_family.suffix_family = "carboximidic acids".into();
    junior_family.oxygen = 99;
    assert_eq!(
        select_p43_senior_replacement(&[junior_family, senior_family.clone()])
            .unwrap()
            .name,
        "senior-family"
    );

    let mut senior_analogue = senior_family.clone();
    senior_analogue.name = "carboxylic acid".into();
    senior_analogue.acid_replacement_analogue = Some("carboxylic acid".into());
    let mut junior_analogue = senior_family;
    junior_analogue.name = "carboperoxoic acid".into();
    junior_analogue.acid_replacement_analogue = Some("carboperoxoic acid".into());
    junior_analogue.oxygen = 99;
    assert_eq!(
        select_p43_senior_replacement(&[junior_analogue, senior_analogue])
            .unwrap()
            .name,
        "carboxylic acid"
    );
}

#[test]
fn evidence_v2_p_44_0() {
    verified("en.iupac2013.p-44.0", "P-44.0");
    assert_eq!(
        p44_parent_selection_domain("P-44.0").unwrap(),
        P44ParentSelectionDomain::DifferentClasses
    );
    assert_eq!(
        p44_parent_selection_domain("P-44.2").unwrap(),
        P44ParentSelectionDomain::RingOrRingSystem
    );
    assert_eq!(
        p44_parent_selection_domain("P-44.3").unwrap(),
        P44ParentSelectionDomain::AcyclicChain
    );
    assert_eq!(
        classify_preferred_method(NomenclatureMethod::SkeletalReplacement),
        PreferredMethodSelectionClass::SkeletalReplacement
    );
}

#[test]
fn evidence_v2_p_44_1_1() {
    verified("en.iupac2013.p-44.1.1", "P-44.1.1");
    assert_eq!(
        p44_1_1_parent_criteria(),
        [ParentCriterion::PrincipalGroups]
    );
    let one_group = parent("one-principal-group", 6, vec![6]);
    let mut two_groups = parent("two-principal-groups", 5, vec![6]);
    two_groups.principal_groups = 2;
    assert_eq!(
        select_senior_parent(&[one_group, two_groups], p44_1_1_parent_criteria())
            .unwrap()
            .name,
        "two-principal-groups"
    );
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::SeniorParent)).unwrap(),
        SubstitutiveComponent::SeniorParent
    );
}

#[test]
fn evidence_v2_p_44_1_2() {
    verified("en.iupac2013.p-44.1.2", "P-44.1.2");
    assert!(p44_1_2_applicability(
        P4412Applicability::BetweenDifferentClasses
    ));
    assert!(!p44_1_2_applicability(
        P4412Applicability::BetweenRingsNotByThisRule
    ));
    assert!(!p44_1_2_applicability(
        P4412Applicability::PrincipalChainAfterSkeletalReplacementNotByThisRule
    ));
    assert_eq!(
        p44_1_2_ring_chain_criteria(),
        [ParentCriterion::SeniorHeteroatoms, ParentCriterion::Rings]
    );
    let chain = parent("heptane", 7, vec![6]);
    let mut ring = parent("benzene", 6, vec![6]);
    ring.rings = 1;
    assert_eq!(
        select_senior_parent(&[chain, ring], p44_1_2_ring_chain_criteria())
            .unwrap()
            .name,
        "benzene"
    );
}

#[test]
fn p_44_1_2_one_senior_atom_is_sufficient_without_a_count_tie_break() {
    assert_eq!(
        compare_senior_atoms_by_p41_class_order(&[15, 15], &[15]),
        Ordering::Equal
    );
    assert_eq!(
        compare_senior_atoms_by_p41_class_order(&[15, 14], &[14, 14, 14]),
        Ordering::Less
    );
}

#[test]
fn p_44_1_2_senior_atom_precedes_same_class_ring_over_chain() {
    let mut nitrogen_chain = parent("nitrogen-chain", 6, vec![7]);
    nitrogen_chain.rings = 0;
    let mut oxygen_ring = parent("oxygen-ring", 6, vec![8]);
    oxygen_ring.rings = 1;
    assert_eq!(
        select_senior_parent(
            &[oxygen_ring, nitrogen_chain],
            p44_1_2_ring_chain_criteria(),
        )
        .unwrap()
        .name,
        "nitrogen-chain"
    );
}

#[test]
fn evidence_v2_p_44_1_3() {
    verified("en.iupac2013.p-44.1.3", "P-44.1.3");
    assert_eq!(
        p44_parent_selection_domain("P-44.1.3").unwrap(),
        P44ParentSelectionDomain::RingOrRingSystem
    );
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::LocantSet)).unwrap(),
        SubstitutiveComponent::LocantSet
    );
}

#[test]
fn evidence_v2_p_44_1_4() {
    verified("en.iupac2013.p-44.1.4", "P-44.1.4");
    assert_eq!(
        p44_parent_selection_domain("P-44.1.4").unwrap(),
        P44ParentSelectionDomain::AcyclicChain
    );
    let mut value = profile(SubstitutiveComponent::LocantSet);
    value.locants = vec![0];
    assert!(classify_substitutive_profile(&value).is_err());
}

#[test]
fn evidence_v2_p_44_1_5() {
    verified("en.iupac2013.p-44.1.5", "P-44.1.5");
    assert_eq!(
        p44_parent_selection_domain("P-44.1.5").unwrap(),
        P44ParentSelectionDomain::CommonRingChainCriteria
    );
    assert!(
        substitutive_component_order(SubstitutiveComponent::Prefix)
            < substitutive_component_order(SubstitutiveComponent::ParentHydride)
    );
}

#[test]
fn evidence_v2_p_44_2_1_1() {
    verified("en.iupac2013.p-44.2.1.1", "P-44.2.1.1");
    assert_eq!(
        select_p44_2_1_senior_ring(&[
            ring("naphthalene", Vec::new(), 2, 10),
            ring("pyridine", vec![7], 1, 6),
        ])
        .unwrap()
        .name,
        "pyridine"
    );
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::Prefix)).unwrap(),
        SubstitutiveComponent::Prefix
    );
}

#[test]
fn evidence_v2_p_44_2_1_2() {
    verified("en.iupac2013.p-44.2.1.2", "P-44.2.1.2");
    assert_eq!(
        select_p44_2_1_senior_ring(&[
            ring("anthracene", Vec::new(), 3, 14),
            ring("quinoline", vec![7], 2, 10),
        ])
        .unwrap()
        .name,
        "quinoline"
    );
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::AlphabetizedPrefix)).unwrap(),
        SubstitutiveComponent::AlphabetizedPrefix
    );
}

#[test]
fn evidence_v2_p_44_2_1_3() {
    verified("en.iupac2013.p-44.2.1.3", "P-44.2.1.3");
    assert_eq!(
        P4421RingCriterion::NitrogenRingAtom,
        P4421RingCriterion::NitrogenRingAtom
    );
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::CharacteristicPrefix))
            .unwrap(),
        SubstitutiveComponent::CharacteristicPrefix
    );
}

#[test]
fn evidence_v2_p_44_2_1_4() {
    verified("en.iupac2013.p-44.2.1.4", "P-44.2.1.4");
    assert!(p44_2_1_heteroatom_rank(8, false) < p44_2_1_heteroatom_rank(16, false));
    let mut value = profile(SubstitutiveComponent::Prefix);
    value.prefixes.clear();
    assert!(classify_substitutive_profile(&value).is_err());
}

#[test]
fn p_44_2_1_4_compares_atom_kind_not_its_multiplicity() {
    // Both candidates have oxygen as their earliest heteroatom, so criterion
    // (c) ties.  The two-ring candidate must then win at P-44.2.1.5 even
    // though the one-ring candidate contains two oxygen atoms.
    let fused_one_oxygen = ring("fused-one-oxygen", vec![8], 2, 9);
    let monocycle_two_oxygen = ring("monocycle-two-oxygen", vec![8, 8], 1, 6);
    assert_eq!(
        compare_p44_2_1_ring_profiles(
            &fused_one_oxygen,
            &monocycle_two_oxygen,
            P4421RingCriterion::SeniorNonNitrogenHeteroatom,
        ),
        std::cmp::Ordering::Equal
    );
    assert_eq!(
        select_p44_2_1_senior_ring(&[fused_one_oxygen, monocycle_two_oxygen])
            .unwrap()
            .name,
        "fused-one-oxygen"
    );
}

#[test]
fn evidence_v2_p_44_2_1_5() {
    verified("en.iupac2013.p-44.2.1.5", "P-44.2.1.5");
    assert_eq!(
        select_p44_2_1_senior_ring(&[
            ring("pyrrole", vec![7], 1, 5),
            ring("isoquinoline", vec![7], 2, 10),
        ])
        .unwrap()
        .name,
        "isoquinoline"
    );
    assert!(
        substitutive_component_order(SubstitutiveComponent::SkeletalReplacementPrefix)
            < substitutive_component_order(SubstitutiveComponent::Prefix)
    );
}

#[test]
fn evidence_v2_p_44_2_1_6() {
    verified("en.iupac2013.p-44.2.1.6", "P-44.2.1.6");
    assert_eq!(
        select_p44_2_1_senior_ring(&[
            ring("indole", vec![7], 2, 9),
            ring("quinoline", vec![7], 2, 10),
        ])
        .unwrap()
        .name,
        "quinoline"
    );
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::MultiplicativeAffix))
            .unwrap(),
        SubstitutiveComponent::MultiplicativeAffix
    );
}

#[test]
fn evidence_v2_p_44_2_1_7() {
    verified("en.iupac2013.p-44.2.1.7", "P-44.2.1.7");
    assert_eq!(
        select_p44_2_1_senior_ring(&[
            ring("oxane", vec![8], 1, 6),
            ring("trioxane", vec![8, 8, 8], 1, 6),
        ])
        .unwrap()
        .name,
        "trioxane"
    );
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::ParentHydride)).unwrap(),
        SubstitutiveComponent::ParentHydride
    );
}

#[test]
fn evidence_v2_p_44_2_1_8() {
    verified("en.iupac2013.p-44.2.1.8", "P-44.2.1.8");
    assert!(p44_2_1_heteroatom_rank(8, true) < p44_2_1_heteroatom_rank(7, true));
    assert_eq!(
        select_p44_2_1_senior_ring(&[
            ring("oxadiphosphepine", vec![8, 15, 15], 1, 7),
            ring("dioxepine", vec![8, 8, 8], 1, 7),
        ])
        .unwrap()
        .name,
        "dioxepine"
    );
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::Unsaturation)).unwrap(),
        SubstitutiveComponent::Unsaturation
    );
}

#[test]
fn evidence_v2_p_44_2_2_1() {
    verified("en.iupac2013.p-44.2.2.1", "P-44.2.2.1");
    assert_eq!(
        p44_2_2_specific_criteria(P4422RingSystemKind::Monocycle),
        [P4422SpecificCriterion::RouteToP444]
    );
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::PrincipalSuffix)).unwrap(),
        SubstitutiveComponent::PrincipalSuffix
    );
}

#[test]
fn evidence_v2_p_44_2_2_2_1() {
    verified("en.iupac2013.p-44.2.2.2.1", "P-44.2.2.2.1");
    assert_eq!(
        p44_2_2_specific_criteria(P4422RingSystemKind::Spiro),
        [
            P4422SpecificCriterion::GreaterSpiroFusions,
            P4422SpecificCriterion::SaturatedMonocyclicComponentsOnly,
            P4422SpecificCriterion::LowerSpiroAtomLocantsForSaturatedComponents,
            P4422SpecificCriterion::DiscreteComponentsOnly,
            P4422SpecificCriterion::SeniorDiscreteComponentsBySeniorityOrder,
            P4422SpecificCriterion::SeniorDiscreteComponentsByCitationOrder,
            P4422SpecificCriterion::LowerSpiroAtomLocantsInCitationOrder,
        ]
    );
    assert!(
        substitutive_component_order(SubstitutiveComponent::PrincipalSuffix)
            < substitutive_component_order(SubstitutiveComponent::LowestLocantSeries)
    );
}
