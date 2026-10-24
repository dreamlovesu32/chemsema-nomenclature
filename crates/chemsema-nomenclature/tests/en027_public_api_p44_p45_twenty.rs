use chemsema_nomenclature::english::fundamentals::Locant;
use chemsema_nomenclature::english::name_oxygen_compound;
use chemsema_nomenclature::english::preferred::{
    MultiplicativeNameUse, P4PreferredNameSelectionProfile, P41CompleteAcidSeniority,
    P41WithinClassSeniority, P42AcidSeniorityClass, P42OxoAcidSeniorityProfile,
    P43ReplacementSeniorityProfile, P44CompleteParentKind, P44CompleteParentProfile,
    P45NameSelectionProfile, P45PrefixSubstituent, P443PrincipalChainProfile, P444CommonCriterion,
    P444CommonProfile, P444IsotopicUnit, P444NonstandardBondingAtom, P444ReplacementAtom,
    P444StereoDescriptor, P444StereogenicUnit, P451MultiplicativeCandidate,
    P4421RingSeniorityProfile, P4422CompositeLocant, P4422CyclicPhaneSkeletonKind,
    P4422RingSystemKind, P4422SpecificCriterion, P4422SpecificProfile, P44411IsotopeCriterion,
    P44412StereoCriterion, SubstitutiveComponent, SubstitutiveConstructionProfile,
    classify_substitutive_profile, compare_p44_2_2_specific_profiles,
    compare_p44_4_common_profiles, p44_2_2_specific_criteria, p44_3_acyclic_heteroatom_rank,
    p44_4_1_11_isotope_criteria, p44_4_1_12_stereo_criteria, p44_4_1_common_criteria,
    select_p4_preferred_name, select_p44_2_2_senior_ring_system, select_p44_3_principal_chain,
    select_p44_4_common_parent, select_p44_complete_parent, substitutive_component_order,
};
use chemsema_nomenclature::rules::{RuleDirection, RuleStatus, rule_record};
use chemsema_nomenclature::smiles::parse_smiles;

fn verified(rule_id: &str, section: &str) {
    let record = rule_record(rule_id).expect("rule exists");
    assert_eq!(record.source_section, section);
    assert_eq!(record.status, RuleStatus::Verified);
    assert_eq!(record.direction, RuleDirection::Both);
}

fn profile(component: SubstitutiveComponent) -> SubstitutiveConstructionProfile {
    SubstitutiveConstructionProfile {
        prefixes: vec!["methyl".into(), "chloro".into()],
        parent: "cyclohexane".into(),
        unsaturation: Some("1-ene".into()),
        suffix: Some("1-carboxylic acid".into()),
        locants: vec![1, 2],
        component,
    }
}

#[test]
fn p_44_real_functional_route_preserves_polyene_and_enyne_parents() {
    let dienol = parse_smiles("OCC=CC=CC").unwrap();
    assert_eq!(
        name_oxygen_compound(&dienol).unwrap().name,
        "hexa-2,4-dien-1-ol"
    );
    let enynol = parse_smiles("OCC=CC#CC").unwrap();
    assert_eq!(
        name_oxygen_compound(&enynol).unwrap().name,
        "hex-2-en-4-yn-1-ol"
    );
}

fn chain(name: &str, heteroatoms: Vec<u8>, skeletal_atoms: usize) -> P443PrincipalChainProfile {
    P443PrincipalChainProfile {
        name: name.into(),
        heteroatoms,
        skeletal_atoms,
    }
}

fn common(name: &str) -> P444CommonProfile {
    P444CommonProfile {
        name: name.into(),
        multiple_bonds: 0,
        double_bonds: 0,
        nonstandard_bonding_atoms: Vec::new(),
        indicated_hydrogen_locants: Vec::new(),
        replacement_atoms: Vec::new(),
        fusion_carbon_locants: Vec::new(),
        suffix_locants: Vec::new(),
        attachment_locants: Vec::new(),
        hydrogenation_change_locants: Vec::new(),
        ene_locants: Vec::new(),
        hydro_dehydro_locants: Vec::new(),
        dehydro_locants: Vec::new(),
        isotopic_units: Vec::new(),
        stereogenic_units: Vec::new(),
        cip_like_sequence: Vec::new(),
    }
}

fn a(number: usize) -> Locant {
    Locant::Arabic(number)
}

#[test]
fn evidence_v2_p_44_2_2_2_2() {
    verified("en.iupac2013.p-44.2.2.2.2", "P-44.2.2.2.2");
    assert_eq!(
        p44_2_2_specific_criteria(P4422RingSystemKind::CyclicPhane)[0],
        P4422SpecificCriterion::EarlierBasicPhaneSkeleton
    );
    assert_eq!(
        p44_2_2_specific_criteria(P4422RingSystemKind::CyclicPhane).len(),
        9
    );
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::SuffixLocant)).unwrap(),
        SubstitutiveComponent::SuffixLocant
    );
}

#[test]
fn evidence_v2_p_44_2_2_2_3() {
    verified("en.iupac2013.p-44.2.2.2.3", "P-44.2.2.2.3");
    assert_eq!(
        p44_2_2_specific_criteria(P4422RingSystemKind::Fused)[0],
        P4422SpecificCriterion::LargerIndividualRingComponent
    );
    assert_eq!(
        p44_2_2_specific_criteria(P4422RingSystemKind::Fused)[4],
        P4422SpecificCriterion::SeniorFusedComponent
    );
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::SuffixMultiplicativeAffix))
            .unwrap(),
        SubstitutiveComponent::SuffixMultiplicativeAffix
    );
}

#[test]
fn evidence_v2_p_44_2_2_2_4() {
    verified("en.iupac2013.p-44.2.2.2.4", "P-44.2.2.2.4");
    assert_eq!(
        p44_2_2_specific_criteria(P4422RingSystemKind::BridgedFused)[0],
        P4422SpecificCriterion::GreaterRingsBeforeBridging
    );
    assert_eq!(
        p44_2_2_specific_criteria(P4422RingSystemKind::BridgedFused).len(),
        14
    );
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::SuffixReplacementPrefix))
            .unwrap(),
        SubstitutiveComponent::SuffixReplacementPrefix
    );
}

#[test]
fn evidence_v2_p_44_2_2_2_5() {
    verified("en.iupac2013.p-44.2.2.2.5", "P-44.2.2.2.5");
    assert_eq!(
        p44_2_2_specific_criteria(P4422RingSystemKind::BridgedNonfusedVonBaeyer)[0],
        P4422SpecificCriterion::LowerVonBaeyerDescriptorSet
    );
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::SuffixCumulativeOperation))
            .unwrap(),
        SubstitutiveComponent::SuffixCumulativeOperation
    );
}

#[test]
fn evidence_v2_p_44_2_2_2_6() {
    verified("en.iupac2013.p-44.2.2.2.6", "P-44.2.2.2.6");
    assert_eq!(
        p44_2_2_specific_criteria(P4422RingSystemKind::LinearPhane)[0],
        P4422SpecificCriterion::SeniorAmplificant
    );
    assert_eq!(
        p44_2_2_specific_criteria(P4422RingSystemKind::LinearPhane).len(),
        10
    );
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::SuffixFunctionalClassTerm))
            .unwrap(),
        SubstitutiveComponent::SuffixFunctionalClassTerm
    );
}

#[test]
fn evidence_v2_p_44_2_2_2_7() {
    verified("en.iupac2013.p-44.2.2.2.7", "P-44.2.2.2.7");
    assert_eq!(
        p44_2_2_specific_criteria(P4422RingSystemKind::RingAssembly)[0],
        P4422SpecificCriterion::RingAssemblyHeterocycle
    );
    assert_eq!(
        p44_2_2_specific_criteria(P4422RingSystemKind::RingAssembly)[6],
        P4422SpecificCriterion::RingAssemblyGreaterSeniorHeteroatoms
    );
    let mut value = profile(SubstitutiveComponent::SuffixLocant);
    value.suffix = None;
    assert!(classify_substitutive_profile(&value).is_err());
}

#[test]
fn evidence_v2_p_44_3_1() {
    verified("en.iupac2013.p-44.3.1", "P-44.3.1");
    assert_eq!(
        select_p44_3_principal_chain(&[
            chain("tetraoxaheptadecane", vec![8, 8, 8, 8], 17),
            chain("pentaoxahexadecane", vec![8, 8, 8, 8, 8], 16),
        ])
        .unwrap()
        .name,
        "pentaoxahexadecane"
    );
    assert!(
        substitutive_component_order(SubstitutiveComponent::ParentHydride)
            < substitutive_component_order(SubstitutiveComponent::Unsaturation)
    );
}

#[test]
fn evidence_v2_p_44_3_3() {
    verified("en.iupac2013.p-44.3.3", "P-44.3.3");
    assert!(p44_3_acyclic_heteroatom_rank(8) < p44_3_acyclic_heteroatom_rank(16));
    assert_eq!(
        select_p44_3_principal_chain(&[
            chain("trioxa-thia", vec![8, 8, 8, 16], 13),
            chain("tetraoxa", vec![8, 8, 8, 8], 13),
        ])
        .unwrap()
        .name,
        "tetraoxa"
    );
    assert!(
        substitutive_component_order(SubstitutiveComponent::Unsaturation)
            < substitutive_component_order(SubstitutiveComponent::PrincipalSuffix)
    );
}

#[test]
fn evidence_v2_p_44_4_1_3() {
    verified("en.iupac2013.p-44.4.1.3", "P-44.4.1.3");
    assert_eq!(
        p44_4_1_common_criteria()[2],
        P444CommonCriterion::NonstandardBondingAtoms
    );
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::DetachablePrefix)).unwrap(),
        SubstitutiveComponent::DetachablePrefix
    );
}

#[test]
fn evidence_v2_p_44_4_1_4() {
    verified("en.iupac2013.p-44.4.1.4", "P-44.4.1.4");
    assert_eq!(
        p44_4_1_common_criteria()[3],
        P444CommonCriterion::LowestIndicatedHydrogenLocants
    );
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::NondetachablePrefix))
            .unwrap(),
        SubstitutiveComponent::NondetachablePrefix
    );
}

#[test]
fn evidence_v2_p_44_4_1_5() {
    verified("en.iupac2013.p-44.4.1.5", "P-44.4.1.5");
    assert_eq!(
        p44_4_1_common_criteria()[4],
        P444CommonCriterion::LowestSkeletalReplacementHeteroatomLocantsAsSet
    );
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::PrefixLocantSet)).unwrap(),
        SubstitutiveComponent::PrefixLocantSet
    );
}

#[test]
fn evidence_v2_p_44_4_1_6() {
    verified("en.iupac2013.p-44.4.1.6", "P-44.4.1.6");
    assert_eq!(
        p44_4_1_common_criteria()[5],
        P444CommonCriterion::LowestSkeletalReplacementHeteroatomLocantsByOrder
    );
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::PrefixMultiplicativeAffix))
            .unwrap(),
        SubstitutiveComponent::PrefixMultiplicativeAffix
    );
}

#[test]
fn evidence_v2_p_44_4_1_7() {
    verified("en.iupac2013.p-44.4.1.7", "P-44.4.1.7");
    assert_eq!(
        p44_4_1_common_criteria()[6],
        P444CommonCriterion::LowestFusionCarbonLocants
    );
    assert!(
        substitutive_component_order(SubstitutiveComponent::AlphabetizedPrefix)
            < substitutive_component_order(SubstitutiveComponent::CharacteristicPrefix)
    );
}

#[test]
fn evidence_v2_p_44_4_1_8() {
    verified("en.iupac2013.p-44.4.1.8", "P-44.4.1.8");
    assert_eq!(
        p44_4_1_common_criteria()[7],
        P444CommonCriterion::LowestSuffixLocants
    );
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::PrefixSeniority)).unwrap(),
        SubstitutiveComponent::PrefixSeniority
    );
}

#[test]
fn evidence_v2_p_44_4_1_9() {
    verified("en.iupac2013.p-44.4.1.9", "P-44.4.1.9");
    assert_eq!(
        p44_4_1_common_criteria()[8],
        P444CommonCriterion::LowestAttachmentLocants
    );
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::PrefixReplacement)).unwrap(),
        SubstitutiveComponent::PrefixReplacement
    );
}

#[test]
fn evidence_v2_p_44_4_1_10() {
    verified("en.iupac2013.p-44.4.1.10", "P-44.4.1.10");
    assert_eq!(
        p44_4_1_common_criteria()[9],
        P444CommonCriterion::LowestHydrogenationChangeLocants
    );
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::PrefixAddedHydrogen))
            .unwrap(),
        SubstitutiveComponent::PrefixAddedHydrogen
    );
}

#[test]
fn evidence_v2_p_44_4_1_11() {
    verified("en.iupac2013.p-44.4.1.11", "P-44.4.1.11");
    assert_eq!(
        p44_4_1_common_criteria()[10],
        P444CommonCriterion::IsotopicModification
    );
    assert_eq!(
        p44_4_1_11_isotope_criteria()[0],
        P44411IsotopeCriterion::GreaterModifiedAtomOrGroupCount
    );
    assert_eq!(
        p44_4_1_11_isotope_criteria()[5],
        P44411IsotopeCriterion::LowestHigherMassNumberNuclideLocants
    );
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::PrefixStereochemicalUnit))
            .unwrap(),
        SubstitutiveComponent::PrefixStereochemicalUnit
    );
}

#[test]
fn evidence_v2_p_44_4_1_12() {
    verified("en.iupac2013.p-44.4.1.12", "P-44.4.1.12");
    assert_eq!(
        p44_4_1_common_criteria()[11],
        P444CommonCriterion::StereogenicUnits
    );
    assert_eq!(
        p44_4_1_12_stereo_criteria()[0],
        P44412StereoCriterion::GreaterZDoubleBondCount
    );
    assert_eq!(
        p44_4_1_12_stereo_criteria()[4],
        P44412StereoCriterion::EzBeforeRsWhenBothPresent
    );
    let mut value = profile(SubstitutiveComponent::DetachablePrefix);
    value.prefixes.clear();
    assert!(classify_substitutive_profile(&value).is_err());
}

#[test]
fn evidence_v2_p_45_0() {
    verified("en.iupac2013.p-45.0", "P-45.0");
    assert!(
        substitutive_component_order(SubstitutiveComponent::PrefixLocantSet)
            < substitutive_component_order(SubstitutiveComponent::DetachablePrefix)
    );
}

#[test]
fn evidence_v2_p_45_1_1() {
    verified("en.iupac2013.p-45.1.1", "P-45.1.1");
    let mut value = profile(SubstitutiveComponent::PrefixLocantSet);
    value.locants = vec![0];
    assert!(classify_substitutive_profile(&value).is_err());
}

#[test]
fn p_44_4_common_cascade_is_executable_not_only_enumerated() {
    let mut more_multiple = common("more-multiple");
    more_multiple.multiple_bonds = 2;
    more_multiple.double_bonds = 1;
    more_multiple.suffix_locants = vec![a(4)];
    let mut lower_suffix = common("lower-suffix");
    lower_suffix.multiple_bonds = 1;
    lower_suffix.double_bonds = 1;
    lower_suffix.suffix_locants = vec![a(1)];

    // P-44.4.1.1 precedes P-44.4.1.8, so a lower suffix locant cannot
    // compensate for a parent containing fewer multiple bonds.
    assert_eq!(
        select_p44_4_common_parent(&[lower_suffix, more_multiple])
            .unwrap()
            .name,
        "more-multiple"
    );
}

#[test]
fn p_44_4_nonstandard_and_replacement_subcriteria_are_ordered() {
    let mut higher_bonding = common("lambda-five");
    higher_bonding.nonstandard_bonding_atoms = vec![P444NonstandardBondingAtom {
        locant: a(4),
        bonding_number: 5,
    }];
    higher_bonding.replacement_atoms = vec![P444ReplacementAtom {
        locant: a(3),
        atomic_number: 8,
    }];
    let mut lower_bonding = common("lambda-three");
    lower_bonding.nonstandard_bonding_atoms = vec![P444NonstandardBondingAtom {
        locant: a(1),
        bonding_number: 3,
    }];
    lower_bonding.replacement_atoms = vec![P444ReplacementAtom {
        locant: a(1),
        atomic_number: 8,
    }];
    assert_eq!(
        compare_p44_4_common_profiles(
            &higher_bonding,
            &lower_bonding,
            P444CommonCriterion::NonstandardBondingAtoms,
        ),
        std::cmp::Ordering::Less
    );

    let mut oxygen_low = common("oxygen-low");
    oxygen_low.replacement_atoms = vec![
        P444ReplacementAtom {
            locant: a(1),
            atomic_number: 8,
        },
        P444ReplacementAtom {
            locant: a(4),
            atomic_number: 16,
        },
    ];
    let mut sulfur_low = common("sulfur-low");
    sulfur_low.replacement_atoms = vec![
        P444ReplacementAtom {
            locant: a(4),
            atomic_number: 8,
        },
        P444ReplacementAtom {
            locant: a(1),
            atomic_number: 16,
        },
    ];
    assert_eq!(
        compare_p44_4_common_profiles(
            &oxygen_low,
            &sulfur_low,
            P444CommonCriterion::LowestSkeletalReplacementHeteroatomLocantsByOrder,
        ),
        std::cmp::Ordering::Less
    );
}

#[test]
fn p_44_4_replacement_order_keeps_halogen_atoms_before_oxygen() {
    let mut fluorine_low = common("fluorine-low");
    fluorine_low.replacement_atoms = vec![
        P444ReplacementAtom {
            locant: a(1),
            atomic_number: 9,
        },
        P444ReplacementAtom {
            locant: a(4),
            atomic_number: 8,
        },
    ];
    let mut oxygen_low = common("oxygen-low");
    oxygen_low.replacement_atoms = vec![
        P444ReplacementAtom {
            locant: a(4),
            atomic_number: 9,
        },
        P444ReplacementAtom {
            locant: a(1),
            atomic_number: 8,
        },
    ];
    assert_eq!(
        compare_p44_4_common_profiles(
            &fluorine_low,
            &oxygen_low,
            P444CommonCriterion::LowestSkeletalReplacementHeteroatomLocantsByOrder,
        ),
        std::cmp::Ordering::Less
    );
}

#[test]
fn p_44_4_isotope_comparison_counts_nuclides_before_locants() {
    let mut higher_z = common("higher-z");
    higher_z.isotopic_units = vec![P444IsotopicUnit {
        locant: a(5),
        atomic_number: 8,
        mass_number: 18,
        modified_group: None,
    }];
    let mut lower_locant = common("lower-locant");
    lower_locant.isotopic_units = vec![P444IsotopicUnit {
        locant: a(1),
        atomic_number: 6,
        mass_number: 14,
        modified_group: None,
    }];
    assert_eq!(
        compare_p44_4_common_profiles(
            &higher_z,
            &lower_locant,
            P444CommonCriterion::IsotopicModification,
        ),
        std::cmp::Ordering::Less
    );
}

#[test]
fn p_44_4_1_11_1_counts_one_modified_group_once() {
    let mut two_atoms = common("two-modified-parent-atoms");
    two_atoms.isotopic_units = vec![
        P444IsotopicUnit {
            locant: a(4),
            atomic_number: 1,
            mass_number: 2,
            modified_group: None,
        },
        P444IsotopicUnit {
            locant: a(5),
            atomic_number: 1,
            mass_number: 2,
            modified_group: None,
        },
    ];
    let mut one_group = common("one-multiply-labelled-group");
    one_group.isotopic_units = vec![
        P444IsotopicUnit {
            locant: a(1),
            atomic_number: 8,
            mass_number: 18,
            modified_group: Some(1),
        },
        P444IsotopicUnit {
            locant: a(1),
            atomic_number: 6,
            mass_number: 14,
            modified_group: Some(1),
        },
    ];
    assert_eq!(
        compare_p44_4_common_profiles(
            &two_atoms,
            &one_group,
            P444CommonCriterion::IsotopicModification,
        ),
        std::cmp::Ordering::Less
    );
}

#[test]
fn p_44_4_stereo_comparison_prefers_z_before_lower_r_locants() {
    let mut z = common("z-parent");
    z.stereogenic_units = vec![
        P444StereogenicUnit {
            locant: a(6),
            descriptor: P444StereoDescriptor::Z,
        },
        P444StereogenicUnit {
            locant: a(2),
            descriptor: P444StereoDescriptor::S,
        },
    ];
    let mut r = common("r-parent");
    r.stereogenic_units = vec![
        P444StereogenicUnit {
            locant: a(6),
            descriptor: P444StereoDescriptor::E,
        },
        P444StereogenicUnit {
            locant: a(1),
            descriptor: P444StereoDescriptor::R,
        },
    ];
    assert_eq!(
        compare_p44_4_common_profiles(&z, &r, P444CommonCriterion::StereogenicUnits,),
        std::cmp::Ordering::Less
    );
}

#[test]
fn p_44_4_cis_trans_uses_the_same_priority_as_z_e() {
    let mut cis = common("cis-parent");
    cis.stereogenic_units = vec![P444StereogenicUnit {
        locant: a(3),
        descriptor: P444StereoDescriptor::Cis,
    }];
    let mut trans = common("trans-parent");
    trans.stereogenic_units = vec![P444StereogenicUnit {
        locant: a(2),
        descriptor: P444StereoDescriptor::Trans,
    }];
    assert_eq!(
        compare_p44_4_common_profiles(&cis, &trans, P444CommonCriterion::StereogenicUnits,),
        std::cmp::Ordering::Less
    );
}

#[test]
fn p_44_4_nonstandard_bonding_uses_locants_after_bonding_number_counts() {
    let mut lower = common("lower");
    lower.nonstandard_bonding_atoms = vec![P444NonstandardBondingAtom {
        locant: a(2),
        bonding_number: 5,
    }];
    let mut higher = common("higher");
    higher.nonstandard_bonding_atoms = vec![P444NonstandardBondingAtom {
        locant: a(4),
        bonding_number: 5,
    }];
    assert_eq!(
        compare_p44_4_common_profiles(
            &lower,
            &higher,
            P444CommonCriterion::NonstandardBondingAtoms,
        ),
        std::cmp::Ordering::Less
    );
}

#[test]
fn p_44_4_nonstandard_bonding_maximizes_atoms_before_lambda_value() {
    let mut one_lambda_six = common("one-lambda-six");
    one_lambda_six.nonstandard_bonding_atoms = vec![P444NonstandardBondingAtom {
        locant: a(1),
        bonding_number: 6,
    }];
    let mut two_lambda_four = common("two-lambda-four");
    two_lambda_four.nonstandard_bonding_atoms = vec![
        P444NonstandardBondingAtom {
            locant: a(1),
            bonding_number: 4,
        },
        P444NonstandardBondingAtom {
            locant: a(3),
            bonding_number: 4,
        },
    ];
    assert_eq!(
        compare_p44_4_common_profiles(
            &two_lambda_four,
            &one_lambda_six,
            P444CommonCriterion::NonstandardBondingAtoms,
        ),
        std::cmp::Ordering::Less
    );
}

#[test]
fn p_44_4_hydrogenation_locants_compare_all_endings_then_enes() {
    let mut left = common("left");
    left.hydrogenation_change_locants = vec![a(1), a(3), a(5)];
    left.ene_locants = vec![a(1), a(3)];
    let mut right = common("right");
    right.hydrogenation_change_locants = vec![a(1), a(3), a(5)];
    right.ene_locants = vec![a(1), a(5)];
    assert_eq!(
        compare_p44_4_common_profiles(
            &left,
            &right,
            P444CommonCriterion::LowestHydrogenationChangeLocants,
        ),
        std::cmp::Ordering::Less
    );
}

#[test]
fn p_44_4_accepts_fused_and_compound_locants_from_the_source_examples() {
    let mut fusion_2a = common("fusion-2a");
    fusion_2a.fusion_carbon_locants = vec![Locant::Fused {
        number: 2,
        primes: 0,
        letter: 'a',
    }];
    let mut fusion_3a = common("fusion-3a");
    fusion_3a.fusion_carbon_locants = vec![Locant::Fused {
        number: 3,
        primes: 0,
        letter: 'a',
    }];
    assert_eq!(
        compare_p44_4_common_profiles(
            &fusion_2a,
            &fusion_3a,
            P444CommonCriterion::LowestFusionCarbonLocants,
        ),
        std::cmp::Ordering::Less
    );

    let mut attachment_13 = common("attachment-1-3");
    attachment_13.attachment_locants = vec![Locant::Compound { outer: 1, inner: 3 }];
    let mut attachment_14 = common("attachment-1-4");
    attachment_14.attachment_locants = vec![Locant::Compound { outer: 1, inner: 4 }];
    assert_eq!(
        compare_p44_4_common_profiles(
            &attachment_13,
            &attachment_14,
            P444CommonCriterion::LowestAttachmentLocants,
        ),
        std::cmp::Ordering::Less
    );
}

#[test]
fn p_44_4_rs_comparison_applies_like_then_r_before_s() {
    let mut rr = common("rr");
    rr.stereogenic_units = vec![
        P444StereogenicUnit {
            locant: a(5),
            descriptor: P444StereoDescriptor::R,
        },
        P444StereogenicUnit {
            locant: a(7),
            descriptor: P444StereoDescriptor::R,
        },
    ];
    let mut rs = common("rs");
    rs.stereogenic_units = vec![
        P444StereogenicUnit {
            locant: a(5),
            descriptor: P444StereoDescriptor::R,
        },
        P444StereogenicUnit {
            locant: a(7),
            descriptor: P444StereoDescriptor::S,
        },
    ];
    let mut ss = common("ss");
    ss.stereogenic_units = vec![
        P444StereogenicUnit {
            locant: a(5),
            descriptor: P444StereoDescriptor::S,
        },
        P444StereogenicUnit {
            locant: a(7),
            descriptor: P444StereoDescriptor::S,
        },
    ];
    assert_eq!(
        compare_p44_4_common_profiles(&rr, &rs, P444CommonCriterion::StereogenicUnits),
        std::cmp::Ordering::Less
    );
    assert_eq!(
        compare_p44_4_common_profiles(&rr, &ss, P444CommonCriterion::StereogenicUnits),
        std::cmp::Ordering::Less
    );
}

#[test]
fn p_44_4_cip_order_is_like_then_lowercase_then_uppercase() {
    let mut lower_r = common("lower-r");
    lower_r.stereogenic_units = vec![P444StereogenicUnit {
        locant: a(2),
        descriptor: P444StereoDescriptor::LowerR,
    }];
    let mut lower_s = lower_r.clone();
    lower_s.name = "lower-s".into();
    lower_s.stereogenic_units[0].descriptor = P444StereoDescriptor::LowerS;
    assert_eq!(
        compare_p44_4_common_profiles(&lower_r, &lower_s, P444CommonCriterion::StereogenicUnits,),
        std::cmp::Ordering::Less
    );

    let mut like = common("like");
    like.stereogenic_units = vec![
        P444StereogenicUnit {
            locant: a(2),
            descriptor: P444StereoDescriptor::S,
        },
        P444StereogenicUnit {
            locant: a(4),
            descriptor: P444StereoDescriptor::S,
        },
    ];
    like.cip_like_sequence = vec![true];
    let mut unlike = like.clone();
    unlike.name = "unlike".into();
    unlike.stereogenic_units[1].descriptor = P444StereoDescriptor::R;
    unlike.cip_like_sequence = vec![false];
    assert_eq!(
        compare_p44_4_common_profiles(&like, &unlike, P444CommonCriterion::StereogenicUnits,),
        std::cmp::Ordering::Less
    );
}

#[test]
fn p_44_2_2_executes_every_ring_system_family() {
    let benzene = P4421RingSeniorityProfile {
        name: "benzene".into(),
        heteroatoms: Vec::new(),
        ring_count: 1,
        skeletal_atoms: 6,
    };
    let mut spiro_one = P4422SpecificProfile::empty("one-spiro", P4422RingSystemKind::Spiro);
    spiro_one.spiro_fusions = 1;
    spiro_one.general_ring_profile = Some(P4421RingSeniorityProfile {
        name: "one-spiro".into(),
        heteroatoms: Vec::new(),
        ring_count: 3,
        skeletal_atoms: 12,
    });
    let mut spiro_two = P4422SpecificProfile::empty("two-spiro", P4422RingSystemKind::Spiro);
    spiro_two.spiro_fusions = 2;
    spiro_two.general_ring_profile = Some(P4421RingSeniorityProfile {
        name: "two-spiro".into(),
        ..spiro_one.general_ring_profile.clone().unwrap()
    });
    assert_eq!(
        select_p44_2_2_senior_ring_system(&[spiro_one, spiro_two])
            .unwrap()
            .name,
        "two-spiro"
    );

    let mut cyclic_later =
        P4422SpecificProfile::empty("later-cyclic-phane", P4422RingSystemKind::CyclicPhane);
    cyclic_later.cyclic_phane_skeleton = Some(P4422CyclicPhaneSkeletonKind::Monocyclic);
    cyclic_later.amplificant_profiles = vec![benzene.clone()];
    let mut cyclic_earlier =
        P4422SpecificProfile::empty("earlier-cyclic-phane", P4422RingSystemKind::CyclicPhane);
    cyclic_earlier.cyclic_phane_skeleton = Some(P4422CyclicPhaneSkeletonKind::Spiro);
    cyclic_earlier.amplificant_profiles = vec![benzene.clone()];
    assert_eq!(
        select_p44_2_2_senior_ring_system(&[cyclic_later, cyclic_earlier])
            .unwrap()
            .name,
        "earlier-cyclic-phane"
    );

    let mut fused_small = P4422SpecificProfile::empty("small-fused", P4422RingSystemKind::Fused);
    fused_small.general_ring_profile = Some(P4421RingSeniorityProfile {
        name: "small-fused".into(),
        heteroatoms: Vec::new(),
        ring_count: 2,
        skeletal_atoms: 10,
    });
    fused_small.decreasing_individual_ring_sizes = vec![6, 5];
    fused_small.fused_components_by_seniority = vec!["quinoline".into()];
    let mut fused_large = P4422SpecificProfile::empty("large-fused", P4422RingSystemKind::Fused);
    fused_large.general_ring_profile = Some(P4421RingSeniorityProfile {
        name: "large-fused".into(),
        ..fused_small.general_ring_profile.clone().unwrap()
    });
    fused_large.decreasing_individual_ring_sizes = vec![7, 5];
    fused_large.fused_components_by_seniority = vec!["quinoline".into()];
    assert_eq!(
        select_p44_2_2_senior_ring_system(&[fused_small, fused_large])
            .unwrap()
            .name,
        "large-fused"
    );

    let mut bridged_more_hetero =
        P4422SpecificProfile::empty("more-hetero-bridged", P4422RingSystemKind::BridgedFused);
    bridged_more_hetero.rings_before_bridging = 3;
    bridged_more_hetero.ring_atoms_before_bridging = 12;
    bridged_more_hetero.heteroatoms_before_bridging = 2;
    bridged_more_hetero.general_ring_profile = Some(P4421RingSeniorityProfile {
        name: "more-hetero-bridged".into(),
        heteroatoms: vec![8, 8],
        ring_count: 4,
        skeletal_atoms: 14,
    });
    let mut unbridged = P4422SpecificProfile::empty("unbridged-fused", P4422RingSystemKind::Fused);
    unbridged.general_ring_profile = Some(P4421RingSeniorityProfile {
        name: "unbridged-fused".into(),
        heteroatoms: Vec::new(),
        ring_count: 3,
        skeletal_atoms: 12,
    });
    unbridged.decreasing_individual_ring_sizes = vec![6, 6];
    unbridged.fused_components_by_seniority = vec!["naphthalene".into()];
    bridged_more_hetero.fused_system_before_bridging = Some(Box::new(unbridged));
    let mut bridged_fewer_hetero = bridged_more_hetero.clone();
    bridged_fewer_hetero.name = "fewer-hetero-bridged".into();
    bridged_fewer_hetero
        .general_ring_profile
        .as_mut()
        .unwrap()
        .name = "fewer-hetero-bridged".into();
    bridged_fewer_hetero.heteroatoms_before_bridging = 1;
    assert_eq!(
        select_p44_2_2_senior_ring_system(&[bridged_more_hetero, bridged_fewer_hetero])
            .unwrap()
            .name,
        "fewer-hetero-bridged"
    );

    let mut von_high =
        P4422SpecificProfile::empty("von-high", P4422RingSystemKind::BridgedNonfusedVonBaeyer);
    von_high.general_ring_profile = Some(P4421RingSeniorityProfile {
        name: "von-high".into(),
        heteroatoms: Vec::new(),
        ring_count: 3,
        skeletal_atoms: 9,
    });
    von_high.von_baeyer_descriptor_set = vec![3, 2, 1];
    let mut von_low =
        P4422SpecificProfile::empty("von-low", P4422RingSystemKind::BridgedNonfusedVonBaeyer);
    von_low.general_ring_profile = Some(P4421RingSeniorityProfile {
        name: "von-low".into(),
        ..von_high.general_ring_profile.clone().unwrap()
    });
    von_low.von_baeyer_descriptor_set = vec![2, 2, 1];
    assert_eq!(
        select_p44_2_2_senior_ring_system(&[von_high, von_low])
            .unwrap()
            .name,
        "von-low"
    );

    let mut linear_fewer =
        P4422SpecificProfile::empty("linear-fewer", P4422RingSystemKind::LinearPhane);
    linear_fewer.amplificant_profiles = vec![P4421RingSeniorityProfile {
        name: "benzene".into(),
        heteroatoms: Vec::new(),
        ring_count: 1,
        skeletal_atoms: 6,
    }];
    linear_fewer.skeletal_nodes = 10;
    let mut linear_more = linear_fewer.clone();
    linear_more.name = "linear-more".into();
    linear_more.skeletal_nodes = 12;
    assert_eq!(
        select_p44_2_2_senior_ring_system(&[linear_fewer, linear_more])
            .unwrap()
            .name,
        "linear-more"
    );

    let mut carbon_assembly =
        P4422SpecificProfile::empty("carbon-assembly", P4422RingSystemKind::RingAssembly);
    carbon_assembly.general_ring_profile = Some(P4421RingSeniorityProfile {
        name: "carbon-assembly".into(),
        heteroatoms: Vec::new(),
        ring_count: 2,
        skeletal_atoms: 12,
    });
    carbon_assembly.ring_assembly_components = (1..=2)
        .map(|index| P4421RingSeniorityProfile {
            name: format!("benzene-{index}"),
            heteroatoms: Vec::new(),
            ring_count: 1,
            skeletal_atoms: 6,
        })
        .collect();
    let mut hetero_assembly =
        P4422SpecificProfile::empty("hetero-assembly", P4422RingSystemKind::RingAssembly);
    hetero_assembly.general_ring_profile = Some(P4421RingSeniorityProfile {
        name: "hetero-assembly".into(),
        heteroatoms: vec![7, 7],
        ring_count: 2,
        skeletal_atoms: 12,
    });
    hetero_assembly.ring_assembly_components = (1..=2)
        .map(|index| P4421RingSeniorityProfile {
            name: format!("pyridine-{index}"),
            heteroatoms: vec![7],
            ring_count: 1,
            skeletal_atoms: 6,
        })
        .collect();
    assert_eq!(
        select_p44_2_2_senior_ring_system(&[carbon_assembly, hetero_assembly])
            .unwrap()
            .name,
        "hetero-assembly"
    );
}

fn composite(primary: usize, letter: Option<char>) -> P4422CompositeLocant {
    P4422CompositeLocant {
        primary,
        letter,
        primes: 0,
        secondary: None,
    }
}

#[test]
fn p_44_2_2_2_7_compares_ring_assembly_properties_per_component() {
    let mut biquinoline =
        P4422SpecificProfile::empty("2,2'-biquinoline", P4422RingSystemKind::RingAssembly);
    biquinoline.general_ring_profile = Some(P4421RingSeniorityProfile {
        name: "biquinoline-total".into(),
        heteroatoms: vec![7, 7],
        ring_count: 4,
        skeletal_atoms: 20,
    });
    biquinoline.ring_assembly_components = (1..=2)
        .map(|index| P4421RingSeniorityProfile {
            name: format!("quinoline-{index}"),
            heteroatoms: vec![7],
            ring_count: 2,
            skeletal_atoms: 10,
        })
        .collect();

    let mut terpyridine =
        P4422SpecificProfile::empty("terpyridine", P4422RingSystemKind::RingAssembly);
    terpyridine.general_ring_profile = Some(P4421RingSeniorityProfile {
        name: "terpyridine-total".into(),
        heteroatoms: vec![7, 7, 7],
        ring_count: 3,
        skeletal_atoms: 18,
    });
    terpyridine.ring_assembly_components = (1..=3)
        .map(|index| P4421RingSeniorityProfile {
            name: format!("pyridine-{index}"),
            heteroatoms: vec![7],
            ring_count: 1,
            skeletal_atoms: 6,
        })
        .collect();

    // P-44.2.2.2.7.4: two rings in each quinoline component outrank one
    // ring in each pyridine component; the number of assembly components
    // itself is not the quantity compared.
    assert_eq!(
        compare_p44_2_2_specific_profiles(
            &biquinoline,
            &terpyridine,
            P4422SpecificCriterion::RingAssemblyGreaterRings,
        )
        .unwrap(),
        std::cmp::Ordering::Less
    );
}

#[test]
fn p_44_2_2_spiro_subcriteria_are_applied_only_in_their_source_domains() {
    let mut left = P4422SpecificProfile::empty("left", P4422RingSystemKind::Spiro);
    let mut right = P4422SpecificProfile::empty("right", P4422RingSystemKind::Spiro);
    left.saturated_monocyclic_components_only = true;
    right.saturated_monocyclic_components_only = true;
    left.spiro_atom_locants_as_set = vec![composite(4, None), composite(6, None)];
    right.spiro_atom_locants_as_set = vec![composite(4, None), composite(7, None)];
    assert_eq!(
        compare_p44_2_2_specific_profiles(
            &left,
            &right,
            P4422SpecificCriterion::LowerSpiroAtomLocantsForSaturatedComponents,
        )
        .unwrap(),
        std::cmp::Ordering::Less
    );

    left.saturated_monocyclic_components_only = false;
    right.saturated_monocyclic_components_only = false;
    assert_eq!(
        compare_p44_2_2_specific_profiles(
            &left,
            &right,
            P4422SpecificCriterion::LowerSpiroAtomLocantsForSaturatedComponents,
        )
        .unwrap(),
        std::cmp::Ordering::Equal
    );
}

#[test]
fn p_44_2_2_2_1_3_compares_actual_discrete_spiro_components() {
    let component = |name: &str,
                     kind: P4422RingSystemKind,
                     heteroatoms: Vec<u8>,
                     ring_count: usize,
                     skeletal_atoms: usize| {
        let mut profile = P4422SpecificProfile::empty(name, kind);
        profile.general_ring_profile = Some(P4421RingSeniorityProfile {
            name: name.into(),
            heteroatoms,
            ring_count,
            skeletal_atoms,
        });
        profile.common_parent_profile = Some(common(name));
        if kind == P4422RingSystemKind::Fused {
            profile.decreasing_individual_ring_sizes = if skeletal_atoms == 9 {
                vec![6, 5]
            } else {
                vec![6, 6]
            };
            profile.fused_components_by_seniority = vec![name.into()];
        }
        profile
    };
    let isoquinoline = component("isoquinoline", P4422RingSystemKind::Fused, vec![7], 2, 10);
    let cyclopentane = component(
        "cyclopentane",
        P4422RingSystemKind::Monocycle,
        Vec::new(),
        1,
        5,
    );
    let piperidine = component("piperidine", P4422RingSystemKind::Monocycle, vec![7], 1, 6);
    let indene = component("indene", P4422RingSystemKind::Fused, Vec::new(), 2, 9);

    let mut printed_senior = P4422SpecificProfile::empty(
        "spiro[cyclopentane-1,1'-isoquinoline]",
        P4422RingSystemKind::Spiro,
    );
    printed_senior.spiro_fusions = 1;
    printed_senior.general_ring_profile = Some(P4421RingSeniorityProfile {
        name: "spiro[cyclopentane-1,1'-isoquinoline]".into(),
        heteroatoms: vec![7],
        ring_count: 3,
        skeletal_atoms: 14,
    });
    printed_senior.discrete_components_only = true;
    printed_senior.discrete_components_by_seniority =
        vec![isoquinoline.clone(), cyclopentane.clone()];
    printed_senior.discrete_components_in_citation_order = vec![cyclopentane, isoquinoline];

    let mut printed_junior =
        P4422SpecificProfile::empty("spiro[indene-1,4'-piperidine]", P4422RingSystemKind::Spiro);
    printed_junior.spiro_fusions = 1;
    printed_junior.general_ring_profile = Some(P4421RingSeniorityProfile {
        name: "spiro[indene-1,4'-piperidine]".into(),
        heteroatoms: vec![7],
        ring_count: 3,
        skeletal_atoms: 14,
    });
    printed_junior.discrete_components_only = true;
    printed_junior.discrete_components_by_seniority = vec![piperidine.clone(), indene.clone()];
    printed_junior.discrete_components_in_citation_order = vec![indene, piperidine];

    assert_eq!(
        select_p44_2_2_senior_ring_system(&[printed_senior, printed_junior])
            .unwrap()
            .name,
        "spiro[cyclopentane-1,1'-isoquinoline]"
    );

    let mut diene_ring = component("diene-ring", P4422RingSystemKind::Monocycle, vec![7], 1, 6);
    diene_ring
        .common_parent_profile
        .as_mut()
        .unwrap()
        .multiple_bonds = 2;
    diene_ring
        .common_parent_profile
        .as_mut()
        .unwrap()
        .double_bonds = 2;
    let mut ene_ring = component("ene-ring", P4422RingSystemKind::Monocycle, vec![7], 1, 6);
    ene_ring
        .common_parent_profile
        .as_mut()
        .unwrap()
        .multiple_bonds = 1;
    ene_ring
        .common_parent_profile
        .as_mut()
        .unwrap()
        .double_bonds = 1;
    let carbon_ring = component(
        "carbon-ring",
        P4422RingSystemKind::Monocycle,
        Vec::new(),
        1,
        5,
    );
    let mut more_unsaturated =
        P4422SpecificProfile::empty("more-unsaturated", P4422RingSystemKind::Spiro);
    more_unsaturated.spiro_fusions = 1;
    more_unsaturated.general_ring_profile = Some(P4421RingSeniorityProfile {
        name: "more-unsaturated".into(),
        heteroatoms: vec![7],
        ring_count: 2,
        skeletal_atoms: 10,
    });
    more_unsaturated.discrete_components_only = true;
    more_unsaturated.discrete_components_by_seniority =
        vec![diene_ring.clone(), carbon_ring.clone()];
    more_unsaturated.discrete_components_in_citation_order = vec![carbon_ring.clone(), diene_ring];
    let mut less_unsaturated =
        P4422SpecificProfile::empty("less-unsaturated", P4422RingSystemKind::Spiro);
    less_unsaturated.spiro_fusions = 1;
    less_unsaturated.general_ring_profile = Some(P4421RingSeniorityProfile {
        name: "less-unsaturated".into(),
        heteroatoms: vec![7],
        ring_count: 2,
        skeletal_atoms: 10,
    });
    less_unsaturated.discrete_components_only = true;
    less_unsaturated.discrete_components_by_seniority = vec![ene_ring.clone(), carbon_ring.clone()];
    less_unsaturated.discrete_components_in_citation_order = vec![carbon_ring, ene_ring];
    assert_eq!(
        select_p44_2_2_senior_ring_system(&[less_unsaturated, more_unsaturated])
            .unwrap()
            .name,
        "more-unsaturated"
    );
}

#[test]
fn p_44_2_2_preserves_set_and_citation_order_distinctions() {
    let mut fused_left = P4422SpecificProfile::empty("fused-left", P4422RingSystemKind::Fused);
    let mut fused_right = P4422SpecificProfile::empty("fused-right", P4422RingSystemKind::Fused);
    fused_left.fusion_descriptor_letters = vec!['c', 'a'];
    fused_right.fusion_descriptor_letters = vec!['b', 'c'];
    assert_eq!(
        compare_p44_2_2_specific_profiles(
            &fused_left,
            &fused_right,
            P4422SpecificCriterion::LowerFusionDescriptorLetters,
        )
        .unwrap(),
        std::cmp::Ordering::Less
    );

    let mut von_left =
        P4422SpecificProfile::empty("von-left", P4422RingSystemKind::BridgedNonfusedVonBaeyer);
    let mut von_right =
        P4422SpecificProfile::empty("von-right", P4422RingSystemKind::BridgedNonfusedVonBaeyer);
    von_left.von_baeyer_descriptor_set = vec![2, 4, 1];
    von_right.von_baeyer_descriptor_set = vec![3, 1, 1];
    assert_eq!(
        compare_p44_2_2_specific_profiles(
            &von_left,
            &von_right,
            P4422SpecificCriterion::LowerVonBaeyerDescriptorSet,
        )
        .unwrap(),
        std::cmp::Ordering::Less
    );
}

#[test]
fn p_44_2_2_derives_amplificant_seniority_from_p_44_2_1_properties() {
    let pyridine = P4421RingSeniorityProfile {
        name: "pyridine".into(),
        heteroatoms: vec![7],
        ring_count: 1,
        skeletal_atoms: 6,
    };
    let pyrazine = P4421RingSeniorityProfile {
        name: "pyrazine".into(),
        heteroatoms: vec![7, 7],
        ring_count: 1,
        skeletal_atoms: 6,
    };
    let mut less =
        P4422SpecificProfile::empty("dipyridina-linear-phane", P4422RingSystemKind::LinearPhane);
    less.amplificant_profiles = vec![pyridine.clone(), pyridine.clone()];
    let mut senior =
        P4422SpecificProfile::empty("pyrazina-linear-phane", P4422RingSystemKind::LinearPhane);
    senior.amplificant_profiles = vec![pyrazine];
    assert_eq!(
        compare_p44_2_2_specific_profiles(
            &senior,
            &less,
            P4422SpecificCriterion::SeniorAmplificant,
        )
        .unwrap(),
        std::cmp::Ordering::Less
    );

    let mut more =
        P4422SpecificProfile::empty("dipyridina-linear-phane", P4422RingSystemKind::LinearPhane);
    more.amplificant_profiles = vec![pyridine.clone(), pyridine.clone()];
    let mut fewer =
        P4422SpecificProfile::empty("pyridina-linear-phane", P4422RingSystemKind::LinearPhane);
    fewer.amplificant_profiles = vec![pyridine];
    assert_eq!(
        compare_p44_2_2_specific_profiles(
            &more,
            &fewer,
            P4422SpecificCriterion::MostAmplificantsBySeniority,
        )
        .unwrap(),
        std::cmp::Ordering::Less
    );
}

#[test]
fn p_44_2_2_selects_between_unlike_polycyclic_system_types() {
    let general = P4421RingSeniorityProfile {
        name: "same-general-profile".into(),
        heteroatoms: Vec::new(),
        ring_count: 2,
        skeletal_atoms: 10,
    };
    let mut spiro = P4422SpecificProfile::empty("spiro", P4422RingSystemKind::Spiro);
    spiro.general_ring_profile = Some(general.clone());
    spiro.spiro_fusions = 1;
    let mut fused = P4422SpecificProfile::empty("fused", P4422RingSystemKind::Fused);
    fused.general_ring_profile = Some(general.clone());
    fused.decreasing_individual_ring_sizes = vec![6, 6];
    fused.fused_components_by_seniority = vec!["naphthalene".into()];
    let mut bridged =
        P4422SpecificProfile::empty("bridged", P4422RingSystemKind::BridgedNonfusedVonBaeyer);
    bridged.general_ring_profile = Some(general);
    bridged.von_baeyer_descriptor_set = vec![4, 2, 2];

    let candidates = [bridged, fused, spiro];
    assert_eq!(
        select_p44_2_2_senior_ring_system(&candidates).unwrap().name,
        "spiro"
    );
}

#[test]
fn p_44_2_1_precedes_same_kind_p_44_2_2_specific_criteria() {
    let mut heterofused = P4422SpecificProfile::empty("heterofused", P4422RingSystemKind::Fused);
    heterofused.general_ring_profile = Some(P4421RingSeniorityProfile {
        name: "heterofused".into(),
        heteroatoms: vec![7],
        ring_count: 2,
        skeletal_atoms: 10,
    });
    heterofused.decreasing_individual_ring_sizes = vec![6, 5];
    heterofused.fused_components_by_seniority = vec!["quinoline".into()];

    let mut carbofused = P4422SpecificProfile::empty("carbofused", P4422RingSystemKind::Fused);
    carbofused.general_ring_profile = Some(P4421RingSeniorityProfile {
        name: "carbofused".into(),
        heteroatoms: Vec::new(),
        ring_count: 2,
        skeletal_atoms: 10,
    });
    // If the implementation incorrectly starts at P-44.2.2.2.3, this
    // larger individual ring would win. P-44.2.1.2 has already selected
    // the heterocyclic fused system before that criterion is reached.
    carbofused.decreasing_individual_ring_sizes = vec![7, 5];
    carbofused.fused_components_by_seniority = vec!["naphthalene".into()];

    assert_eq!(
        select_p44_2_2_senior_ring_system(&[carbofused, heterofused])
            .unwrap()
            .name,
        "heterofused"
    );
}

#[test]
fn p_41_and_all_p_44_layers_execute_as_one_parent_selection() {
    let ring = |name: &str, class_rank: u8, atoms: Vec<u8>, heteroatoms: Vec<u8>| {
        let mut specific = P4422SpecificProfile::empty(name, P4422RingSystemKind::Monocycle);
        specific.general_ring_profile = Some(P4421RingSeniorityProfile {
            name: name.into(),
            heteroatoms,
            ring_count: 1,
            skeletal_atoms: 6,
        });
        P44CompleteParentProfile {
            name: name.into(),
            seniority_class_rank: class_rank,
            within_class: P41WithinClassSeniority::NoAdditionalOrder,
            senior_class_occurrences: 1,
            parent_skeletal_atoms: atoms,
            kind: P44CompleteParentKind::RingOrRingSystem(specific),
            common: common(name),
        }
    };
    let chain = |name: &str, class_rank: u8, atoms: Vec<u8>, skeletal_atoms: usize| {
        P44CompleteParentProfile {
            name: name.into(),
            seniority_class_rank: class_rank,
            within_class: P41WithinClassSeniority::NoAdditionalOrder,
            senior_class_occurrences: 1,
            parent_skeletal_atoms: atoms,
            kind: P44CompleteParentKind::AcyclicChain(P443PrincipalChainProfile {
                name: name.into(),
                heteroatoms: Vec::new(),
                skeletal_atoms,
            }),
            common: common(name),
        }
    };

    // P-44.1.2.2: within carbon class 40, a ring remains senior to a
    // longer chain.
    let cyclohexane = ring("cyclohexane", 40, vec![6], Vec::new());
    let octane = chain("octane", 40, vec![6], 8);
    assert_eq!(
        select_p44_complete_parent(&[octane, cyclohexane])
            .unwrap()
            .name,
        "cyclohexane"
    );

    // P-41/P-44.1.2: a senior class is decided before ring-over-chain, so
    // a phosphorus-chain parent outranks an oxygen-ring parent.
    let phosphane = chain("phosphane-chain", 22, vec![15], 3);
    let oxane = ring("oxane", 35, vec![8, 6], vec![8]);
    assert_eq!(
        select_p44_complete_parent(&[oxane, phosphane])
            .unwrap()
            .name,
        "phosphane-chain"
    );

    // When P-44.3 leaves two equal chains, the total selector continues
    // through P-44.4 rather than silently returning an arbitrary spelling.
    let saturated = chain("saturated", 40, vec![6], 6);
    let mut unsaturated = chain("unsaturated", 40, vec![6], 6);
    unsaturated.common.multiple_bonds = 1;
    unsaturated.common.double_bonds = 1;
    assert_eq!(
        select_p44_complete_parent(&[saturated, unsaturated])
            .unwrap()
            .name,
        "unsaturated"
    );

    let halogen_parent = |name: &str, atomic_number: u8| P44CompleteParentProfile {
        name: name.into(),
        seniority_class_rank: 39,
        within_class: P41WithinClassSeniority::Halogen { atomic_number },
        senior_class_occurrences: 1,
        parent_skeletal_atoms: vec![atomic_number],
        kind: P44CompleteParentKind::AcyclicChain(P443PrincipalChainProfile {
            name: name.into(),
            heteroatoms: Vec::new(),
            skeletal_atoms: 1,
        }),
        common: common(name),
    };
    assert_eq!(
        select_p44_complete_parent(&[
            halogen_parent("lambda-chlorane", 17),
            halogen_parent("lambda-fluorane", 9),
        ])
        .unwrap()
        .name,
        "lambda-fluorane"
    );

    let replacement_chain = |name: &str, atoms: Vec<u8>| P44CompleteParentProfile {
        name: name.into(),
        seniority_class_rank: 40,
        within_class: P41WithinClassSeniority::NoAdditionalOrder,
        senior_class_occurrences: 1,
        parent_skeletal_atoms: {
            let mut skeletal = vec![6; 6 - atoms.len()];
            skeletal.extend(&atoms);
            skeletal
        },
        kind: P44CompleteParentKind::AcyclicChain(P443PrincipalChainProfile {
            name: name.into(),
            heteroatoms: atoms,
            skeletal_atoms: 6,
        }),
        common: common(name),
    };
    // P-44.1.2 expressly excludes skeletal-replacement chain selection.
    // P-44.3.1 therefore lets two S atoms outrank one O atom.
    assert_eq!(
        select_p44_complete_parent(&[
            replacement_chain("one-oxa-chain", vec![8]),
            replacement_chain("two-thia-chain", vec![16, 16]),
        ])
        .unwrap()
        .name,
        "two-thia-chain"
    );
}

#[test]
fn p_42_and_p_43_suborders_execute_inside_the_complete_p_44_entry() {
    let acid = |name: &str, family: &str| P42OxoAcidSeniorityProfile {
        name: name.into(),
        class: P42AcidSeniorityClass::SuffixAcid7a,
        family: Some(family.into()),
        central_atomic_number: 6,
        central_atom_count: 1,
        homopolyacid_or_isopolyacid: false,
        maximum_contiguous_central_atoms: 1,
        acidic_hydroxy_groups: 1,
        central_atom_oxidation_number: 3,
    };
    let suffix = |name: &str, family: &str| P43ReplacementSeniorityProfile {
        name: name.into(),
        suffix_family: family.into(),
        acid_replacement_analogue: None,
        oxygen: 1,
        sulfur: 0,
        selenium: 0,
        tellurium: 0,
        imido: usize::from(family == "carboximidic acids"),
        hydrazono: 0,
        peroxy_group_atoms_by_element: [0; 4],
        acidic_hydroxy_site_atoms: vec![8],
    };
    let candidate = |name: &str, acid_family: &str, suffix_name: &str, suffix_family: &str| {
        P44CompleteParentProfile {
            name: name.into(),
            seniority_class_rank: 7,
            within_class: P41WithinClassSeniority::Acid(P41CompleteAcidSeniority {
                acid: acid(name, acid_family),
                suffix: Some(suffix(suffix_name, suffix_family)),
            }),
            senior_class_occurrences: 1,
            parent_skeletal_atoms: vec![6],
            kind: P44CompleteParentKind::AcyclicChain(P443PrincipalChainProfile {
                name: name.into(),
                heteroatoms: Vec::new(),
                skeletal_atoms: 3,
            }),
            common: common(name),
        }
    };

    // P-43 Table 4.4 places carboximidic acids before sulfonic acids.
    // A total P-44 entry that retained only class rank 7 would miss this
    // decision and fall through to unrelated structural criteria.
    let carboximidic = candidate(
        "carboximidic-parent",
        "carboxylic and oic acids",
        "carboximidic suffix",
        "carboximidic acids",
    );
    let sulfonic = candidate(
        "sulfonic-parent",
        "sulfonic acids",
        "sulfonic suffix",
        "sulfonic acids",
    );
    let mut cyclic_ester_in_wrong_class = candidate(
        "cyclic-ester",
        "carboxylic and oic acids",
        "carboxylic suffix",
        "carboxylic acids",
    );
    cyclic_ester_in_wrong_class.seniority_class_rank = 9;
    cyclic_ester_in_wrong_class.within_class = P41WithinClassSeniority::Ester { cyclic: true };
    assert!(select_p44_complete_parent(&[cyclic_ester_in_wrong_class]).is_err());

    assert_eq!(
        select_p44_complete_parent(&[sulfonic, carboximidic])
            .unwrap()
            .name,
        "carboximidic-parent"
    );
}

#[test]
fn p_44_then_p_45_execute_in_one_chapter_order() {
    let parent = |name: &str, multiple_bonds: usize| {
        let mut common = common(name);
        common.multiple_bonds = multiple_bonds;
        common.double_bonds = multiple_bonds;
        P44CompleteParentProfile {
            name: name.into(),
            seniority_class_rank: 40,
            within_class: P41WithinClassSeniority::NoAdditionalOrder,
            senior_class_occurrences: 1,
            parent_skeletal_atoms: vec![6],
            kind: P44CompleteParentKind::AcyclicChain(P443PrincipalChainProfile {
                name: name.into(),
                heteroatoms: Vec::new(),
                skeletal_atoms: 6,
            }),
            common,
        }
    };
    let candidate = |complete_name: &str, parent: P44CompleteParentProfile, prefix_count: usize| {
        P4PreferredNameSelectionProfile {
            parent,
            multiplicative: P451MultiplicativeCandidate {
                name: complete_name.into(),
                name_use: MultiplicativeNameUse::Substitutive,
                parent_is_alkane: false,
                // Deliberately unrelated values: P-45.1.2 must not rank
                // ordinary substitutive candidates by this field.
                identical_parent_count: prefix_count + 1,
                identical_linking_bonds: false,
                symmetrically_substituted_units: false,
                identical_substituent_locants: false,
                identical_configurations: true,
            },
            name_selection: P45NameSelectionProfile {
                name: complete_name.into(),
                prefix_substituents: (0..prefix_count)
                    .map(|index| P45PrefixSubstituent {
                        name: format!("prefix-{index}"),
                        locant: Locant::Arabic(index + 1),
                        citation_index: index,
                        directly_attached_bonding_number: None,
                        isotopic_units: Vec::new(),
                        stereodescriptors: Vec::new(),
                        hydro_or_dehydro: false,
                    })
                    .collect(),
            },
        }
    };

    // P-44.4 is earlier than P-45: the unsaturated parent wins even though
    // the alternative complete name carries more prefix substituents.
    let unsaturated = candidate("unsaturated-name", parent("same-parent", 1), 1);
    let many_prefixes = candidate("many-prefix-name", parent("same-parent", 0), 4);
    assert_eq!(
        select_p4_preferred_name(&[many_prefixes, unsaturated])
            .unwrap()
            .name_selection
            .name,
        "unsaturated-name"
    );

    // Once P-44 truly ties, P-45.1 leaves ordinary substitutive candidates
    // tied and P-45.2.1 selects the one with more cited prefix groups.
    let fewer = candidate("fewer-prefix-name", parent("same-parent", 0), 1);
    let more = candidate("more-prefix-name", parent("same-parent", 0), 2);
    assert_eq!(
        select_p4_preferred_name(&[fewer, more])
            .unwrap()
            .name_selection
            .name,
        "more-prefix-name"
    );
}
