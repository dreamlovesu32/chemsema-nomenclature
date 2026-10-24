use std::cmp::Ordering;

use chemsema_nomenclature::english::preferred::{
    CharacteristicGroup, FreeValence, FreeValenceOrder, ParentCandidate, ParentCriterion,
    ParentSelectionTieBreakCriterion, ParentSelectionTieBreakProfile, SubstituentGroupName,
    SubstituentLocant, compare_characteristic_groups_by_p41_seniority,
    compare_iupac_alphanumerical_names, compare_parent_candidates,
    compare_parent_selection_tie_breaks, compare_senior_atoms_by_p41_class_order,
    p41_class_senior_atom_rank, select_parent_by_tie_breaks, select_principal_group,
    select_senior_parent,
};
use chemsema_nomenclature::rules::{RuleStatus, rule_record};

fn parent_candidate(name: &str, heteroatoms: Vec<u8>, skeletal_atoms: usize) -> ParentCandidate {
    ParentCandidate {
        name: name.into(),
        principal_groups: 0,
        rings: 0,
        skeletal_atoms,
        heteroatoms,
        nonstandard_bonding_atoms: 0,
        indicated_hydrogen_locants: Vec::new(),
        replacement_locants: Vec::new(),
        suffix_locants: Vec::new(),
        attachment_locants: Vec::new(),
        unsaturation_locants: Vec::new(),
        isotope_locants: Vec::new(),
        stereogenic_units: 0,
    }
}

fn tie_profile(
    name: &str,
    skeletal_atoms: usize,
    multiple_bonds: usize,
    double_bonds: usize,
) -> ParentSelectionTieBreakProfile {
    ParentSelectionTieBreakProfile {
        name: name.into(),
        skeletal_atoms,
        multiple_bonds,
        double_bonds,
        free_valences: Vec::new(),
        multiple_bond_locants: Vec::new(),
        double_bond_locants: Vec::new(),
        substituents: Vec::new(),
    }
}

#[test]
fn evidence_v2_p_32_1_1_unsaturated_acyclic_substituent_suffix_roundtrips() {
    let section = "P-32.1.1";
    let group = SubstituentGroupName {
        parent: "but-1-en".into(),
        free_valences: vec![FreeValence {
            locant: 2,
            order: FreeValenceOrder::Single,
        }],
        nondetachable_hydro: Vec::new(),
    };

    let rendered = group.render().expect(section);
    assert_eq!(rendered, "but-1-en-2-yl");
    assert_eq!(SubstituentGroupName::parse(&rendered), Ok(group));

    let divalent = SubstituentGroupName {
        parent: "prop-1-en".into(),
        free_valences: vec![FreeValence {
            locant: 1,
            order: FreeValenceOrder::Double,
        }],
        nondetachable_hydro: Vec::new(),
    };
    assert_eq!(divalent.render().expect(section), "prop-1-en-1-ylidene");
    assert!(SubstituentGroupName::parse("but-1-enyl").is_err());
}

#[test]
fn evidence_v2_p_41_class_seniority_orders_groups_and_senior_atoms() {
    let section = "P-41";
    assert_eq!(
        select_principal_group(&[CharacteristicGroup::Alcohol, CharacteristicGroup::Amide]),
        Ok(CharacteristicGroup::Amide),
        "{section}: amide is senior to alcohol"
    );
    assert_eq!(
        compare_characteristic_groups_by_p41_seniority(
            CharacteristicGroup::CarboxylicAcid,
            CharacteristicGroup::Ketone,
        ),
        Ordering::Less
    );
    assert_eq!(p41_class_senior_atom_rank(7), Some(0));
    assert_eq!(
        compare_senior_atoms_by_p41_class_order(&[15], &[14]),
        Ordering::Less,
        "{section}: P is senior to Si in class-based senior-atom order"
    );
    assert_eq!(
        compare_senior_atoms_by_p41_class_order(&[8], &[16]),
        Ordering::Less,
        "{section}: O is senior to S inside chalcogen seniority"
    );
}

#[test]
fn evidence_v2_p_44_1_2_selects_senior_parent_by_class_senior_atom() {
    let section = "P-44.1.2";
    let phosphane: ParentCandidate = parent_candidate("methyl(silyl)phosphane", vec![15], 3);
    let silane: ParentCandidate = parent_candidate("silylmethylsilane", vec![14], 3);

    assert_eq!(
        compare_parent_candidates(&phosphane, &silane, ParentCriterion::SeniorHeteroatoms),
        Ordering::Less
    );
    assert_eq!(
        compare_senior_atoms_by_p41_class_order(&phosphane.heteroatoms, &silane.heteroatoms),
        Ordering::Less
    );
    let candidates = [silane.clone(), phosphane.clone()];
    let selected =
        select_senior_parent(&candidates, &[ParentCriterion::SeniorHeteroatoms]).expect(section);
    assert_eq!(selected.name, phosphane.name);
    assert!(select_senior_parent(&[], &[ParentCriterion::SeniorHeteroatoms]).is_err());
}

#[test]
fn evidence_v2_p_44_4_1_2_prefers_greater_double_bond_count_after_multiple_bond_tie() {
    let section = "P-44.4.1.2";
    let diene: ParentSelectionTieBreakProfile = tie_profile("cycloicosa-1,8-diene", 20, 2, 2);
    let enyne: ParentSelectionTieBreakProfile = tie_profile("cycloicos-1-en-3-yne", 20, 2, 1);

    assert_eq!(
        compare_parent_selection_tie_breaks(
            &diene,
            &enyne,
            ParentSelectionTieBreakCriterion::GreaterDoubleBonds,
        ),
        Ordering::Less
    );
    let candidates = [enyne, diene];
    let selected = select_parent_by_tie_breaks(
        &candidates,
        &[ParentSelectionTieBreakCriterion::GreaterDoubleBonds],
    )
    .expect(section);
    assert_eq!(selected.name, "cycloicosa-1,8-diene");
    assert!(
        select_parent_by_tie_breaks(&[], &[ParentSelectionTieBreakCriterion::GreaterDoubleBonds])
            .is_err()
    );
}

#[test]
fn evidence_v2_p_45_5_1_chooses_earlier_alphanumerical_name_when_prior_locants_tie() {
    let section = "P-45.5.1";
    assert_eq!(
        compare_iupac_alphanumerical_names(
            "2-bromo-4-chloro-N-(2,4-dibromophenyl)aniline",
            "2,4-dibromo-N-(2-bromo-4-chlorophenyl)aniline",
        ),
        Ordering::Less
    );

    let bromo_first: ParentSelectionTieBreakProfile =
        tie_profile("bromo-chloro-dibromo-parent", 14, 0, 0);
    let dibromo_first: ParentSelectionTieBreakProfile =
        tie_profile("dibromo-bromo-chloro-parent", 14, 0, 0);
    let candidates = [dibromo_first, bromo_first];
    let selected = select_parent_by_tie_breaks(
        &candidates,
        &[ParentSelectionTieBreakCriterion::EarlierAlphanumericalName],
    )
    .expect(section);
    assert_eq!(selected.name, "bromo-chloro-dibromo-parent");
    assert_eq!(
        compare_iupac_alphanumerical_names("bromo-2-parent", "bromo-4-parent"),
        Ordering::Less
    );
}

#[test]
fn evidence_v2_p_45_artifact_records_are_not_independent_fourth_chapter_rules() {
    let p4552 = rule_record("en.iupac2013.p-45.5.2").expect("P-45.5.2 record exists");
    assert_eq!(p4552.source_section, "P-45.5.2");
    assert_eq!(p4552.status, RuleStatus::ExtractionArtifact);

    let p4564 = rule_record("en.iupac2013.p-45.6.4").expect("P-45.6.4 record exists");
    assert_eq!(p4564.source_section, "P-45.6.4");
    assert_eq!(p4564.status, RuleStatus::ExtractionArtifact);

    assert!(
        !matches!(p4552.status, RuleStatus::Verified),
        "P-45.5.2 duplicates the P-45.5 body and must not be counted as a separate verified rule"
    );
    assert!(
        !matches!(p4564.status, RuleStatus::Verified),
        "P-45.6.4 aggregates P-45.6.1-P-45.6.3 and must not be counted as a separate verified rule"
    );
}

#[test]
fn evidence_v2_p_46_1_2_prefers_principal_substituent_chain_with_more_skeletal_atoms() {
    let section = "P-46.1.2";
    let pentylidene: ParentSelectionTieBreakProfile = tie_profile("pentan-2-ylidene", 5, 0, 0);
    let butylidene: ParentSelectionTieBreakProfile = tie_profile("1-methylbutylidene", 4, 0, 0);

    assert_eq!(
        compare_parent_selection_tie_breaks(
            &pentylidene,
            &butylidene,
            ParentSelectionTieBreakCriterion::GreaterSkeletalAtoms,
        ),
        Ordering::Less
    );
    let candidates = [butylidene, pentylidene];
    let selected = select_parent_by_tie_breaks(
        &candidates,
        &[ParentSelectionTieBreakCriterion::GreaterSkeletalAtoms],
    )
    .expect(section);
    assert_eq!(selected.name, "pentan-2-ylidene");
}

#[test]
fn evidence_v2_p_46_1_4_prefers_more_multiple_bonds_then_more_double_bonds() {
    let section = "P-46.1.4";
    let dienyl: ParentSelectionTieBreakProfile = tie_profile("4-ethylhexa-1,4-dien-3-yl", 6, 2, 2);
    let enyl: ParentSelectionTieBreakProfile =
        tie_profile("1-ethenyl-2-ethylbut-2-en-1-yl", 6, 1, 1);

    assert_eq!(
        compare_parent_selection_tie_breaks(
            &dienyl,
            &enyl,
            ParentSelectionTieBreakCriterion::GreaterMultipleBondsThenDoubleBonds,
        ),
        Ordering::Less
    );
    let candidates = [enyl, dienyl];
    let selected = select_parent_by_tie_breaks(
        &candidates,
        &[ParentSelectionTieBreakCriterion::GreaterMultipleBondsThenDoubleBonds],
    )
    .expect(section);
    assert_eq!(selected.name, "4-ethylhexa-1,4-dien-3-yl");
}

#[test]
fn evidence_v2_p_46_1_8_compares_free_valence_locants_in_yl_ylidene_ylidyne_order() {
    let section = "P-46.1.8";
    let low_yl = ParentSelectionTieBreakProfile {
        name: "low-yl-before-ylidene".into(),
        skeletal_atoms: 14,
        multiple_bonds: 0,
        double_bonds: 0,
        free_valences: vec![
            FreeValence {
                locant: 1,
                order: FreeValenceOrder::Single,
            },
            FreeValence {
                locant: 13,
                order: FreeValenceOrder::Double,
            },
        ],
        multiple_bond_locants: Vec::new(),
        double_bond_locants: Vec::new(),
        substituents: Vec::new(),
    };
    let high_yl = ParentSelectionTieBreakProfile {
        name: "high-yl-before-ylidene".into(),
        free_valences: vec![
            FreeValence {
                locant: 13,
                order: FreeValenceOrder::Single,
            },
            FreeValence {
                locant: 1,
                order: FreeValenceOrder::Double,
            },
        ],
        ..low_yl.clone()
    };

    assert_eq!(
        compare_parent_selection_tie_breaks(
            &low_yl,
            &high_yl,
            ParentSelectionTieBreakCriterion::LowestFreeValenceLocantsYlYlideneYlidyne,
        ),
        Ordering::Less
    );
    let candidates = [high_yl, low_yl];
    let selected = select_parent_by_tie_breaks(
        &candidates,
        &[ParentSelectionTieBreakCriterion::LowestFreeValenceLocantsYlYlideneYlidyne],
    )
    .expect(section);
    assert_eq!(selected.name, "low-yl-before-ylidene");
}

#[test]
fn evidence_v2_p_46_1_9_compares_multiple_bond_locants_before_double_bond_locants() {
    let section = "P-46.1.9";
    let low_multiple = ParentSelectionTieBreakProfile {
        name: "octa-1,6-dien-3-yl".into(),
        skeletal_atoms: 8,
        multiple_bonds: 2,
        double_bonds: 2,
        free_valences: Vec::new(),
        multiple_bond_locants: vec![1, 6],
        double_bond_locants: vec![1, 6],
        substituents: Vec::new(),
    };
    let high_multiple = ParentSelectionTieBreakProfile {
        name: "hex-4-en-1-yl".into(),
        multiple_bond_locants: vec![1, 7],
        double_bond_locants: vec![1, 7],
        ..low_multiple.clone()
    };

    assert_eq!(
        compare_parent_selection_tie_breaks(
            &low_multiple,
            &high_multiple,
            ParentSelectionTieBreakCriterion::LowestMultipleBondLocantsThenDoubleBondLocants,
        ),
        Ordering::Less
    );
    let candidates = [high_multiple, low_multiple];
    let selected = select_parent_by_tie_breaks(
        &candidates,
        &[ParentSelectionTieBreakCriterion::LowestMultipleBondLocantsThenDoubleBondLocants],
    )
    .expect(section);
    assert_eq!(selected.name, "octa-1,6-dien-3-yl");
}

#[test]
fn evidence_v2_p_46_1_11_prefers_greatest_number_of_substituents_any_kind() {
    let section = "P-46.1.11";
    let more_substituted = ParentSelectionTieBreakProfile {
        name: "1-hydroxypropan-2-yl".into(),
        skeletal_atoms: 3,
        multiple_bonds: 0,
        double_bonds: 0,
        free_valences: Vec::new(),
        multiple_bond_locants: Vec::new(),
        double_bond_locants: Vec::new(),
        substituents: vec![SubstituentLocant {
            name: "hydroxy".into(),
            locant: 1,
        }],
    };
    let embedded_substituent = ParentSelectionTieBreakProfile {
        name: "1-(hydroxymethyl)ethyl".into(),
        substituents: Vec::new(),
        ..more_substituted.clone()
    };

    assert_eq!(
        compare_parent_selection_tie_breaks(
            &more_substituted,
            &embedded_substituent,
            ParentSelectionTieBreakCriterion::GreatestSubstituentCount,
        ),
        Ordering::Less
    );
    let candidates = [embedded_substituent, more_substituted];
    let selected = select_parent_by_tie_breaks(
        &candidates,
        &[ParentSelectionTieBreakCriterion::GreatestSubstituentCount],
    )
    .expect(section);
    assert_eq!(selected.name, "1-hydroxypropan-2-yl");
}

#[test]
fn evidence_v2_p_46_1_12_prefers_lowest_locants_for_substituents() {
    let section = "P-46.1.12";
    let low_locants = ParentSelectionTieBreakProfile {
        name: "1,4-dihydroxypentan-3-yl".into(),
        skeletal_atoms: 5,
        multiple_bonds: 0,
        double_bonds: 0,
        free_valences: Vec::new(),
        multiple_bond_locants: Vec::new(),
        double_bond_locants: Vec::new(),
        substituents: vec![
            SubstituentLocant {
                name: "hydroxy".into(),
                locant: 1,
            },
            SubstituentLocant {
                name: "hydroxy".into(),
                locant: 4,
            },
        ],
    };
    let high_locants = ParentSelectionTieBreakProfile {
        name: "2,5-dihydroxypentan-3-yl".into(),
        substituents: vec![
            SubstituentLocant {
                name: "hydroxy".into(),
                locant: 2,
            },
            SubstituentLocant {
                name: "hydroxy".into(),
                locant: 5,
            },
        ],
        ..low_locants.clone()
    };

    assert_eq!(
        compare_parent_selection_tie_breaks(
            &low_locants,
            &high_locants,
            ParentSelectionTieBreakCriterion::LowestSubstituentLocants,
        ),
        Ordering::Less
    );
    let candidates = [high_locants, low_locants];
    let selected = select_parent_by_tie_breaks(
        &candidates,
        &[ParentSelectionTieBreakCriterion::LowestSubstituentLocants],
    )
    .expect(section);
    assert_eq!(selected.name, "1,4-dihydroxypentan-3-yl");
}

#[test]
fn evidence_v2_p_46_1_13_prefers_lowest_locants_for_alphabetically_earlier_substituents() {
    let section = "P-46.1.13";
    let bromo_low = ParentSelectionTieBreakProfile {
        name: "2-bromo-4-chloropentan-3-yl".into(),
        skeletal_atoms: 5,
        multiple_bonds: 0,
        double_bonds: 0,
        free_valences: Vec::new(),
        multiple_bond_locants: Vec::new(),
        double_bond_locants: Vec::new(),
        substituents: vec![
            SubstituentLocant {
                name: "bromo".into(),
                locant: 2,
            },
            SubstituentLocant {
                name: "chloro".into(),
                locant: 4,
            },
        ],
    };
    let bromo_high = ParentSelectionTieBreakProfile {
        name: "4-bromo-2-chloropentan-3-yl".into(),
        substituents: vec![
            SubstituentLocant {
                name: "bromo".into(),
                locant: 4,
            },
            SubstituentLocant {
                name: "chloro".into(),
                locant: 2,
            },
        ],
        ..bromo_low.clone()
    };

    assert_eq!(
        compare_parent_selection_tie_breaks(
            &bromo_low,
            &bromo_high,
            ParentSelectionTieBreakCriterion::LowestLocantsForAlphabeticallyEarlierSubstituents,
        ),
        Ordering::Less
    );
    let candidates = [bromo_high, bromo_low];
    let selected = select_parent_by_tie_breaks(
        &candidates,
        &[ParentSelectionTieBreakCriterion::LowestLocantsForAlphabeticallyEarlierSubstituents],
    )
    .expect(section);
    assert_eq!(selected.name, "2-bromo-4-chloropentan-3-yl");
}
