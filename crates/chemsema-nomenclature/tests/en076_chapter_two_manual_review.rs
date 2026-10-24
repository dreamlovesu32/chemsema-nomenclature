//! Regression examples added during the line-by-line Chapter P-2 source review.
//! Each test targets a source distinction that the earlier leaf-presence probes
//! did not exercise.

use std::cmp::Ordering;

use chemsema_nomenclature::english::advanced::*;
use chemsema_nomenclature::english::preferred::P4421RingSeniorityProfile;

fn locant(number: usize) -> PrimeLocant {
    PrimeLocant::new(number, 0).unwrap()
}

fn fused_profile(name: &str) -> FusedParentSeniorityProfile {
    FusedParentSeniorityProfile {
        name: name.into(),
        earliest_heteroatom_rank: Some(5),
        ring_count: 2,
        decreasing_ring_sizes: vec![6, 5],
        heteroatom_count: 1,
        heteroatom_variety: 1,
        heteroatom_counts_by_seniority: vec![1],
        horizontal_row_ring_count: 2,
        heteroatom_locants: vec![locant(1)],
        heteroatom_locants_by_seniority: vec![vec![locant(1)]],
        peripheral_fusion_carbon_locants: vec![locant(4)],
    }
}

#[test]
fn p_25_3_2_4_uses_ring_size_before_heteroatom_count() {
    let mut left = fused_profile("larger-ring");
    left.decreasing_ring_sizes = vec![7, 5];
    left.heteroatom_count = 1;
    let mut right = fused_profile("more-heteroatoms");
    right.decreasing_ring_sizes = vec![6, 6];
    right.heteroatom_count = 3;
    assert_eq!(
        compare_fused_parent_seniority(&left, &right),
        Ordering::Less
    );
}

#[test]
fn p_25_3_2_4_compares_heteroatom_kinds_before_fusion_carbons() {
    let mut left = fused_profile("senior-hetero-locant");
    left.heteroatom_locants_by_seniority = vec![vec![locant(1)], vec![locant(5)]];
    left.peripheral_fusion_carbon_locants = vec![locant(8)];
    let mut right = fused_profile("fusion-carbon-locant");
    right.heteroatom_locants_by_seniority = vec![vec![locant(2)], vec![locant(3)]];
    right.peripheral_fusion_carbon_locants = vec![locant(1)];
    assert_eq!(
        compare_fused_parent_seniority(&left, &right),
        Ordering::Less
    );
}

#[test]
fn p_25_3_2_4_does_not_invent_an_alphabetical_eleventh_criterion() {
    // P-25.3.2.4(a-j), PDF pp. 211-214: the ordered comparison ends with
    // peripheral fusion-carbon locants. Different diagnostic labels cannot
    // decide two otherwise identical chemical profiles.
    let left = fused_profile("z-diagnostic-label");
    let right = fused_profile("a-diagnostic-label");
    assert_eq!(
        compare_fused_parent_seniority(&left, &right),
        Ordering::Equal
    );
}

fn bridged_profile(name: &str) -> BridgedFusedParentProfile {
    BridgedFusedParentProfile {
        name: name.into(),
        fused_ring_count: 3,
        fused_skeletal_atom_count: 12,
        fused_heteroatom_count: 0,
        fused_ring_seniority: P25FusedRingSystemSeniorityProfile {
            general: P4421RingSeniorityProfile {
                name: name.into(),
                heteroatoms: vec![8],
                ring_count: 3,
                skeletal_atoms: 12,
            },
            decreasing_ring_sizes: vec![6, 6, 6],
            horizontal_row_ring_count: 3,
            fusion_descriptor_letters: vec!['a', 'b'],
            fusion_descriptor_numbers: vec![locant(1), locant(2)],
            fused_components_by_seniority: vec!["quinoline".into()],
        },
        polyvalent_bridge_count: 0,
        dependent_bridge_count: 0,
        dependent_bridge_atom_count: 0,
        bridge_valence_class_counts: vec![2, 0],
        independent_bridge_attachment_locants: vec![locant(1), locant(4)],
        dependent_bridge_attachment_locants: Vec::new(),
        noncumulative_double_bond_count: 4,
    }
}

#[test]
fn p_25_4_3_4_maximizes_fused_rings_before_atoms() {
    let mut left = bridged_profile("more-rings");
    left.fused_ring_count = 4;
    left.fused_skeletal_atom_count = 11;
    let mut right = bridged_profile("more-atoms");
    right.fused_ring_count = 3;
    right.fused_skeletal_atom_count = 20;
    assert_eq!(
        compare_bridged_fused_parent_profiles(&left, &right),
        Ordering::Less
    );
}

#[test]
fn p_25_4_3_4_d_uses_the_complete_p44_fused_system_chain() {
    // P-25.4.3.4(d), PDF pp. 246-247, delegates to P-44.2.  After the
    // general ring-system comparison ties, P-44.2.2.2.3 applies these five
    // fused-system criteria in order.
    let base = bridged_profile("base").fused_ring_seniority;

    let mut preferred = base.clone();
    let mut other = base.clone();
    preferred.decreasing_ring_sizes = vec![7, 6, 5];
    other.decreasing_ring_sizes = vec![6, 6, 6];
    assert!(compare_p25_fused_ring_system_seniority(&preferred, &other).is_lt());

    let mut preferred = base.clone();
    let mut other = base.clone();
    preferred.horizontal_row_ring_count = 4;
    other.horizontal_row_ring_count = 3;
    assert!(compare_p25_fused_ring_system_seniority(&preferred, &other).is_lt());

    let mut preferred = base.clone();
    let mut other = base.clone();
    preferred.fusion_descriptor_letters = vec!['a', 'c'];
    other.fusion_descriptor_letters = vec!['b', 'c'];
    assert!(compare_p25_fused_ring_system_seniority(&preferred, &other).is_lt());

    let mut preferred = base.clone();
    let mut other = base.clone();
    preferred.fusion_descriptor_numbers = vec![locant(1), locant(5)];
    other.fusion_descriptor_numbers = vec![locant(2), locant(3)];
    assert!(compare_p25_fused_ring_system_seniority(&preferred, &other).is_lt());

    let preferred = P25FusedRingSystemSeniorityProfile {
        fused_components_by_seniority: vec!["quinoline".into()],
        ..base.clone()
    };
    let other = P25FusedRingSystemSeniorityProfile {
        fused_components_by_seniority: vec!["isoquinoline".into()],
        ..base
    };
    assert!(compare_p25_fused_ring_system_seniority(&preferred, &other).is_lt());
}

#[test]
fn p_25_4_3_4_applies_every_remaining_parent_criterion_in_source_order() {
    // P-25.4.3.4(b-j), PDF pp. 246-249. Each pair differs first at the
    // cited criterion; a lower comparator result is the printed preference.
    let mut left = bridged_profile("left");
    let right = bridged_profile("right");
    left.fused_skeletal_atom_count = 13;
    assert!(compare_bridged_fused_parent_profiles(&left, &right).is_lt());

    let left = bridged_profile("left");
    let mut right = bridged_profile("right");
    right.fused_heteroatom_count = 2;
    assert!(compare_bridged_fused_parent_profiles(&left, &right).is_lt());

    let mut left = bridged_profile("left");
    let mut right = bridged_profile("right");
    // P-25.4.3.4(d) points to the fused-ring-system criteria in
    // P-44.2.2.2.3.  The larger individual ring wins before horizontal-row
    // count or descriptor locants are considered.
    left.fused_ring_seniority.decreasing_ring_sizes = vec![7, 6, 6];
    right.fused_ring_seniority.decreasing_ring_sizes = vec![6, 6, 6];
    assert!(compare_bridged_fused_parent_profiles(&left, &right).is_lt());

    let left = bridged_profile("left");
    let mut right = bridged_profile("right");
    right.polyvalent_bridge_count = 1;
    assert!(compare_bridged_fused_parent_profiles(&left, &right).is_lt());

    let left = bridged_profile("left");
    let mut right = bridged_profile("right");
    right.dependent_bridge_count = 1;
    assert!(compare_bridged_fused_parent_profiles(&left, &right).is_lt());

    let mut left = bridged_profile("left");
    let mut right = bridged_profile("right");
    left.dependent_bridge_count = 1;
    right.dependent_bridge_count = 1;
    left.dependent_bridge_atom_count = 1;
    right.dependent_bridge_atom_count = 2;
    assert!(compare_bridged_fused_parent_profiles(&left, &right).is_lt());

    let mut left = bridged_profile("left");
    let mut right = bridged_profile("right");
    left.bridge_valence_class_counts =
        p25_bridge_valence_class_counts(&[P25BridgeValenceClass::Diyl]);
    right.bridge_valence_class_counts =
        p25_bridge_valence_class_counts(&[P25BridgeValenceClass::Ylylidene]);
    assert!(compare_bridged_fused_parent_profiles(&left, &right).is_lt());
    assert_eq!(
        p25_bridge_valence_class_counts(&[
            P25BridgeValenceClass::Diyl,
            P25BridgeValenceClass::Ylylidene,
            P25BridgeValenceClass::Triyl,
            P25BridgeValenceClass::Diylidene,
            P25BridgeValenceClass::Diylylidene,
            P25BridgeValenceClass::Tetrayl,
            P25BridgeValenceClass::Higher,
        ]),
        vec![1, 1, 1, 1, 1, 1, 1]
    );

    let mut left = bridged_profile("left");
    let mut right = bridged_profile("right");
    left.independent_bridge_attachment_locants = vec![locant(3), locant(2), locant(4)];
    right.independent_bridge_attachment_locants = vec![locant(3), locant(2), locant(5)];
    assert!(compare_bridged_fused_parent_profiles(&left, &right).is_lt());

    let mut left = bridged_profile("left");
    let mut right = bridged_profile("right");
    left.independent_bridge_attachment_locants.clear();
    right.independent_bridge_attachment_locants.clear();
    left.dependent_bridge_attachment_locants = vec![locant(2), locant(4)];
    right.dependent_bridge_attachment_locants = vec![locant(3), locant(4)];
    assert!(compare_bridged_fused_parent_profiles(&left, &right).is_lt());

    let mut left = bridged_profile("left");
    let right = bridged_profile("right");
    left.noncumulative_double_bond_count = 5;
    assert!(compare_bridged_fused_parent_profiles(&left, &right).is_lt());

    // The source list ends at (j); candidate spelling is not an
    // unprinted tie-breaker.
    let mut alphabetically_first = bridged_profile("alphabetically-first");
    let mut zeta = bridged_profile("zeta");
    alphabetically_first.fused_ring_seniority.general.name = "same-parent".into();
    zeta.fused_ring_seniority.general.name = "same-parent".into();
    assert_eq!(
        compare_bridged_fused_parent_profiles(&alphabetically_first, &zeta),
        Ordering::Equal
    );
}

#[test]
fn p_25_4_3_1_cites_dependent_bridges_first() {
    let bridge = |name: &str, dependency| BridgedFusedBridge {
        prefix: BridgePrefix {
            attachment_locants: vec![locant(1), locant(4)],
            name: name.into(),
            valence: 2,
        },
        dependency,
    };
    let mut bridges = vec![
        bridge("ethano", BridgedFusedBridgeDependency::Independent),
        bridge("methano", BridgedFusedBridgeDependency::Dependent),
        bridge("epoxy", BridgedFusedBridgeDependency::Independent),
    ];
    order_bridged_fused_bridge_citation(&mut bridges);
    assert_eq!(
        bridges
            .iter()
            .map(|bridge| bridge.prefix.name.as_str())
            .collect::<Vec<_>>(),
        ["methano", "epoxy", "ethano"]
    );
}

#[test]
fn p_25_4_5_numbers_bridges_in_the_source_order() {
    let bridge = |name: &str, locants: &[usize], dependency| BridgedFusedBridge {
        prefix: BridgePrefix {
            attachment_locants: locants.iter().map(|number| locant(*number)).collect(),
            name: name.into(),
            valence: locants.len(),
        },
        dependency,
    };

    // P-25.4.5.1: independent bridges number before dependent bridges,
    // opposite to their P-25.4.3.1 citation grouping.
    let mut bridges = vec![
        bridge(
            "dependent",
            &[13, 16],
            BridgedFusedBridgeDependency::Dependent,
        ),
        bridge(
            "independent",
            &[1, 4],
            BridgedFusedBridgeDependency::Independent,
        ),
    ];
    order_p25_bridges_for_numbering(&mut bridges);
    assert_eq!(bridges[0].prefix.name, "independent");

    // P-25.4.5.2: among bridges of the same type, compare the higher
    // bridgehead locant at the first point of difference.
    let mut bridges = vec![
        bridge("ethano", &[1, 4], BridgedFusedBridgeDependency::Independent),
        bridge(
            "methano",
            &[5, 8],
            BridgedFusedBridgeDependency::Independent,
        ),
    ];
    order_p25_bridges_for_numbering(&mut bridges);
    assert_eq!(bridges[0].prefix.name, "methano");

    let mut bridges = vec![
        bridge(
            "methano-low",
            &[6, 14],
            BridgedFusedBridgeDependency::Independent,
        ),
        bridge(
            "methano-high",
            &[7, 14],
            BridgedFusedBridgeDependency::Independent,
        ),
    ];
    order_p25_bridges_for_numbering(&mut bridges);
    assert_eq!(bridges[0].prefix.name, "methano-high");

    // P-25.4.5.3: identical bridgeheads leave citation order as the
    // decision; ethano precedes methano alphanumerically.
    let mut bridges = vec![
        bridge(
            "methano",
            &[6, 13],
            BridgedFusedBridgeDependency::Independent,
        ),
        bridge(
            "ethano",
            &[6, 13],
            BridgedFusedBridgeDependency::Independent,
        ),
    ];
    order_p25_bridges_for_numbering(&mut bridges);
    assert_eq!(
        bridges
            .iter()
            .map(|bridge| bridge.prefix.name.as_str())
            .collect::<Vec<_>>(),
        ["ethano", "methano"]
    );
}

#[test]
fn p_25_5_uses_the_three_limitation_routes_in_printed_order() {
    let replacement = ReplacementPrefix {
        locant: locant(10),
        prefix: "aza".into(),
    };
    let analysis = P25FusionLimitationAnalysis {
        normal_pairwise_fusion_possible: false,
        replacement_hydrocarbon_parent: Some("cyclopenta[cd]pentalene".into()),
        bridge_contains_replaced_heteroatoms: true,
        alternative_parents: vec![P25AlternativeFusionParent {
            name: "anthracene".into(),
            permits_pairwise_fusion_name: true,
            replacement_prefixes: vec![replacement.clone()],
        }],
        bridged_fused_name: Some("bridged fallback".into()),
    };
    assert_eq!(
        select_p25_fusion_limitation_route(&analysis).unwrap(),
        P25FusionLimitationRoute::SkeletalReplacement {
            hydrocarbon_parent: "cyclopenta[cd]pentalene".into(),
            replace_bridge_atoms: true,
        }
    );

    // P-25.5.2: if the preferred hydrocarbon system cannot supply the
    // replacement route, take the first less-senior parent that permits a
    // fusion name; replacement prefixes on that parent remain attached.
    let mut less_senior = analysis.clone();
    less_senior.replacement_hydrocarbon_parent = None;
    less_senior.alternative_parents.insert(
        0,
        P25AlternativeFusionParent {
            name: "naphthalene".into(),
            permits_pairwise_fusion_name: false,
            replacement_prefixes: Vec::new(),
        },
    );
    assert_eq!(
        select_p25_fusion_limitation_route(&less_senior).unwrap(),
        P25FusionLimitationRoute::LessSeniorParent(P25AlternativeFusionParent {
            name: "anthracene".into(),
            permits_pairwise_fusion_name: true,
            replacement_prefixes: vec![replacement],
        })
    );

    // P-25.5.3 is reached only when both earlier construction routes fail.
    let mut bridged = less_senior;
    bridged
        .alternative_parents
        .iter_mut()
        .for_each(|parent| parent.permits_pairwise_fusion_name = false);
    assert_eq!(
        select_p25_fusion_limitation_route(&bridged).unwrap(),
        P25FusionLimitationRoute::BridgedFusion("bridged fallback".into())
    );

    let mut normal = bridged;
    normal.normal_pairwise_fusion_possible = true;
    assert_eq!(
        select_p25_fusion_limitation_route(&normal).unwrap(),
        P25FusionLimitationRoute::NormalFusion
    );
}

#[test]
fn p_25_7_2_delta_counts_double_bonds_not_bonding_number() {
    assert_eq!(delta_descriptor(locant(8), 2).unwrap(), "8δ2");
    assert!(delta_descriptor(locant(8), 1).is_err());
}

#[test]
fn p_26_5_4_primary_locants_precede_element_seniority() {
    let left = HeterophaneNumberingProfile {
        primary_heteroatom_locants: vec![2, 5],
        complete_heteroatom_locants: vec![
            CompositePhaneLocant {
                superatom: 2,
                amplificant_locant: 4,
            },
            CompositePhaneLocant {
                superatom: 5,
                amplificant_locant: 1,
            },
        ],
        primary_locants_by_element_seniority: vec![vec![5], vec![2]],
        complete_locants_by_element_seniority: Vec::new(),
    };
    let right = HeterophaneNumberingProfile {
        primary_heteroatom_locants: vec![3, 4],
        complete_heteroatom_locants: Vec::new(),
        primary_locants_by_element_seniority: vec![vec![3], vec![4]],
        complete_locants_by_element_seniority: Vec::new(),
    };
    assert_eq!(
        compare_heterophane_numberings(&left, &right),
        Ordering::Less
    );
}

#[test]
fn p_28_7_does_not_invent_a_nonidentical_ring_assembly_name() {
    let graph = chemsema_nomenclature::smiles::parse_smiles("C1CC1").unwrap();
    let assembly = RingAssembly {
        component_names: vec!["cyclopropane".into(), "pyridine".into()],
        component_graphs: vec![graph.clone(), graph],
        junctions: vec![RingJunction {
            left_component: 0,
            left_atom: "a1".into(),
            right_component: 1,
            right_atom: "a1".into(),
            bond: AssemblyBond::Single,
        }],
    };
    assert_eq!(
        classify_ring_assembly(&assembly).unwrap(),
        RingAssemblyTopology::Nonidentical
    );
    assert!(assembly.name().is_err());
}

#[test]
fn p_29_2_mixed_suffixes_are_cited_yl_before_ylidene() {
    let sites = vec![
        FreeValenceSite {
            locant: locant(2),
            kind: FreeValence::Ylidene,
        },
        FreeValenceSite {
            locant: locant(1),
            kind: FreeValence::Yl,
        },
    ];
    assert_eq!(
        render_mixed_free_valence_suffixes("ethane", &sites).unwrap(),
        "ethan-1-yl-2-ylidene"
    );
}

#[test]
fn p_29_6_distinguishes_fully_substitutable_and_removed_prefixes() {
    assert!(validate_retained_substituent_prefix_use("phenyl", true, true).is_ok());
    assert!(validate_retained_substituent_prefix_use("ethylene", false, true).is_ok());
    assert!(validate_retained_substituent_prefix_use("sec-butyl", false, false).is_err());
    assert_eq!(
        retained_substituent_prefix_status("sec-butyl").unwrap(),
        RetainedSubstituentPrefixStatus::NotRecommended
    );
}
