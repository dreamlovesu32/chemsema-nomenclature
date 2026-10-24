use chemsema_nomenclature::english::advanced::{
    AttachedComponentLocationProfile, FusedNumberingProfile, FusedOrientationProfile,
    FusedPerimeterLocant, FusionLocantOmissionContext, FusionLocantSeniorityProfile,
    FusionPrefixCitationProfile, LambdaPrefix, NonstandardFusedRingName,
    PolycomponentParentLocationProfile, PrimeLocant, assign_interior_fused_locants,
    compare_attached_component_locations, compare_fused_numberings, compare_fused_orientations,
    compare_fusion_locant_seniority, compare_fusion_prefix_citation,
    compare_polycomponent_parent_locations, maximum_noncumulative_double_bond_set,
    may_omit_indicated_hydrogen_in_general_nomenclature, number_interior_fused_atoms,
    omit_fusion_locants, p25_delta_descriptor_for_graph_atom, p25_graph_atom_bonding_number,
    p25_lambda_prefix_for_graph_atom,
};
use chemsema_nomenclature::{
    NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure, structure_to_name,
};

fn locant(number: usize) -> PrimeLocant {
    PrimeLocant::new(number, 0).unwrap()
}

#[test]
fn p25_3_2_3_3_applies_all_four_orientation_criteria_in_source_order() {
    let preferred = FusedOrientationProfile {
        horizontal_row_rings: 3,
        upper_right_half_rings: 7,
        lower_left_half_rings: 1,
        above_horizontal_half_rings: 5,
    };
    let fewer_horizontal = FusedOrientationProfile {
        horizontal_row_rings: 2,
        upper_right_half_rings: 20,
        lower_left_half_rings: 0,
        above_horizontal_half_rings: 20,
    };
    assert!(compare_fused_orientations(&preferred, &fewer_horizontal).is_lt());

    let more_lower_left = FusedOrientationProfile {
        lower_left_half_rings: 3,
        ..preferred.clone()
    };
    assert!(compare_fused_orientations(&preferred, &more_lower_left).is_lt());
}

#[test]
fn p25_3_3_numbering_reaches_indicated_hydrogen_only_after_structural_locants() {
    let preferred = FusedNumberingProfile {
        heteroatom_locants: vec![locant(1), locant(2)],
        heteroatom_locants_by_seniority: vec![vec![locant(1)], vec![locant(2)]],
        fusion_carbon_locants: vec![locant(3)],
        fusion_heteroatom_locants: vec![locant(4)],
        interior_heteroatom_paths: vec![(1, locant(3))],
        indicated_hydrogen_locants: vec![locant(2), locant(4)],
    };
    let worse_hydrogen = FusedNumberingProfile {
        indicated_hydrogen_locants: vec![locant(2), locant(6)],
        ..preferred.clone()
    };
    assert!(compare_fused_numberings(&preferred, &worse_hydrogen).is_lt());

    let worse_heteroatom = FusedNumberingProfile {
        heteroatom_locants: vec![locant(1), locant(4)],
        indicated_hydrogen_locants: vec![locant(1)],
        ..preferred.clone()
    };
    assert!(compare_fused_numberings(&preferred, &worse_heteroatom).is_lt());
}

#[test]
fn p25_3_3_numbers_interior_atoms_by_shortest_path_then_peripheral_locant() {
    let adjacency = vec![vec![1], vec![0, 2, 3], vec![1], vec![1, 4], vec![3]];
    let order = number_interior_fused_atoms(
        &adjacency,
        &[(0, locant(1)), (2, locant(3)), (4, locant(8))],
        &[1, 3],
        &[usize::MAX, 0, usize::MAX, 1, usize::MAX],
    )
    .unwrap();
    assert_eq!(order, vec![1, 3]);
}

#[test]
fn p25_3_3_renders_revised_interior_carbon_locants_from_path_length() {
    // P-25.3.3.3.1, PDF pp. 220-221: atoms one and two bonds inward
    // from fusion locant 3a become 3a1 and 3a2, not the former terminal
    // letter locants used by CAS.
    let adjacency = vec![vec![1], vec![0, 2], vec![1]];
    let assigned = assign_interior_fused_locants(
        &adjacency,
        &[(
            0,
            FusedPerimeterLocant {
                number: 3,
                fusion_letter_index: 1,
            },
        )],
        &[1, 2],
        &[usize::MAX; 3],
    )
    .unwrap();
    assert_eq!(assigned[0].1.render().unwrap(), "3a1");
    assert_eq!(assigned[1].1.render().unwrap(), "3a2");
}

#[test]
fn p25_3_4_parent_and_attached_locations_follow_separate_comparators() {
    let normal = PolycomponentParentLocationProfile {
        expressible_by_normal_fusion: true,
        highest_attached_order_above_first: 0,
        attached_component_counts_by_order: vec![2],
        identical_attached_multiplicity: 2,
        interparent_seniority_rank: 1,
        preferred_attached_component_ranks: vec![2, 3],
    };
    let bridged = PolycomponentParentLocationProfile {
        expressible_by_normal_fusion: false,
        ..normal.clone()
    };
    assert!(compare_polycomponent_parent_locations(&normal, &bridged).is_lt());

    let attached = AttachedComponentLocationProfile {
        seniority_rank: 1,
        fusion_locant_set: vec![locant(1), locant(2)],
        fusion_locants_in_citation_order: vec![locant(1), locant(2)],
    };
    let worse = AttachedComponentLocationProfile {
        fusion_locant_set: vec![locant(3), locant(4)],
        ..attached.clone()
    };
    assert!(compare_attached_component_locations(&attached, &worse).is_lt());
}

#[test]
fn p25_3_4_2_4_compares_all_eight_locant_classes_in_order() {
    let preferred = FusionLocantSeniorityProfile {
        parent_letters_as_set: vec!['a', 'h'],
        parent_letters_in_citation_order: vec!['a', 'h'],
        first_order_to_parent_as_set: vec![locant(3), locant(4)],
        first_order_to_parent_in_citation_order: vec![locant(3), locant(4)],
        lower_to_higher_as_set: vec![locant(4), locant(5)],
        lower_to_higher_in_citation_order: vec![locant(4), locant(5)],
        higher_to_lower_as_set: vec![locant(1), locant(7)],
        higher_to_lower_in_citation_order: vec![locant(1), locant(7)],
    };
    let worse = FusionLocantSeniorityProfile {
        parent_letters_in_citation_order: vec!['h', 'a'],
        ..preferred.clone()
    };
    assert!(compare_fusion_locant_seniority(&preferred, &worse).is_lt());
}

#[test]
fn p25_3_4_2_3_keeps_nonintegral_multipliers_out_of_alphabetization() {
    let difuro = FusionPrefixCitationProfile {
        component_name: "furo".into(),
        multiplicative_prefix: Some("di".into()),
        multiplicative_prefix_is_integral: false,
        fusion_locants: vec![locant(2), locant(3)],
        heteroatom_locants: vec![locant(1)],
    };
    let thieno = FusionPrefixCitationProfile {
        component_name: "thieno".into(),
        multiplicative_prefix: None,
        multiplicative_prefix_is_integral: false,
        fusion_locants: vec![locant(2), locant(3)],
        heteroatom_locants: vec![locant(1)],
    };
    assert!(compare_fusion_prefix_citation(&difuro, &thieno).is_lt());
}

#[test]
fn p25_3_8_locant_omission_has_explicit_higher_order_and_terminal_exceptions() {
    let terminal = FusionLocantOmissionContext {
        attached_order: 1,
        higher_order_locants_required: false,
        attached_is_monocyclic_hydrocarbon: true,
        attached_is_terminal: true,
        attached_is_benzo_or_retained_prefix: false,
        both_components_are_monocyclic_hydrocarbons: false,
        ortho_and_peri_fused: false,
        descriptor_has_terminal_ortho_fusion_atom: false,
    };
    assert_eq!(omit_fusion_locants(terminal).unwrap(), (true, true));
    assert_eq!(
        omit_fusion_locants(FusionLocantOmissionContext {
            attached_order: 2,
            higher_order_locants_required: true,
            ..terminal
        })
        .unwrap(),
        (false, false)
    );
    // P-25.3.8.2, PDF p. 235: terminal cyclopenta still omits its
    // redundant locants in a component chain unless P-25.3.8.3 says the
    // higher-order fusion actually requires them.
    assert_eq!(
        omit_fusion_locants(FusionLocantOmissionContext {
            attached_order: 2,
            higher_order_locants_required: false,
            ..terminal
        })
        .unwrap(),
        (true, true)
    );
    // P-25.3.8.1: benzo[g]quinoline is the printed counterexample to
    // conditioning benzo omission on two monocyclic components.
    assert_eq!(
        omit_fusion_locants(FusionLocantOmissionContext {
            attached_is_monocyclic_hydrocarbon: false,
            attached_is_terminal: false,
            attached_is_benzo_or_retained_prefix: true,
            both_components_are_monocyclic_hydrocarbons: false,
            ..terminal
        })
        .unwrap(),
        (true, true)
    );
    assert_eq!(
        omit_fusion_locants(FusionLocantOmissionContext {
            ortho_and_peri_fused: true,
            descriptor_has_terminal_ortho_fusion_atom: true,
            ..terminal
        })
        .unwrap(),
        (true, false)
    );
}

#[test]
fn p25_6_lambda_is_rendered_on_the_complete_fused_name_after_indicated_hydrogen() {
    let name = NonstandardFusedRingName {
        indicated_hydrogen: vec![locant(2)],
        lambdas: vec![LambdaPrefix {
            locant: locant(5),
            bonding_number: 5,
        }],
        fused_parent_name: "phosphinino[3,2-b]pyran".into(),
    };
    assert_eq!(name.render().unwrap(), "2H-5λ5-phosphinino[3,2-b]pyran");
}

#[test]
fn p25_6_and_p25_7_2_derive_lambda_and_delta_from_the_public_graph() {
    // P-25.6/P-25.7.2, PDF p. 258: phosphorus 2 in the printed
    // isophosphinoline example has bonding number five and two directly
    // attached formal double bonds.  Read both descriptors from the
    // ChemicalGraphV1 returned by the public name parser.
    let parsed = name_to_structure(&NameInput {
        name: "2λ5δ2-6,2-(epiethanylylidene)isophosphinoline".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    let phosphorus = parsed
        .graph
        .atoms
        .iter()
        .find(|atom| atom.atomic_number == 15)
        .expect("source graph contains phosphorus");
    assert_eq!(
        p25_graph_atom_bonding_number(&parsed.graph, &phosphorus.id).unwrap(),
        5
    );
    let lambda = p25_lambda_prefix_for_graph_atom(&parsed.graph, &phosphorus.id, locant(2), &[3])
        .unwrap()
        .expect("bonding number five is nonstandard for this parent");
    assert_eq!(lambda.render().unwrap(), "2λ5");
    assert_eq!(
        p25_delta_descriptor_for_graph_atom(&parsed.graph, &phosphorus.id, locant(2)).unwrap(),
        "2δ2"
    );
}

#[test]
fn p25_7_maximum_noncumulative_bonds_are_a_graph_matching() {
    let cycle = vec![(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0)];
    assert_eq!(
        maximum_noncumulative_double_bond_set(6, &cycle, &Default::default()).unwrap(),
        vec![(0, 1), (2, 3), (4, 5)]
    );
    assert_eq!(
        maximum_noncumulative_double_bond_set(6, &cycle, &std::collections::BTreeSet::from([0]))
            .unwrap()
            .len(),
        2
    );
}

#[test]
fn p25_7_indicated_hydrogen_omission_is_only_a_general_nomenclature_exception() {
    assert!(may_omit_indicated_hydrogen_in_general_nomenclature(
        "indole", true
    ));
    assert!(!may_omit_indicated_hydrogen_in_general_nomenclature(
        "unlisted-parent",
        true
    ));
    assert!(may_omit_indicated_hydrogen_in_general_nomenclature(
        "unlisted-parent",
        false
    ));
}

#[test]
fn p25_3_unprinted_mixed_chalcogen_fusion_uses_the_public_graph_kernel() {
    // P-25.3.1.3/P-25.3.2.4(a)/P-25.3.2.5: this is deliberately not one of
    // the printed source examples. Oxygen makes furan the parent cited last;
    // the descriptor constructs the shared bond in both public directions.
    let name = "selenopheno[2,3-b]furan";
    let parsed = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(parsed.canonical_name, name);
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    assert_eq!(
        structure_to_name(&parsed.graph, &options).unwrap().name,
        name
    );

    let mut reordered = parsed.graph;
    reordered.atoms.reverse();
    reordered.bonds.reverse();
    reordered.components[0].atoms.reverse();
    assert_eq!(structure_to_name(&reordered, &options).unwrap().name, name);

    assert!(
        name_to_structure(&NameInput {
            name: "furo[2,3-b]selenophene".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err()
    );
}

#[test]
fn p25_3_locanted_hantzsch_widman_brackets_are_not_fusion_descriptors() {
    // P-25.3.2.1.2: preferred oxazole/thiazole components keep their
    // heteroatom locants. The parser must distinguish that bracket from the
    // following P-25.3.1.3 fusion descriptor.
    let name = "[1,3]selenazolo[5,4-d][1,3]thiazole";
    let parsed = chemsema_nomenclature::english::advanced::FusedRingName::parse(name).unwrap();
    assert_eq!(parsed.prefixes.len(), 1);
    assert_eq!(parsed.prefixes[0].component, "[1,3]selenazolo");
    assert_eq!(parsed.prefixes[0].descriptor, "5,4-d");
    assert_eq!(parsed.parent, "[1,3]thiazole");
    assert_eq!(parsed.render().unwrap(), name);

    let public = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(public.canonical_name, name);
    assert_eq!(
        structure_to_name(
            &public.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap()
        .name,
        name
    );
}
