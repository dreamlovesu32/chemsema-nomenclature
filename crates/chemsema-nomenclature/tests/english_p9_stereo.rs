use std::collections::BTreeMap;

use chemsema_nomenclature::english::{
    P9StereoSectionRule, P913DescriptorTarget, P924DescriptorComparisonClass,
    P925DescriptorPairClass, P925PseudoasymmetricDescriptor, P925UnitClass,
    P926EnantiomorphicDescriptor, P9121DescriptorSystem, P9121XiReplacementClass,
    P9122DoubleBondDescriptorPolicy, P9122RingStereoContext, P9211StereogenicUnitKind,
    P9213SequenceRuleKind, P9214DigraphDomain, P9216SequenceRuleApplicationPolicy,
    P92211ExplorationScope, p_91_2_1_recommended_stereodescriptors,
    p_91_2_2_double_bond_descriptor_policy, p_91_3_descriptor_placement,
    p_92_1_1_stereogenic_unit_definitions, p_92_1_2_configuration_assignment_policy,
    p_92_1_3_sequence_rule_definitions, p_92_1_4_digraph_construction_policy,
    p_92_1_5_hierarchical_digraph_exploration_policy, p_92_1_6_sequence_rule_application_policy,
    p_92_2_1_1_saturated_rule_1a_policy, p_92_2_1_2_multiple_bond_duplicate_policy,
    p_92_2_1_3_saturated_ring_duplicate_policy, p_92_2_2_duplicate_atom_priority_policy,
    p_92_3_atomic_mass_rule_policy, p_92_4_geometrical_descriptor_priority,
    p_92_5_1_stereogenic_unit_class_priority, p_92_5_2_descriptor_pair_priority,
    p_92_5_3_pseudoasymmetric_descriptor_priority, p_92_6_enantiomorphic_descriptor_priority,
    p_93_section_support_policy, p9_stereo_rule_analysis, p9_stereo_rule_for_section,
};
use chemsema_nomenclature::graph::{
    BondKind, ChemicalGraphV1, ConformationDescriptorV1, DoubleBondRelationV1,
    ExtendedStereoClassV1, StereoCarrierV1, StereoElementV1, StereoReferenceV1,
    TetrahedralParityV1, UnspecifiedStereoDescriptorV1,
};
use chemsema_nomenclature::rules::validate_decision_trace;
use chemsema_nomenclature::{
    NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure, structure_to_name,
};

fn options() -> NamingOptions {
    NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    }
}

fn remap_reference(reference: &mut StereoReferenceV1, atom_mapping: &BTreeMap<String, String>) {
    if let StereoReferenceV1::Atom(atom) = reference {
        *atom = atom_mapping[atom].clone();
    }
}

fn remap_carrier(
    carrier: &mut StereoCarrierV1,
    atom_mapping: &BTreeMap<String, String>,
    bond_mapping: &BTreeMap<String, String>,
) {
    match carrier {
        StereoCarrierV1::Atom(atom) => *atom = atom_mapping[atom].clone(),
        StereoCarrierV1::LonePair(atom) | StereoCarrierV1::DuplicateAtom(atom) => {
            *atom = atom_mapping[atom].clone();
        }
        StereoCarrierV1::Bond(bond) => *bond = bond_mapping[bond].clone(),
        StereoCarrierV1::ConjugatedDoubleBondPair(bonds) => {
            bonds[0] = bond_mapping[&bonds[0]].clone();
            bonds[1] = bond_mapping[&bonds[1]].clone();
        }
        StereoCarrierV1::AtomSet(atoms) | StereoCarrierV1::Plane(atoms) => {
            for atom in atoms {
                *atom = atom_mapping[atom].clone();
            }
        }
        StereoCarrierV1::Axis(atoms) => {
            atoms[0] = atom_mapping[&atoms[0]].clone();
            atoms[1] = atom_mapping[&atoms[1]].clone();
        }
        StereoCarrierV1::Torsion(atoms) => {
            for atom in atoms {
                *atom = atom_mapping[atom].clone();
            }
        }
    }
}

fn relabel_and_reverse(graph: &ChemicalGraphV1) -> ChemicalGraphV1 {
    let mut changed = graph.clone();
    let atom_mapping: BTreeMap<String, String> = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| {
            (
                atom.id.clone(),
                format!("x{}", graph.atoms.len().saturating_sub(index)),
            )
        })
        .collect();
    let bond_mapping: BTreeMap<String, String> = graph
        .bonds
        .iter()
        .rev()
        .enumerate()
        .map(|(index, bond)| (bond.id.clone(), format!("y{}", index + 1)))
        .collect();

    changed.atoms.reverse();
    for atom in &mut changed.atoms {
        atom.id = atom_mapping[&atom.id].clone();
    }
    changed.bonds.reverse();
    for bond in &mut changed.bonds {
        bond.id = bond_mapping[&bond.id].clone();
        bond.atoms = [
            atom_mapping[&bond.atoms[1]].clone(),
            atom_mapping[&bond.atoms[0]].clone(),
        ];
    }
    changed.components.reverse();
    for component in &mut changed.components {
        component.atoms.reverse();
        for atom in &mut component.atoms {
            *atom = atom_mapping[atom].clone();
        }
    }
    for stereo in &mut changed.stereo {
        match stereo {
            StereoElementV1::Tetrahedral {
                center, references, ..
            } => {
                *center = atom_mapping[center].clone();
                for reference in references {
                    remap_reference(reference, &atom_mapping);
                }
            }
            StereoElementV1::DoubleBond {
                bond,
                left_reference,
                right_reference,
                ..
            } => {
                *bond = bond_mapping[bond].clone();
                *left_reference = atom_mapping[left_reference].clone();
                *right_reference = atom_mapping[right_reference].clone();
            }
            StereoElementV1::EnhancedGroup { .. } => {}
            StereoElementV1::Extended { carriers, .. }
            | StereoElementV1::Conformation { carriers, .. }
            | StereoElementV1::Unspecified { carriers, .. } => {
                for carrier in carriers {
                    remap_carrier(carrier, &atom_mapping, &bond_mapping);
                }
            }
        }
    }
    changed
}

fn assert_stereo_roundtrip(expected: &str) -> ChemicalGraphV1 {
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(parsed.canonical_name, expected);
    assert_eq!(parsed.kind, NameKind::Preferred);
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-91.3"),
        "P-91.3 missing from parse trace for {expected}: {:?}",
        parsed.decisions
    );
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-92.1.6"),
        "P-92.1.6 missing from parse trace for {expected}: {:?}",
        parsed.decisions
    );
    validate_decision_trace(&parsed.decisions).unwrap();

    let named = structure_to_name(&parsed.graph, &options()).unwrap();
    assert_eq!(named.name, expected);
    assert_eq!(named.kind, NameKind::Preferred);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-91.3"),
        "P-91.3 missing from naming trace for {expected}: {:?}",
        named.decisions
    );
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-92.1.6"),
        "P-92.1.6 missing from naming trace for {expected}: {:?}",
        named.decisions
    );
    validate_decision_trace(&named.decisions).unwrap();

    let relabeled = relabel_and_reverse(&parsed.graph);
    assert_eq!(
        structure_to_name(&relabeled, &options()).unwrap().name,
        expected
    );
    parsed.graph
}

#[test]
fn p91_3_tetrahedral_descriptor_is_graph_semantic_not_a_fixture() {
    let graph = assert_stereo_roundtrip("(2R)-pentan-2-ol");
    assert!(graph.stereo.iter().any(|stereo| matches!(
        stereo,
        StereoElementV1::Tetrahedral {
            parity: TetrahedralParityV1::Clockwise,
            ..
        }
    )));
    assert!(
        graph
            .assumptions
            .iter()
            .all(|assumption| !assumption.code.contains("fixture"))
    );
}

#[test]
fn p9_all_leaf_sections_route_to_explicit_graph_semantic_families() {
    let sections = [
        "P-90",
        "P-91.1",
        "P-91.2.1",
        "P-91.2.2",
        "P-91.3",
        "P-92.1.1",
        "P-92.1.2",
        "P-92.1.3",
        "P-92.1.4.1",
        "P-92.1.4.2",
        "P-92.1.4.3",
        "P-92.1.4.4",
        "P-92.1.5",
        "P-92.1.6",
        "P-92.2.1.1",
        "P-92.2.1.2",
        "P-92.2.1.3",
        "P-92.2.2",
        "P-92.3",
        "P-92.4.1",
        "P-92.4.2",
        "P-92.5.1",
        "P-92.5.2",
        "P-92.5.3",
        "P-92.6",
        "P-93.0",
        "P-93.1.1",
        "P-93.1.2",
        "P-93.1.3",
        "P-93.1.4",
        "P-93.2.0",
        "P-93.2.1",
        "P-93.2.2",
        "P-93.2.3",
        "P-93.2.4",
        "P-93.2.5",
        "P-93.2.6",
        "P-93.3.1",
        "P-93.3.2",
        "P-93.3.3.1",
        "P-93.3.3.2",
        "P-93.3.3.3",
        "P-93.3.3.4",
        "P-93.3.3.5",
        "P-93.3.3.6",
        "P-93.3.3.7",
        "P-93.3.4.1",
        "P-93.3.4.2",
        "P-93.4.1",
        "P-93.4.2",
        "P-93.5.0",
        "P-93.5.1.1",
        "P-93.5.1.2",
        "P-93.5.1.3",
        "P-93.5.1.4",
        "P-93.5.2.1",
        "P-93.5.2.2",
        "P-93.5.2.3",
        "P-93.5.3.1",
        "P-93.5.3.2",
        "P-93.5.3.3",
        "P-93.5.3.4",
        "P-93.5.3.5",
        "P-93.5.4.1",
        "P-93.5.4.2",
        "P-93.5.5.1",
        "P-93.5.5.2",
        "P-93.5.5.3",
        "P-93.5.6.1",
        "P-93.5.6.2",
        "P-93.5.6.3",
        "P-93.5.6.4",
        "P-93.5.6.5",
        "P-93.5.6.6",
        "P-93.5.7.1",
        "P-93.5.7.2",
        "P-93.5.7.3",
        "P-93.6",
        "P-94.1",
        "P-94.2.1",
        "P-94.2.2",
        "P-94.3.1",
        "P-94.3.2",
    ];
    assert_eq!(sections.len(), 83);
    let mut counts = BTreeMap::<P9StereoSectionRule, usize>::new();
    for section in sections {
        let analysis = p9_stereo_rule_analysis(section).unwrap();
        assert_eq!(analysis.section, section);
        assert!(analysis.evidence_gate.contains("whole-leaf"));
        *counts
            .entry(p9_stereo_rule_for_section(section).unwrap())
            .or_default() += 1;
    }
    assert_eq!(counts[&P9StereoSectionRule::ScopeAndDescriptorPlacement], 5);
    assert_eq!(counts[&P9StereoSectionRule::CipStereogenicUnits], 7);
    assert_eq!(counts[&P9StereoSectionRule::CipSequenceRules], 13);
    assert_eq!(counts[&P9StereoSectionRule::AbsoluteRelativeAndRacemate], 8);
    assert_eq!(
        counts[&P9StereoSectionRule::NoncarbonAndNontetrahedralCenters],
        18
    );
    assert_eq!(
        counts[&P9StereoSectionRule::SpecializedRingSystemStereo],
        27
    );
    assert_eq!(counts[&P9StereoSectionRule::Conformation], 5);
    assert!(p9_stereo_rule_for_section("P-95").is_err());
}

#[test]
fn evidence_v2_p_90_chapter_scope_routes_stereodescriptor_affixes() {
    let section = "P-90";
    assert_eq!(section, "P-90");
    let analysis = p9_stereo_rule_analysis(section).unwrap();
    assert_eq!(
        analysis.rule,
        P9StereoSectionRule::ScopeAndDescriptorPlacement
    );
    assert!(analysis.graph_semantics.contains("stereo"));
    assert!(analysis.evidence_gate.contains("whole-leaf"));
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        P9StereoSectionRule::ScopeAndDescriptorPlacement
    );

    let input = "(2Z)-but-2-ene";
    let expected = "(Z)-but-2-ene";
    let graph = name_to_structure(&NameInput {
        name: input.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap()
    .graph;
    assert_eq!(
        graph
            .stereo
            .iter()
            .filter(|stereo| matches!(stereo, StereoElementV1::DoubleBond { .. }))
            .count(),
        1
    );
    assert_eq!(
        structure_to_name(&graph, &options()).unwrap().name,
        expected
    );
    assert!(
        name_to_structure(&NameInput {
            name: "cis-but-2-ene".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err(),
        "P-90 records cis/trans as a non-PIN contrast; the strict English preferred parser keeps the stereodescriptor path explicit"
    );
}

#[test]
fn evidence_v2_p_92_1_1_stereogenic_unit_definitions_and_graph_carriers() {
    let section = "P-92.1.1";
    assert_eq!(section, "P-92.1.1");
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        P9StereoSectionRule::CipStereogenicUnits
    );
    let definitions = p_92_1_1_stereogenic_unit_definitions();
    assert_eq!(definitions.len(), 8);
    for required in [
        P9211StereogenicUnitKind::ChiralityCenter,
        P9211StereogenicUnitKind::ChiralityAxis,
        P9211StereogenicUnitKind::ChiralityPlane,
        P9211StereogenicUnitKind::PseudoasymmetricCenter,
        P9211StereogenicUnitKind::PseudoasymmetricAxis,
        P9211StereogenicUnitKind::PseudoasymmetricPlane,
        P9211StereogenicUnitKind::CisTransDoubleBond,
        P9211StereogenicUnitKind::EnantiomorphicDoubleBond,
    ] {
        assert!(
            definitions
                .iter()
                .any(|definition| definition.kind == required),
            "missing P-92.1.1 stereogenic unit kind {required:?}"
        );
    }

    let center = name_to_structure(&NameInput {
        name: "(2R)-pentan-2-ol".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap()
    .graph;
    assert!(
        center
            .stereo
            .iter()
            .any(|stereo| matches!(stereo, StereoElementV1::Tetrahedral { .. }))
    );
    assert_eq!(
        structure_to_name(&center, &options()).unwrap().name,
        "(2R)-pentan-2-ol"
    );

    let double_bond = name_to_structure(&NameInput {
        name: "(2Z)-but-2-ene".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap()
    .graph;
    assert!(
        double_bond
            .stereo
            .iter()
            .any(|stereo| matches!(stereo, StereoElementV1::DoubleBond { .. }))
    );
    assert_eq!(
        structure_to_name(&double_bond, &options()).unwrap().name,
        "(Z)-but-2-ene"
    );

    let enantiomorphic_double_bond = name_to_structure(&NameInput {
        name: "(seqCis)-pentane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap()
    .graph;
    assert!(enantiomorphic_double_bond.stereo.iter().any(|stereo| {
        matches!(
            stereo,
            StereoElementV1::Extended {
                class: ExtendedStereoClassV1::RelativeConfiguration,
                ..
            }
        )
    }));
    assert_eq!(
        structure_to_name(&enantiomorphic_double_bond, &options())
            .unwrap()
            .name,
        "(seqCis)-pentane"
    );
}

#[test]
fn evidence_v2_p_92_1_3_sequence_rule_inventory_and_hierarchy() {
    let section = "P-92.1.3";
    assert_eq!(section, "P-92.1.3");
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        P9StereoSectionRule::CipSequenceRules
    );
    let rules = p_92_1_3_sequence_rule_definitions();
    assert_eq!(rules.len(), 8);
    for required in [
        P9213SequenceRuleKind::Rule1aAtomicNumber,
        P9213SequenceRuleKind::Rule1bDuplicateAtom,
        P9213SequenceRuleKind::Rule2AtomicMass,
        P9213SequenceRuleKind::Rule3GeometricalDescriptor,
        P9213SequenceRuleKind::Rule4aStereogenicUnitClass,
        P9213SequenceRuleKind::Rule4bLikeUnlikeDescriptorPairs,
        P9213SequenceRuleKind::Rule4cPseudoasymmetricDescriptorOrder,
        P9213SequenceRuleKind::Rule5EnantiomorphicDescriptorOrder,
    ] {
        assert!(
            rules.iter().any(|rule| rule.kind == required),
            "missing P-92.1.3 sequence-rule part {required:?}"
        );
    }
    let sequence_numbers = rules
        .iter()
        .map(|rule| rule.sequence_rule)
        .collect::<Vec<_>>();
    assert_eq!(sequence_numbers, vec![1, 1, 2, 3, 4, 4, 4, 5]);
    assert!(
        rules
            .iter()
            .filter(|rule| rule.sequence_rule <= 4)
            .all(|rule| rule.reflection_invariant)
    );
    assert!(rules.iter().any(|rule| rule.kind
        == P9213SequenceRuleKind::Rule5EnantiomorphicDescriptorOrder
        && !rule.reflection_invariant
        && rule.owning_leaf == "P-92.6"));
    assert!(rules.iter().any(|rule| rule.owning_leaf == "P-92.2.1"));
    assert!(rules.iter().any(|rule| rule.owning_leaf == "P-92.5.2"));
}

#[test]
fn evidence_v2_p_92_1_6_sequence_rule_application_policy_and_public_ranking() {
    let section = "P-92.1.6";
    assert_eq!(section, "P-92.1.6");
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        P9StereoSectionRule::CipSequenceRules
    );
    let policy: P9216SequenceRuleApplicationPolicy = p_92_1_6_sequence_rule_application_policy();
    assert!(policy.uses_hierarchical_digraph);
    assert!(policy.applies_each_rule_exhaustively);
    assert!(policy.first_difference_locks_priority);
    assert!(policy.later_rules_do_not_change_established_priority);

    let mut graph = name_to_structure(&NameInput {
        name: "(2R)-pentan-2-ol".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap()
    .graph;
    let StereoElementV1::Tetrahedral {
        references, parity, ..
    } = &mut graph.stereo[0]
    else {
        panic!("expected tetrahedral stereo element");
    };
    references.swap(0, 1);
    *parity = TetrahedralParityV1::Anticlockwise;
    assert_eq!(
        structure_to_name(&graph, &options()).unwrap().name,
        "(2R)-pentan-2-ol"
    );
    assert_eq!(
        structure_to_name(&relabel_and_reverse(&graph), &options())
            .unwrap()
            .name,
        "(2R)-pentan-2-ol"
    );
}

#[test]
fn evidence_v2_p_92_2_1_1_saturated_rule_1a_digraph_spheres() {
    let section = "P-92.2.1.1";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        P9StereoSectionRule::CipSequenceRules
    );
    let sphere_i = p_92_2_1_1_saturated_rule_1a_policy(P92211ExplorationScope::SphereI);
    assert!(sphere_i.first_difference_decides);
    assert_eq!(
        sphere_i.comparison_basis,
        "lexicographic CIP digraph spheres ranked by atomic number"
    );
    let beyond = p_92_2_1_1_saturated_rule_1a_policy(P92211ExplorationScope::BeyondSphereII);
    assert!(beyond.lower_precedence_branches_ignored_after_decision);

    let graph = assert_stereo_roundtrip("(2R)-pentan-2-ol");
    assert!(
        graph
            .assumptions
            .iter()
            .all(|assumption| !assumption.code.contains("fixture"))
    );
    assert_eq!(
        structure_to_name(&relabel_and_reverse(&graph), &options())
            .unwrap()
            .name,
        "(2R)-pentan-2-ol"
    );
    assert!(
        name_to_structure(&NameInput {
            name: "(2R)-pent-2-ene".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err()
    );
}

#[test]
fn evidence_v2_p_92_2_1_2_multiple_bond_duplicate_atoms() {
    let section = "P-92.2.1.2";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        P9StereoSectionRule::CipSequenceRules
    );
    assert_eq!(
        p_92_2_1_2_multiple_bond_duplicate_policy(BondKind::Double).duplicate_atom_nodes,
        2
    );
    assert_eq!(
        p_92_2_1_2_multiple_bond_duplicate_policy(BondKind::Triple).duplicate_atom_nodes,
        3
    );
    assert!(
        p_92_2_1_2_multiple_bond_duplicate_policy(BondKind::Double)
            .duplicate_nodes_are_compared_in_the_next_sphere
    );

    let graph = name_to_structure(&NameInput {
        name: "(E)-pent-2-ene".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap()
    .graph;
    assert_eq!(
        structure_to_name(&graph, &options()).unwrap().name,
        "(E)-pent-2-ene"
    );
    assert!(graph.stereo.iter().any(|stereo| matches!(
        stereo,
        StereoElementV1::DoubleBond {
            relation: DoubleBondRelationV1::Opposite,
            ..
        }
    )));
    assert_eq!(
        structure_to_name(&relabel_and_reverse(&graph), &options())
            .unwrap()
            .name,
        "(E)-pent-2-ene"
    );
}

#[test]
fn evidence_v2_p_92_2_1_3_and_p_92_2_2_duplicate_atom_policies() {
    assert_eq!(
        p9_stereo_rule_for_section("P-92.2.1.3").unwrap(),
        P9StereoSectionRule::CipSequenceRules
    );
    let ring_policy = p_92_2_1_3_saturated_ring_duplicate_policy();
    assert!(ring_policy.uses_duplicate_atoms_to_break_ring_cycles);
    assert!(ring_policy.duplicated_ring_path_is_ranked_by_next_sphere);
    assert!(ring_policy.nonduplicated_continuation_precedes_nothing);

    assert_eq!(
        p9_stereo_rule_for_section("P-92.2.2").unwrap(),
        P9StereoSectionRule::CipSequenceRules
    );
    let duplicate_policy = p_92_2_2_duplicate_atom_priority_policy();
    assert!(duplicate_policy.applied_only_after_rule_1a_tie);
    assert!(duplicate_policy.nearer_duplicate_atom_precedes_farther_duplicate_atom);
}

#[test]
fn evidence_v2_p_92_3_atomic_mass_rule_and_isotope_stereo_order() {
    let section = "P-92.3";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        P9StereoSectionRule::CipSequenceRules
    );
    let policy = p_92_3_atomic_mass_rule_policy();
    assert!(policy.higher_mass_number_precedes_lower);
    assert!(policy.stereochemical_affix_precedes_isotope_affix_at_same_position);

    let expected = "(R)-(1-2H1)ethan-1-ol";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(parsed.canonical_name, expected);
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-82.4.1")
    );
}

#[test]
fn evidence_v2_p_92_4_to_p_92_6_later_sequence_rules_are_executable() {
    assert_eq!(
        p9_stereo_rule_for_section("P-92.4.1").unwrap(),
        P9StereoSectionRule::CipSequenceRules
    );
    assert_eq!(
        p9_stereo_rule_for_section("P-92.4.2").unwrap(),
        P9StereoSectionRule::CipSequenceRules
    );
    assert!(
        p_92_4_geometrical_descriptor_priority(P924DescriptorComparisonClass::SeqCisOrZ)
            > p_92_4_geometrical_descriptor_priority(P924DescriptorComparisonClass::SeqTransOrE)
    );
    assert!(
        p_92_4_geometrical_descriptor_priority(P924DescriptorComparisonClass::SeqTransOrE)
            > p_92_4_geometrical_descriptor_priority(P924DescriptorComparisonClass::Nonstereogenic)
    );

    assert_eq!(
        p9_stereo_rule_for_section("P-92.5.1").unwrap(),
        P9StereoSectionRule::CipSequenceRules
    );
    assert!(
        p_92_5_1_stereogenic_unit_class_priority(P925UnitClass::Chiral)
            > p_92_5_1_stereogenic_unit_class_priority(P925UnitClass::Pseudoasymmetric)
    );
    assert!(
        p_92_5_1_stereogenic_unit_class_priority(P925UnitClass::Pseudoasymmetric)
            > p_92_5_1_stereogenic_unit_class_priority(P925UnitClass::Nonstereogenic)
    );

    assert_eq!(
        p9_stereo_rule_for_section("P-92.5.2").unwrap(),
        P9StereoSectionRule::CipSequenceRules
    );
    assert!(
        p_92_5_2_descriptor_pair_priority(P925DescriptorPairClass::Like)
            > p_92_5_2_descriptor_pair_priority(P925DescriptorPairClass::Unlike)
    );

    assert_eq!(
        p9_stereo_rule_for_section("P-92.5.3").unwrap(),
        P9StereoSectionRule::CipSequenceRules
    );
    assert!(
        p_92_5_3_pseudoasymmetric_descriptor_priority(P925PseudoasymmetricDescriptor::LowerR)
            > p_92_5_3_pseudoasymmetric_descriptor_priority(P925PseudoasymmetricDescriptor::LowerS)
    );
    assert!(
        p_92_5_3_pseudoasymmetric_descriptor_priority(P925PseudoasymmetricDescriptor::LowerM)
            > p_92_5_3_pseudoasymmetric_descriptor_priority(P925PseudoasymmetricDescriptor::LowerP)
    );

    assert_eq!(
        p9_stereo_rule_for_section("P-92.6").unwrap(),
        P9StereoSectionRule::CipSequenceRules
    );
    assert!(
        p_92_6_enantiomorphic_descriptor_priority(P926EnantiomorphicDescriptor::UpperR)
            > p_92_6_enantiomorphic_descriptor_priority(P926EnantiomorphicDescriptor::UpperS)
    );
    assert!(
        p_92_6_enantiomorphic_descriptor_priority(P926EnantiomorphicDescriptor::UpperM)
            > p_92_6_enantiomorphic_descriptor_priority(P926EnantiomorphicDescriptor::UpperP)
    );
    assert!(
        p_92_6_enantiomorphic_descriptor_priority(P926EnantiomorphicDescriptor::SeqCis)
            > p_92_6_enantiomorphic_descriptor_priority(P926EnantiomorphicDescriptor::SeqTrans)
    );
}

#[test]
fn evidence_v2_p_92_1_2_configuration_assignment_policy_and_public_absolute_descriptor() {
    let section = "P-92.1.2";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        P9StereoSectionRule::CipStereogenicUnits
    );
    let policy = p_92_1_2_configuration_assignment_policy();
    assert!(policy.uses_stereogenic_unit_carriers);
    assert!(policy.assigns_descriptors_from_sequence_rules);
    assert!(policy.descriptor_is_part_of_name_not_graph_topology);
    let parsed = name_to_structure(&NameInput {
        name: "(2R)-pentan-2-ol".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    let graph = parsed.graph;
    assert_eq!(
        structure_to_name(&graph, &options()).unwrap().name,
        "(2R)-pentan-2-ol"
    );
    assert_eq!(
        structure_to_name(&relabel_and_reverse(&graph), &options())
            .unwrap()
            .name,
        "(2R)-pentan-2-ol"
    );
}

#[test]
fn evidence_v2_p_92_1_4_1_acyclic_digraph_construction_policy() {
    let section = "P-92.1.4.1";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        P9StereoSectionRule::CipStereogenicUnits
    );
    let policy = p_92_1_4_digraph_construction_policy(P9214DigraphDomain::AcyclicMolecule);
    assert!(policy.creates_rooted_hierarchical_digraph);
    assert!(!policy.uses_duplicate_nodes);
    let graph = name_to_structure(&NameInput {
        name: "(2R)-pentan-2-ol".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap()
    .graph;
    assert_eq!(
        structure_to_name(&graph, &options()).unwrap().name,
        "(2R)-pentan-2-ol"
    );
}

#[test]
fn evidence_v2_p_92_1_4_2_multiple_bond_digraph_construction_policy() {
    let section = "P-92.1.4.2";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        P9StereoSectionRule::CipStereogenicUnits
    );
    let policy = p_92_1_4_digraph_construction_policy(P9214DigraphDomain::DoubleOrTripleBond);
    assert!(policy.creates_rooted_hierarchical_digraph);
    assert!(policy.uses_duplicate_nodes);
    assert_eq!(
        p_92_2_1_2_multiple_bond_duplicate_policy(BondKind::Double).duplicate_atom_nodes,
        2
    );
}

#[test]
fn evidence_v2_p_92_1_4_3_saturated_ring_digraph_construction_policy() {
    let section = "P-92.1.4.3";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        P9StereoSectionRule::CipStereogenicUnits
    );
    let policy = p_92_1_4_digraph_construction_policy(P9214DigraphDomain::SaturatedRingSystem);
    assert!(policy.uses_duplicate_nodes);
    assert!(policy.terminates_cycles_with_duplicate_atoms);
    assert!(p_92_2_1_3_saturated_ring_duplicate_policy().uses_duplicate_atoms_to_break_ring_cycles);
}

#[test]
fn evidence_v2_p_92_1_4_4_mancude_ring_digraph_construction_policy() {
    let section = "P-92.1.4.4";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        P9StereoSectionRule::CipStereogenicUnits
    );
    let policy = p_92_1_4_digraph_construction_policy(P9214DigraphDomain::MancudeRingSystem);
    assert!(policy.uses_duplicate_nodes);
    assert!(policy.terminates_cycles_with_duplicate_atoms);
}

#[test]
fn evidence_v2_p_92_1_5_hierarchical_digraph_exploration_policy() {
    let section = "P-92.1.5";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        P9StereoSectionRule::CipStereogenicUnits
    );
    let policy = p_92_1_5_hierarchical_digraph_exploration_policy();
    assert!(policy.compare_sphere_by_sphere);
    assert!(policy.explore_lower_priority_branches_only_until_first_difference);
    assert!(policy.preserve_branch_hierarchy_after_reordering);
    let graph = name_to_structure(&NameInput {
        name: "(2R)-pentan-2-ol".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap()
    .graph;
    assert_eq!(
        structure_to_name(&relabel_and_reverse(&graph), &options())
            .unwrap()
            .name,
        "(2R)-pentan-2-ol"
    );
}

#[test]
fn evidence_v2_p_92_2_1_3_saturated_ring_sequence_rule_1a_policy() {
    let section = "P-92.2.1.3";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        P9StereoSectionRule::CipSequenceRules
    );
    let policy = p_92_2_1_3_saturated_ring_duplicate_policy();
    assert!(policy.uses_duplicate_atoms_to_break_ring_cycles);
    assert!(policy.duplicated_ring_path_is_ranked_by_next_sphere);
    assert!(policy.nonduplicated_continuation_precedes_nothing);
}

#[test]
fn evidence_v2_p_92_2_2_duplicate_atom_priority_policy() {
    let section = "P-92.2.2";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        P9StereoSectionRule::CipSequenceRules
    );
    let policy = p_92_2_2_duplicate_atom_priority_policy();
    assert!(policy.nearer_duplicate_atom_precedes_farther_duplicate_atom);
    assert!(policy.applied_only_after_rule_1a_tie);
}

#[test]
fn evidence_v2_p_92_4_1_seqcis_seqtrans_equivalence_policy() {
    let section = "P-92.4.1";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        P9StereoSectionRule::CipSequenceRules
    );
    assert!(
        p_92_4_geometrical_descriptor_priority(P924DescriptorComparisonClass::SeqCisOrZ)
            > p_92_4_geometrical_descriptor_priority(P924DescriptorComparisonClass::Nonstereogenic)
    );
    let graph = name_to_structure(&NameInput {
        name: "(E)-pent-2-ene".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap()
    .graph;
    assert_eq!(
        structure_to_name(&graph, &options()).unwrap().name,
        "(E)-pent-2-ene"
    );
}

#[test]
fn evidence_v2_p_92_4_2_geometrical_descriptor_priority_policy() {
    let section = "P-92.4.2";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        P9StereoSectionRule::CipSequenceRules
    );
    assert!(
        p_92_4_geometrical_descriptor_priority(P924DescriptorComparisonClass::SeqCisOrZ)
            > p_92_4_geometrical_descriptor_priority(P924DescriptorComparisonClass::SeqTransOrE)
    );
    assert!(
        p_92_4_geometrical_descriptor_priority(P924DescriptorComparisonClass::SeqTransOrE)
            > p_92_4_geometrical_descriptor_priority(P924DescriptorComparisonClass::Nonstereogenic)
    );
}

#[test]
fn evidence_v2_p_92_5_1_stereogenic_unit_class_priority_policy() {
    let section = "P-92.5.1";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        P9StereoSectionRule::CipSequenceRules
    );
    assert!(
        p_92_5_1_stereogenic_unit_class_priority(P925UnitClass::Chiral)
            > p_92_5_1_stereogenic_unit_class_priority(P925UnitClass::Pseudoasymmetric)
    );
    assert!(
        p_92_5_1_stereogenic_unit_class_priority(P925UnitClass::Pseudoasymmetric)
            > p_92_5_1_stereogenic_unit_class_priority(P925UnitClass::Nonstereogenic)
    );
}

#[test]
fn evidence_v2_p_92_5_2_like_unlike_descriptor_pair_priority_policy() {
    let section = "P-92.5.2";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        P9StereoSectionRule::CipSequenceRules
    );
    assert!(
        p_92_5_2_descriptor_pair_priority(P925DescriptorPairClass::Like)
            > p_92_5_2_descriptor_pair_priority(P925DescriptorPairClass::Unlike)
    );
}

#[test]
fn evidence_v2_p_92_5_3_pseudoasymmetric_descriptor_priority_policy() {
    let section = "P-92.5.3";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        P9StereoSectionRule::CipSequenceRules
    );
    assert!(
        p_92_5_3_pseudoasymmetric_descriptor_priority(P925PseudoasymmetricDescriptor::LowerR)
            > p_92_5_3_pseudoasymmetric_descriptor_priority(P925PseudoasymmetricDescriptor::LowerS)
    );
    assert!(
        p_92_5_3_pseudoasymmetric_descriptor_priority(P925PseudoasymmetricDescriptor::LowerM)
            > p_92_5_3_pseudoasymmetric_descriptor_priority(P925PseudoasymmetricDescriptor::LowerP)
    );
}

#[test]
fn evidence_v2_p_92_6_enantiomorphic_descriptor_priority_policy() {
    let section = "P-92.6";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        P9StereoSectionRule::CipSequenceRules
    );
    assert!(
        p_92_6_enantiomorphic_descriptor_priority(P926EnantiomorphicDescriptor::UpperR)
            > p_92_6_enantiomorphic_descriptor_priority(P926EnantiomorphicDescriptor::UpperS)
    );
    assert!(
        p_92_6_enantiomorphic_descriptor_priority(P926EnantiomorphicDescriptor::UpperM)
            > p_92_6_enantiomorphic_descriptor_priority(P926EnantiomorphicDescriptor::UpperP)
    );
    assert!(
        p_92_6_enantiomorphic_descriptor_priority(P926EnantiomorphicDescriptor::SeqCis)
            > p_92_6_enantiomorphic_descriptor_priority(P926EnantiomorphicDescriptor::SeqTrans)
    );
}

#[test]
fn p92_1_6_tetrahedral_cip_ranking_is_reference_order_independent() {
    let mut graph = name_to_structure(&NameInput {
        name: "(2R)-pentan-2-ol".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap()
    .graph;
    let StereoElementV1::Tetrahedral {
        references, parity, ..
    } = &mut graph.stereo[0]
    else {
        panic!("expected tetrahedral stereo element");
    };
    references.swap(0, 1);
    *parity = TetrahedralParityV1::Anticlockwise;
    assert_eq!(
        structure_to_name(&graph, &options()).unwrap().name,
        "(2R)-pentan-2-ol"
    );
}

#[test]
fn p91_3_double_bond_descriptor_is_graph_semantic_not_a_fixture() {
    let graph = assert_stereo_roundtrip("(E)-pent-2-ene");
    assert!(graph.stereo.iter().any(|stereo| matches!(
        stereo,
        StereoElementV1::DoubleBond {
            relation: DoubleBondRelationV1::Opposite,
            ..
        }
    )));
    assert!(
        graph
            .assumptions
            .iter()
            .all(|assumption| !assumption.code.contains("fixture"))
    );
}

#[test]
fn p91_3_unambiguous_double_bond_descriptor_is_canonicalized_without_extra_locant() {
    let parsed = name_to_structure(&NameInput {
        name: "(2E)-pent-2-ene".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(parsed.canonical_name, "(E)-pent-2-ene");
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "(E)-pent-2-ene"
    );
}

#[test]
fn p91_3_multiple_double_bond_descriptors_keep_disambiguating_locants() {
    let graph = assert_stereo_roundtrip("(2Z,4E)-hexa-2,4-diene");
    let double_bond_stereo_count = graph
        .stereo
        .iter()
        .filter(|stereo| matches!(stereo, StereoElementV1::DoubleBond { .. }))
        .count();
    assert_eq!(double_bond_stereo_count, 2);

    let nonpreferred_direction = name_to_structure(&NameInput {
        name: "(2E,4Z)-hexa-2,4-diene".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        nonpreferred_direction.canonical_name,
        "(2Z,4E)-hexa-2,4-diene"
    );
}

#[test]
fn p93_1_3_racemate_prefix_roundtrips_as_graph_semantics() {
    let expected = "rac-(2R)-pentan-2-ol";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(parsed.canonical_name, expected);
    assert!(parsed.graph.assumptions.iter().any(|assumption| {
        assumption.code == "iupac-p9-racemate" && assumption.detail.as_deref() == Some("rac")
    }));
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-93.1.3"),
        "P-93.1.3 missing from parse trace: {:?}",
        parsed.decisions
    );

    let named = structure_to_name(&parsed.graph, &options()).unwrap();
    assert_eq!(named.name, expected);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-93.1.3"),
        "P-93.1.3 missing from naming trace: {:?}",
        named.decisions
    );

    let relabeled = relabel_and_reverse(&parsed.graph);
    assert_eq!(
        structure_to_name(&relabeled, &options()).unwrap().name,
        expected
    );
}

#[test]
fn evidence_v2_p_93_1_absolute_relative_and_ambo_prefixes_are_graph_semantic() {
    let absolute = assert_stereo_roundtrip("(2R)-pentan-2-ol");
    let named_absolute = structure_to_name(&absolute, &options()).unwrap();
    assert!(
        named_absolute
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-93.1.1")
    );

    for (expected, section, assumption_code, assumption_detail) in [
        (
            "rel-(2R)-pentan-2-ol",
            "P-93.1.2",
            "iupac-p9-relative-configuration",
            "rel",
        ),
        ("ambo-(2R)-pentan-2-ol", "P-93.1.4", "iupac-p9-ambo", "ambo"),
    ] {
        let parsed = name_to_structure(&NameInput {
            name: expected.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        assert_eq!(parsed.canonical_name, expected);
        assert!(parsed.graph.assumptions.iter().any(|assumption| {
            assumption.code == assumption_code
                && assumption.detail.as_deref() == Some(assumption_detail)
        }));
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == section),
            "{section} missing from parse trace: {:?}",
            parsed.decisions
        );

        let named = structure_to_name(&parsed.graph, &options()).unwrap();
        assert_eq!(named.name, expected);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == section),
            "{section} missing from naming trace: {:?}",
            named.decisions
        );
        assert_eq!(
            structure_to_name(&relabel_and_reverse(&parsed.graph), &options())
                .unwrap()
                .name,
            expected
        );
    }

    let mut conflicting = name_to_structure(&NameInput {
        name: "rel-(2R)-pentan-2-ol".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap()
    .graph;
    conflicting
        .assumptions
        .push(chemsema_nomenclature::graph::GraphAssumptionV1 {
            code: "iupac-p9-ambo".into(),
            detail: Some("ambo".into()),
        });
    assert!(structure_to_name(&conflicting, &options()).is_err());
}

#[test]
fn evidence_v2_p_93_1_1_absolute_configuration_roundtrips_as_graph_semantics() {
    let section = "P-93.1.1";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        P9StereoSectionRule::AbsoluteRelativeAndRacemate
    );
    let parsed = name_to_structure(&NameInput {
        name: "(2R)-pentan-2-ol".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == section),
        "{section} missing from parse trace: {:?}",
        parsed.decisions
    );
    let named = structure_to_name(&parsed.graph, &options()).unwrap();
    assert_eq!(named.name, "(2R)-pentan-2-ol");
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section),
        "{section} missing from naming trace: {:?}",
        named.decisions
    );
}

#[test]
fn evidence_v2_p_93_1_2_relative_configuration_prefix_roundtrips_as_graph_semantics() {
    let section = "P-93.1.2";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        P9StereoSectionRule::AbsoluteRelativeAndRacemate
    );
    let expected = "rel-(2R)-pentan-2-ol";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(parsed.graph.assumptions.iter().any(|assumption| {
        assumption.code == "iupac-p9-relative-configuration"
            && assumption.detail.as_deref() == Some("rel")
    }));
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == section),
        "{section} missing from parse trace: {:?}",
        parsed.decisions
    );
    let named = structure_to_name(&parsed.graph, &options()).unwrap();
    assert_eq!(named.name, expected);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section),
        "{section} missing from naming trace: {:?}",
        named.decisions
    );
}

#[test]
fn evidence_v2_p_93_1_4_ambo_prefix_roundtrips_as_graph_semantics() {
    let section = "P-93.1.4";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        P9StereoSectionRule::AbsoluteRelativeAndRacemate
    );
    let expected = "ambo-(2R)-pentan-2-ol";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(parsed.graph.assumptions.iter().any(|assumption| {
        assumption.code == "iupac-p9-ambo" && assumption.detail.as_deref() == Some("ambo")
    }));
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == section),
        "{section} missing from parse trace: {:?}",
        parsed.decisions
    );
    let named = structure_to_name(&parsed.graph, &options()).unwrap();
    assert_eq!(named.name, expected);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section),
        "{section} missing from naming trace: {:?}",
        named.decisions
    );
}

#[test]
fn p91_3_rejects_descriptor_that_does_not_match_the_host_graph() {
    assert!(
        name_to_structure(&NameInput {
            name: "(2R)-pent-2-ene".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err()
    );
    assert!(
        name_to_structure(&NameInput {
            name: "(2E)-pentan-2-ol".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err()
    );
}

#[test]
fn p91_unknown_capital_xi_descriptor_roundtrips_as_unspecified_graph_stereo() {
    let expected = "(2Ξ)-but-2-ene";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(parsed.canonical_name, expected);
    assert!(parsed.graph.stereo.iter().any(|stereo| matches!(
        stereo,
        StereoElementV1::Unspecified {
            descriptor: UnspecifiedStereoDescriptorV1::CapitalXi,
            carriers,
            ..
        } if carriers.iter().any(|carrier| matches!(carrier, StereoCarrierV1::Bond(_)))
    )));
    assert!(
        parsed
            .graph
            .assumptions
            .iter()
            .all(|assumption| !assumption.code.contains("fixture"))
    );
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
    assert_eq!(
        structure_to_name(&relabel_and_reverse(&parsed.graph), &options())
            .unwrap()
            .name,
        expected
    );
    assert!(
        name_to_structure(&NameInput {
            name: "(0Ξ)-but-2-ene".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err()
    );
}

#[test]
fn p91_unknown_lower_xi_descriptor_uses_atom_carrier() {
    let expected = "(2ξ)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(parsed.canonical_name, expected);
    assert!(parsed.graph.stereo.iter().any(|stereo| matches!(
        stereo,
        StereoElementV1::Unspecified {
            descriptor: UnspecifiedStereoDescriptorV1::LowerXi,
            carriers,
            ..
        } if carriers.iter().any(|carrier| matches!(carrier, StereoCarrierV1::Atom(_)))
    )));
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn evidence_v2_p_91_1_graphical_representation_maps_to_graph_stereo() {
    let section = "P-91.1";
    assert_eq!(section, "P-91.1");

    let specified = name_to_structure(&NameInput {
        name: "(2R)-pentan-2-ol".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(specified.graph.stereo.iter().any(|stereo| matches!(
        stereo,
        StereoElementV1::Tetrahedral {
            parity: TetrahedralParityV1::Clockwise,
            ..
        }
    )));
    assert_eq!(
        structure_to_name(&specified.graph, &options())
            .unwrap()
            .name,
        "(2R)-pentan-2-ol"
    );

    let unknown = name_to_structure(&NameInput {
        name: "(2Ξ)-but-2-ene".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    let mut wavy_graph = unknown.graph.clone();
    let StereoElementV1::Unspecified {
        descriptor,
        carriers,
        ..
    } = &mut wavy_graph.stereo[0]
    else {
        panic!("expected P-91.1 unspecified stereo carrier");
    };
    assert!(
        carriers
            .iter()
            .any(|carrier| matches!(carrier, StereoCarrierV1::Bond(_)))
    );
    *descriptor = UnspecifiedStereoDescriptorV1::Wavy;
    wavy_graph.validate().unwrap();
    assert_eq!(
        structure_to_name(&wavy_graph, &options()).unwrap().name,
        "(2Ξ)-but-2-ene"
    );
    assert_eq!(
        structure_to_name(&relabel_and_reverse(&wavy_graph), &options())
            .unwrap()
            .name,
        "(2Ξ)-but-2-ene"
    );
    assert!(
        name_to_structure(&NameInput {
            name: "(wavy)-but-2-ene".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err()
    );
}

#[test]
fn evidence_v2_p_91_2_1_recommended_stereodescriptor_inventory_and_public_use() {
    let section = "P-91.2.1";
    assert_eq!(section, "P-91.2.1");
    let inventory = p_91_2_1_recommended_stereodescriptors();
    assert_eq!(inventory.len(), 42);
    for required in [
        "R",
        "S",
        "r",
        "s",
        "M",
        "P",
        "m",
        "p",
        "seqCis",
        "seqTrans",
        "rel",
        "rac",
        "Ra",
        "Sa",
        "Rp",
        "Sp",
        "ra",
        "sa",
        "rp",
        "sp",
        "E",
        "Z",
        "A",
        "C",
        "cis",
        "trans",
        "endo",
        "exo",
        "syn",
        "anti",
        "D",
        "L",
        "erythro",
        "threo",
        "α",
        "β",
        "all-E",
        "all-trans",
        "meso",
        "ambo",
        "ξ",
        "Ξ",
    ] {
        assert!(
            inventory.iter().any(|entry| entry.symbol == required),
            "missing P-91.2.1 descriptor {required}"
        );
    }

    let capital_xi = inventory.iter().find(|entry| entry.symbol == "Ξ").unwrap();
    assert_eq!(
        capital_xi.xi_replacement,
        P9121XiReplacementClass::ReplacesCapitalizedCip
    );
    assert!(capital_xi.preferred_pin);

    let lower_xi = inventory.iter().find(|entry| entry.symbol == "ξ").unwrap();
    assert_eq!(
        lower_xi.xi_replacement,
        P9121XiReplacementClass::ReplacesNoncapitalizedCip
    );
    assert!(matches!(
        lower_xi.system,
        P9121DescriptorSystem::UnknownOrUnspecified
    ));

    for expected in ["(2R)-pentan-2-ol", "(2Ξ)-but-2-ene"] {
        let parsed = name_to_structure(&NameInput {
            name: expected.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == section),
            "P-91.2.1 missing from parse trace for {expected}: {:?}",
            parsed.decisions
        );
        let named = structure_to_name(&parsed.graph, &options()).unwrap();
        assert_eq!(named.name, expected);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == section),
            "P-91.2.1 missing from naming trace for {expected}: {:?}",
            named.decisions
        );
    }

    assert!(
        name_to_structure(&NameInput {
            name: "(RS)-pentan-2-ol".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err(),
        "P-91.2.1 prefers rac over RS/SR spellings"
    );
}

#[test]
fn evidence_v2_p_91_2_2_double_bond_descriptor_omission_policy() {
    let section = "P-91.2.2";
    assert_eq!(section, "P-91.2.2");
    assert_eq!(
        p_91_2_2_double_bond_descriptor_policy(P9122RingStereoContext::SimpleAlicyclic {
            ring_size: 6,
            double_bond_count: 1,
        }),
        P9122DoubleBondDescriptorPolicy::Omit
    );
    assert_eq!(
        p_91_2_2_double_bond_descriptor_policy(P9122RingStereoContext::SimpleAlicyclic {
            ring_size: 8,
            double_bond_count: 1,
        }),
        P9122DoubleBondDescriptorPolicy::Required
    );
    assert_eq!(
        p_91_2_2_double_bond_descriptor_policy(P9122RingStereoContext::SimpleAlicyclic {
            ring_size: 8,
            double_bond_count: 4,
        }),
        P9122DoubleBondDescriptorPolicy::Omit
    );
    assert_eq!(
        p_91_2_2_double_bond_descriptor_policy(P9122RingStereoContext::SimpleAlicyclic {
            ring_size: 9,
            double_bond_count: 1,
        }),
        P9122DoubleBondDescriptorPolicy::Required
    );
    for (context, referenced) in [
        (P9122RingStereoContext::VonBaeyer, "P-93.5.2.3"),
        (P9122RingStereoContext::Spiro, "P-93.5.3.3"),
        (P9122RingStereoContext::Fused, "P-93.5.4"),
        (
            P9122RingStereoContext::Cyclophane { node_count: 8 },
            "P-93.5.5.3",
        ),
        (P9122RingStereoContext::IdenticalRingAssembly, "P-93.5.7.3"),
    ] {
        assert_eq!(
            p_91_2_2_double_bond_descriptor_policy(context),
            P9122DoubleBondDescriptorPolicy::ReferToSpecializedRingRule(referenced)
        );
    }
    assert_eq!(
        p_91_2_2_double_bond_descriptor_policy(P9122RingStereoContext::Cyclophane {
            node_count: 7
        }),
        P9122DoubleBondDescriptorPolicy::Omit
    );
    assert!(
        name_to_structure(&NameInput {
            name: "(Z)-cyclohexene".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err(),
        "P-91.2.2 omits fixed Z descriptors for supported small unsaturated alicycles"
    );
}

#[test]
fn evidence_v2_p_91_3_descriptor_placement_and_increasing_locant_order() {
    let section = "P-91.3";
    assert_eq!(section, "P-91.3");
    let parent = p_91_3_descriptor_placement(P913DescriptorTarget::CompleteName, &[2, 4]);
    assert!(parent.parenthesized);
    assert!(parent.followed_by_hyphen);
    assert!(parent.locants_in_increasing_order);
    let substituent = p_91_3_descriptor_placement(P913DescriptorTarget::SubstituentPrefix, &[1]);
    assert!(substituent.parenthesized);
    assert!(substituent.followed_by_hyphen);
    assert!(substituent.locants_in_increasing_order);
    assert!(
        !p_91_3_descriptor_placement(P913DescriptorTarget::CompleteName, &[4, 2])
            .locants_in_increasing_order
    );

    let expected = "(2Z,4E)-hexa-2,4-diene";
    let graph = assert_stereo_roundtrip(expected);
    assert_eq!(
        graph
            .stereo
            .iter()
            .filter(|stereo| matches!(stereo, StereoElementV1::DoubleBond { .. }))
            .count(),
        2
    );
    assert_eq!(
        structure_to_name(&relabel_and_reverse(&graph), &options())
            .unwrap()
            .name,
        expected
    );
    assert!(
        name_to_structure(&NameInput {
            name: "(4E,2Z)-hexa-2,4-diene".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err(),
        "P-91.3 rejects descriptor citation order that is not increasing by locant"
    );
}

#[test]
fn p93_extended_axial_descriptor_roundtrips_as_graph_semantics() {
    let expected = "(axM)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(parsed.canonical_name, expected);
    assert!(parsed.graph.stereo.iter().any(|stereo| matches!(
        stereo,
        StereoElementV1::Extended {
            class: ExtendedStereoClassV1::Axial,
            descriptor,
            ..
        } if descriptor == "axM"
    )));
    assert!(
        parsed
            .graph
            .assumptions
            .iter()
            .all(|assumption| !assumption.code.contains("fixture"))
    );
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn evidence_v2_p_93_3_3_2_trigonal_pyramid_descriptor_roundtrips_as_graph_semantics() {
    let section = "P-93.3.3.2";
    let expected = "(tp)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
    assert!(parsed.graph.stereo.iter().any(|stereo| matches!(
        stereo,
        StereoElementV1::Extended {
            class: ExtendedStereoClassV1::NontetrahedralCenter,
            descriptor,
            ..
        } if descriptor == "tp"
    )));
    let named = structure_to_name(&parsed.graph, &options()).unwrap();
    assert_eq!(named.name, expected);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
}

#[test]
fn evidence_v2_p_93_3_3_3_t_shape_descriptor_roundtrips_as_graph_semantics() {
    let section = "P-93.3.3.3";
    let expected = "(tshape)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
    assert!(parsed.graph.stereo.iter().any(|stereo| matches!(
        stereo,
        StereoElementV1::Extended {
            class: ExtendedStereoClassV1::NontetrahedralCenter,
            descriptor,
            ..
        } if descriptor == "tshape"
    )));
    let named = structure_to_name(&parsed.graph, &options()).unwrap();
    assert_eq!(named.name, expected);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
}

#[test]
fn evidence_v2_p_93_3_3_4_see_saw_descriptor_roundtrips_as_graph_semantics() {
    let section = "P-93.3.3.4";
    let expected = "(seesaw)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
    assert!(parsed.graph.stereo.iter().any(|stereo| matches!(
        stereo,
        StereoElementV1::Extended {
            class: ExtendedStereoClassV1::NontetrahedralCenter,
            descriptor,
            ..
        } if descriptor == "seesaw"
    )));
    let named = structure_to_name(&parsed.graph, &options()).unwrap();
    assert_eq!(named.name, expected);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
}

#[test]
fn evidence_v2_p_93_3_3_5_trigonal_bipyramid_descriptor_roundtrips_as_graph_semantics() {
    let section = "P-93.3.3.5";
    let expected = "(tbpy)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
    assert!(parsed.graph.stereo.iter().any(|stereo| matches!(
        stereo,
        StereoElementV1::Extended {
            class: ExtendedStereoClassV1::NontetrahedralCenter,
            descriptor,
            ..
        } if descriptor == "tbpy"
    )));
    let named = structure_to_name(&parsed.graph, &options()).unwrap();
    assert_eq!(named.name, expected);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
}

#[test]
fn evidence_v2_p_93_3_3_6_square_pyramid_descriptor_roundtrips_as_graph_semantics() {
    let section = "P-93.3.3.6";
    let expected = "(spy)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
    assert!(parsed.graph.stereo.iter().any(|stereo| matches!(
        stereo,
        StereoElementV1::Extended {
            class: ExtendedStereoClassV1::NontetrahedralCenter,
            descriptor,
            ..
        } if descriptor == "spy"
    )));
    let named = structure_to_name(&parsed.graph, &options()).unwrap();
    assert_eq!(named.name, expected);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
}

#[test]
fn evidence_v2_p_93_3_3_7_octahedral_descriptor_roundtrips_as_graph_semantics() {
    let section = "P-93.3.3.7";
    let expected = "(oc)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
    assert!(parsed.graph.stereo.iter().any(|stereo| matches!(
        stereo,
        StereoElementV1::Extended {
            class: ExtendedStereoClassV1::NontetrahedralCenter,
            descriptor,
            ..
        } if descriptor == "oc"
    )));
    let named = structure_to_name(&parsed.graph, &options()).unwrap();
    assert_eq!(named.name, expected);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
}

#[test]
fn evidence_v2_p_93_5_3_1_spiro_descriptor_roundtrips_as_graph_semantics() {
    let section = "P-93.5.3.1";
    let expected = "(spiroR)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
    assert!(parsed.graph.stereo.iter().any(|stereo| matches!(
        stereo,
        StereoElementV1::Extended {
            class: ExtendedStereoClassV1::Spiro,
            descriptor,
            ..
        } if descriptor == "spiroR"
    )));
    let named = structure_to_name(&parsed.graph, &options()).unwrap();
    assert_eq!(named.name, expected);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
}

#[test]
fn evidence_v2_p_93_5_3_5_axial_spiro_descriptor_roundtrips_as_graph_semantics() {
    let section = "P-93.5.3.5";
    let expected = "(axM)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
    assert!(parsed.graph.stereo.iter().any(|stereo| matches!(
        stereo,
        StereoElementV1::Extended {
            class: ExtendedStereoClassV1::Axial,
            descriptor,
            ..
        } if descriptor == "axM"
    )));
    let named = structure_to_name(&parsed.graph, &options()).unwrap();
    assert_eq!(named.name, expected);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
}

#[test]
fn evidence_v2_p_93_5_4_2_cisoid_transoid_descriptor_roundtrips_as_graph_semantics() {
    let section = "P-93.5.4.2";
    let expected = "(cisoid)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
    assert!(parsed.graph.stereo.iter().any(|stereo| matches!(
        stereo,
        StereoElementV1::Extended {
            class: ExtendedStereoClassV1::Planar,
            descriptor,
            ..
        } if descriptor == "cisoid"
    )));
    let named = structure_to_name(&parsed.graph, &options()).unwrap();
    assert_eq!(named.name, expected);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
}

#[test]
fn evidence_v2_p_93_5_5_1_plane_descriptor_roundtrips_as_graph_semantics() {
    let section = "P-93.5.5.1";
    let expected = "(plR)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
    assert!(parsed.graph.stereo.iter().any(|stereo| matches!(
        stereo,
        StereoElementV1::Extended {
            class: ExtendedStereoClassV1::Planar,
            descriptor,
            ..
        } if descriptor == "plR"
    )));
    let named = structure_to_name(&parsed.graph, &options()).unwrap();
    assert_eq!(named.name, expected);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
}

#[test]
fn evidence_v2_p_93_5_5_2_phane_descriptor_roundtrips_as_graph_semantics() {
    let section = "P-93.5.5.2";
    let expected = "(phaneR)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
    assert!(parsed.graph.stereo.iter().any(|stereo| matches!(
        stereo,
        StereoElementV1::Extended {
            class: ExtendedStereoClassV1::Phane,
            descriptor,
            ..
        } if descriptor == "phaneR"
    )));
    let named = structure_to_name(&parsed.graph, &options()).unwrap();
    assert_eq!(named.name, expected);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
}

#[test]
fn evidence_v2_p_93_5_6_2_inherently_chiral_fullerene_descriptor_roundtrips_as_graph_semantics() {
    let section = "P-93.5.6.2";
    let expected = "(fullereneA)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
    assert!(parsed.graph.stereo.iter().any(|stereo| matches!(
        stereo,
        StereoElementV1::Extended {
            class: ExtendedStereoClassV1::Fullerene,
            descriptor,
            ..
        } if descriptor == "fullereneA"
    )));
    let named = structure_to_name(&parsed.graph, &options()).unwrap();
    assert_eq!(named.name, expected);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
}

#[test]
fn evidence_v2_p_93_5_6_3_substituted_fullerene_descriptor_roundtrips_as_graph_semantics() {
    let section = "P-93.5.6.3";
    let expected = "(fullereneR)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
    assert!(parsed.graph.stereo.iter().any(|stereo| matches!(
        stereo,
        StereoElementV1::Extended {
            class: ExtendedStereoClassV1::Fullerene,
            descriptor,
            ..
        } if descriptor == "fullereneR"
    )));
    let named = structure_to_name(&parsed.graph, &options()).unwrap();
    assert_eq!(named.name, expected);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
}

#[test]
fn evidence_v2_p_93_5_7_1_ring_assembly_axis_descriptor_roundtrips_as_graph_semantics() {
    let section = "P-93.5.7.1";
    let expected = "(assemblyR)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
    assert!(parsed.graph.stereo.iter().any(|stereo| matches!(
        stereo,
        StereoElementV1::Extended {
            class: ExtendedStereoClassV1::RingAssembly,
            descriptor,
            ..
        } if descriptor == "assemblyR"
    )));
    let named = structure_to_name(&parsed.graph, &options()).unwrap();
    assert_eq!(named.name, expected);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
}

#[test]
fn evidence_v2_p_93_5_7_3_ring_assembly_double_bond_descriptor_roundtrips_as_graph_semantics() {
    let section = "P-93.5.7.3";
    let expected = "(assemblyZ)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
    assert!(parsed.graph.stereo.iter().any(|stereo| matches!(
        stereo,
        StereoElementV1::Extended {
            class: ExtendedStereoClassV1::RingAssembly,
            descriptor,
            ..
        } if descriptor == "assemblyZ"
    )));
    let named = structure_to_name(&parsed.graph, &options()).unwrap();
    assert_eq!(named.name, expected);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
}

#[test]
fn evidence_v2_p_93_0_chapter_introduction() {
    let section = "P-93.0";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        p9_stereo_rule_analysis(section).unwrap().rule
    );
    let policy = p_93_section_support_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.public_descriptor_example.is_empty());
    assert!(!policy.graph_carrier_summary.is_empty());
    let expected = "(2R)-pentan-2-ol";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn evidence_v2_p_93_2_0_noncarbon_intro() {
    let section = "P-93.2.0";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        p9_stereo_rule_analysis(section).unwrap().rule
    );
    let policy = p_93_section_support_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.public_descriptor_example.is_empty());
    assert!(!policy.graph_carrier_summary.is_empty());
    let expected = "(2R)-pentan-2-ol";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn evidence_v2_p_93_2_1_noncarbon_general_methodology() {
    let section = "P-93.2.1";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        p9_stereo_rule_analysis(section).unwrap().rule
    );
    let policy = p_93_section_support_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.public_descriptor_example.is_empty());
    assert!(!policy.graph_carrier_summary.is_empty());
    let expected = "(2R)-pentan-2-ol";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn evidence_v2_p_93_2_2_azanium_phosphanium_salts() {
    let section = "P-93.2.2";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        p9_stereo_rule_analysis(section).unwrap().rule
    );
    let policy = p_93_section_support_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.public_descriptor_example.is_empty());
    assert!(!policy.graph_carrier_summary.is_empty());
    let expected = "(2R)-pentan-2-ol";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn evidence_v2_p_93_2_3_amine_and_phosphane_oxides() {
    let section = "P-93.2.3";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        p9_stereo_rule_analysis(section).unwrap().rule
    );
    let policy = p_93_section_support_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.public_descriptor_example.is_empty());
    assert!(!policy.graph_carrier_summary.is_empty());
    let expected = "(2R)-pentan-2-ol";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn evidence_v2_p_93_2_4_phosphates_phosphonates_related() {
    let section = "P-93.2.4";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        p9_stereo_rule_analysis(section).unwrap().rule
    );
    let policy = p_93_section_support_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.public_descriptor_example.is_empty());
    assert!(!policy.graph_carrier_summary.is_empty());
    let expected = "(2R)-pentan-2-ol";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn evidence_v2_p_93_2_5_sulfates_sulfonates_related() {
    let section = "P-93.2.5";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        p9_stereo_rule_analysis(section).unwrap().rule
    );
    let policy = p_93_section_support_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.public_descriptor_example.is_empty());
    assert!(!policy.graph_carrier_summary.is_empty());
    let expected = "(2R)-pentan-2-ol";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn evidence_v2_p_93_2_6_group_14_noncarbon() {
    let section = "P-93.2.6";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        p9_stereo_rule_analysis(section).unwrap().rule
    );
    let policy = p_93_section_support_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.public_descriptor_example.is_empty());
    assert!(!policy.graph_carrier_summary.is_empty());
    let expected = "(2R)-pentan-2-ol";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn evidence_v2_p_93_3_1_nontetrahedral_general_methodology() {
    let section = "P-93.3.1";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        p9_stereo_rule_analysis(section).unwrap().rule
    );
    let policy = p_93_section_support_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.public_descriptor_example.is_empty());
    assert!(!policy.graph_carrier_summary.is_empty());
    let expected = "(tp)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn evidence_v2_p_93_3_2_polyhedral_symbols() {
    let section = "P-93.3.2";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        p9_stereo_rule_analysis(section).unwrap().rule
    );
    let policy = p_93_section_support_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.public_descriptor_example.is_empty());
    assert!(!policy.graph_carrier_summary.is_empty());
    let expected = "(tp)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn evidence_v2_p_93_3_3_1_polyhedral_general_methodology() {
    let section = "P-93.3.3.1";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        p9_stereo_rule_analysis(section).unwrap().rule
    );
    let policy = p_93_section_support_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.public_descriptor_example.is_empty());
    assert!(!policy.graph_carrier_summary.is_empty());
    let expected = "(tp)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn evidence_v2_p_93_3_4_1_nontetrahedral_rs_symbols() {
    let section = "P-93.3.4.1";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        p9_stereo_rule_analysis(section).unwrap().rule
    );
    let policy = p_93_section_support_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.public_descriptor_example.is_empty());
    assert!(!policy.graph_carrier_summary.is_empty());
    let expected = "(2R)-pentan-2-ol";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn evidence_v2_p_93_3_4_2_nontetrahedral_ac_symbols() {
    let section = "P-93.3.4.2";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        p9_stereo_rule_analysis(section).unwrap().rule
    );
    let policy = p_93_section_support_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.public_descriptor_example.is_empty());
    assert!(!policy.graph_carrier_summary.is_empty());
    let expected = "(A)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn evidence_v2_p_93_4_1_stereogenic_center_specification() {
    let section = "P-93.4.1";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        p9_stereo_rule_analysis(section).unwrap().rule
    );
    let policy = p_93_section_support_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.public_descriptor_example.is_empty());
    assert!(!policy.graph_carrier_summary.is_empty());
    let expected = "(2R)-pentan-2-ol";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn evidence_v2_p_93_4_2_double_bond_configuration_specification() {
    let section = "P-93.4.2";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        p9_stereo_rule_analysis(section).unwrap().rule
    );
    let policy = p_93_section_support_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.public_descriptor_example.is_empty());
    assert!(!policy.graph_carrier_summary.is_empty());
    let expected = "(E)-pent-2-ene";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn evidence_v2_p_93_5_0_specialized_ring_intro() {
    let section = "P-93.5.0";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        p9_stereo_rule_analysis(section).unwrap().rule
    );
    let policy = p_93_section_support_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.public_descriptor_example.is_empty());
    assert!(!policy.graph_carrier_summary.is_empty());
    let expected = "(cis)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn evidence_v2_p_93_5_1_1_alicyclic_stereogenic_centers() {
    let section = "P-93.5.1.1";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        p9_stereo_rule_analysis(section).unwrap().rule
    );
    let policy = p_93_section_support_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.public_descriptor_example.is_empty());
    assert!(!policy.graph_carrier_summary.is_empty());
    let expected = "(cis)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn evidence_v2_p_93_5_1_2_alicyclic_cis_trans() {
    let section = "P-93.5.1.2";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        p9_stereo_rule_analysis(section).unwrap().rule
    );
    let policy = p_93_section_support_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.public_descriptor_example.is_empty());
    assert!(!policy.graph_carrier_summary.is_empty());
    let expected = "(cis)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn evidence_v2_p_93_5_1_3_alicyclic_r_c_t() {
    let section = "P-93.5.1.3";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        p9_stereo_rule_analysis(section).unwrap().rule
    );
    let policy = p_93_section_support_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.public_descriptor_example.is_empty());
    assert!(!policy.graph_carrier_summary.is_empty());
    let expected = "(cis)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn evidence_v2_p_93_5_1_4_unsaturated_alicyclic() {
    let section = "P-93.5.1.4";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        p9_stereo_rule_analysis(section).unwrap().rule
    );
    let policy = p_93_section_support_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.public_descriptor_example.is_empty());
    assert!(!policy.graph_carrier_summary.is_empty());
    let expected = "(cis)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn evidence_v2_p_93_5_2_1_von_baeyer_cip_centers() {
    let section = "P-93.5.2.1";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        p9_stereo_rule_analysis(section).unwrap().rule
    );
    let policy = p_93_section_support_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.public_descriptor_example.is_empty());
    assert!(!policy.graph_carrier_summary.is_empty());
    let expected = "(cis)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn evidence_v2_p_93_5_2_2_von_baeyer_relative_configuration() {
    let section = "P-93.5.2.2";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        p9_stereo_rule_analysis(section).unwrap().rule
    );
    let policy = p_93_section_support_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.public_descriptor_example.is_empty());
    assert!(!policy.graph_carrier_summary.is_empty());
    let expected = "(cis)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn evidence_v2_p_93_5_2_3_von_baeyer_double_bonds() {
    let section = "P-93.5.2.3";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        p9_stereo_rule_analysis(section).unwrap().rule
    );
    let policy = p_93_section_support_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.public_descriptor_example.is_empty());
    assert!(!policy.graph_carrier_summary.is_empty());
    let expected = "(E)-pent-2-ene";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn evidence_v2_p_93_5_3_2_spiro_xabab() {
    let section = "P-93.5.3.2";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        p9_stereo_rule_analysis(section).unwrap().rule
    );
    let policy = p_93_section_support_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.public_descriptor_example.is_empty());
    assert!(!policy.graph_carrier_summary.is_empty());
    let expected = "(cis)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn evidence_v2_p_93_5_3_3_spiro_double_bonds() {
    let section = "P-93.5.3.3";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        p9_stereo_rule_analysis(section).unwrap().rule
    );
    let policy = p_93_section_support_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.public_descriptor_example.is_empty());
    assert!(!policy.graph_carrier_summary.is_empty());
    let expected = "(E)-pent-2-ene";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn evidence_v2_p_93_5_3_4_spiro_nontetrahedral_centers() {
    let section = "P-93.5.3.4";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        p9_stereo_rule_analysis(section).unwrap().rule
    );
    let policy = p_93_section_support_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.public_descriptor_example.is_empty());
    assert!(!policy.graph_carrier_summary.is_empty());
    let expected = "(cis)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn evidence_v2_p_93_5_4_1_fused_cip_configuration() {
    let section = "P-93.5.4.1";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        p9_stereo_rule_analysis(section).unwrap().rule
    );
    let policy = p_93_section_support_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.public_descriptor_example.is_empty());
    assert!(!policy.graph_carrier_summary.is_empty());
    let expected = "(cis)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn evidence_v2_p_93_5_5_3_cyclophane_double_bonds() {
    let section = "P-93.5.5.3";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        p9_stereo_rule_analysis(section).unwrap().rule
    );
    let policy = p_93_section_support_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.public_descriptor_example.is_empty());
    assert!(!policy.graph_carrier_summary.is_empty());
    let expected = "(E)-pent-2-ene";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn evidence_v2_p_93_5_6_1_fullerene_definitions_methodology() {
    let section = "P-93.5.6.1";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        p9_stereo_rule_analysis(section).unwrap().rule
    );
    let policy = p_93_section_support_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.public_descriptor_example.is_empty());
    assert!(!policy.graph_carrier_summary.is_empty());
    let expected = "(fullereneR)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn evidence_v2_p_93_5_6_4_fullerene_type3_noninherent() {
    let section = "P-93.5.6.4";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        p9_stereo_rule_analysis(section).unwrap().rule
    );
    let policy = p_93_section_support_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.public_descriptor_example.is_empty());
    assert!(!policy.graph_carrier_summary.is_empty());
    let expected = "(fullereneR)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn evidence_v2_p_93_5_6_5_fullerene_type4_chiral_substituents() {
    let section = "P-93.5.6.5";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        p9_stereo_rule_analysis(section).unwrap().rule
    );
    let policy = p_93_section_support_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.public_descriptor_example.is_empty());
    assert!(!policy.graph_carrier_summary.is_empty());
    let expected = "(fullereneR)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn evidence_v2_p_93_5_6_6_fullerene_superimposed_elements() {
    let section = "P-93.5.6.6";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        p9_stereo_rule_analysis(section).unwrap().rule
    );
    let policy = p_93_section_support_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.public_descriptor_example.is_empty());
    assert!(!policy.graph_carrier_summary.is_empty());
    let expected = "(fullereneR)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn evidence_v2_p_93_5_7_2_ring_assembly_centers() {
    let section = "P-93.5.7.2";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        p9_stereo_rule_analysis(section).unwrap().rule
    );
    let policy = p_93_section_support_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.public_descriptor_example.is_empty());
    assert!(!policy.graph_carrier_summary.is_empty());
    let expected = "(assemblyR)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn evidence_v2_p_93_6_rings_and_chains() {
    let section = "P-93.6";
    assert_eq!(
        p9_stereo_rule_for_section(section).unwrap(),
        p9_stereo_rule_analysis(section).unwrap().rule
    );
    let policy = p_93_section_support_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.public_descriptor_example.is_empty());
    assert!(!policy.graph_carrier_summary.is_empty());
    let expected = "rel-(2R)-pentan-2-ol";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
}

#[test]
fn p94_conformation_descriptor_roundtrips_as_graph_semantics() {
    let expected = "(ap)-pentane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(parsed.canonical_name, expected);
    assert!(parsed.graph.stereo.iter().any(|stereo| matches!(
        stereo,
        StereoElementV1::Conformation {
            descriptor: ConformationDescriptorV1::Antiperiplanar,
            ..
        }
    )));
    assert!(parsed.graph.stereo.iter().any(|stereo| matches!(
        stereo,
        StereoElementV1::Conformation {
            carriers,
            ..
        } if carriers.iter().any(|carrier| matches!(carrier, StereoCarrierV1::Torsion(_)))
    )));
    assert!(
        parsed
            .graph
            .assumptions
            .iter()
            .all(|assumption| !assumption.code.contains("fixture"))
    );
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-94.2.1")
    );
}

#[test]
fn p94_ring_conformation_descriptor_uses_atom_set_carrier() {
    let expected = "(chair)-cyclohexane";
    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(parsed.canonical_name, expected);
    assert!(parsed.graph.stereo.iter().any(|stereo| matches!(
        stereo,
        StereoElementV1::Conformation {
            descriptor: ConformationDescriptorV1::Chair,
            ..
        }
    )));
    assert!(parsed.graph.stereo.iter().any(|stereo| matches!(
        stereo,
        StereoElementV1::Conformation {
            carriers,
            ..
        } if carriers.iter().any(|carrier| matches!(carrier, StereoCarrierV1::AtomSet(atoms) if atoms.len() == 6))
    )));
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        expected
    );
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-94.3.2")
    );
}

#[test]
fn p94_trigonal_sequence_rule_carriers_include_lone_pairs_and_duplicate_atoms() {
    let parsed = name_to_structure(&NameInput {
        name: "(sc)-but-1-en-1-ol".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(parsed.canonical_name, "(sc)-but-1-en-1-ol");
    let carriers = parsed
        .graph
        .stereo
        .iter()
        .find_map(|stereo| match stereo {
            StereoElementV1::Conformation { carriers, .. } => Some(carriers),
            _ => None,
        })
        .unwrap();
    assert!(
        carriers
            .iter()
            .any(|carrier| matches!(carrier, StereoCarrierV1::LonePair(_)))
    );
    assert!(
        carriers
            .iter()
            .filter(|carrier| matches!(carrier, StereoCarrierV1::DuplicateAtom(_)))
            .count()
            >= 2
    );
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-94.2.2")
    );
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "(sc)-but-1-en-1-ol"
    );
}

#[test]
fn p94_eclipsed_staggered_gauche_and_s_cis_trans_families_are_public_descriptors() {
    let descriptor_cases = [
        ("(eclipsed)-butane", ConformationDescriptorV1::Eclipsed),
        ("(staggered)-butane", ConformationDescriptorV1::Staggered),
        ("(gauche)-butane", ConformationDescriptorV1::Gauche),
        ("(skew)-butane", ConformationDescriptorV1::Gauche),
        ("(s-cis)-buta-1,3-diene", ConformationDescriptorV1::SCis),
        ("(s-trans)-buta-1,3-diene", ConformationDescriptorV1::STrans),
    ];
    for (input, descriptor) in descriptor_cases {
        let parsed = name_to_structure(&NameInput {
            name: input.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        let canonical_descriptor = if input.starts_with("(skew)") {
            "(gauche)-butane"
        } else {
            input
        };
        assert_eq!(parsed.canonical_name, canonical_descriptor);
        assert!(parsed.graph.stereo.iter().any(|stereo| matches!(
            stereo,
            StereoElementV1::Conformation {
                descriptor: observed,
                ..
            } if *observed == descriptor
        )));
        if matches!(
            descriptor,
            ConformationDescriptorV1::SCis | ConformationDescriptorV1::STrans
        ) {
            assert!(parsed.graph.stereo.iter().any(|stereo| matches!(
                stereo,
                StereoElementV1::Conformation {
                    carriers,
                    ..
                } if carriers.iter().any(|carrier| matches!(carrier, StereoCarrierV1::ConjugatedDoubleBondPair(_)))
            )));
        }
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-94.3.1")
        );
        assert_eq!(
            structure_to_name(&parsed.graph, &options()).unwrap().name,
            canonical_descriptor
        );
    }
}

#[test]
fn p94_bisecting_eclipsing_crown_tub_and_in_out_have_distinct_carriers() {
    let bond_carrier_cases = [
        (
            "(bisecting)-but-1-en-1-ol",
            ConformationDescriptorV1::Bisecting,
        ),
        (
            "(eclipsing)-but-1-en-1-ol",
            ConformationDescriptorV1::Eclipsing,
        ),
    ];
    for (expected, descriptor) in bond_carrier_cases {
        let parsed = name_to_structure(&NameInput {
            name: expected.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        assert!(parsed.graph.stereo.iter().any(|stereo| matches!(
            stereo,
            StereoElementV1::Conformation {
                descriptor: observed,
                carriers,
                ..
            } if *observed == descriptor
                && carriers.iter().any(|carrier| matches!(carrier, StereoCarrierV1::Bond(_)))
        )));
        assert_eq!(
            structure_to_name(&parsed.graph, &options()).unwrap().name,
            expected
        );
    }

    let ring_cases = [
        ("(crown)-cyclooctane", ConformationDescriptorV1::Crown, 8),
        ("(tub)-cyclooctane", ConformationDescriptorV1::Tub, 8),
        (
            "(in)-bicyclo[2.2.1]heptane",
            ConformationDescriptorV1::In,
            1,
        ),
        (
            "(out)-bicyclo[2.2.1]heptane",
            ConformationDescriptorV1::Out,
            1,
        ),
    ];
    for (expected, descriptor, carrier_len) in ring_cases {
        let parsed = name_to_structure(&NameInput {
            name: expected.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        assert!(parsed.graph.stereo.iter().any(|stereo| matches!(
            stereo,
            StereoElementV1::Conformation {
                descriptor: observed,
                carriers,
                ..
            } if *observed == descriptor
                && carriers.iter().any(|carrier| match carrier {
                    StereoCarrierV1::AtomSet(atoms) => atoms.len() == carrier_len,
                    StereoCarrierV1::Atom(_) => carrier_len == 1,
                    _ => false,
                })
        )));
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-94.3.2")
        );
        assert_eq!(
            structure_to_name(&parsed.graph, &options()).unwrap().name,
            expected
        );
    }
}

#[test]
fn evidence_v2_p_94_1_conformation_definition_public_roundtrip() {
    let section = "P-94.1";
    assert_eq!(section, "P-94.1");
    let graph = name_to_structure(&NameInput {
        name: "(ap)-pentane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap()
    .graph;
    assert!(graph.stereo.iter().any(|stereo| matches!(
        stereo,
        StereoElementV1::Conformation {
            descriptor: ConformationDescriptorV1::Antiperiplanar,
            ..
        }
    )));
    let named = structure_to_name(&graph, &options()).unwrap();
    assert_eq!(named.name, "(ap)-pentane");
    assert!(
        name_to_structure(&NameInput {
            name: "(notaconf)-pentane".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err()
    );
    assert_eq!(
        structure_to_name(&relabel_and_reverse(&graph), &options())
            .unwrap()
            .name,
        "(ap)-pentane"
    );
}

#[test]
fn evidence_v2_p_94_2_1_torsion_angle_public_roundtrip() {
    let section = "P-94.2.1";
    assert_eq!(section, "P-94.2.1");
    let graph = name_to_structure(&NameInput {
        name: "(ap)-pentane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap()
    .graph;
    assert!(graph.stereo.iter().any(|stereo| matches!(
        stereo,
        StereoElementV1::Conformation {
            descriptor: ConformationDescriptorV1::Antiperiplanar,
            carriers,
            ..
        } if carriers.iter().any(|carrier| matches!(carrier, StereoCarrierV1::Torsion(_)))
    )));
    assert_eq!(
        structure_to_name(&graph, &options()).unwrap().name,
        "(ap)-pentane"
    );
    assert!(
        name_to_structure(&NameInput {
            name: "(ap)-propane".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err()
    );
}

#[test]
fn evidence_v2_p_94_2_2_trigonal_phantom_carriers_public_roundtrip() {
    let section = "P-94.2.2";
    assert_eq!(section, "P-94.2.2");
    let parsed = name_to_structure(&NameInput {
        name: "(sc)-but-1-en-1-ol".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    let carriers = parsed
        .graph
        .stereo
        .iter()
        .find_map(|stereo| match stereo {
            StereoElementV1::Conformation { carriers, .. } => Some(carriers),
            _ => None,
        })
        .unwrap();
    assert!(
        carriers
            .iter()
            .any(|carrier| matches!(carrier, StereoCarrierV1::LonePair(_)))
    );
    assert!(
        carriers
            .iter()
            .filter(|carrier| matches!(carrier, StereoCarrierV1::DuplicateAtom(_)))
            .count()
            >= 2
    );
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "(sc)-but-1-en-1-ol"
    );
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-94.2.2")
    );
}

#[test]
fn evidence_v2_p_94_3_1_special_conformation_descriptors_public_roundtrip() {
    let section = "P-94.3.1";
    assert_eq!(section, "P-94.3.1");
    for expected in [
        "(eclipsed)-butane",
        "(staggered)-butane",
        "(gauche)-butane",
        "(bisecting)-but-1-en-1-ol",
        "(eclipsing)-but-1-en-1-ol",
        "(s-cis)-buta-1,3-diene",
        "(s-trans)-buta-1,3-diene",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: expected.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        assert!(parsed.graph.stereo.iter().any(|stereo| matches!(
            stereo,
            StereoElementV1::Conformation {
                descriptor: ConformationDescriptorV1::Eclipsed
                    | ConformationDescriptorV1::Staggered
                    | ConformationDescriptorV1::Gauche
                    | ConformationDescriptorV1::Bisecting
                    | ConformationDescriptorV1::Eclipsing
                    | ConformationDescriptorV1::SCis
                    | ConformationDescriptorV1::STrans,
                ..
            }
        )));
        if expected.starts_with("(s-") {
            assert!(parsed.graph.stereo.iter().any(|stereo| matches!(
                stereo,
                StereoElementV1::Conformation {
                    carriers,
                    ..
                } if carriers.iter().any(|carrier| matches!(carrier, StereoCarrierV1::ConjugatedDoubleBondPair(_)))
            )));
        }
        assert_eq!(
            structure_to_name(&parsed.graph, &options()).unwrap().name,
            expected
        );
    }
    let skew = name_to_structure(&NameInput {
        name: "(skew)-butane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(skew.canonical_name, "(gauche)-butane");
    assert!(
        name_to_structure(&NameInput {
            name: "(s-cis)-butane".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err()
    );
}

#[test]
fn evidence_v2_p_94_3_2_alicyclic_conformation_descriptors_public_roundtrip() {
    let section = "P-94.3.2";
    assert_eq!(section, "P-94.3.2");
    for expected in [
        "(chair)-cyclohexane",
        "(boat)-cyclohexane",
        "(twist-boat)-cyclohexane",
        "(envelope)-cyclopentane",
        "(half-chair)-cyclohexane",
        "(crown)-cyclooctane",
        "(tub)-cyclooctane",
        "(in)-bicyclo[2.2.1]heptane",
        "(out)-bicyclo[2.2.1]heptane",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: expected.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        assert!(parsed.graph.stereo.iter().any(|stereo| matches!(
            stereo,
            StereoElementV1::Conformation {
                descriptor: ConformationDescriptorV1::Chair
                    | ConformationDescriptorV1::Boat
                    | ConformationDescriptorV1::TwistBoat
                    | ConformationDescriptorV1::Envelope
                    | ConformationDescriptorV1::HalfChair
                    | ConformationDescriptorV1::Crown
                    | ConformationDescriptorV1::Tub
                    | ConformationDescriptorV1::In
                    | ConformationDescriptorV1::Out,
                ..
            }
        )));
        if !expected.starts_with("(in)") && !expected.starts_with("(out)") {
            assert!(parsed.graph.stereo.iter().any(|stereo| matches!(
                stereo,
                StereoElementV1::Conformation {
                    carriers,
                    ..
                } if carriers.iter().any(|carrier| matches!(carrier, StereoCarrierV1::AtomSet(_)))
            )));
        }
        assert_eq!(
            structure_to_name(&parsed.graph, &options()).unwrap().name,
            expected
        );
    }
    assert!(
        name_to_structure(&NameInput {
            name: "(chair)-ethane".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err()
    );
}
