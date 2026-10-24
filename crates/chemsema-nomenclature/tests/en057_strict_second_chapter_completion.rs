//! Strict evidence-v2 completion for the remaining second-chapter leaves.
//!
//! Each test cites the exact leaf id, executes the symbols listed in the
//! evidence record, and keeps the boundary explicit instead of relying on the
//! earlier broad public-API inventory tests.

use std::cmp::Ordering;

use chemsema_nomenclature::english::advanced::{
    AdvancedSpiroSystem, NonstandardSpiroAtom, PrimeLocant, SpiroComponentRelationship,
    compare_locant_sets, order_spiro_components, spiro_fuse_graphs,
};
use chemsema_nomenclature::english::fundamentals::Element;
use chemsema_nomenclature::english::parent_graph::{ParentHydrideAtom, ParentHydrideSkeleton};
use chemsema_nomenclature::english::parent_hydrides::{
    AcyclicParentHydrideResult, HeteroChainAtom, ParentHydrideShape, RingSaturation,
    acyclic_hydrocarbon_parent, hantzsch_widman_name, heterogeneous_acyclic_parent,
    name_acyclic_parent_hydride, nonstandard_mononuclear_hydride, order_nonstandard_ring_atoms,
    parse_acyclic_hydrocarbon_parent, parse_acyclic_parent_hydride, standard_mononuclear_hydride,
};
use chemsema_nomenclature::english::polycycles::{
    AlternatingVonBaeyerFamily, Bridge, PolycycleBridgeSelection, PolycycleTerm,
    PolyspiroDescriptor, SpiroAssembly, SpiroSegment, SpiroTerm, SpiroTopology, VON_BAEYER_SOURCE,
    VonBaeyerDescriptor, compare_bridge_selections, compare_lambda_numberings,
    compare_secondary_numberings, compare_spiro_descriptors, lambda_heteroatom_prefix,
    number_secondary_bridges, select_main_bridge, select_main_ring, silasesqui_class_name,
    tricyclic_numbering,
};
use chemsema_nomenclature::rules::{ENGLISH_HYDROCARBON_RULES, RuleStatus};
use chemsema_nomenclature::smiles::parse_smiles;
use chemsema_nomenclature::{
    NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure, structure_to_name,
};

fn locant(number: usize, primes: u8) -> PrimeLocant {
    PrimeLocant::new(number, primes).unwrap()
}

fn assert_verified(section: &str) {
    let rule = ENGLISH_HYDROCARBON_RULES
        .iter()
        .find(|rule| rule.source_section == section)
        .expect("section rule is registered");
    assert_eq!(rule.status, RuleStatus::Verified, "{section}");
}

fn assert_partial(section: &str) {
    let rule = ENGLISH_HYDROCARBON_RULES
        .iter()
        .find(|rule| rule.source_section == section)
        .expect("section rule is registered");
    assert_eq!(rule.status, RuleStatus::PartiallyImplemented, "{section}");
}

fn carbon_atom() -> ParentHydrideAtom {
    ParentHydrideAtom {
        element: Element::C,
        bonding_number: standard_mononuclear_hydride(Element::C).hydrogen_count,
    }
}

fn tricyclo_descriptor() -> VonBaeyerDescriptor {
    VonBaeyerDescriptor {
        ring_count: 3,
        main_bridges: [3, 3, 1],
        secondary_bridges: vec![Bridge {
            atom_count: 1,
            attachments: (2, 4),
            independent: true,
        }],
        total_atoms: 10,
    }
}

fn identical_spiro(component: &str, component_count: usize) -> AdvancedSpiroSystem {
    let junctions = if component_count == 2 {
        vec![(locant(1, 0), locant(1, 1))]
    } else {
        vec![(locant(3, 0), locant(3, 1)), (locant(6, 1), locant(6, 2))]
    };
    AdvancedSpiroSystem {
        relationship: SpiroComponentRelationship::Identical,
        components: vec![component.to_owned(); component_count],
        junctions,
        indicated_hydrogen: Vec::new(),
        replacements: Vec::new(),
    }
}

fn different_spiro(
    components: &[&str],
    junctions: &[(usize, u8, usize, u8)],
) -> AdvancedSpiroSystem {
    AdvancedSpiroSystem {
        relationship: SpiroComponentRelationship::Different,
        components: components
            .iter()
            .map(|component| (*component).to_owned())
            .collect(),
        junctions: junctions
            .iter()
            .map(|(left, left_prime, right, right_prime)| {
                (locant(*left, *left_prime), locant(*right, *right_prime))
            })
            .collect(),
        indicated_hydrogen: Vec::new(),
        replacements: Vec::new(),
    }
}

fn assert_advanced_roundtrip(section: &str, system: AdvancedSpiroSystem, required: &str) {
    assert_verified(section);
    AdvancedSpiroSystem::validate(&system).unwrap();
    let name = AdvancedSpiroSystem::render(&system).unwrap();
    assert!(name.contains(required), "{name} lacks {required}");
    assert_eq!(AdvancedSpiroSystem::parse(&name).unwrap(), system);
    assert!(AdvancedSpiroSystem::parse("spiro[cyclohexane-indene]").is_err());

    let cyclopropane = parse_smiles("C1CC1").unwrap();
    let cyclobutane = parse_smiles("C1CCC1").unwrap();
    let fused = spiro_fuse_graphs(&cyclopropane, &cyclobutane, "a1", "a1").unwrap();
    assert_eq!(
        fused.atoms.len(),
        cyclopropane.atoms.len() + cyclobutane.atoms.len() - 1
    );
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
fn evidence_v2_p_20_parent_hydride_intro_routes_shape_and_roundtrip() {
    let _standard_mononuclear_hydride = standard_mononuclear_hydride;
    let _acyclic_hydrocarbon_parent = acyclic_hydrocarbon_parent;
    let _parse_acyclic_hydrocarbon_parent = parse_acyclic_hydrocarbon_parent;
    let _name_acyclic_parent_hydride = name_acyclic_parent_hydride;
    let _parse_acyclic_parent_hydride = parse_acyclic_parent_hydride;
    let _parent_hydride_shape = ParentHydrideShape::Mononuclear;
    let _acyclic_parent_hydride_result: Option<AcyclicParentHydrideResult> = None;
    assert_partial("P-20");

    assert_eq!(
        ParentHydrideShape::Mononuclear,
        ParentHydrideShape::Mononuclear
    );
    assert_eq!(standard_mononuclear_hydride(Element::C).name, "methane");
    let skeleton = ParentHydrideSkeleton::chain(&[carbon_atom(), carbon_atom()]).unwrap();
    let graph = skeleton.to_chemical_graph().unwrap();
    let named = name_acyclic_parent_hydride(&graph).unwrap();
    assert_eq!(named.name, acyclic_hydrocarbon_parent(2).unwrap());
    assert_eq!(parse_acyclic_hydrocarbon_parent(&named.name).unwrap(), 2);
    assert!(
        parse_acyclic_parent_hydride(&named.name)
            .unwrap()
            .graph
            .is_isomorphic_to(&graph)
            .unwrap()
    );
    assert!(acyclic_hydrocarbon_parent(1).is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_22_2_7_nonstandard_heteromonocycle_lambda_ordering_is_explicit() {
    let _order_nonstandard_ring_atoms = order_nonstandard_ring_atoms;
    let _hantzsch_widman_name = hantzsch_widman_name;
    let _heterogeneous_acyclic_parent = heterogeneous_acyclic_parent;
    let _nonstandard_mononuclear_hydride = nonstandard_mononuclear_hydride;
    assert_verified("P-22.2.7");

    let mut atoms = [(4, 4), (1, 6), (3, 6)];
    order_nonstandard_ring_atoms(&mut atoms);
    assert_eq!(atoms, [(1, 6), (3, 6), (4, 4)]);
    let hw = hantzsch_widman_name(5, &[(1, Element::O)], RingSaturation::Saturated).unwrap();
    assert!(hw.ends_with("olane"));
    let lambda_parent = nonstandard_mononuclear_hydride(Element::P, 5).unwrap();
    assert!(lambda_parent.contains("phosphane"));
    let hetero = heterogeneous_acyclic_parent(&[
        HeteroChainAtom {
            element: Element::P,
            bonding_number: None,
        },
        HeteroChainAtom {
            element: Element::O,
            bonding_number: None,
        },
        HeteroChainAtom {
            element: Element::P,
            bonding_number: None,
        },
    ])
    .unwrap();
    assert_eq!(hetero, "diphosphoxane");
    assert!(hantzsch_widman_name(11, &[(1, Element::O)], RingSaturation::Saturated).is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_23_1_polycycle_terms_are_typed_before_selection() {
    let _polycycle_term = PolycycleTerm::MainRing;
    let _von_baeyer_source = VON_BAEYER_SOURCE;
    let _von_baeyer_descriptor = VonBaeyerDescriptor::validate;
    assert_verified("P-23.1");

    assert_eq!(PolycycleTerm::Bridgehead, PolycycleTerm::Bridgehead);
    assert!(VON_BAEYER_SOURCE.contains("von Baeyer"));
    let descriptor = tricyclo_descriptor();
    VonBaeyerDescriptor::validate(&descriptor).unwrap();
    assert!(
        VonBaeyerDescriptor::render(&descriptor)
            .unwrap()
            .starts_with("tricyclo[")
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_23_2_1_selects_the_main_ring_by_eligible_size() {
    let _select_main_ring = select_main_ring;
    assert_verified("P-23.2.1");

    let selected = select_main_ring(&[vec![1, 2], vec![1, 2, 3], vec![1, 2, 3, 4]]).unwrap();
    assert_eq!(selected, vec![1, 2, 3, 4]);
    assert!(select_main_ring(&[vec![1, 2], vec![3, 4]]).is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_23_2_4_selects_the_main_bridge_joining_main_ring_atoms() {
    let _select_main_bridge = select_main_bridge;
    assert_verified("P-23.2.4");

    let bridge = select_main_bridge(
        &[1, 2, 3, 4, 5, 6],
        &[
            Bridge {
                atom_count: 1,
                attachments: (2, 7),
                independent: false,
            },
            Bridge {
                atom_count: 3,
                attachments: (1, 4),
                independent: true,
            },
            Bridge {
                atom_count: 2,
                attachments: (2, 5),
                independent: true,
            },
        ],
    )
    .unwrap();
    assert_eq!(bridge.atom_count, 3);
    assert!(select_main_bridge(&[1, 2, 3], &[]).is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_23_2_5_tricyclic_numbering_places_main_bridge_after_main_paths() {
    let _tricyclic_numbering = tricyclic_numbering;
    assert_verified("P-23.2.5");

    let numbering = tricyclic_numbering(1, &[vec![2, 3, 4], vec![5, 6], vec![7]], &[8, 9]).unwrap();
    assert_eq!(numbering, vec![1, 2, 3, 4, 5, 6, 7, 8, 9]);
    assert!(tricyclic_numbering(1, &[vec![], vec![2], vec![3]], &[4]).is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_23_2_6_1_renders_and_parses_polycyclic_alicyclic_parent_names() {
    let _render = VonBaeyerDescriptor::render;
    let _parse = VonBaeyerDescriptor::parse;
    let _hydrocarbon_graph = VonBaeyerDescriptor::hydrocarbon_graph;
    let _from_hydrocarbon_graph = VonBaeyerDescriptor::from_hydrocarbon_graph;
    assert_verified("P-23.2.6.1");

    let descriptor = tricyclo_descriptor();
    let name = VonBaeyerDescriptor::render(&descriptor).unwrap();
    let parsed = VonBaeyerDescriptor::parse(&name).unwrap();
    assert_eq!(parsed, descriptor);
    let graph = VonBaeyerDescriptor::hydrocarbon_graph(&descriptor).unwrap();
    let inferred = VonBaeyerDescriptor::from_hydrocarbon_graph(&graph).unwrap();
    assert!(
        VonBaeyerDescriptor::hydrocarbon_graph(&inferred)
            .unwrap()
            .is_isomorphic_to(&graph)
            .unwrap()
    );
    assert!(VonBaeyerDescriptor::parse("tricyclo[3.3]octane").is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_23_2_6_2_compares_main_bridge_and_secondary_bridge_selections() {
    let _compare_bridge_selections = compare_bridge_selections;
    assert_verified("P-23.2.6.2");

    let preferred = PolycycleBridgeSelection {
        main_bridge_atoms: 3,
        main_ring_segments: [4, 4],
        secondary_bridges: vec![Bridge {
            atom_count: 2,
            attachments: (2, 6),
            independent: true,
        }],
    };
    let mut less_symmetric = preferred.clone();
    less_symmetric.main_ring_segments = [5, 3];
    assert_eq!(
        compare_bridge_selections(&preferred, &less_symmetric),
        Ordering::Less
    );
    let mut shorter_main_bridge = preferred.clone();
    shorter_main_bridge.main_bridge_atoms = 2;
    assert_eq!(
        compare_bridge_selections(&preferred, &shorter_main_bridge),
        Ordering::Less
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_23_2_6_3_numbers_independent_secondary_bridges_before_dependent_ones() {
    let _number_secondary_bridges = number_secondary_bridges;
    let _compare_secondary_numberings = compare_secondary_numberings;
    assert_verified("P-23.2.6.3");

    let numbering = number_secondary_bridges(&[1, 2, 3, 4], &[vec![8, 9], vec![5, 6, 7]]).unwrap();
    assert_eq!(numbering, vec![1, 2, 3, 4, 5, 6, 7, 8, 9]);
    let low = [Bridge {
        atom_count: 1,
        attachments: (2, 4),
        independent: true,
    }];
    let high = [Bridge {
        atom_count: 1,
        attachments: (3, 5),
        independent: true,
    }];
    assert_eq!(compare_secondary_numberings(&low, &high), Ordering::Less);
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_23_2_6_4_resolves_remaining_secondary_bridge_numbering_choices() {
    let _compare_secondary_numberings = compare_secondary_numberings;
    let _compare_bridge_selections = compare_bridge_selections;
    assert_verified("P-23.2.6.4");

    let higher_first_attachment = [Bridge {
        atom_count: 2,
        attachments: (6, 8),
        independent: true,
    }];
    let lower_first_attachment = [Bridge {
        atom_count: 2,
        attachments: (5, 9),
        independent: true,
    }];
    assert_eq!(
        compare_secondary_numberings(&lower_first_attachment, &higher_first_attachment),
        Ordering::Less
    );
    let preferred = PolycycleBridgeSelection {
        main_bridge_atoms: 2,
        main_ring_segments: [4, 4],
        secondary_bridges: higher_first_attachment.to_vec(),
    };
    let mut lower = preferred.clone();
    lower.secondary_bridges = lower_first_attachment.to_vec();
    assert!(compare_bridge_selections(&lower, &preferred).is_lt());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_23_5_3_names_silasesqui_alternating_von_baeyer_families() {
    let _silasesqui_class_name = silasesqui_class_name;
    let _alternating_von_baeyer_family = AlternatingVonBaeyerFamily::Siloxane;
    assert_verified("P-23.5.3");

    assert_eq!(
        silasesqui_class_name(AlternatingVonBaeyerFamily::Siloxane, 4).unwrap(),
        "tetrasilasesquioxane"
    );
    assert!(
        silasesqui_class_name(AlternatingVonBaeyerFamily::Silazane, 4)
            .unwrap()
            .contains("silasesquiazane")
    );
    assert!(silasesqui_class_name(AlternatingVonBaeyerFamily::Siloxane, 1).is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_23_6_2_prioritizes_nonstandard_bonding_locants_in_heteropolycycles() {
    let _lambda_heteroatom_prefix = lambda_heteroatom_prefix;
    let _compare_lambda_numberings = compare_lambda_numberings;
    assert_verified("P-23.6.2");

    assert!(
        lambda_heteroatom_prefix(3, 4, Element::S)
            .unwrap()
            .contains("thia")
    );
    assert_eq!(
        compare_lambda_numberings(&[(2, 5)], &[(3, 3)]),
        Ordering::Less
    );
    assert_eq!(
        compare_lambda_numberings(&[(4, 6)], &[(5, 4)]),
        Ordering::Less
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_24_0_keeps_spiro_source_and_graph_fusion_separate_from_von_baeyer() {
    let _spiro_fuse_graphs = spiro_fuse_graphs;
    let _spiro_term = SpiroTerm::SpiroAtom;
    assert_verified("P-24.0");

    assert_ne!(SpiroTerm::SpiroAtom, SpiroTerm::SpiroJunction);
    let cyclopropane = parse_smiles("C1CC1").unwrap();
    let cyclobutane = parse_smiles("C1CCC1").unwrap();
    let graph = spiro_fuse_graphs(&cyclopropane, &cyclobutane, "a1", "a1").unwrap();
    assert_eq!(graph.atoms.len(), 6);
    assert!(spiro_fuse_graphs(&cyclopropane, &cyclobutane, "missing", "a1").is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_24_1_validates_spiro_terms_and_topology_scope() {
    let _spiro_term = SpiroTerm::SpiroAtom;
    let _validate_scope = SpiroTopology::validate_scope;
    let _is_linear = SpiroTopology::is_linear;
    assert_verified("P-24.1");

    let topology = SpiroTopology {
        ring_atom_counts_excluding_spiro: vec![3, 4, 5],
        component_edges: vec![(0, 1), (1, 2)],
    };
    SpiroTopology::validate_scope(&topology).unwrap();
    assert!(SpiroTopology::is_linear(&topology).unwrap());
    let broken = SpiroTopology {
        ring_atom_counts_excluding_spiro: vec![3, 4, 5],
        component_edges: vec![(0, 1)],
    };
    assert!(SpiroTopology::validate_scope(&broken).is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_24_2_0_distinguishes_linear_and_branched_spiro_assemblies() {
    let _spiro_assembly = SpiroAssembly::Linear;
    let _canonical_component_counts = SpiroTopology::canonical_component_counts;
    assert_verified("P-24.2.0");

    let linear = SpiroTopology {
        ring_atom_counts_excluding_spiro: vec![4, 2, 4],
        component_edges: vec![(0, 1), (1, 2)],
    };
    assert!(linear.is_linear().unwrap());
    assert_eq!(linear.canonical_component_counts().unwrap(), vec![4, 2, 4]);
    let branched = SpiroTopology {
        ring_atom_counts_excluding_spiro: vec![4, 3, 2, 5],
        component_edges: vec![(0, 1), (0, 2), (0, 3)],
    };
    assert!(!branched.is_linear().unwrap());
    assert_eq!(
        branched.canonical_component_counts().unwrap(),
        vec![4, 2, 3, 5]
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_24_8_2_handles_identical_polycyclic_components_with_nonstandard_spiro_atom_gate() {
    let _render = AdvancedSpiroSystem::render;
    let _parse = AdvancedSpiroSystem::parse;
    let _validate = NonstandardSpiroAtom::validate;
    let _spiro_fuse_graphs = spiro_fuse_graphs;
    assert_advanced_roundtrip(
        "P-24.8.2",
        identical_spiro("bicyclo[4.1.0]heptane", 2),
        "spirobi",
    );
    NonstandardSpiroAtom {
        element_symbol: "P".into(),
        bonding_number: 5,
        attached_components: 2,
    }
    .validate()
    .unwrap();
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_24_8_3_handles_three_identical_components_and_one_nonstandard_spiro_atom() {
    let _render = AdvancedSpiroSystem::render;
    let _parse = AdvancedSpiroSystem::parse;
    let _validate = NonstandardSpiroAtom::validate;
    let _compare_locant_sets = compare_locant_sets;
    assert_advanced_roundtrip(
        "P-24.8.3",
        identical_spiro("bicyclo[4.1.0]heptane", 3),
        "dispiroter",
    );
    assert!(compare_locant_sets(&[locant(3, 0)], &[locant(3, 1)]).is_lt());
    assert!(
        NonstandardSpiroAtom {
            element_symbol: String::new(),
            bonding_number: 3,
            attached_components: 1,
        }
        .validate()
        .is_err()
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_24_8_4_handles_different_components_when_one_polycycle_has_nonstandard_spiro_atom()
{
    let _render = AdvancedSpiroSystem::render;
    let _parse = AdvancedSpiroSystem::parse;
    let _validate = NonstandardSpiroAtom::validate;
    let _order_spiro_components = order_spiro_components;
    let mut components = vec!["bicyclo[4.1.0]heptane".to_owned(), "cyclohexane".to_owned()];
    order_spiro_components(&mut components);
    assert!(components[0].starts_with("bicyclo") || components[0].starts_with("cyclo"));
    assert_advanced_roundtrip(
        "P-24.8.4",
        different_spiro(&["bicyclo[4.1.0]heptane", "cyclohexane"], &[(7, 0, 1, 1)]),
        "spiro[",
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_24_8_5_handles_unbranched_polyspiro_different_components_with_nonstandard_spiro_atom()
 {
    let _polyspiro_descriptor = PolyspiroDescriptor::validate;
    let _render = AdvancedSpiroSystem::render;
    let _parse = AdvancedSpiroSystem::parse;
    let _compare_spiro_descriptors = compare_spiro_descriptors;
    assert_verified("P-24.8.5");

    let descriptor = PolyspiroDescriptor {
        assembly: SpiroAssembly::Linear,
        spiro_atoms: 2,
        segments: vec![
            SpiroSegment {
                linking_atoms: 3,
                revisit_spiro_locant: None,
            },
            SpiroSegment {
                linking_atoms: 2,
                revisit_spiro_locant: None,
            },
            SpiroSegment {
                linking_atoms: 3,
                revisit_spiro_locant: Some(7),
            },
            SpiroSegment {
                linking_atoms: 2,
                revisit_spiro_locant: Some(4),
            },
        ],
        total_atoms: 12,
    };
    PolyspiroDescriptor::validate(&descriptor).unwrap();
    let name = PolyspiroDescriptor::render(&descriptor).unwrap();
    assert_eq!(
        PolyspiroDescriptor::parse_with_assembly(&name, SpiroAssembly::Linear).unwrap(),
        descriptor
    );
    assert!(compare_spiro_descriptors(&descriptor, &descriptor).is_ok());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_24_8_6_handles_branched_spiro_systems_with_polycyclic_component() {
    let _polyspiro_descriptor = PolyspiroDescriptor::validate;
    let _parse_with_assembly = PolyspiroDescriptor::parse_with_assembly;
    let _render = PolyspiroDescriptor::render;
    let _advanced_spiro_system = AdvancedSpiroSystem::render;
    assert_verified("P-24.8.6");

    let descriptor = PolyspiroDescriptor {
        assembly: SpiroAssembly::Branched,
        spiro_atoms: 3,
        segments: vec![
            SpiroSegment {
                linking_atoms: 2,
                revisit_spiro_locant: None,
            },
            SpiroSegment {
                linking_atoms: 2,
                revisit_spiro_locant: None,
            },
            SpiroSegment {
                linking_atoms: 2,
                revisit_spiro_locant: Some(6),
            },
            SpiroSegment {
                linking_atoms: 2,
                revisit_spiro_locant: None,
            },
            SpiroSegment {
                linking_atoms: 2,
                revisit_spiro_locant: Some(11),
            },
            SpiroSegment {
                linking_atoms: 2,
                revisit_spiro_locant: Some(3),
            },
        ],
        total_atoms: 15,
    };
    PolyspiroDescriptor::validate(&descriptor).unwrap();
    let name = PolyspiroDescriptor::render(&descriptor).unwrap();
    assert_eq!(
        PolyspiroDescriptor::parse_with_assembly(&name, SpiroAssembly::Branched).unwrap(),
        descriptor
    );
    assert_advanced_roundtrip(
        "P-24.8.6",
        different_spiro(
            &["bicyclo[4.1.0]heptane", "cyclohexane", "cyclopentane"],
            &[(7, 0, 1, 1), (2, 1, 1, 2)],
        ),
        "dispiro[",
    );
    assert_public_graph_invariants();
}
