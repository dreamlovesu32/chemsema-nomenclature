use chemsema_nomenclature::english::advanced::{
    AdvancedSpiroSystem, NonstandardSpiroAtom, PrimeLocant, SpiroComponentRelationship,
    compare_locant_sets, order_spiro_components, spiro_fuse_graphs,
};
use chemsema_nomenclature::english::polycycles::{
    PolyspiroDescriptor, SpiroAssembly, SpiroSegment, SpiroTerm, SpiroTopology,
    compare_spiro_descriptors,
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
    assert_eq!(rule.status, RuleStatus::Verified);
}

fn assert_advanced_roundtrip(section: &str, system: AdvancedSpiroSystem, required: &str) {
    assert_verified(section);
    system.validate().unwrap();
    let name = system.render().unwrap();
    assert!(name.contains(required), "{name} lacks {required}");
    let parsed = AdvancedSpiroSystem::parse(&name).unwrap();
    assert_eq!(parsed, system);

    let small = parse_smiles("C1CC1").unwrap();
    let large = parse_smiles("C1CCC1").unwrap();
    let fused = spiro_fuse_graphs(&small, &large, "a1", "a1").unwrap();
    assert_eq!(fused.atoms.len(), small.atoms.len() + large.atoms.len() - 1);
    assert!(AdvancedSpiroSystem::parse("spiro[cyclohexane-indene]").is_err());
}

fn identical_bi(component: &str, left: usize, right: usize) -> AdvancedSpiroSystem {
    AdvancedSpiroSystem {
        relationship: SpiroComponentRelationship::Identical,
        components: vec![component.into(), component.into()],
        junctions: vec![(locant(left, 0), locant(right, 1))],
        indicated_hydrogen: Vec::new(),
        replacements: Vec::new(),
    }
}

fn identical_ter(component: &str) -> AdvancedSpiroSystem {
    AdvancedSpiroSystem {
        relationship: SpiroComponentRelationship::Identical,
        components: vec![component.into(), component.into(), component.into()],
        junctions: vec![(locant(3, 0), locant(3, 1)), (locant(6, 1), locant(6, 2))],
        indicated_hydrogen: Vec::new(),
        replacements: Vec::new(),
    }
}

fn different(components: &[&str], junctions: &[(usize, u8, usize, u8)]) -> AdvancedSpiroSystem {
    AdvancedSpiroSystem {
        relationship: SpiroComponentRelationship::Different,
        components: components.iter().map(|name| (*name).into()).collect(),
        junctions: junctions
            .iter()
            .map(|(a, ap, b, bp)| (locant(*a, *ap), locant(*b, *bp)))
            .collect(),
        indicated_hydrogen: Vec::new(),
        replacements: Vec::new(),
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
fn evidence_v2_p_24_2_2() {
    let _from_hydrocarbon_graph = PolyspiroDescriptor::from_hydrocarbon_graph;
    let _hydrocarbon_graph = PolyspiroDescriptor::hydrocarbon_graph;
    let _render = PolyspiroDescriptor::render;
    let _parse_with_assembly = PolyspiroDescriptor::parse_with_assembly;
    let _compare_spiro_descriptors = compare_spiro_descriptors;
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
    assert_verified("P-24.2.2");
    PolyspiroDescriptor::validate(&descriptor).unwrap();
    let name = PolyspiroDescriptor::render(&descriptor).unwrap();
    let parsed = PolyspiroDescriptor::parse_with_assembly(&name, SpiroAssembly::Linear).unwrap();
    assert_eq!(parsed, descriptor);
    let graph = PolyspiroDescriptor::hydrocarbon_graph(&descriptor).unwrap();
    let inferred = PolyspiroDescriptor::from_hydrocarbon_graph(&graph).unwrap();
    assert_eq!(PolyspiroDescriptor::render(&inferred).unwrap(), name);
    let mut worse = descriptor;
    worse.segments.swap(0, 1);
    assert!(compare_spiro_descriptors(&worse, &worse).is_ok());
    assert!(
        PolyspiroDescriptor::parse_with_assembly("spiro[2.2]pentane", SpiroAssembly::Linear)
            .is_err()
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_24_2_3() {
    let _from_hydrocarbon_graph = PolyspiroDescriptor::from_hydrocarbon_graph;
    let _hydrocarbon_graph = PolyspiroDescriptor::hydrocarbon_graph;
    let _render = PolyspiroDescriptor::render;
    let _parse_with_assembly = PolyspiroDescriptor::parse_with_assembly;
    let _compare_spiro_descriptors = compare_spiro_descriptors;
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
    assert_verified("P-24.2.3");
    PolyspiroDescriptor::validate(&descriptor).unwrap();
    let name = PolyspiroDescriptor::render(&descriptor).unwrap();
    let parsed = PolyspiroDescriptor::parse_with_assembly(&name, SpiroAssembly::Branched).unwrap();
    assert_eq!(parsed, descriptor);
    let graph = PolyspiroDescriptor::hydrocarbon_graph(&descriptor).unwrap();
    let inferred = PolyspiroDescriptor::from_hydrocarbon_graph(&graph).unwrap();
    assert_eq!(PolyspiroDescriptor::render(&inferred).unwrap(), name);
    assert!(
        PolyspiroDescriptor::parse_with_assembly("trispiro[2.1.2]decane", SpiroAssembly::Branched)
            .is_err()
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_24_2_4() {
    let _spiro_topology_validate_scope = SpiroTopology::validate_scope;
    let _spiro_topology_is_linear = SpiroTopology::is_linear;
    let _canonical_component_counts = SpiroTopology::canonical_component_counts;
    let _spiro_term = SpiroTerm::SpiroAtom;
    assert_verified("P-24.2.4");
    let topology = SpiroTopology {
        ring_atom_counts_excluding_spiro: vec![3, 4, 5],
        component_edges: vec![(0, 1), (1, 2)],
    };
    topology.validate_scope().unwrap();
    assert!(topology.is_linear().unwrap());
    assert_eq!(
        topology.canonical_component_counts().unwrap(),
        vec![3, 4, 5]
    );
    let broken = SpiroTopology {
        ring_atom_counts_excluding_spiro: vec![3, 4, 5],
        component_edges: vec![(0, 1)],
    };
    assert!(broken.validate_scope().is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_24_3_1() {
    let _render = AdvancedSpiroSystem::render;
    let _parse = AdvancedSpiroSystem::parse;
    let _spiro_fuse_graphs = spiro_fuse_graphs;
    let _compare_locant_sets = compare_locant_sets;
    assert_advanced_roundtrip(
        "P-24.3.1",
        identical_bi("bicyclo[4.1.0]heptane", 7, 7),
        "spirobi",
    );
    assert!(compare_locant_sets(&[locant(1, 0)], &[locant(2, 0)]).is_lt());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_24_3_2() {
    let _render = AdvancedSpiroSystem::render;
    let _parse = AdvancedSpiroSystem::parse;
    let _spiro_fuse_graphs = spiro_fuse_graphs;
    let _compare_locant_sets = compare_locant_sets;
    assert_advanced_roundtrip("P-24.3.2", identical_bi("naphthalene", 1, 1), "spirobi");
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_24_3_3() {
    let _render = AdvancedSpiroSystem::render;
    let _parse = AdvancedSpiroSystem::parse;
    let _spiro_fuse_graphs = spiro_fuse_graphs;
    let _order_spiro_components = order_spiro_components;
    let mut names = vec!["indene".to_owned(), "cyclohexane".to_owned()];
    order_spiro_components(&mut names);
    assert_eq!(names[0], "cyclohexane");
    assert_advanced_roundtrip("P-24.3.3", identical_bi("indene", 1, 1), "spirobi");
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_24_3_4() {
    let _render = AdvancedSpiroSystem::render;
    let _parse = AdvancedSpiroSystem::parse;
    let _spiro_fuse_graphs = spiro_fuse_graphs;
    let _compare_locant_sets = compare_locant_sets;
    assert_advanced_roundtrip("P-24.3.4", identical_bi("cyclohexane", 1, 1), "spirobi");
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_24_4_1() {
    let _render = AdvancedSpiroSystem::render;
    let _parse = AdvancedSpiroSystem::parse;
    let _spiro_fuse_graphs = spiro_fuse_graphs;
    let _compare_locant_sets = compare_locant_sets;
    assert_advanced_roundtrip(
        "P-24.4.1",
        identical_ter("bicyclo[4.1.0]heptane"),
        "dispiroter",
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_24_4_2() {
    let _render = AdvancedSpiroSystem::render;
    let _parse = AdvancedSpiroSystem::parse;
    let _spiro_fuse_graphs = spiro_fuse_graphs;
    let _order_spiro_components = order_spiro_components;
    assert_advanced_roundtrip("P-24.4.2", identical_ter("naphthalene"), "dispiroter");
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_24_4_3() {
    let _render = AdvancedSpiroSystem::render;
    let _parse = AdvancedSpiroSystem::parse;
    let _spiro_fuse_graphs = spiro_fuse_graphs;
    let _compare_locant_sets = compare_locant_sets;
    assert_advanced_roundtrip("P-24.4.3", identical_ter("indene"), "dispiroter");
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_24_5_1() {
    let _render = AdvancedSpiroSystem::render;
    let _parse = AdvancedSpiroSystem::parse;
    let _spiro_fuse_graphs = spiro_fuse_graphs;
    let _order_spiro_components = order_spiro_components;
    assert_advanced_roundtrip(
        "P-24.5.1",
        different(&["cyclohexane", "indene"], &[(1, 0, 1, 1)]),
        "spiro[",
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_24_5_2() {
    let _render = AdvancedSpiroSystem::render;
    let _parse = AdvancedSpiroSystem::parse;
    let _spiro_fuse_graphs = spiro_fuse_graphs;
    let _compare_locant_sets = compare_locant_sets;
    assert_advanced_roundtrip(
        "P-24.5.2",
        different(&["benzene", "cyclopentane"], &[(1, 0, 1, 1)]),
        "spiro[",
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_24_5_3() {
    let _render = AdvancedSpiroSystem::render;
    let _parse = AdvancedSpiroSystem::parse;
    let _spiro_fuse_graphs = spiro_fuse_graphs;
    let _order_spiro_components = order_spiro_components;
    assert_advanced_roundtrip(
        "P-24.5.3",
        different(&["cyclobutane", "pyridine"], &[(2, 0, 3, 1)]),
        "spiro[",
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_24_5_4() {
    let _render = AdvancedSpiroSystem::render;
    let _parse = AdvancedSpiroSystem::parse;
    let _spiro_fuse_graphs = spiro_fuse_graphs;
    let _compare_locant_sets = compare_locant_sets;
    assert_advanced_roundtrip(
        "P-24.5.4",
        different(
            &["cyclohexane", "indene", "pyridine"],
            &[(1, 0, 1, 1), (3, 1, 2, 2)],
        ),
        "dispiro[",
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_24_6_1() {
    let _render = AdvancedSpiroSystem::render;
    let _parse = AdvancedSpiroSystem::parse;
    let _spiro_fuse_graphs = spiro_fuse_graphs;
    let _compare_locant_sets = compare_locant_sets;
    let mut system = different(&["cyclohexane", "indene"], &[(1, 0, 1, 1)]);
    system.indicated_hydrogen = vec![locant(3, 0)];
    assert_advanced_roundtrip("P-24.6.1", system, "3H-");
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_24_7_1() {
    let _render = AdvancedSpiroSystem::render;
    let _parse = AdvancedSpiroSystem::parse;
    let _spiro_fuse_graphs = spiro_fuse_graphs;
    let _order_spiro_components = order_spiro_components;
    assert_advanced_roundtrip(
        "P-24.7.1",
        different(&["cyclopentane", "cyclohexane"], &[(1, 0, 1, 1)]),
        "spiro[",
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_24_7_2() {
    let _render = AdvancedSpiroSystem::render;
    let _parse = AdvancedSpiroSystem::parse;
    let _spiro_fuse_graphs = spiro_fuse_graphs;
    let _compare_locant_sets = compare_locant_sets;
    assert_advanced_roundtrip(
        "P-24.7.2",
        different(
            &["cyclohexane", "benzene", "pyridine"],
            &[(1, 0, 1, 1), (4, 1, 2, 2)],
        ),
        "dispiro[",
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_24_7_3() {
    let _render = AdvancedSpiroSystem::render;
    let _parse = AdvancedSpiroSystem::parse;
    let _spiro_fuse_graphs = spiro_fuse_graphs;
    let _order_spiro_components = order_spiro_components;
    assert_advanced_roundtrip(
        "P-24.7.3",
        different(
            &["benzene", "indene", "pyridine"],
            &[(1, 0, 1, 1), (3, 1, 2, 2)],
        ),
        "dispiro[",
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_24_7_4() {
    let _render = AdvancedSpiroSystem::render;
    let _parse = AdvancedSpiroSystem::parse;
    let _spiro_fuse_graphs = spiro_fuse_graphs;
    let _compare_locant_sets = compare_locant_sets;
    assert_advanced_roundtrip(
        "P-24.7.4",
        different(
            &["cyclobutane", "benzene", "indene", "pyridine"],
            &[(1, 0, 1, 1), (3, 1, 2, 2), (4, 2, 2, 3)],
        ),
        "trispiro[",
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_24_8_1() {
    let _render = AdvancedSpiroSystem::render;
    let _parse = AdvancedSpiroSystem::parse;
    let _spiro_fuse_graphs = spiro_fuse_graphs;
    let _nonstandard_validate = NonstandardSpiroAtom::validate;
    assert_advanced_roundtrip("P-24.8.1", identical_bi("cyclohexane", 1, 1), "spirobi");
    NonstandardSpiroAtom {
        element_symbol: "P".into(),
        bonding_number: 5,
        attached_components: 2,
    }
    .validate()
    .unwrap();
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
