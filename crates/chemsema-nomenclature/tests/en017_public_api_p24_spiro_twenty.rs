use chemsema_nomenclature::english::advanced::{
    AdvancedSpiroSystem, BranchedSpiroCitationPlan, CommonSpiroAtomSystem, LambdaPrefix,
    NonstandardSpiroAtom, NonstandardSpiroName, PrimeLocant, SpiroBracketStyle,
    SpiroComponentRelationship, compare_locant_sets, compare_nonstandard_spiro_numberings,
    compare_spiro_locant_choices, order_spiro_components, spiro_fuse_graphs, spiro_fuse_many,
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
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    assert_eq!(structure_to_name(&graph, &options).unwrap().name, name);
    let parsed_public = name_to_structure(&NameInput {
        name: name.clone(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(parsed_public.graph.is_isomorphic_to(&graph).unwrap());
    let mut reordered = graph.clone();
    reordered.atoms.reverse();
    reordered.bonds.reverse();
    reordered.components[0].atoms.reverse();
    assert_eq!(structure_to_name(&reordered, &options).unwrap().name, name);
    let mut worse = descriptor;
    worse.segments.swap(0, 1);
    assert!(compare_spiro_descriptors(&worse, &worse).is_ok());
    assert!(
        PolyspiroDescriptor::parse_with_assembly("spiro[2.2]pentane", SpiroAssembly::Linear)
            .is_err()
    );
    // P-24.2.2, PDF pp. 170-171: the second printed dispiro example and the
    // first numbering-priority example must use the same public graph route,
    // not only the typed descriptor helper.
    for printed in ["dispiro[2.2.3⁶.2³]undecane", "dispiro[4.1.4⁷.2⁵]tridecane"] {
        let parsed = name_to_structure(&NameInput {
            name: printed.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{printed}: {error:?}"));
        assert_eq!(
            structure_to_name(&parsed.graph, &options).unwrap().name,
            printed
        );
    }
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
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    assert_eq!(structure_to_name(&graph, &options).unwrap().name, name);
    let parsed_public = name_to_structure(&NameInput {
        name: name.clone(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(parsed_public.graph.is_isomorphic_to(&graph).unwrap());
    let mut reordered = graph.clone();
    reordered.atoms.reverse();
    reordered.bonds.reverse();
    reordered.components[0].atoms.reverse();
    assert_eq!(structure_to_name(&reordered, &options).unwrap().name, name);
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
    // P-24.2.4.1.1-.2, PDF pp. 173-174: retain the hydrocarbon-spiro
    // numbering, minimize all heteroatom locants as a set, then use the
    // printed seniority order. Exercise the actual public bidirectional
    // graph route for both one and two replacement classes.
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    PolyspiroDescriptor::parse_with_assembly(
        "dispiro[4.2.4⁸.2⁵]tetradecane",
        SpiroAssembly::Linear,
    )
    .expect("printed P-24.2.4 dispiro hydrocarbon descriptor");
    for printed in [
        "6-oxaspiro[4.5]decane",
        "9-oxa-6-azaspiro[4.5]decane",
        "7-thia-9-azaspiro[4.5]decane",
        // P-24.2.4.1.1, PDF p. 173: skeletal replacement applies to a
        // spiro system made from monocyclic components, not merely to the
        // two-ring monospiro special case.
        "6,7,13,14-tetraoxadispiro[4.2.4⁸.2⁵]tetradecane",
        // P-24.2.4.2, PDF p. 174: the all-silicon preselected parent omits
        // exhaustive locants and uses the homogeneous decasilane stem.
        "spiro[4.5]decasilane",
        // P-24.2.4.3, PDF p. 174: alternating Si/O uses the short,
        // preselected siloxane family name; the printed skeletal-replacement
        // construction is the longer systematic alternative.
        "spiro[5.5]pentasiloxane",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: printed.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{printed}: {error:?}"));
        assert_eq!(parsed.canonical_name, printed);
        let named = structure_to_name(&parsed.graph, &options).unwrap();
        assert_eq!(named.name, printed);
        if matches!(printed, "spiro[4.5]decasilane" | "spiro[5.5]pentasiloxane") {
            assert!(
                parsed
                    .decisions
                    .iter()
                    .any(|decision| decision.source_section == "P-52.1.6")
            );
            assert!(
                named
                    .decisions
                    .iter()
                    .any(|decision| decision.source_section == "P-52.1.6")
            );
        }
        let mut reordered = parsed.graph;
        reordered.atoms.reverse();
        reordered.bonds.reverse();
        reordered.components[0].atoms.reverse();
        assert_eq!(
            structure_to_name(&reordered, &options).unwrap().name,
            printed
        );
    }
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
    // P-24.3.1, PDF pp. 174-175: the printed saturated example must pass
    // through the public graph API. The component numbering is retained,
    // the second component receives primes, and unprimed locants are cited
    // first before the nondetachable spirobi prefix.
    let printed = "7,7′-spirobi[bicyclo[4.1.0]heptane]";
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    let parsed = name_to_structure(&NameInput {
        name: printed.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap_or_else(|error| panic!("{printed}: {error:?}"));
    assert_eq!(parsed.canonical_name, printed);
    assert_eq!(
        structure_to_name(&parsed.graph, &options).unwrap().name,
        printed
    );
    let mut reordered = parsed.graph;
    reordered.atoms.reverse();
    reordered.bonds.reverse();
    reordered.components[0].atoms.reverse();
    assert_eq!(
        structure_to_name(&reordered, &options).unwrap().name,
        printed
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
    // P-24.3.2, PDF p. 175: maximum noncumulative double bonds are assigned
    // only after the two naphthalene skeletons are joined. The two remaining
    // indicated hydrogens precede the spiro-junction locants.
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    for printed in [
        "1H,1′H-2,2′-spirobi[naphthalene]",
        "3H,3′H-2,2′-spirobi[[1]benzothiophene]",
        "1,1′-spirobi[indene]",
        "1,1′-spirobi[isoindole]",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: printed.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{printed}: {error:?}"));
        assert_eq!(parsed.canonical_name, printed);
        assert_eq!(
            structure_to_name(&parsed.graph, &options).unwrap().name,
            printed
        );
        let mut reordered = parsed.graph;
        reordered.atoms.reverse();
        reordered.bonds.reverse();
        reordered.components[0].atoms.reverse();
        assert_eq!(
            structure_to_name(&reordered, &options).unwrap().name,
            printed
        );
    }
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
    // P-24.3.3, PDF p. 175: when the two identical components may exchange
    // primed status, the lower spiro locant belongs to the unprimed component.
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    for printed in [
        "1′H,2H-1,2′-spirobi[azulene]",
        "2′H,3H-2,3′-spirobi[[1]benzothiophene]",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: printed.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{printed}: {error:?}"));
        assert_eq!(
            structure_to_name(&parsed.graph, &options).unwrap().name,
            printed
        );
    }
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_24_3_4() {
    let _render = AdvancedSpiroSystem::render;
    let _parse = AdvancedSpiroSystem::parse;
    let _spiro_fuse_graphs = spiro_fuse_graphs;
    let _compare_locant_sets = compare_locant_sets;
    assert_advanced_roundtrip("P-24.3.4", identical_bi("cyclohexane", 1, 1), "spirobi");
    // P-24.3.4, PDF p. 176: heteroatoms in von Baeyer components are cited
    // as skeletal-replacement prefixes before the completed hydrocarbon
    // spirobi name. Spiro locants are minimized before heteroatom locants.
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    for printed in [
        "5,6′-dithia-2,2′-spirobi[bicyclo[2.2.2]octane]",
        "6,6′-dioxa-3,3′-spirobi[bicyclo[3.2.1]octane]",
        "6-sila-2,2′-spirobi[bicyclo[2.2.1]heptane]",
        "6-oxa-6′-thia-2,2′-spirobi[bicyclo[2.2.1]heptane]",
        "2-sila-2,3′-spirobi[bicyclo[3.2.1]octane]",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: printed.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{printed}: {error:?}"));
        assert_eq!(
            structure_to_name(&parsed.graph, &options).unwrap().name,
            printed
        );
    }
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
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    for printed in [
        "3,3′:6′,6′′-dispiroter[bicyclo[3.1.0]hexane]",
        "1H,1′H,1′′H,3′H-2,2′:7′,2′′-dispiroter[naphthalene]",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: printed.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{printed}: {error:?}"));
        assert_eq!(
            structure_to_name(&parsed.graph, &options).unwrap().name,
            printed
        );
    }
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_24_4_2() {
    let _render = AdvancedSpiroSystem::render;
    let _parse = AdvancedSpiroSystem::parse;
    let _spiro_fuse_graphs = spiro_fuse_graphs;
    let _order_spiro_components = order_spiro_components;
    assert_advanced_roundtrip("P-24.4.2", identical_ter("naphthalene"), "dispiroter");
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    for printed in [
        "2,3′:7′,7′′-dispiroter[bicyclo[4.1.0]heptane]",
        "1′′H,2H,5′H,7′H-1,6′:1′,2′′-dispiroter[naphthalene]",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: printed.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{printed}: {error:?}"));
        assert_eq!(
            structure_to_name(&parsed.graph, &options).unwrap().name,
            printed
        );
    }
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_24_4_3() {
    let _render = AdvancedSpiroSystem::render;
    let _parse = AdvancedSpiroSystem::parse;
    let _spiro_fuse_graphs = spiro_fuse_graphs;
    let _compare_locant_sets = compare_locant_sets;
    assert_advanced_roundtrip("P-24.4.3", identical_ter("indene"), "dispiroter");
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    for printed in [
        "1′H,2H,3′′H,4′aH-3,7′:2′,7′′-dispiroter[quinoline]",
        "7-oxa-2,3′:7′,7′′-dispiroter[bicyclo[4.1.0]heptane]",
        "6,6′,6′′,8,8′,8′′-hexaoxa-2,7′:2′,7′′-dispiroter[bicyclo[3.2.1]octane]",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: printed.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{printed}: {error:?}"));
        assert_eq!(
            structure_to_name(&parsed.graph, &options).unwrap().name,
            printed
        );
    }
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
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    for printed in [
        "spiro[cyclohexane-1,1′-indene]",
        "spiro[piperidine-4,9′-xanthene]",
        "1′H-spiro[imidazolidine-4,2′-quinoxaline]",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: printed.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{printed}: {error:?}"));
        assert_eq!(
            structure_to_name(&parsed.graph, &options).unwrap().name,
            printed
        );
    }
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
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    for printed in [
        "3-thiaspiro[bicyclo[2.2.2]octane-2,9′-fluorene]",
        "2′,12′-dioxaspiro[bicyclo[2.2.1]heptane-2,1′-cyclododecane]",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: printed.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{printed}: {error:?}"));
        assert_eq!(
            structure_to_name(&parsed.graph, &options).unwrap().name,
            printed
        );
    }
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
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    for printed in [
        "1H,2′H-spiro[benzo[g]isoquinoline-8,9′-benzo[h]isoquinoline]",
        "2′H,5H-spiro[thieno[2,3-b]furan-4,3′-thieno[3,2-b]furan]",
        "spiro[[1,2]benzodithiole-3,2′-[1,3]benzodithiole]",
        "spiro[[3,1]benzoxazine-7,6′-[2,3]benzoxazine]",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: printed.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{printed}: {error:?}"));
        assert_eq!(
            structure_to_name(&parsed.graph, &options).unwrap().name,
            printed
        );
    }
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
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    for printed in [
        "spiro[bicyclo[2.2.2]octane-2,3′-bicyclo[3.2.1]octane]",
        "3,3′-dioxaspiro[bicyclo[2.2.2]octane-2,6′-bicyclo[3.2.1]octane]",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: printed.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{printed}: {error:?}"));
        assert_eq!(
            structure_to_name(&parsed.graph, &options).unwrap().name,
            printed
        );
    }
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_24_6_1() {
    let _render = AdvancedSpiroSystem::render;
    let _parse = AdvancedSpiroSystem::parse;
    let _spiro_fuse_graphs = spiro_fuse_graphs;
    let _compare_spiro_locant_choices = compare_spiro_locant_choices;
    let mut system = different(&["cyclohexane", "indene"], &[(1, 0, 1, 1)]);
    system.indicated_hydrogen = vec![locant(3, 0)];
    assert_advanced_roundtrip("P-24.6.1", system, "3H-");
    assert!(
        compare_spiro_locant_choices(
            &[(locant(2, 0), locant(3, 1))],
            &[(locant(2, 0), locant(6, 1))]
        )
        .is_lt()
    );
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    for printed in [
        "dispiro[fluorene-9,1′-cyclohexane-4′,1′′-indene]",
        "2′′H,4′′H-trispiro[cyclohexane-1,1′-cyclopentane-3′,3′′-cyclopenta[b]pyran-6′′,1′′′-cyclohexane]",
        "7′-azadispiro[fluorene-9,2′-bicyclo[2.2.1]heptane-5′,1′′-indene]",
        "3,6-dioxadispiro[bicyclo[2.2.1]heptane-2,2′-[1,4]dioxane-5′,2′′-pyran]",
        "dispiro[[1,3]dioxolane-2,3′-bicyclo[3.2.1]octane-6′,2′′-[1,3]dioxolane]",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: printed.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{printed}: {error:?}"));
        assert_eq!(
            structure_to_name(&parsed.graph, &options).unwrap().name,
            printed
        );
    }
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_24_7_1() {
    let _render = AdvancedSpiroSystem::render;
    let _parse = AdvancedSpiroSystem::parse;
    let _spiro_fuse_graphs = spiro_fuse_graphs;
    let _branched_plan = BranchedSpiroCitationPlan::ordered_terminals;
    assert_advanced_roundtrip(
        "P-24.7.1",
        different(&["cyclopentane", "cyclohexane"], &[(1, 0, 1, 1)]),
        "spiro[",
    );
    let plan = BranchedSpiroCitationPlan {
        central_component: "[1,3,5]trithiane".into(),
        terminal_components: vec![
            "bicyclo[2.2.1]heptane".into(),
            "bicyclo[2.2.1]heptane".into(),
            "bicyclo[2.2.1]heptane".into(),
        ],
        central_spiro_locants: vec![locant(6, 0), locant(2, 0), locant(4, 0)],
    };
    assert_eq!(plan.ordered_terminals().unwrap()[0].1, locant(2, 0));
    let printed = "trispiro[[1,3,5]trithiane-2,2′:4,2′′:6,2′′′-tris(bicyclo[2.2.1]heptane)]";
    let parsed = name_to_structure(&NameInput {
        name: printed.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            }
        )
        .unwrap()
        .name,
        printed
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
    let plan = BranchedSpiroCitationPlan {
        central_component: "cycloheptane".into(),
        terminal_components: vec!["indene".into(), "cyclopentane".into(), "imidazole".into()],
        central_spiro_locants: vec![locant(5, 1), locant(1, 1), locant(3, 1)],
    };
    let ordered = plan.ordered_terminals().unwrap();
    assert_eq!(ordered[0].0, "cyclopentane");
    assert_eq!(ordered[0].1, locant(1, 1));
    assert_eq!(ordered[1].0, "imidazole");
    assert_eq!(ordered[1].1, locant(3, 1));
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    for printed in [
        "trispiro[[1,3]benzodioxole-2,1′-cyclohexane-2′,2′′:4′,2′′′-bis([1,3]dioxolane)]",
        "trispiro[cyclohexane-1,2′-[1,5]dithiocane-6′,1′′-cyclopentane-4′,2′′′-indene]",
        "3H-trispiro[[1,4]benzodioxine-2,1′-cycloheptane-3′,1′′:5′,1′′′-bis(cyclopentane)]",
        "trispiro[cyclopentane-1,1′-cyclohexane-3′,2′′-imidazole-5′,1′′′-indene]",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: printed.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{printed}: {error:?}"));
        assert_eq!(
            structure_to_name(&parsed.graph, &options).unwrap().name,
            printed
        );
    }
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
    let printed = "trispiro[bis(cyclohexane)-1,2′:6′,1′′-[1,5]dithiocane-4′,2′′′-indene]";
    let parsed = name_to_structure(&NameInput {
        name: printed.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            }
        )
        .unwrap()
        .name,
        printed
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_24_7_4() {
    let _render = AdvancedSpiroSystem::render;
    let _parse = AdvancedSpiroSystem::parse;
    let _spiro_fuse_graphs = spiro_fuse_graphs;
    let _compare_locant_sets = compare_locant_sets;
    let composite = different(
        &["cyclobutane", "benzene", "indene", "pyridine"],
        &[(1, 0, 1, 1), (3, 1, 2, 2), (4, 2, 2, 3)],
    );
    assert_verified("P-24.7.4");
    assert!(
        composite
            .render_with_bracket_style(SpiroBracketStyle::Brace)
            .unwrap()
            .contains("trispiro{")
    );
    assert_eq!(
        AdvancedSpiroSystem::parse(
            &composite
                .render_with_bracket_style(SpiroBracketStyle::Brace)
                .unwrap()
        )
        .unwrap(),
        composite
    );
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    for printed in [
        "trispiro{bis(cyclohexane)-1,4′:1′′,6′-furo[3,4-d][1,3]oxathiole-2′,14′′′-[7]oxadispiro[5.1.5⁸.2⁶]pentadecane}",
        "trispiro{1-oxaspiro[2.3]hexane-2,3′:4,3′′:5,3′′′-tris(tetracyclo[3.2.0.0²,⁷.0⁴,⁶]heptane)}",
        "1λ5,3λ5,5λ5,7λ5-tetraspiro{tetraspiro[2,4,6,8,9,10-hexathia-1,3,5,7-tetraphosphaadamantane-1,2′:3,2′′:5,2′′′:7,2′′′ ′-tetrakis([1,3,2]oxathiaphosphetane)]-4′,7′′′ ′′:4′′,7′′′ ′′′:4′′′,7′′′ ′′′ ′:4′′′ ′,7′′′ ′′′ ′′-tetrakis(pyrano[2,3-c]acridine)}",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: printed.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{printed}: {error:?}"));
        assert_eq!(
            structure_to_name(&parsed.graph, &options).unwrap().name,
            printed
        );
        if printed.starts_with("1λ5") {
            // P-24.7.4.1, example 2, p.194 erratum: the inner unit ends here.
            let unclosed = printed.replace("oxathiaphosphetane)]-", "oxathiaphosphetane)-");
            assert_ne!(unclosed, printed);
            assert!(name_to_structure(&NameInput {
                name: unclosed, language: NamingLanguage::English, kind: Some(NameKind::Preferred),
            }).is_err());
            assert_eq!(parsed.graph.atoms.len(), 90);
            for atom in parsed.graph.atoms.iter().filter(|a| matches!(a.atomic_number, 8 | 16)) {
                let bonds = parsed.graph.bonds.iter().filter(|b| b.atoms.contains(&atom.id)).collect::<Vec<_>>();
                assert_eq!(bonds.len(), 2);
                assert!(bonds.iter().all(|b| b.kind == chemsema_nomenclature::graph::BondKind::Single));
            }
            let analysis = chemsema_nomenclature::analyze_name(&NameInput {
                name: printed.into(), language: NamingLanguage::English, kind: Some(NameKind::Preferred),
            }, &Default::default()).unwrap();
            analysis.input_requirement.unwrap();
            for (atomic_number, expected) in [(6, 64), (7, 4), (8, 8), (15, 4), (16, 10)] {
                assert_eq!(
                    parsed
                        .graph
                        .atoms
                        .iter()
                        .filter(|atom| atom.atomic_number == atomic_number)
                        .count(),
                    expected
                );
            }
        }
    }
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
    let lambda = LambdaPrefix {
        locant: locant(7, 0),
        bonding_number: 5,
    };
    assert_eq!(lambda.render().unwrap(), "7λ5");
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
fn evidence_v2_p_24_8_2_lambda_prefix_belongs_to_complete_spirobi_name() {
    let _nonstandard_name = NonstandardSpiroName::render;
    assert_verified("P-24.8.2");
    let spiro = identical_bi("[1,3,2]benzodioxathiole", 2, 2);
    let name = NonstandardSpiroName {
        indicated_hydrogen: Vec::new(),
        lambdas: vec![LambdaPrefix {
            locant: locant(2, 0),
            bonding_number: 4,
        }],
        spiro,
        bracket_style: SpiroBracketStyle::Square,
    };
    assert_eq!(
        name.render().unwrap(),
        "2λ4-2,2′-spirobi[[1,3,2]benzodioxathiole]"
    );
    let mut bad = name;
    bad.lambdas[0].locant = locant(2, 1);
    assert!(bad.validate().is_err());
    assert_public_graph_invariants();
}

#[test]
fn p24_6_and_p24_7_do_not_impose_a_four_component_ceiling() {
    let system = different(
        &[
            "cyclopropane",
            "cyclobutane",
            "cyclopentane",
            "cyclohexane",
            "cycloheptane",
        ],
        &[(1, 0, 1, 1), (2, 1, 1, 2), (2, 2, 1, 3), (2, 3, 1, 4)],
    );
    let name = system.render().unwrap();
    assert!(name.starts_with("tetraspiro["));
    assert_eq!(AdvancedSpiroSystem::parse(&name).unwrap(), system);
}

#[test]
fn p24_8_1_2_prefers_the_higher_bonding_number_at_the_lower_locant() {
    assert!(
        compare_nonstandard_spiro_numberings(
            &[(locant(2, 0), 6), (locant(4, 0), 4)],
            &[(locant(2, 0), 4), (locant(4, 0), 6)],
        )
        .is_lt()
    );
}

#[test]
fn p24_8_3_common_nonstandard_spiro_atom_uses_spiroter_and_one_graph_node() {
    let system = CommonSpiroAtomSystem {
        component: "[1,3,2]benzodioxathiole".into(),
        locants: vec![locant(2, 0), locant(2, 1), locant(2, 2)],
        indicated_hydrogen: Vec::new(),
        lambda: LambdaPrefix {
            locant: locant(2, 0),
            bonding_number: 6,
        },
    };
    assert_eq!(
        system.render().unwrap(),
        "2λ6-2,2′,2′′-spiroter[[1,3,2]benzodioxathiole]"
    );

    let ring = parse_smiles("C1CC1").unwrap();
    let fused = spiro_fuse_many(&[(&ring, "a1"), (&ring, "a1"), (&ring, "a1")]).unwrap();
    assert_eq!(fused.atoms.len(), ring.atoms.len() * 3 - 2);
    assert_eq!(
        fused
            .bonds
            .iter()
            .filter(|bond| bond.atoms.iter().any(|atom| atom == "p-p-a1"))
            .count(),
        6
    );
}

#[test]
fn p24_8_5_renders_each_nonstandard_spiro_atom_at_its_own_lower_locant() {
    let spiro = different(
        &["thiane", "benzo[1,2-c:4,5-c′]dithiophene", "thiolane"],
        &[(2, 0, 2, 1), (6, 1, 1, 2)],
    );
    let name = NonstandardSpiroName {
        indicated_hydrogen: vec![locant(1, 1), locant(3, 1)],
        lambdas: vec![
            LambdaPrefix {
                locant: locant(2, 0),
                bonding_number: 4,
            },
            LambdaPrefix {
                locant: locant(1, 2),
                bonding_number: 4,
            },
        ],
        spiro,
        bracket_style: SpiroBracketStyle::Square,
    };
    assert!(
        name.render()
            .unwrap()
            .starts_with("1′H,3′H-1′′λ4,2λ4-dispiro[")
    );
}

#[test]
fn p24_8_manually_reviewed_source_names_use_the_public_graph_path() {
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    for printed in [
        "7λ5-phosphaspiro[3.5]nonane",
        "7λ5-phospha-2-silaspiro[3.5]nonane",
        "4λ4-thiaspiro[3.5]nonane",
        "2λ6,4λ4-dithiaspiro[5.5]undecane",
        "1,4,6,9,10,13-hexaoxa-5λ6-thiaspiro[4.4³.4⁵]tridecane",
        "3λ6-thiaspiro[2.4³.5³]dodecane",
        "7λ6-thiatrispiro[2.0.2.2⁷.3⁷.2⁴.3³]heptadecane",
        "3λ6-thiatrispiro[2.2.2⁶.2.2¹¹.2³.2³]heptadecane",
        "5λ6-thiatrispiro[2.1.1.2⁷.1⁵.2⁵.2³]tetradecane",
        "2λ4-2,2′-spirobi[[1,3,2]benzodioxathiole]",
        "1H-2λ5-2,2′-spirobi[[1,3,2]benzodiazaphosphinine]",
        "2λ6-2,2′,2′′-spiroter[[1,3,2]benzodioxathiole]",
        "3H-2λ5-spiro[[1,3,2]benzoxazaphosphole-2,2′-[1,3,5,2]triazaphosphinine]",
        "3H-1′λ5-spiro[[1,4,2]oxazaphosphole-2,1′-[2,8,9]trioxa[1]phosphaadamantane]",
        "3H-2λ5,5′λ5-spiro[[1,3,2]benzoxazaphosphole-2,2′-[1,3,2,5]diazadiphosphinine]",
        "2λ6-spiro[[1,3,2]benzodioxathiole-2,2′-([1,2,3]benzoxadithiole)-2,5′′-dibenzo[b,d]thiophene]",
        "2λ6-spiro[bis([1,3,2]benzodioxathiole)-2,2′:2′,2′′-[1,2,3]benzoxadithiole]",
        "1′H,3′H-1λ4,1′′λ4-dispiro[thiane-1,2′-benzo[1,2-c:4,5-c′]dithiophene-6′,1′′-thiolane]",
        "1′′λ6-dispiro[bis([1,3,2]benzodioxathiole)-2,1′′:2′,1′′-thiopyran-4′′,1′′′-cyclopentane]",
        "1′λ4-trispiro[cyclopentane-1,5′-[1,4]dithiane-2′,2′′-indene-1′,1′′′-thiophene]",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: printed.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{printed}: {error:?}"));
        assert_eq!(
            structure_to_name(&parsed.graph, &options).unwrap().name,
            printed
        );
    }
}
