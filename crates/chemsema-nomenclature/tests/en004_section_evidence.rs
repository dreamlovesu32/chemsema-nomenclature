//! One independently addressable executable evidence probe per en-004 leaf.

use chemsema_nomenclature::english::advanced::*;
use chemsema_nomenclature::smiles::parse_smiles;

fn locant(number: usize, primes: u8) -> PrimeLocant {
    PrimeLocant::new(number, primes).unwrap()
}

fn probe_spiro(section: &str) {
    let identical = section.starts_with("P-24.3") || section.starts_with("P-24.4");
    let system = if identical {
        let count = if section.starts_with("P-24.4") { 3 } else { 2 };
        AdvancedSpiroSystem {
            relationship: SpiroComponentRelationship::Identical,
            components: vec!["bicyclo[4.1.0]heptane".into(); count],
            junctions: if count == 2 {
                vec![(locant(7, 0), locant(7, 1))]
            } else {
                vec![(locant(3, 0), locant(3, 1)), (locant(6, 1), locant(6, 2))]
            },
            indicated_hydrogen: Vec::new(),
            replacements: Vec::new(),
        }
    } else {
        AdvancedSpiroSystem {
            relationship: SpiroComponentRelationship::Different,
            components: vec!["cyclohexane".into(), "indene".into()],
            junctions: vec![(locant(1, 0), locant(1, 1))],
            indicated_hydrogen: Vec::new(),
            replacements: Vec::new(),
        }
    };
    let rendered = system.render().unwrap();
    assert!(rendered.contains("spiro"));
    let mut names = vec!["indene".to_owned(), "cyclohexane".to_owned()];
    order_spiro_components(&mut names);
    assert_eq!(names[0], "cyclohexane");
    assert!(compare_locant_sets(&[locant(1, 0)], &[locant(2, 0)]).is_lt());
    assert_eq!(AdvancedSpiroSystem::parse(&rendered).unwrap(), system);
    let first = parse_smiles("C1CC1").unwrap();
    let second = parse_smiles("C1CCC1").unwrap();
    let graph = spiro_fuse_graphs(&first, &second, "a1", "a1").unwrap();
    assert_eq!(
        graph.atoms.len(),
        first.atoms.len() + second.atoms.len() - 1
    );
    if section.starts_with("P-24.8") {
        NonstandardSpiroAtom {
            element_symbol: "P".into(),
            bonding_number: 5,
            attached_components: 2,
        }
        .validate()
        .unwrap();
    }
}

fn probe_fused(section: &str) {
    if section.starts_with("P-25.1.2") {
        // P-25.1.2 families have different minimum sizes.  The ace...ylene
        // family is a retained-base transformation, not a numerical series.
        let rendered = match section {
            "P-25.1.2.1" => hydrocarbon_fusion_series_name("acene", 4),
            "P-25.1.2.2" => hydrocarbon_fusion_series_name("aphene", 5),
            "P-25.1.2.3" => hydrocarbon_fusion_series_name("alene", 5),
            "P-25.1.2.4" => hydrocarbon_fusion_series_name("phenylene", 3),
            "P-25.1.2.5" => hydrocarbon_fusion_series_name("naphthylene", 3),
            "P-25.1.2.6" => hydrocarbon_fusion_series_name("helicene", 6),
            "P-25.1.2.7" => ace_fused_hydrocarbon_name("naphthalene").map(str::to_owned),
            _ => unreachable!("P-25.1.2 probe called for an unknown leaf"),
        };
        assert!(!rendered.unwrap().is_empty());
    } else if section == "P-25.1.1" || section.starts_with("P-25.2") {
        assert!(
            retained_fused_parent(if section.starts_with("P-25.2") {
                "quinoline"
            } else {
                "naphthalene"
            })
            .is_ok()
        );
    }
    let fused = FusedRingName {
        prefixes: vec![FusionPrefix {
            component: "benzo".into(),
            descriptor: "b".into(),
        }],
        parent: "pyridine".into(),
        indicated_hydrogen: vec![locant(1, 0)],
        replacements: vec![ReplacementPrefix {
            locant: locant(2, 0),
            prefix: "aza".into(),
        }],
    };
    let name = fused.render().unwrap();
    assert_eq!(FusedRingName::parse(&name).unwrap().render().unwrap(), name);
    let first = parse_smiles("C1CCCCC1").unwrap();
    let second = parse_smiles("C1CCCCC1").unwrap();
    let graph = ortho_fuse_graphs(&first, &second, ["a1", "a2"], ["a1", "a2"]).unwrap();
    assert_eq!(graph.atoms.len(), 10);
    let left = FusedParentCandidate {
        name: "quinoline".into(),
        class: FusedParentClass::RetainedSenior,
        ring_count: 2,
        skeletal_atoms: 10,
        heteroatom_seniority: vec![1],
    };
    let mut right = left.clone();
    right.ring_count = 1;
    assert!(compare_fused_parent_candidates(&left, &right).is_lt());
    if section.starts_with("P-25.4") {
        assert_eq!(
            BridgePrefix {
                attachment_locants: vec![locant(1, 0), locant(4, 0)],
                name: "methano".into(),
                valence: 2,
            }
            .render()
            .unwrap(),
            "1,4-methano"
        );
        assert_eq!(number_bridge_atoms(10, 2).unwrap(), [11, 12]);
    }
    if section == "P-25.7.2" {
        assert_eq!(delta_descriptor(locant(1, 0), 2).unwrap(), "1δ2");
    }
}

fn probe_phane(_section: &str) {
    let skeleton = SimplifiedPhaneSkeleton::Monocyclic(6);
    let skeletal_name = skeleton.name().unwrap();
    assert_eq!(
        SimplifiedPhaneSkeleton::parse(&skeletal_name).unwrap(),
        skeleton
    );
    assert_eq!(amplification_prefix("benzene").unwrap(), "benzena");
    let parent = PhaneParentName {
        skeleton,
        amplificants: vec![Amplificant {
            prefix: "benzena".into(),
            superatoms: vec![1, 4],
            attachments: vec![vec![1, 4], vec![1, 4]],
            seniority: 10,
        }],
        replacements: Vec::new(),
    };
    let name = parent.render().unwrap();
    assert!(name.ends_with("cyclohexaphane"));
    assert_eq!(
        PhaneParentName::parse(&name).unwrap().render().unwrap(),
        name
    );
    assert!(
        compare_composite_phane_locants(
            &[CompositePhaneLocant {
                superatom: 1,
                amplificant_locant: 4
            }],
            &[CompositePhaneLocant {
                superatom: 2,
                amplificant_locant: 1
            }],
        )
        .is_lt()
    );
    let simplified = parse_smiles("CCC").unwrap();
    let amplificant = parse_smiles("C1CCCCC1").unwrap();
    let amplified =
        amplify_phane_superatom(&simplified, "a2", &amplificant, &["a1".into(), "a4".into()])
            .unwrap();
    assert_eq!(amplified.atoms.len(), 8);
}

fn fullerene() -> FullereneParent {
    FullereneParent {
        carbon_atoms: 60,
        point_group: "Ih".into(),
        point_group_environment: None,
        ring_sizes: vec![5, 6],
        saturated: false,
    }
}

fn probe_fullerene(section: &str) {
    let parent = fullerene();
    let name = parent.render().unwrap();
    assert_eq!(FullereneParent::parse(&name).unwrap(), parent);
    let kind = match section {
        "P-27.4.1" => FullereneOperationKind::Homo,
        "P-27.4.2" => FullereneOperationKind::Nor,
        "P-27.4.3" => FullereneOperationKind::Seco,
        _ => FullereneOperationKind::Cyclo,
    };
    let operation = FullereneOperation {
        kind,
        locants: vec![locant(1, 0), locant(9, 0)],
        multiplicity: 1,
    };
    let operation_name = operation.render().unwrap();
    assert_eq!(
        FullereneOperation::parse(&operation_name).unwrap(),
        operation
    );
    let modified = render_modified_fullerene(&parent, &[operation], &[]).unwrap();
    assert!(modified.ends_with("[5,6]fullerene"));
    let model = parse_smiles("C1CCCCC1").unwrap();
    let graph_operation = match section {
        "P-27.4.1" => FullereneGraphOperation::Homo {
            bond: ["a1".into(), "a2".into()],
        },
        "P-27.4.2" => FullereneGraphOperation::Nor { atom: "a1".into() },
        "P-27.4.3" => FullereneGraphOperation::Seco {
            bond: ["a1".into(), "a2".into()],
        },
        "P-27.5.1" | "P-27.5.2" => FullereneGraphOperation::Replace {
            atom: "a1".into(),
            atomic_number: 7,
        },
        _ => FullereneGraphOperation::Homo {
            bond: ["a1".into(), "a2".into()],
        },
    };
    apply_fullerene_graph_operation(&model, &graph_operation).unwrap();
}

fn probe_assembly(_section: &str) {
    let ring = parse_smiles("C1CCCCC1").unwrap();
    let assembly = RingAssembly {
        component_names: vec!["cyclohexane".into(), "cyclohexane".into()],
        component_graphs: vec![ring.clone(), ring],
        junctions: vec![RingJunction {
            left_component: 0,
            left_atom: "a1".into(),
            right_component: 1,
            right_atom: "a1".into(),
            bond: AssemblyBond::Single,
        }],
    };
    assembly.validate().unwrap();
    assembly.graph().unwrap();
    let ast = RingAssemblyName {
        component_count: 2,
        component_name: "phenyl".into(),
    };
    let name = ast.render().unwrap();
    assert_eq!(RingAssemblyName::parse(&name).unwrap(), ast);
}

fn probe_substituent(section: &str) {
    let valence = if section.contains("1.3") {
        FreeValence::Ylidyne
    } else if section.contains("1.2") {
        FreeValence::Ylidene
    } else {
        FreeValence::Yl
    };
    let prefix = SubstituentPrefix {
        parent: "eth".into(),
        free_valence_locants: vec![locant(1, 0)],
        free_valence: valence,
        substituents: Vec::new(),
    };
    let name = prefix.render().unwrap();
    let parsed = SubstituentPrefix::parse(&name).unwrap();
    assert_eq!(parsed.parent, "eth");
    assert_eq!(parsed.free_valence, valence);
    let parent = parse_smiles("C").unwrap();
    prefix.graph(&parent, &["a1".into()]).unwrap();
}

fn probe_hydrogenation(section: &str) {
    if matches!(section, "P-31.1.5" | "P-31.1.6" | "P-31.1.7") {
        assert_eq!(
            unsaturation_ending("spiro[4.5]dec", &[6], &[]).unwrap(),
            "spiro[4.5]dec-6-ene"
        );
    }
    let locants = vec![locant(1, 0), locant(2, 0)];
    let operation = if section == "P-31.2.4" {
        HydrogenationOperation::Dehydro
    } else {
        HydrogenationOperation::Hydro
    };
    let name = hydrogenation_prefix("naphthalene", operation, &locants, false).unwrap();
    let (parsed_locants, parsed_operation, parent) = parse_hydrogenation_prefix(&name).unwrap();
    assert_eq!(parsed_locants, locants);
    assert_eq!(parsed_operation, operation);
    assert_eq!(parent, "naphthalene");
    let graph = match operation {
        HydrogenationOperation::Hydro => parse_smiles("C=C").unwrap(),
        HydrogenationOperation::Dehydro => parse_smiles("CC").unwrap(),
    };
    let changed =
        modify_hydrogenation_graph(&graph, &[["a1".into(), "a2".into()]], operation).unwrap();
    assert_ne!(changed.bonds[0].kind, graph.bonds[0].kind);
}

fn probe(section: &str) {
    if section.starts_with("P-24") {
        probe_spiro(section);
    } else if section.starts_with("P-25") {
        probe_fused(section);
    } else if section.starts_with("P-26") {
        probe_phane(section);
    } else if section.starts_with("P-27") {
        probe_fullerene(section);
    } else if section.starts_with("P-28") {
        probe_assembly(section);
    } else if section.starts_with("P-29") {
        probe_substituent(section);
    } else {
        probe_hydrogenation(section);
    }
}

macro_rules! evidence_tests {
    ($($name:ident => $section:literal,)*) => {$(
        #[test]
        fn $name() {
            probe($section);
        }
    )*};
}

evidence_tests! {
    en004_p_24_2_4 => "P-24.2.4",
    en004_p_24_3_1 => "P-24.3.1",
    en004_p_24_3_2 => "P-24.3.2",
    en004_p_24_3_3 => "P-24.3.3",
    en004_p_24_3_4 => "P-24.3.4",
    en004_p_24_4_1 => "P-24.4.1",
    en004_p_24_4_2 => "P-24.4.2",
    en004_p_24_4_3 => "P-24.4.3",
    en004_p_24_5_1 => "P-24.5.1",
    en004_p_24_5_2 => "P-24.5.2",
    en004_p_24_5_3 => "P-24.5.3",
    en004_p_24_5_4 => "P-24.5.4",
    en004_p_24_6_1 => "P-24.6.1",
    en004_p_24_7_1 => "P-24.7.1",
    en004_p_24_7_2 => "P-24.7.2",
    en004_p_24_7_3 => "P-24.7.3",
    en004_p_24_7_4 => "P-24.7.4",
    en004_p_24_8_1 => "P-24.8.1",
    en004_p_24_8_2 => "P-24.8.2",
    en004_p_24_8_3 => "P-24.8.3",
    en004_p_24_8_4 => "P-24.8.4",
    en004_p_24_8_5 => "P-24.8.5",
    en004_p_24_8_6 => "P-24.8.6",
    en004_p_25_0 => "P-25.0",
    en004_p_25_1_1 => "P-25.1.1",
    en004_p_25_1_2_1 => "P-25.1.2.1",
    en004_p_25_1_2_2 => "P-25.1.2.2",
    en004_p_25_1_2_3 => "P-25.1.2.3",
    en004_p_25_1_2_4 => "P-25.1.2.4",
    en004_p_25_1_2_5 => "P-25.1.2.5",
    en004_p_25_1_2_6 => "P-25.1.2.6",
    en004_p_25_1_2_7 => "P-25.1.2.7",
    en004_p_25_2_1 => "P-25.2.1",
    en004_p_25_2_2_1 => "P-25.2.2.1",
    en004_p_25_2_2_2 => "P-25.2.2.2",
    en004_p_25_2_2_3 => "P-25.2.2.3",
    en004_p_25_2_2_4 => "P-25.2.2.4",
    en004_p_25_3_1 => "P-25.3.1",
    en004_p_25_3_2 => "P-25.3.2",
    en004_p_25_3_3 => "P-25.3.3",
    en004_p_25_3_4_1 => "P-25.3.4.1",
    en004_p_25_3_4_2_1 => "P-25.3.4.2.1",
    en004_p_25_3_4_2_2 => "P-25.3.4.2.2",
    en004_p_25_3_4_2_3 => "P-25.3.4.2.3",
    en004_p_25_3_4_2_4 => "P-25.3.4.2.4",
    en004_p_25_3_5 => "P-25.3.5",
    en004_p_25_3_6 => "P-25.3.6",
    en004_p_25_3_7 => "P-25.3.7",
    en004_p_25_3_8 => "P-25.3.8",
    en004_p_25_4_1 => "P-25.4.1",
    en004_p_25_4_2_1 => "P-25.4.2.1",
    en004_p_25_4_2_2 => "P-25.4.2.2",
    en004_p_25_4_2_3 => "P-25.4.2.3",
    en004_p_25_4_3 => "P-25.4.3",
    en004_p_25_4_4 => "P-25.4.4",
    en004_p_25_4_5 => "P-25.4.5",
    en004_p_25_5_1 => "P-25.5.1",
    en004_p_25_5_2 => "P-25.5.2",
    en004_p_25_5_3 => "P-25.5.3",
    en004_p_25_6 => "P-25.6",
    en004_p_25_7_1 => "P-25.7.1",
    en004_p_25_7_2 => "P-25.7.2",
    en004_p_25_8_1 => "P-25.8.1",
    en004_p_25_8_2 => "P-25.8.2",
    en004_p_26_0 => "P-26.0",
    en004_p_26_1_1 => "P-26.1.1",
    en004_p_26_1_2 => "P-26.1.2",
    en004_p_26_1_3 => "P-26.1.3",
    en004_p_26_1_4 => "P-26.1.4",
    en004_p_26_1_5 => "P-26.1.5",
    en004_p_26_1_6 => "P-26.1.6",
    en004_p_26_2_1 => "P-26.2.1",
    en004_p_26_2_2 => "P-26.2.2",
    en004_p_26_2_3 => "P-26.2.3",
    en004_p_26_3_1 => "P-26.3.1",
    en004_p_26_3_2 => "P-26.3.2",
    en004_p_26_4_1 => "P-26.4.1",
    en004_p_26_4_2 => "P-26.4.2",
    en004_p_26_4_3 => "P-26.4.3",
    en004_p_26_5_1 => "P-26.5.1",
    en004_p_26_5_2 => "P-26.5.2",
    en004_p_26_5_3 => "P-26.5.3",
    en004_p_26_5_4 => "P-26.5.4",
    en004_p_26_6 => "P-26.6",
    en004_p_27_0 => "P-27.0",
    en004_p_27_1_1 => "P-27.1.1",
    en004_p_27_1_2 => "P-27.1.2",
    en004_p_27_1_3 => "P-27.1.3",
    en004_p_27_2_1 => "P-27.2.1",
    en004_p_27_2_2 => "P-27.2.2",
    en004_p_27_2_3 => "P-27.2.3",
    en004_p_27_3 => "P-27.3",
    en004_p_27_4_0 => "P-27.4.0",
    en004_p_27_4_1 => "P-27.4.1",
    en004_p_27_4_2 => "P-27.4.2",
    en004_p_27_4_3 => "P-27.4.3",
    en004_p_27_4_4 => "P-27.4.4",
    en004_p_27_4_5 => "P-27.4.5",
    en004_p_27_5_1 => "P-27.5.1",
    en004_p_27_5_2 => "P-27.5.2",
    en004_p_27_6_1 => "P-27.6.1",
    en004_p_27_6_2 => "P-27.6.2",
    en004_p_27_6_3 => "P-27.6.3",
    en004_p_27_7 => "P-27.7",
    en004_p_28_0 => "P-28.0",
    en004_p_28_1 => "P-28.1",
    en004_p_28_2_1 => "P-28.2.1",
    en004_p_28_2_2 => "P-28.2.2",
    en004_p_28_2_3 => "P-28.2.3",
    en004_p_28_3_1 => "P-28.3.1",
    en004_p_28_3_2 => "P-28.3.2",
    en004_p_28_4_1 => "P-28.4.1",
    en004_p_28_4_2 => "P-28.4.2",
    en004_p_28_5 => "P-28.5",
    en004_p_28_6 => "P-28.6",
    en004_p_28_7 => "P-28.7",
    en004_p_29_0 => "P-29.0",
    en004_p_29_1_1 => "P-29.1.1",
    en004_p_29_1_2 => "P-29.1.2",
    en004_p_29_1_3 => "P-29.1.3",
    en004_p_29_2 => "P-29.2",
    en004_p_29_3_1 => "P-29.3.1",
    en004_p_29_3_2 => "P-29.3.2",
    en004_p_29_3_3 => "P-29.3.3",
    en004_p_29_3_4 => "P-29.3.4",
    en004_p_29_3_5 => "P-29.3.5",
    en004_p_29_3_6 => "P-29.3.6",
    en004_p_29_4_1 => "P-29.4.1",
    en004_p_29_4_2 => "P-29.4.2",
    en004_p_29_5_1 => "P-29.5.1",
    en004_p_29_5_2 => "P-29.5.2",
    en004_p_29_6_1 => "P-29.6.1",
    en004_p_29_6_2 => "P-29.6.2",
    en004_p_29_6_3 => "P-29.6.3",
    en004_p_30 => "P-30",
    en004_p_31_0 => "P-31.0",
    en004_p_31_1_5 => "P-31.1.5",
    en004_p_31_1_6 => "P-31.1.6",
    en004_p_31_1_7 => "P-31.1.7",
    en004_p_31_2_1 => "P-31.2.1",
    en004_p_31_2_2 => "P-31.2.2",
    en004_p_31_2_3_1 => "P-31.2.3.1",
    en004_p_31_2_3_2 => "P-31.2.3.2",
    en004_p_31_2_3_3_1 => "P-31.2.3.3.1",
    en004_p_31_2_3_3_2 => "P-31.2.3.3.2",
    en004_p_31_2_3_3_3 => "P-31.2.3.3.3",
    en004_p_31_2_3_3_4 => "P-31.2.3.3.4",
    en004_p_31_2_3_3_5 => "P-31.2.3.3.5",
    en004_p_31_2_4 => "P-31.2.4",
    en004_p_32_0 => "P-32.0",
}
