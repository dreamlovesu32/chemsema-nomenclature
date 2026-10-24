use chemsema_nomenclature::english::advanced::{
    AssemblyBond, BranchedRingAssemblyCandidate, FreeValence, PrimeLocant, ReplacementPrefix,
    RingAssembly, RingAssemblyCompositeLocant, RingAssemblyName, RingAssemblyNamingMethod,
    RingAssemblyTopology, RingJunction, SubstituentPrefix, SubstituentPrefixClass,
    SubstituentPrefixComposition, SubstituentPrefixFormationMethod, SubstituentSourceParentClass,
    TwoComponentRingAssemblyName, choose_substituent_prefix_formation_method,
    classify_ring_assembly, classify_substituent_prefix, classify_substituent_prefix_composition,
    compare_branched_ring_assembly_candidates, free_valence_suffix_order,
    general_only_mononuclear_substituent_prefix, preferred_large_ring_assembly_phane_name,
    preselected_mononuclear_substituent_prefix, render_ring_assembly_junction_locants,
};
use chemsema_nomenclature::graph::BondKind;
use chemsema_nomenclature::rules::{RuleDirection, RuleStatus, rule_record};
use chemsema_nomenclature::smiles::parse_smiles;
use chemsema_nomenclature::{
    NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure, structure_to_name,
};

fn verified(section: &str, slug: &str) {
    let record = rule_record(&format!("en.iupac2013.{slug}")).unwrap();
    assert_eq!(record.source_section, section);
    assert_eq!(record.direction, RuleDirection::Both);
    assert_eq!(record.status, RuleStatus::Verified);
}

fn locant(number: usize) -> PrimeLocant {
    PrimeLocant::new(number, 0).unwrap()
}

fn ring() -> chemsema_nomenclature::graph::ChemicalGraphV1 {
    parse_smiles("C1CCCCC1").unwrap()
}

fn two_ring_assembly(bond: AssemblyBond) -> RingAssembly {
    let ring = ring();
    RingAssembly {
        component_names: vec!["cyclohexane".into(), "cyclohexane".into()],
        component_graphs: vec![ring.clone(), ring],
        junctions: vec![RingJunction {
            left_component: 0,
            left_atom: "a1".into(),
            right_component: 1,
            right_atom: "a1".into(),
            bond,
        }],
    }
}

fn substituent(parent: &str, free_valence: FreeValence) -> SubstituentPrefix {
    SubstituentPrefix {
        parent: parent.into(),
        free_valence_locants: vec![locant(1)],
        free_valence,
        substituents: Vec::new(),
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
fn evidence_v2_p_28_0() {
    // P-28.0 introduces ring assemblies as multiple cyclic components linked by direct junctions.
    verified("P-28.0", "p28.0");
    let assembly = two_ring_assembly(AssemblyBond::Single);
    assert!(RingAssembly::validate(&assembly).is_ok());
    assert_eq!(RingAssembly::name(&assembly).unwrap(), "bicyclohexane");
    assert_eq!(RingAssembly::graph(&assembly).unwrap().components.len(), 1);
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_28_1() {
    // P-28.1 requires actual cyclic systems, a connected n-1 junction tree,
    // and structural identity rather than caller-supplied equal labels.
    verified("P-28.1", "p28.1");
    let ast = RingAssemblyName {
        component_count: 2,
        component_name: "cyclohexane".into(),
    };
    let name = RingAssemblyName::render(&ast).unwrap();
    assert_eq!(name, "bicyclohexane");
    assert_eq!(RingAssemblyName::parse(&name).unwrap(), ast);
    assert!(RingAssemblyName::parse("monocyclohexane").is_err());
    let chain = parse_smiles("CCCCCC").unwrap();
    let acyclic = RingAssembly {
        component_names: vec!["cyclohexane".into(), "cyclohexane".into()],
        component_graphs: vec![chain.clone(), chain],
        junctions: vec![RingJunction {
            left_component: 0,
            left_atom: "a1".into(),
            right_component: 1,
            right_atom: "a1".into(),
            bond: AssemblyBond::Single,
        }],
    };
    assert!(RingAssembly::validate(&acyclic).is_err());

    let cyclohexane = ring();
    let cyclopentane = parse_smiles("C1CCCC1").unwrap();
    let mislabeled = RingAssembly {
        component_names: vec!["cyclohexane".into(), "cyclohexane".into()],
        component_graphs: vec![cyclohexane, cyclopentane],
        junctions: vec![RingJunction {
            left_component: 0,
            left_atom: "a1".into(),
            right_component: 1,
            right_atom: "a1".into(),
            bond: AssemblyBond::Single,
        }],
    };
    assert_eq!(
        classify_ring_assembly(&mislabeled).unwrap(),
        RingAssemblyTopology::Nonidentical
    );

    let ring = ring();
    let disconnected = RingAssembly {
        component_names: vec!["cyclohexane".into(); 3],
        component_graphs: vec![ring.clone(), ring.clone(), ring],
        junctions: vec![
            RingJunction {
                left_component: 0,
                left_atom: "a1".into(),
                right_component: 1,
                right_atom: "a1".into(),
                bond: AssemblyBond::Single,
            },
            RingJunction {
                left_component: 0,
                left_atom: "a2".into(),
                right_component: 1,
                right_atom: "a2".into(),
                bond: AssemblyBond::Single,
            },
        ],
    };
    assert!(RingAssembly::validate(&disconnected).is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_28_2_1() {
    // P-28.2.1 two identical cyclic systems joined by a single bond form a two-component assembly.
    verified("P-28.2.1", "p28.2.1");
    let pin = TwoComponentRingAssemblyName {
        left_locant: PrimeLocant::new(1, 0).unwrap(),
        right_locant: PrimeLocant::new(1, 1).unwrap(),
        component_name: "cyclopropane".into(),
        method: RingAssemblyNamingMethod::ParentHydride,
        junction: AssemblyBond::Single,
    };
    assert_eq!(pin.render().unwrap(), "1,1′-bi(cyclopropane)");
    let assembly = two_ring_assembly(AssemblyBond::Single);
    assert_eq!(
        classify_ring_assembly(&assembly).unwrap(),
        RingAssemblyTopology::TwoComponent
    );
    let graph = RingAssembly::graph(&assembly).unwrap();
    assert!(
        graph
            .bonds
            .iter()
            .any(|bond| bond.id == "assembly-1" && bond.kind == BondKind::Single)
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_28_2_2() {
    // P-28.2.2 double-bond junctions must use substituent-group method; the older delta notation
    // is not accepted by the modeled preferred-name path.
    verified("P-28.2.2", "p28.2.2");
    let pin = TwoComponentRingAssemblyName {
        left_locant: PrimeLocant::new(1, 0).unwrap(),
        right_locant: PrimeLocant::new(1, 1).unwrap(),
        component_name: "cyclopentylidene".into(),
        method: RingAssemblyNamingMethod::SubstituentGroup,
        junction: AssemblyBond::Double,
    };
    assert_eq!(pin.render().unwrap(), "1,1′-bi(cyclopentylidene)");
    let rejected = TwoComponentRingAssemblyName {
        method: RingAssemblyNamingMethod::ParentHydride,
        ..pin.clone()
    };
    assert!(rejected.render().is_err());
    let assembly = two_ring_assembly(AssemblyBond::Double);
    let graph = RingAssembly::graph(&assembly).unwrap();
    assert!(
        graph
            .bonds
            .iter()
            .any(|bond| bond.id == "assembly-1" && bond.kind == BondKind::Double)
    );
    assert_eq!(RingAssembly::name(&assembly).unwrap(), "bicyclohexane");
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_28_2_3() {
    // P-28.2.3 ignores indicated H on the isolated component names, joins
    // the components, maximizes noncumulative unsaturation, and only then
    // cites remaining indicated H before the complete assembly name.
    verified("P-28.2.3", "p28.2.3");
    for name in ["1,1′-bipyrrole", "6H,6′H-2,2′-bipyran"] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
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
                },
            )
            .unwrap()
            .name,
            name
        );
    }
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_28_3_1() {
    // P-28.3.1 names unbranched assemblies of three through six identical cyclic systems with Latin multipliers.
    verified("P-28.3.1", "p28.3.1");
    let junctions = [(
        RingAssemblyCompositeLocant {
            assembly_position: 1,
            component_locant: locant(1),
        },
        RingAssemblyCompositeLocant {
            assembly_position: 2,
            component_locant: locant(1),
        },
    )];
    assert_eq!(
        render_ring_assembly_junction_locants(&junctions).unwrap(),
        "11,21"
    );
    for (count, expected) in [(3, "terbenzene"), (4, "quaterbenzene"), (6, "sexibenzene")] {
        let ast = RingAssemblyName {
            component_count: count,
            component_name: "benzene".into(),
        };
        assert_eq!(RingAssemblyName::render(&ast).unwrap(), expected);
        assert_eq!(RingAssemblyName::parse(expected).unwrap(), ast);
    }
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_28_3_2() {
    // P-28.3.2 keeps benzene-ring assembly multiplier names as explicit exceptions to generic hydride naming.
    verified("P-28.3.2", "p28.3.2");
    let ast = RingAssemblyName {
        component_count: 3,
        component_name: "phenyl".into(),
    };
    assert_eq!(RingAssemblyName::render(&ast).unwrap(), "terphenyl");
    assert_eq!(
        RingAssemblyName::parse("terphenyl").unwrap().component_name,
        "phenyl"
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_28_4_1() {
    // P-28.4.1 assemblies of identical heterocycles retain the heterocyclic component name.
    verified("P-28.4.1", "p28.4.1");
    let ast = RingAssemblyName {
        component_count: 2,
        component_name: "pyridine".into(),
    };
    assert_eq!(RingAssemblyName::render(&ast).unwrap(), "bipyridine");
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_28_4_2() {
    // P-28.4.2 skeletal replacement prefixes can be stored on the hydrocarbon assembly parent.
    verified("P-28.4.2", "p28.4.2");
    let replacement = ReplacementPrefix {
        locant: PrimeLocant::new(2, 0).unwrap(),
        prefix: "aza".into(),
    };
    let ast = RingAssemblyName {
        component_count: 2,
        component_name: format!(
            "{}-{}-{}",
            replacement.locant, replacement.prefix, "cyclohexane"
        ),
    };
    assert_eq!(
        RingAssemblyName::render(&ast).unwrap(),
        "bi2-aza-cyclohexane"
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_28_5() {
    // P-28.5 preferred names for assemblies of more than six identical cyclic systems use phane
    // nomenclature; the older numerical assembly form remains only a general-nomenclature parse.
    verified("P-28.5", "p28.5");
    assert_eq!(
        preferred_large_ring_assembly_phane_name(7, "benzene").unwrap(),
        "1,7(1),2,3,4,5,6(1,4)-heptabenzenaheptaphane"
    );
    assert_eq!(
        preferred_large_ring_assembly_phane_name(8, "benzene").unwrap(),
        "1,8(1),2,3,4,5,6,7(1,4)-octabenzenaoctaphane"
    );
    let ast = RingAssemblyName {
        component_count: 7,
        component_name: "cyclohexane".into(),
    };
    assert_eq!(RingAssemblyName::render(&ast).unwrap(), "septicyclohexane");
    assert_eq!(RingAssemblyName::parse("septicyclohexane").unwrap(), ast);
    assert!(RingAssemblyName::parse("heptacyclohexane").is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_28_6() {
    // P-28.6 branched assemblies are recognized by a component with more than two assembly junctions.
    verified("P-28.6", "p28.6");
    let preferred = BranchedRingAssemblyCandidate {
        chain_length: 4,
        attachment_locants: vec![locant(1), locant(2)],
        substituent_count: 2,
        substituent_locants: vec![locant(3), locant(5)],
        citation_name: "terphenyl".into(),
    };
    let worse = BranchedRingAssemblyCandidate {
        chain_length: 3,
        attachment_locants: vec![locant(1), locant(1)],
        substituent_count: 4,
        substituent_locants: vec![locant(1)],
        citation_name: "benzene".into(),
    };
    assert!(compare_branched_ring_assembly_candidates(&preferred, &worse).is_lt());
    let ring = ring();
    let assembly = RingAssembly {
        component_names: vec![
            "cyclohexane".into(),
            "cyclohexane".into(),
            "cyclohexane".into(),
            "cyclohexane".into(),
        ],
        component_graphs: vec![ring.clone(), ring.clone(), ring.clone(), ring],
        junctions: vec![
            RingJunction {
                left_component: 0,
                left_atom: "a1".into(),
                right_component: 1,
                right_atom: "a1".into(),
                bond: AssemblyBond::Single,
            },
            RingJunction {
                left_component: 0,
                left_atom: "a2".into(),
                right_component: 2,
                right_atom: "a1".into(),
                bond: AssemblyBond::Single,
            },
            RingJunction {
                left_component: 0,
                left_atom: "a3".into(),
                right_component: 3,
                right_atom: "a1".into(),
                bond: AssemblyBond::Single,
            },
        ],
    };
    assert_eq!(
        classify_ring_assembly(&assembly).unwrap(),
        RingAssemblyTopology::Branched
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_28_7() {
    // P-28.7 nonidentical cyclic systems are routed to substitutive or phane nomenclature,
    // rather than multiplied or joined into a pseudo ring-assembly name.
    verified("P-28.7", "p28.7");
    let ring = ring();
    let assembly = RingAssembly {
        component_names: vec!["pyridine".into(), "benzene".into()],
        component_graphs: vec![ring.clone(), ring],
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
    assert!(RingAssembly::name(&assembly).is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_29_0() {
    // P-29.0 introduces substituent prefixes as parent hydride names plus free-valence endings.
    verified("P-29.0", "p29.0");
    let prefix = substituent("methan", FreeValence::Yl);
    assert_eq!(SubstituentPrefix::render(&prefix).unwrap(), "methanyl");
    assert_eq!(
        SubstituentPrefix::parse("methanyl").unwrap().free_valence,
        FreeValence::Yl
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_29_1_1() {
    // P-29.1.1 simple substituent groups have no substituent prefix nested on the substituent parent.
    verified("P-29.1.1", "p29.1.1");
    let prefix = substituent("ethan", FreeValence::Yl);
    assert_eq!(
        classify_substituent_prefix(&prefix),
        SubstituentPrefixClass::Simple
    );
    assert_eq!(SubstituentPrefix::render(&prefix).unwrap(), "ethanyl");
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_29_1_2() {
    // P-29.1.2 compound substituent groups carry one substituent on the substituent parent.
    verified("P-29.1.2", "p29.1.2");
    let mut prefix = substituent("ethan", FreeValence::Yl);
    prefix.substituents.push((locant(2), "methyl".into()));
    assert_eq!(
        classify_substituent_prefix(&prefix),
        SubstituentPrefixClass::Compound
    );
    assert_eq!(
        SubstituentPrefix::render(&prefix).unwrap(),
        "2-methylethanyl"
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_29_1_3() {
    // P-29.1.3 complex substituent groups retain multiple substituent records on the prefix parent.
    verified("P-29.1.3", "p29.1.3");
    let mut prefix = substituent("propan", FreeValence::Yl);
    prefix.substituents.push((locant(2), "methyl".into()));
    prefix.substituents.push((locant(3), "ethyl".into()));
    assert_eq!(
        classify_substituent_prefix(&prefix),
        SubstituentPrefixClass::Complex
    );
    assert!(
        SubstituentPrefix::render(&prefix)
            .unwrap()
            .starts_with("3-ethyl-2-methyl")
    );
    assert_eq!(
        classify_substituent_prefix_composition(&SubstituentPrefixComposition {
            parent_component: SubstituentPrefixClass::Simple,
            substituted_components: vec![SubstituentPrefixClass::Compound],
            concatenated_components: 1,
        })
        .unwrap(),
        SubstituentPrefixClass::Complex
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_29_2() {
    // P-29.2 general methodology requires locanted free-valence endings and graph hydrogen removal.
    verified("P-29.2", "p29.2");
    assert!(
        free_valence_suffix_order(FreeValence::Yl)
            < free_valence_suffix_order(FreeValence::Ylidene)
    );
    let prefix = substituent("ethan", FreeValence::Yl);
    let graph = parse_smiles("CC").unwrap();
    let edited = SubstituentPrefix::graph(&prefix, &graph, &["a1".into()]).unwrap();
    assert_eq!(
        edited
            .atoms
            .iter()
            .find(|atom| atom.id == "a1")
            .unwrap()
            .radical,
        chemsema_nomenclature::graph::RadicalState::Doublet
    );
    assert_eq!(
        edited
            .atoms
            .iter()
            .find(|atom| atom.id == "a1")
            .unwrap()
            .implicit_hydrogens,
        graph
            .atoms
            .iter()
            .find(|atom| atom.id == "a1")
            .unwrap()
            .implicit_hydrogens
            - 1
    );
    assert_eq!(
        edited
            .atoms
            .iter()
            .find(|atom| atom.id == "a1")
            .unwrap()
            .radical,
        chemsema_nomenclature::graph::RadicalState::Doublet
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_29_3_1() {
    // P-29.3.1 mononuclear parent hydrides produce yl/ylidene/ylidyne prefix endings.
    verified("P-29.3.1", "p29.3.1");
    assert_eq!(
        choose_substituent_prefix_formation_method(
            SubstituentSourceParentClass::MononuclearCarbonSiGeSnPb,
            FreeValence::Yl,
            &[locant(1)]
        ),
        SubstituentPrefixFormationMethod::Method1ReplaceAne
    );
    assert_eq!(
        choose_substituent_prefix_formation_method(
            SubstituentSourceParentClass::MononuclearOther,
            FreeValence::Yl,
            &[locant(1)]
        ),
        SubstituentPrefixFormationMethod::Method2ElideFinalEAndSuffix
    );
    assert_eq!(
        preselected_mononuclear_substituent_prefix("azane", FreeValence::Yl),
        Some("amino")
    );
    assert_eq!(
        preselected_mononuclear_substituent_prefix("borane", FreeValence::Ylidene),
        Some("boranylidene")
    );
    assert_eq!(
        preselected_mononuclear_substituent_prefix("phosphane", FreeValence::Yl),
        Some("phosphanyl")
    );
    assert_eq!(
        general_only_mononuclear_substituent_prefix("phosphane", FreeValence::Yl),
        Some("phosphino")
    );
    assert_eq!(
        SubstituentPrefix::render(&substituent("silan", FreeValence::Yl)).unwrap(),
        "silanyl"
    );
    assert_eq!(
        SubstituentPrefix::render(&substituent("silan", FreeValence::Ylidene)).unwrap(),
        "silanylidene"
    );
    assert_eq!(
        SubstituentPrefix::render(&substituent("silan", FreeValence::Ylidyne)).unwrap(),
        "silanylidyne"
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_29_3_2() {
    // P-29.3.2 acyclic parent hydrides produce prefixes and reject excessive free-valence removal.
    verified("P-29.3.2", "p29.3.2");
    assert_eq!(
        choose_substituent_prefix_formation_method(
            SubstituentSourceParentClass::TerminalAcyclicHydrocarbon,
            FreeValence::Yl,
            &[locant(1)]
        ),
        SubstituentPrefixFormationMethod::Method1ReplaceAne
    );
    assert_eq!(
        choose_substituent_prefix_formation_method(
            SubstituentSourceParentClass::OtherAcyclicParentHydride,
            FreeValence::Ylidene,
            &[locant(2)]
        ),
        SubstituentPrefixFormationMethod::Method2ElideFinalEAndSuffix
    );
    let prefix = substituent("propan", FreeValence::Ylidene);
    assert_eq!(SubstituentPrefix::render(&prefix).unwrap(), "propanylidene");
    let methane = parse_smiles("C").unwrap();
    let too_much = substituent("methan", FreeValence::Ylidyne);
    assert!(SubstituentPrefix::graph(&too_much, &methane, &["missing".into()]).is_err());
    assert_public_graph_invariants();
}

#[test]
fn p29_generic_compound_alkyl_prefix_uses_the_public_graph_route() {
    // P-29.2/P-29.3.2.2/P-29.4.1: none is a displayed source caption. The
    // same six-carbon principal-chain algorithm must serve yl, ylidene, and
    // ylidyne free-valence multiplicities.
    for name in [
        "4-methylhexan-2-yl",
        "4-methylhexan-2-ylidene",
        "4-methylhexylidyne",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        assert_eq!(parsed.canonical_name, name);
        assert_eq!(
            structure_to_name(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap()
            .name,
            name
        );
        let mut reordered = parsed.graph;
        reordered.atoms.reverse();
        reordered.bonds.reverse();
        reordered.components[0].atoms.reverse();
        assert_eq!(
            structure_to_name(
                &reordered,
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
}

#[test]
fn evidence_v2_p_29_3_3() {
    // P-29.3.3 saturated cyclic parent hydrides produce cyclic substituent prefixes and graph
    // free-valence semantics at a ring atom.
    verified("P-29.3.3", "p29.3.3");
    assert_eq!(
        choose_substituent_prefix_formation_method(
            SubstituentSourceParentClass::MonovalentCycloalkane,
            FreeValence::Yl,
            &[locant(1)]
        ),
        SubstituentPrefixFormationMethod::Method1ReplaceAne
    );
    assert_eq!(
        choose_substituent_prefix_formation_method(
            SubstituentSourceParentClass::OtherSaturatedCyclicParentHydride,
            FreeValence::Ylidene,
            &[locant(1)]
        ),
        SubstituentPrefixFormationMethod::Method2ElideFinalEAndSuffix
    );
    let prefix = substituent("cyclohexan", FreeValence::Yl);
    assert_eq!(SubstituentPrefix::render(&prefix).unwrap(), "cyclohexanyl");
    let graph = ring();
    let edited = SubstituentPrefix::graph(&prefix, &graph, &["a1".into()]).unwrap();
    assert_eq!(
        edited
            .atoms
            .iter()
            .find(|atom| atom.id == "a1")
            .unwrap()
            .implicit_hydrogens,
        graph
            .atoms
            .iter()
            .find(|atom| atom.id == "a1")
            .unwrap()
            .implicit_hydrogens
            - 1
    );
    assert_public_graph_invariants();
}

#[test]
fn p28_6_distinct_simple_and_compound_branches_roundtrip_publicly() {
    // P-28.6/P-29.3.5: phenyl and biphenylyl branches are different
    // substituent groups and therefore remain separately cited.
    let name = "4⁵-([1,1′-biphenyl]-3-yl)-3⁵-phenyl-1¹,2¹:2³,3¹:3³,4¹:4³,5¹:5³,6¹-sexiphenyl";
    let parsed = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(parsed.canonical_name, name);
    let named = structure_to_name(
        &parsed.graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(named.name, name);
}
