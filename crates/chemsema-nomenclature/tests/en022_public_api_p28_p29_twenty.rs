use chemsema_nomenclature::english::advanced::{
    AssemblyBond, FreeValence, PrimeLocant, ReplacementPrefix, RingAssembly, RingAssemblyName,
    RingAssemblyTopology, RingJunction, SubstituentPrefix, SubstituentPrefixClass,
    classify_ring_assembly, classify_substituent_prefix,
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
    // P-28.1 definitions require component count, component name, and assembly multiplier to roundtrip.
    verified("P-28.1", "p28.1");
    let ast = RingAssemblyName {
        component_count: 2,
        component_name: "cyclohexane".into(),
    };
    let name = RingAssemblyName::render(&ast).unwrap();
    assert_eq!(name, "bicyclohexane");
    assert_eq!(RingAssemblyName::parse(&name).unwrap(), ast);
    assert!(RingAssemblyName::parse("monocyclohexane").is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_28_2_1() {
    // P-28.2.1 two identical cyclic systems joined by a single bond form a two-component assembly.
    verified("P-28.2.1", "p28.2.1");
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
    // P-28.2.2 two identical cyclic systems may also have a double-bond junction.
    verified("P-28.2.2", "p28.2.2");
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
    // P-28.2.3 preserves indicated-hydrogen-like component state by keeping component names explicit.
    verified("P-28.2.3", "p28.2.3");
    let ring = ring();
    let assembly = RingAssembly {
        component_names: vec!["1H-pyrrole".into(), "1H-pyrrole".into()],
        component_graphs: vec![ring.clone(), ring],
        junctions: vec![RingJunction {
            left_component: 0,
            left_atom: "a1".into(),
            right_component: 1,
            right_atom: "a2".into(),
            bond: AssemblyBond::Single,
        }],
    };
    assert_eq!(RingAssembly::name(&assembly).unwrap(), "bi1H-pyrrole");
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_28_3_1() {
    // P-28.3.1 names unbranched assemblies of three through six identical cyclic systems with Latin multipliers.
    verified("P-28.3.1", "p28.3.1");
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
    // P-28.5 assemblies of more than six identical cyclic systems fall back to generic numerical terms.
    verified("P-28.5", "p28.5");
    let ast = RingAssemblyName {
        component_count: 7,
        component_name: "cyclohexane".into(),
    };
    assert_eq!(RingAssemblyName::render(&ast).unwrap(), "heptacyclohexane");
    assert_eq!(RingAssemblyName::parse("heptacyclohexane").unwrap(), ast);
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_28_6() {
    // P-28.6 branched assemblies are recognized by a component with more than two assembly junctions.
    verified("P-28.6", "p28.6");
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
    // P-28.7 nonidentical cyclic systems are ordered by component names rather than multiplied as identical assemblies.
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
    assert_eq!(RingAssembly::name(&assembly).unwrap(), "benzene-pyridine");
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
        "2-methyl-ethanyl"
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
            .starts_with("2-methyl-3-ethyl-")
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_29_2() {
    // P-29.2 general methodology requires locanted free-valence endings and graph hydrogen removal.
    verified("P-29.2", "p29.2");
    let prefix = substituent("ethan", FreeValence::Yl);
    let graph = parse_smiles("CC").unwrap();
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
fn evidence_v2_p_29_3_1() {
    // P-29.3.1 mononuclear parent hydrides produce yl/ylidene/ylidyne prefix endings.
    verified("P-29.3.1", "p29.3.1");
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
    let prefix = substituent("propan", FreeValence::Ylidene);
    assert_eq!(SubstituentPrefix::render(&prefix).unwrap(), "propanylidene");
    let methane = parse_smiles("C").unwrap();
    let too_much = substituent("methan", FreeValence::Ylidyne);
    assert!(SubstituentPrefix::graph(&too_much, &methane, &["missing".into()]).is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_29_3_3() {
    // P-29.3.3 saturated cyclic parent hydrides produce cyclic substituent prefixes and graph
    // free-valence semantics at a ring atom.
    verified("P-29.3.3", "p29.3.3");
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
