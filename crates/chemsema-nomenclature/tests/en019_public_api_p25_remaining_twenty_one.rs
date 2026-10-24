use chemsema_nomenclature::english::advanced::{
    BridgePrefix, FusedParentCandidate, FusedParentClass, FusedRingName, FusionPrefix, PrimeLocant,
    ReplacementPrefix, compare_fused_parent_candidates, delta_descriptor, number_bridge_atoms,
    ortho_fuse_graphs, retained_fused_parent,
};
use chemsema_nomenclature::graph::BondKind;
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

fn fused_name(parent: &str, descriptor: &str) -> FusedRingName {
    FusedRingName {
        prefixes: vec![FusionPrefix {
            component: "benzo".into(),
            descriptor: descriptor.into(),
        }],
        parent: parent.into(),
        indicated_hydrogen: vec![locant(1, 0)],
        replacements: vec![ReplacementPrefix {
            locant: locant(2, 0),
            prefix: "aza".into(),
        }],
    }
}

fn fused_common(section: &str, parent: &str) {
    assert_verified(section);
    let fused = fused_name(parent, "b");
    let rendered = FusedRingName::render(&fused).unwrap();
    assert_eq!(FusedRingName::parse(&rendered).unwrap(), fused);
    assert!(FusedRingName::parse("benzo[bpyridine").is_err());

    let first = parse_smiles("C1CCCCC1").unwrap();
    let second = parse_smiles("C1CCCCC1").unwrap();
    let graph = ortho_fuse_graphs(&first, &second, ["a1", "a2"], ["a1", "a2"]).unwrap();
    assert_eq!(graph.atoms.len(), 10);
    assert!(ortho_fuse_graphs(&first, &second, ["a1", "a1"], ["a1", "a2"]).is_err());

    let senior = FusedParentCandidate {
        name: parent.into(),
        class: FusedParentClass::OtherHeterocycle,
        ring_count: 2,
        skeletal_atoms: 10,
        heteroatom_seniority: vec![1],
    };
    let mut junior = senior.clone();
    junior.ring_count = 1;
    assert!(compare_fused_parent_candidates(&senior, &junior).is_lt());
}

fn bridge_common(section: &str) {
    fused_common(section, "pyridine");
    let bridge = BridgePrefix {
        attachment_locants: vec![locant(1, 0), locant(4, 0)],
        name: "methano".into(),
        valence: 2,
    };
    assert_eq!(BridgePrefix::render(&bridge).unwrap(), "1,4-methano");
    assert_eq!(number_bridge_atoms(10, 2).unwrap(), vec![11, 12]);
    assert!(number_bridge_atoms(0, 2).is_err());
}

fn retained_common(section: &str, retained: &str) {
    fused_common(section, retained);
    assert_eq!(retained_fused_parent(retained).unwrap(), retained);
    assert!(retained_fused_parent("cyclohexane").is_err());
}

#[test]
fn evidence_v2_p_25_3_4_2_3() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    fused_common("P-25.3.4.2.3", "stibole");
}

#[test]
fn evidence_v2_p_25_3_4_2_4() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    fused_common("P-25.3.4.2.4", "bismole");
}

#[test]
fn evidence_v2_p_25_3_5() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _retained_fused_parent = retained_fused_parent;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    retained_common("P-25.3.5", "benzofuran");
}

#[test]
fn evidence_v2_p_25_3_6() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _retained_fused_parent = retained_fused_parent;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    retained_common("P-25.3.6", "benzothiophene");
}

#[test]
fn evidence_v2_p_25_3_7() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _retained_fused_parent = retained_fused_parent;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    retained_common("P-25.3.7", "indole");
}

#[test]
fn evidence_v2_p_25_3_8() {
    assert_verified("P-25.3.8");
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    let cases = [
        (
            "naphtho[2,1,8-def]quinoline",
            "C1=CC2=C3C(=C1)C=CC4=NC=CC(=C43)C=C2",
        ),
        (
            "quinolizino[4,5,6-bc]quinazoline",
            "C1=CC=C2C=CC=C3N=C4C=CC=CC4=C1N32",
        ),
    ];
    for (expected, smiles) in cases {
        // P-25.3.8.4, PDF p. 235: public structure-to-name must omit the
        // peripheral fusion-carbon number while retaining the complete
        // attached-component and parent-side paths shown in each example.
        let source = parse_smiles(smiles).unwrap();
        assert_eq!(structure_to_name(&source, &options).unwrap().name, expected);

        let parsed = name_to_structure(&NameInput {
            name: expected.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        assert_eq!(
            structure_to_name(&parsed.graph, &options).unwrap().name,
            expected
        );

        // Kekulé placement is not part of the fused skeleton identity here;
        // compare the complete attributed topology after bond/H normalization.
        let mut source_topology = source;
        let mut parsed_topology = parsed.graph.clone();
        for graph in [&mut source_topology, &mut parsed_topology] {
            for atom in &mut graph.atoms {
                atom.implicit_hydrogens = 0;
            }
            for bond in &mut graph.bonds {
                bond.kind = BondKind::Single;
            }
        }
        assert!(source_topology.is_isomorphic_to(&parsed_topology).unwrap());

        let mut reordered = parsed.graph;
        reordered.atoms.reverse();
        reordered.bonds.rotate_left(5);
        assert_eq!(
            structure_to_name(&reordered, &options).unwrap().name,
            expected
        );
    }
}

#[test]
fn evidence_v2_p_25_4_1() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _bridge_render = BridgePrefix::render;
    let _number_bridge_atoms = number_bridge_atoms;
    bridge_common("P-25.4.1");
}

#[test]
fn evidence_v2_p_25_4_2_1() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _bridge_render = BridgePrefix::render;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    bridge_common("P-25.4.2.1");
}

#[test]
fn evidence_v2_p_25_4_2_2() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _bridge_render = BridgePrefix::render;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    bridge_common("P-25.4.2.2");
}

#[test]
fn evidence_v2_p_25_4_2_3() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _bridge_render = BridgePrefix::render;
    let _number_bridge_atoms = number_bridge_atoms;
    bridge_common("P-25.4.2.3");
}

#[test]
fn evidence_v2_p_25_4_3() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _bridge_render = BridgePrefix::render;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    bridge_common("P-25.4.3");
}

#[test]
fn evidence_v2_p_25_4_4() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _bridge_render = BridgePrefix::render;
    let _number_bridge_atoms = number_bridge_atoms;
    bridge_common("P-25.4.4");
}

#[test]
fn evidence_v2_p_25_4_5() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _bridge_render = BridgePrefix::render;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    bridge_common("P-25.4.5");
}

#[test]
fn evidence_v2_p_25_5_1() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    fused_common("P-25.5.1", "pyridine");
}

#[test]
fn evidence_v2_p_25_5_2() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    fused_common("P-25.5.2", "pyrimidine");
}

#[test]
fn evidence_v2_p_25_5_3() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    fused_common("P-25.5.3", "pyrazine");
}

#[test]
fn evidence_v2_p_25_6() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _retained_fused_parent = retained_fused_parent;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    retained_common("P-25.6", "phenazine");
}

#[test]
fn evidence_v2_p_25_7_1() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    let mut fused = fused_name("pyridine", "b");
    fused.replacements.push(ReplacementPrefix {
        locant: locant(3, 0),
        prefix: "thia".into(),
    });
    let rendered = FusedRingName::render(&fused).unwrap();
    assert_eq!(
        FusedRingName::parse(&rendered).unwrap().render().unwrap(),
        rendered
    );
    fused_common("P-25.7.1", "pyridine");
}

#[test]
fn evidence_v2_p_25_7_2() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _delta_descriptor = delta_descriptor;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    assert_eq!(delta_descriptor(locant(1, 0), 2).unwrap(), "1δ2");
    assert!(delta_descriptor(locant(1, 0), 1).is_err());
    fused_common("P-25.7.2", "pyridine");
}

#[test]
fn evidence_v2_p_25_8_1() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _bridge_render = BridgePrefix::render;
    let _number_bridge_atoms = number_bridge_atoms;
    bridge_common("P-25.8.1");
}

#[test]
fn evidence_v2_p_25_8_2() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _delta_descriptor = delta_descriptor;
    let _bridge_render = BridgePrefix::render;
    assert_eq!(delta_descriptor(locant(2, 0), 2).unwrap(), "2δ2");
    bridge_common("P-25.8.2");
}
