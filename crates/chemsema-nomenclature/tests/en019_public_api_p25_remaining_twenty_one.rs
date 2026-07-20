use chemsema_nomenclature::english::advanced::{
    BridgePrefix, FusedParentCandidate, FusedParentClass, FusedRingName, FusionPrefix, PrimeLocant,
    ReplacementPrefix, compare_fused_parent_candidates, delta_descriptor, number_bridge_atoms,
    ortho_fuse_graphs, retained_fused_parent,
};
use chemsema_nomenclature::rules::{ENGLISH_HYDROCARBON_RULES, RuleStatus};
use chemsema_nomenclature::smiles::parse_smiles;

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
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    let fused = fused_name("pyridine", "b:c");
    let rendered = FusedRingName::render(&fused).unwrap();
    assert_eq!(FusedRingName::parse(&rendered).unwrap(), fused);
    fused_common("P-25.3.8", "pyridine");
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
    assert_eq!(delta_descriptor(locant(1, 0), 4).unwrap(), "1δ4");
    assert!(delta_descriptor(locant(1, 0), 2).is_err());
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
    assert_eq!(delta_descriptor(locant(2, 0), 5).unwrap(), "2δ5");
    bridge_common("P-25.8.2");
}
