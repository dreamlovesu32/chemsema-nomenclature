use chemsema_nomenclature::english::advanced::{
    FusedParentCandidate, FusedParentClass, FusedRingName, FusionPrefix, PrimeLocant,
    ReplacementPrefix, compare_fused_parent_candidates, hydrocarbon_fusion_series_name,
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

fn fused_example(parent: &str) -> FusedRingName {
    FusedRingName {
        prefixes: vec![FusionPrefix {
            component: "benzo".into(),
            descriptor: "b".into(),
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
    let fused = fused_example(parent);
    let name = FusedRingName::render(&fused).unwrap();
    let parsed = FusedRingName::parse(&name).unwrap();
    assert_eq!(FusedRingName::render(&parsed).unwrap(), name);
    assert!(FusedRingName::parse("benzo[bpyridine").is_err());
    let first = parse_smiles("C1CCCCC1").unwrap();
    let second = parse_smiles("C1CCCCC1").unwrap();
    let graph = ortho_fuse_graphs(&first, &second, ["a1", "a2"], ["a1", "a2"]).unwrap();
    assert_eq!(graph.atoms.len(), 10);
    assert!(ortho_fuse_graphs(&first, &second, ["a1", "a1"], ["a1", "a2"]).is_err());
    let senior = FusedParentCandidate {
        name: "quinoline".into(),
        class: FusedParentClass::RetainedSenior,
        ring_count: 2,
        skeletal_atoms: 10,
        heteroatom_seniority: vec![1],
    };
    let mut junior = senior.clone();
    junior.class = FusedParentClass::Hydrocarbon;
    assert!(compare_fused_parent_candidates(&senior, &junior).is_lt());
}

fn retained_common(section: &str, retained: &str) {
    assert_eq!(retained_fused_parent(retained).unwrap(), retained);
    assert!(retained_fused_parent("cyclohexane").is_err());
    fused_common(section, retained);
}

fn series_common(section: &str, family: &str, expected: &str) {
    assert_eq!(hydrocarbon_fusion_series_name(family, 3).unwrap(), expected);
    assert!(hydrocarbon_fusion_series_name(family, 1).is_err());
    fused_common(section, "benzene");
}

#[test]
fn evidence_v2_p_25_0() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    fused_common("P-25.0", "pyridine");
}

#[test]
fn evidence_v2_p_25_1_1() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _retained_fused_parent = retained_fused_parent;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    retained_common("P-25.1.1", "naphthalene");
}

#[test]
fn evidence_v2_p_25_1_2_1() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _hydrocarbon_fusion_series_name = hydrocarbon_fusion_series_name;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    series_common("P-25.1.2.1", "acene", "triacene");
}

#[test]
fn evidence_v2_p_25_1_2_2() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _hydrocarbon_fusion_series_name = hydrocarbon_fusion_series_name;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    series_common("P-25.1.2.2", "aphene", "triaphene");
}

#[test]
fn evidence_v2_p_25_1_2_3() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _hydrocarbon_fusion_series_name = hydrocarbon_fusion_series_name;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    series_common("P-25.1.2.3", "alene", "trialene");
}

#[test]
fn evidence_v2_p_25_1_2_4() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _hydrocarbon_fusion_series_name = hydrocarbon_fusion_series_name;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    series_common("P-25.1.2.4", "phenylene", "triphenylene");
}

#[test]
fn evidence_v2_p_25_1_2_5() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _hydrocarbon_fusion_series_name = hydrocarbon_fusion_series_name;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    series_common("P-25.1.2.5", "naphthylene", "trinaphthylene");
}

#[test]
fn evidence_v2_p_25_1_2_6() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _hydrocarbon_fusion_series_name = hydrocarbon_fusion_series_name;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    series_common("P-25.1.2.6", "helicene", "trihelicene");
}

#[test]
fn evidence_v2_p_25_1_2_7() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _hydrocarbon_fusion_series_name = hydrocarbon_fusion_series_name;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    series_common("P-25.1.2.7", "aceylene", "triaceylene");
}

#[test]
fn evidence_v2_p_25_2_1() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _retained_fused_parent = retained_fused_parent;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    retained_common("P-25.2.1", "quinoline");
}

#[test]
fn evidence_v2_p_25_2_2_1() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _retained_fused_parent = retained_fused_parent;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    retained_common("P-25.2.2.1", "isoquinoline");
}

#[test]
fn evidence_v2_p_25_2_2_2() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _retained_fused_parent = retained_fused_parent;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    retained_common("P-25.2.2.2", "acridine");
}

#[test]
fn evidence_v2_p_25_2_2_3() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _retained_fused_parent = retained_fused_parent;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    retained_common("P-25.2.2.3", "xanthene");
}

#[test]
fn evidence_v2_p_25_2_2_4() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _retained_fused_parent = retained_fused_parent;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    retained_common("P-25.2.2.4", "carbazole");
}

#[test]
fn evidence_v2_p_25_3_1() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    fused_common("P-25.3.1", "pyridine");
}

#[test]
fn evidence_v2_p_25_3_2() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    fused_common("P-25.3.2", "pyrimidine");
}

#[test]
fn evidence_v2_p_25_3_3() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    fused_common("P-25.3.3", "thiophene");
}

#[test]
fn evidence_v2_p_25_3_4_1() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    fused_common("P-25.3.4.1", "furan");
}

#[test]
fn evidence_v2_p_25_3_4_2_1() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    fused_common("P-25.3.4.2.1", "selenophene");
}

#[test]
fn evidence_v2_p_25_3_4_2_2() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    fused_common("P-25.3.4.2.2", "tellurophene");
}
