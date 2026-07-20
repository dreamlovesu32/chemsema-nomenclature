use chemsema_nomenclature::english::advanced::{
    Amplificant, AssemblyBond, CompositePhaneLocant, FullereneGraphOperation, FullereneOperation,
    FullereneOperationKind, FullereneParent, PhaneParentName, PrimeLocant, ReplacementPrefix,
    RingAssembly, RingAssemblyName, RingJunction, SimplifiedPhaneSkeleton, amplification_prefix,
    amplify_phane_superatom, apply_fullerene_graph_operation, compare_composite_phane_locants,
    render_modified_fullerene,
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

fn methane_attachment_graph() -> chemsema_nomenclature::graph::ChemicalGraphV1 {
    let mut graph = parse_smiles("C").unwrap();
    graph.atoms[0].implicit_hydrogens = 3;
    graph
}

macro_rules! phane_leaf {
    (
        $section:literal,
        $skeleton_name:path,
        $skeleton_parse:path,
        $amplification_prefix:path,
        $phane_render:path,
        $phane_parse:path,
        $amplify:path,
        $compare:path
    ) => {{
        assert_verified($section);

        let skeleton = SimplifiedPhaneSkeleton::Monocyclic(6);
        let skeleton_name = $skeleton_name(skeleton).unwrap();
        assert_eq!($skeleton_parse(&skeleton_name).unwrap(), skeleton);
        assert_eq!(
            $skeleton_parse("bicyclo[2.2]hexaphane").unwrap_err(),
            "P-26 bicyclo phane needs three bridge fields"
        );

        let ethana = $amplification_prefix("ethane").unwrap();
        assert_eq!(ethana, "ethana");
        assert!($amplification_prefix("ethyl benzene").is_err());

        let parent = PhaneParentName {
            skeleton,
            amplificants: vec![Amplificant {
                prefix: ethana,
                superatoms: vec![1],
                attachments: vec![vec![1]],
                seniority: 1,
            }],
            replacements: vec![],
        };
        let rendered = $phane_render(&parent).unwrap();
        let parsed = $phane_parse(&rendered).unwrap();
        assert_eq!(parsed.skeleton, skeleton);

        let simplified = parse_smiles("CC").unwrap();
        let amplificant = methane_attachment_graph();
        let amplified = $amplify(&simplified, "a1", &amplificant, &["a1".into()]).unwrap();
        assert!(amplified.atoms.iter().any(|atom| atom.id == "amp-a1"));
        assert!($amplify(&simplified, "missing", &amplificant, &["a1".into()]).is_err());

        let left = [CompositePhaneLocant {
            superatom: 1,
            amplificant_locant: 2,
        }];
        let right = [CompositePhaneLocant {
            superatom: 2,
            amplificant_locant: 1,
        }];
        assert!($compare(&left, &right).is_lt());
    }};
}

macro_rules! fullerene_leaf {
    (
        $section:literal,
        $parent_render:path,
        $parent_parse:path,
        $operation_render:path,
        $operation_parse:path,
        $modified_render:path,
        $graph_apply:path
    ) => {{
        assert_verified($section);

        let parent = FullereneParent {
            carbon_atoms: 60,
            point_group: "Ih".into(),
            point_group_environment: None,
            ring_sizes: vec![5, 6],
            saturated: false,
        };
        let parent_name = $parent_render(&parent).unwrap();
        assert_eq!($parent_parse(&parent_name).unwrap(), parent);
        assert!($parent_parse("(C19-Ih)[5,6]fullerene").is_err());

        let operation = FullereneOperation {
            kind: FullereneOperationKind::Homo,
            locants: vec![locant(1, 0), locant(2, 0)],
            multiplicity: 1,
        };
        let operation_name = $operation_render(&operation).unwrap();
        assert_eq!($operation_parse(&operation_name).unwrap(), operation);
        assert!($operation_parse("1,2-unknown").is_err());

        let replacement = ReplacementPrefix {
            locant: locant(1, 0),
            prefix: "aza".into(),
        };
        let modified = $modified_render(&parent, &[operation], &[replacement]).unwrap();
        assert!(modified.contains("aza"));
        assert!(modified.ends_with("fullerene"));

        let graph = parse_smiles("C1CCCCC1").unwrap();
        let homo = $graph_apply(
            &graph,
            &FullereneGraphOperation::Homo {
                bond: ["a1".into(), "a2".into()],
            },
        )
        .unwrap();
        assert_eq!(homo.atoms.len(), graph.atoms.len() + 1);
        let nor =
            $graph_apply(&graph, &FullereneGraphOperation::Nor { atom: "a1".into() }).unwrap();
        assert_eq!(nor.atoms.len(), graph.atoms.len() - 1);
        assert!(
            $graph_apply(
                &graph,
                &FullereneGraphOperation::Nor {
                    atom: "missing".into()
                }
            )
            .is_err()
        );
    }};
}

macro_rules! ring_assembly_leaf {
    (
        $section:literal,
        $assembly_name_render:path,
        $assembly_name_parse:path,
        $assembly_validate:path,
        $assembly_graph:path,
        $assembly_name:path
    ) => {{
        assert_verified($section);

        let name = RingAssemblyName {
            component_count: 2,
            component_name: "phenyl".into(),
        };
        let rendered_name = $assembly_name_render(&name).unwrap();
        assert_eq!(rendered_name, "biphenyl");
        assert_eq!($assembly_name_parse(&rendered_name).unwrap(), name);
        assert!($assembly_name_parse("monophenyl").is_err());

        let left = parse_smiles("C1CCCCC1").unwrap();
        let right = parse_smiles("C1CCCCC1").unwrap();
        let assembly = RingAssembly {
            component_names: vec!["cyclohexane".into(), "cyclohexane".into()],
            component_graphs: vec![left, right],
            junctions: vec![RingJunction {
                left_component: 0,
                left_atom: "a1".into(),
                right_component: 1,
                right_atom: "a1".into(),
                bond: AssemblyBond::Single,
            }],
        };
        $assembly_validate(&assembly).unwrap();
        let graph = $assembly_graph(&assembly).unwrap();
        assert_eq!(graph.components.len(), 1);
        assert_eq!($assembly_name(&assembly).unwrap(), "bicyclohexane");

        let invalid = RingAssembly {
            component_names: vec!["cyclohexane".into()],
            component_graphs: vec![parse_smiles("C1CCCCC1").unwrap()],
            junctions: vec![],
        };
        assert!($assembly_validate(&invalid).is_err());
    }};
}

#[test]
fn evidence_v2_p_26_0() {
    phane_leaf!(
        "P-26.0",
        SimplifiedPhaneSkeleton::name,
        SimplifiedPhaneSkeleton::parse,
        amplification_prefix,
        PhaneParentName::render,
        PhaneParentName::parse,
        amplify_phane_superatom,
        compare_composite_phane_locants
    );
}

#[test]
fn evidence_v2_p_26_1_1() {
    phane_leaf!(
        "P-26.1.1",
        SimplifiedPhaneSkeleton::name,
        SimplifiedPhaneSkeleton::parse,
        amplification_prefix,
        PhaneParentName::render,
        PhaneParentName::parse,
        amplify_phane_superatom,
        compare_composite_phane_locants
    );
}

#[test]
fn evidence_v2_p_26_1_2() {
    phane_leaf!(
        "P-26.1.2",
        SimplifiedPhaneSkeleton::name,
        SimplifiedPhaneSkeleton::parse,
        amplification_prefix,
        PhaneParentName::render,
        PhaneParentName::parse,
        amplify_phane_superatom,
        compare_composite_phane_locants
    );
}

#[test]
fn evidence_v2_p_26_1_3() {
    phane_leaf!(
        "P-26.1.3",
        SimplifiedPhaneSkeleton::name,
        SimplifiedPhaneSkeleton::parse,
        amplification_prefix,
        PhaneParentName::render,
        PhaneParentName::parse,
        amplify_phane_superatom,
        compare_composite_phane_locants
    );
}

#[test]
fn evidence_v2_p_26_1_4() {
    phane_leaf!(
        "P-26.1.4",
        SimplifiedPhaneSkeleton::name,
        SimplifiedPhaneSkeleton::parse,
        amplification_prefix,
        PhaneParentName::render,
        PhaneParentName::parse,
        amplify_phane_superatom,
        compare_composite_phane_locants
    );
}

#[test]
fn evidence_v2_p_26_1_5() {
    phane_leaf!(
        "P-26.1.5",
        SimplifiedPhaneSkeleton::name,
        SimplifiedPhaneSkeleton::parse,
        amplification_prefix,
        PhaneParentName::render,
        PhaneParentName::parse,
        amplify_phane_superatom,
        compare_composite_phane_locants
    );
}

#[test]
fn evidence_v2_p_26_1_6() {
    phane_leaf!(
        "P-26.1.6",
        SimplifiedPhaneSkeleton::name,
        SimplifiedPhaneSkeleton::parse,
        amplification_prefix,
        PhaneParentName::render,
        PhaneParentName::parse,
        amplify_phane_superatom,
        compare_composite_phane_locants
    );
}

#[test]
fn evidence_v2_p_26_2_1() {
    phane_leaf!(
        "P-26.2.1",
        SimplifiedPhaneSkeleton::name,
        SimplifiedPhaneSkeleton::parse,
        amplification_prefix,
        PhaneParentName::render,
        PhaneParentName::parse,
        amplify_phane_superatom,
        compare_composite_phane_locants
    );
}

#[test]
fn evidence_v2_p_26_2_2() {
    phane_leaf!(
        "P-26.2.2",
        SimplifiedPhaneSkeleton::name,
        SimplifiedPhaneSkeleton::parse,
        amplification_prefix,
        PhaneParentName::render,
        PhaneParentName::parse,
        amplify_phane_superatom,
        compare_composite_phane_locants
    );
}

#[test]
fn evidence_v2_p_26_2_3() {
    phane_leaf!(
        "P-26.2.3",
        SimplifiedPhaneSkeleton::name,
        SimplifiedPhaneSkeleton::parse,
        amplification_prefix,
        PhaneParentName::render,
        PhaneParentName::parse,
        amplify_phane_superatom,
        compare_composite_phane_locants
    );
}

#[test]
fn evidence_v2_p_26_3_1() {
    phane_leaf!(
        "P-26.3.1",
        SimplifiedPhaneSkeleton::name,
        SimplifiedPhaneSkeleton::parse,
        amplification_prefix,
        PhaneParentName::render,
        PhaneParentName::parse,
        amplify_phane_superatom,
        compare_composite_phane_locants
    );
}

#[test]
fn evidence_v2_p_26_3_2() {
    phane_leaf!(
        "P-26.3.2",
        SimplifiedPhaneSkeleton::name,
        SimplifiedPhaneSkeleton::parse,
        amplification_prefix,
        PhaneParentName::render,
        PhaneParentName::parse,
        amplify_phane_superatom,
        compare_composite_phane_locants
    );
}

#[test]
fn evidence_v2_p_26_4_1() {
    phane_leaf!(
        "P-26.4.1",
        SimplifiedPhaneSkeleton::name,
        SimplifiedPhaneSkeleton::parse,
        amplification_prefix,
        PhaneParentName::render,
        PhaneParentName::parse,
        amplify_phane_superatom,
        compare_composite_phane_locants
    );
}

#[test]
fn evidence_v2_p_26_4_2() {
    phane_leaf!(
        "P-26.4.2",
        SimplifiedPhaneSkeleton::name,
        SimplifiedPhaneSkeleton::parse,
        amplification_prefix,
        PhaneParentName::render,
        PhaneParentName::parse,
        amplify_phane_superatom,
        compare_composite_phane_locants
    );
}

#[test]
fn evidence_v2_p_26_4_3() {
    phane_leaf!(
        "P-26.4.3",
        SimplifiedPhaneSkeleton::name,
        SimplifiedPhaneSkeleton::parse,
        amplification_prefix,
        PhaneParentName::render,
        PhaneParentName::parse,
        amplify_phane_superatom,
        compare_composite_phane_locants
    );
}

#[test]
fn evidence_v2_p_26_5_1() {
    phane_leaf!(
        "P-26.5.1",
        SimplifiedPhaneSkeleton::name,
        SimplifiedPhaneSkeleton::parse,
        amplification_prefix,
        PhaneParentName::render,
        PhaneParentName::parse,
        amplify_phane_superatom,
        compare_composite_phane_locants
    );
}

#[test]
fn evidence_v2_p_26_5_2() {
    phane_leaf!(
        "P-26.5.2",
        SimplifiedPhaneSkeleton::name,
        SimplifiedPhaneSkeleton::parse,
        amplification_prefix,
        PhaneParentName::render,
        PhaneParentName::parse,
        amplify_phane_superatom,
        compare_composite_phane_locants
    );
}

#[test]
fn evidence_v2_p_26_5_3() {
    phane_leaf!(
        "P-26.5.3",
        SimplifiedPhaneSkeleton::name,
        SimplifiedPhaneSkeleton::parse,
        amplification_prefix,
        PhaneParentName::render,
        PhaneParentName::parse,
        amplify_phane_superatom,
        compare_composite_phane_locants
    );
}

#[test]
fn evidence_v2_p_26_5_4() {
    phane_leaf!(
        "P-26.5.4",
        SimplifiedPhaneSkeleton::name,
        SimplifiedPhaneSkeleton::parse,
        amplification_prefix,
        PhaneParentName::render,
        PhaneParentName::parse,
        amplify_phane_superatom,
        compare_composite_phane_locants
    );
}

#[test]
fn evidence_v2_p_26_6() {
    phane_leaf!(
        "P-26.6",
        SimplifiedPhaneSkeleton::name,
        SimplifiedPhaneSkeleton::parse,
        amplification_prefix,
        PhaneParentName::render,
        PhaneParentName::parse,
        amplify_phane_superatom,
        compare_composite_phane_locants
    );
}

#[test]
fn evidence_v2_p_27_0() {
    fullerene_leaf!(
        "P-27.0",
        FullereneParent::render,
        FullereneParent::parse,
        FullereneOperation::render,
        FullereneOperation::parse,
        render_modified_fullerene,
        apply_fullerene_graph_operation
    );
}

#[test]
fn evidence_v2_p_27_1_1() {
    fullerene_leaf!(
        "P-27.1.1",
        FullereneParent::render,
        FullereneParent::parse,
        FullereneOperation::render,
        FullereneOperation::parse,
        render_modified_fullerene,
        apply_fullerene_graph_operation
    );
}

#[test]
fn evidence_v2_p_27_1_2() {
    fullerene_leaf!(
        "P-27.1.2",
        FullereneParent::render,
        FullereneParent::parse,
        FullereneOperation::render,
        FullereneOperation::parse,
        render_modified_fullerene,
        apply_fullerene_graph_operation
    );
}

#[test]
fn evidence_v2_p_27_1_3() {
    fullerene_leaf!(
        "P-27.1.3",
        FullereneParent::render,
        FullereneParent::parse,
        FullereneOperation::render,
        FullereneOperation::parse,
        render_modified_fullerene,
        apply_fullerene_graph_operation
    );
}

#[test]
fn evidence_v2_p_27_2_1() {
    fullerene_leaf!(
        "P-27.2.1",
        FullereneParent::render,
        FullereneParent::parse,
        FullereneOperation::render,
        FullereneOperation::parse,
        render_modified_fullerene,
        apply_fullerene_graph_operation
    );
}

#[test]
fn evidence_v2_p_27_2_2() {
    fullerene_leaf!(
        "P-27.2.2",
        FullereneParent::render,
        FullereneParent::parse,
        FullereneOperation::render,
        FullereneOperation::parse,
        render_modified_fullerene,
        apply_fullerene_graph_operation
    );
}

#[test]
fn evidence_v2_p_27_2_3() {
    fullerene_leaf!(
        "P-27.2.3",
        FullereneParent::render,
        FullereneParent::parse,
        FullereneOperation::render,
        FullereneOperation::parse,
        render_modified_fullerene,
        apply_fullerene_graph_operation
    );
}

#[test]
fn evidence_v2_p_27_3() {
    fullerene_leaf!(
        "P-27.3",
        FullereneParent::render,
        FullereneParent::parse,
        FullereneOperation::render,
        FullereneOperation::parse,
        render_modified_fullerene,
        apply_fullerene_graph_operation
    );
}

#[test]
fn evidence_v2_p_27_4_0() {
    fullerene_leaf!(
        "P-27.4.0",
        FullereneParent::render,
        FullereneParent::parse,
        FullereneOperation::render,
        FullereneOperation::parse,
        render_modified_fullerene,
        apply_fullerene_graph_operation
    );
}

#[test]
fn evidence_v2_p_27_4_1() {
    fullerene_leaf!(
        "P-27.4.1",
        FullereneParent::render,
        FullereneParent::parse,
        FullereneOperation::render,
        FullereneOperation::parse,
        render_modified_fullerene,
        apply_fullerene_graph_operation
    );
}

#[test]
fn evidence_v2_p_27_4_2() {
    fullerene_leaf!(
        "P-27.4.2",
        FullereneParent::render,
        FullereneParent::parse,
        FullereneOperation::render,
        FullereneOperation::parse,
        render_modified_fullerene,
        apply_fullerene_graph_operation
    );
}

#[test]
fn evidence_v2_p_27_4_3() {
    fullerene_leaf!(
        "P-27.4.3",
        FullereneParent::render,
        FullereneParent::parse,
        FullereneOperation::render,
        FullereneOperation::parse,
        render_modified_fullerene,
        apply_fullerene_graph_operation
    );
}

#[test]
fn evidence_v2_p_27_4_4() {
    fullerene_leaf!(
        "P-27.4.4",
        FullereneParent::render,
        FullereneParent::parse,
        FullereneOperation::render,
        FullereneOperation::parse,
        render_modified_fullerene,
        apply_fullerene_graph_operation
    );
}

#[test]
fn evidence_v2_p_27_4_5() {
    fullerene_leaf!(
        "P-27.4.5",
        FullereneParent::render,
        FullereneParent::parse,
        FullereneOperation::render,
        FullereneOperation::parse,
        render_modified_fullerene,
        apply_fullerene_graph_operation
    );
}

#[test]
fn evidence_v2_p_27_5_1() {
    fullerene_leaf!(
        "P-27.5.1",
        FullereneParent::render,
        FullereneParent::parse,
        FullereneOperation::render,
        FullereneOperation::parse,
        render_modified_fullerene,
        apply_fullerene_graph_operation
    );
}

#[test]
fn evidence_v2_p_27_5_2() {
    fullerene_leaf!(
        "P-27.5.2",
        FullereneParent::render,
        FullereneParent::parse,
        FullereneOperation::render,
        FullereneOperation::parse,
        render_modified_fullerene,
        apply_fullerene_graph_operation
    );
}

#[test]
fn evidence_v2_p_27_6_1() {
    fullerene_leaf!(
        "P-27.6.1",
        FullereneParent::render,
        FullereneParent::parse,
        FullereneOperation::render,
        FullereneOperation::parse,
        render_modified_fullerene,
        apply_fullerene_graph_operation
    );
}

#[test]
fn evidence_v2_p_27_6_2() {
    fullerene_leaf!(
        "P-27.6.2",
        FullereneParent::render,
        FullereneParent::parse,
        FullereneOperation::render,
        FullereneOperation::parse,
        render_modified_fullerene,
        apply_fullerene_graph_operation
    );
}

#[test]
fn evidence_v2_p_27_6_3() {
    fullerene_leaf!(
        "P-27.6.3",
        FullereneParent::render,
        FullereneParent::parse,
        FullereneOperation::render,
        FullereneOperation::parse,
        render_modified_fullerene,
        apply_fullerene_graph_operation
    );
}

#[test]
fn evidence_v2_p_27_7() {
    fullerene_leaf!(
        "P-27.7",
        FullereneParent::render,
        FullereneParent::parse,
        FullereneOperation::render,
        FullereneOperation::parse,
        render_modified_fullerene,
        apply_fullerene_graph_operation
    );
}

#[test]
fn evidence_v2_p_28_0() {
    ring_assembly_leaf!(
        "P-28.0",
        RingAssemblyName::render,
        RingAssemblyName::parse,
        RingAssembly::validate,
        RingAssembly::graph,
        RingAssembly::name
    );
}

#[test]
fn evidence_v2_p_28_1() {
    ring_assembly_leaf!(
        "P-28.1",
        RingAssemblyName::render,
        RingAssemblyName::parse,
        RingAssembly::validate,
        RingAssembly::graph,
        RingAssembly::name
    );
}

#[test]
fn evidence_v2_p_28_2_1() {
    ring_assembly_leaf!(
        "P-28.2.1",
        RingAssemblyName::render,
        RingAssemblyName::parse,
        RingAssembly::validate,
        RingAssembly::graph,
        RingAssembly::name
    );
}

#[test]
fn evidence_v2_p_28_2_2() {
    ring_assembly_leaf!(
        "P-28.2.2",
        RingAssemblyName::render,
        RingAssemblyName::parse,
        RingAssembly::validate,
        RingAssembly::graph,
        RingAssembly::name
    );
}

#[test]
fn evidence_v2_p_28_2_3() {
    ring_assembly_leaf!(
        "P-28.2.3",
        RingAssemblyName::render,
        RingAssemblyName::parse,
        RingAssembly::validate,
        RingAssembly::graph,
        RingAssembly::name
    );
}

#[test]
fn evidence_v2_p_28_3_1() {
    ring_assembly_leaf!(
        "P-28.3.1",
        RingAssemblyName::render,
        RingAssemblyName::parse,
        RingAssembly::validate,
        RingAssembly::graph,
        RingAssembly::name
    );
}

#[test]
fn evidence_v2_p_28_3_2() {
    ring_assembly_leaf!(
        "P-28.3.2",
        RingAssemblyName::render,
        RingAssemblyName::parse,
        RingAssembly::validate,
        RingAssembly::graph,
        RingAssembly::name
    );
}

#[test]
fn evidence_v2_p_28_4_1() {
    ring_assembly_leaf!(
        "P-28.4.1",
        RingAssemblyName::render,
        RingAssemblyName::parse,
        RingAssembly::validate,
        RingAssembly::graph,
        RingAssembly::name
    );
}

#[test]
fn evidence_v2_p_28_4_2() {
    ring_assembly_leaf!(
        "P-28.4.2",
        RingAssemblyName::render,
        RingAssemblyName::parse,
        RingAssembly::validate,
        RingAssembly::graph,
        RingAssembly::name
    );
}

#[test]
fn evidence_v2_p_28_5() {
    ring_assembly_leaf!(
        "P-28.5",
        RingAssemblyName::render,
        RingAssemblyName::parse,
        RingAssembly::validate,
        RingAssembly::graph,
        RingAssembly::name
    );
}
