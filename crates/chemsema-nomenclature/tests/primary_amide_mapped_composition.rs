//! Independent literal molecular targets for the shared amide suffix join.
use chemsema_nomenclature::{graph::*, *};
fn graph(rows: &[(u8, u8)], edges: &[(usize, usize, BondKind)]) -> ChemicalGraphV1 {
    let atoms = rows
        .iter()
        .enumerate()
        .map(|(i, (z, h))| AtomV1 {
            id: format!("a{i}"),
            atomic_number: *z,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: *h,
        })
        .collect::<Vec<_>>();
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "m".into(),
            atoms: atoms.iter().map(|a| a.id.clone()).collect(),
            count: 1,
        }],
        atoms,
        bonds: edges
            .iter()
            .enumerate()
            .map(|(i, (a, b, k))| BondV1 {
                id: format!("b{i}"),
                atoms: [format!("a{a}"), format!("a{b}")],
                kind: *k,
                dative_direction: None,
            })
            .collect(),
        stereo: vec![],
        assumptions: vec![],
    }
}
fn check(g: &ChemicalGraphV1, name: &str) {
    check_kind(g, name, NameKind::Preferred);
}
fn check_kind(g: &ChemicalGraphV1, name: &str, kind: NameKind) {
    let opts = NamingOptions {
        language: NamingLanguage::English,
        kind,
    };
    assert!(
        english::plan::plan_organic_graph(g).unwrap().is_some()
            || english::amide_plan::plan_substituted_amide(g)
                .unwrap()
                .is_some(),
        "shared plan missing for {name}"
    );
    let mut reordered = g.clone();
    reordered.atoms.rotate_left(2);
    reordered.bonds.reverse();
    for actual in [g, &reordered] {
        assert_eq!(structure_to_name(actual, &opts).unwrap().name, name);
        assert_eq!(
            EnglishIupac2013GraphV2Engine
                .name_graph_v2(&ChemicalGraphV2::from_v1(actual), &opts)
                .unwrap()
                .name,
            name
        );
    }
    let input = NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(kind),
    };
    assert!(
        name_to_structure(&input)
            .unwrap()
            .graph
            .is_isomorphic_to(g)
            .unwrap()
    );
    assert!(
        name_to_structure_v2(&input)
            .unwrap()
            .graph
            .is_isomorphic_to(&ChemicalGraphV2::from_v1(g))
            .unwrap()
    );
}
#[test]
fn actual_amide_is_senior_to_cyano_in_the_shared_plan() {
    use BondKind::*;
    let target = graph(
        &[(7, 0), (6, 0), (6, 2), (6, 0), (8, 0), (7, 2)],
        &[
            (0, 1, Triple),
            (1, 2, Single),
            (2, 3, Single),
            (3, 4, Double),
            (3, 5, Single),
        ],
    );
    check(&target, "2-cyanoacetamide");
}

#[test]
fn a_stored_n4_answer_must_not_be_returned_for_the_single_amide_n() {
    use BondKind::*;
    // Independent full target from PDF658: the amide N has one alkyl child.
    let target = graph(
        &[
            (6, 0),
            (8, 0),
            (7, 1),
            (6, 2),
            (6, 2),
            (6, 2),
            (7, 1),
            (6, 2),
            (6, 2),
            (8, 1),
            (6, 2),
            (6, 2),
            (7, 1),
            (6, 2),
            (6, 2),
            (8, 1),
        ],
        &[
            (0, 1, Double),
            (0, 2, Single),
            (0, 3, Single),
            (3, 4, Single),
            (4, 5, Single),
            (5, 6, Single),
            (6, 7, Single),
            (7, 8, Single),
            (8, 9, Single),
            (2, 10, Single),
            (10, 11, Single),
            (11, 12, Single),
            (12, 13, Single),
            (13, 14, Single),
            (14, 15, Single),
        ],
    );
    let correct = "4-[(2-hydroxyethyl)amino]-N-{2-[(2-hydroxyethyl)amino]ethyl}butanamide";
    let plan = english::amide_plan::plan_substituted_amide(&target)
        .unwrap()
        .expect("actual amide and rooted children");
    assert_eq!(plan.graph(), &target);
    check(&target, correct);
    let opts = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    for seed in 1..=8u64 {
        let mut changed = target.clone();
        let mut state = seed;
        for i in (1..changed.atoms.len()).rev() {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            changed.atoms.swap(i, state as usize % (i + 1));
        }
        let ids = changed
            .atoms
            .iter()
            .enumerate()
            .map(|(i, a)| (a.id.clone(), format!("child{seed}_{i}")))
            .collect::<std::collections::HashMap<_, _>>();
        for a in &mut changed.atoms {
            a.id = ids[&a.id].clone();
        }
        for b in &mut changed.bonds {
            for a in &mut b.atoms {
                *a = ids[a].clone();
            }
            b.atoms.reverse();
        }
        changed
            .bonds
            .rotate_left(seed as usize % target.bonds.len());
        for c in &mut changed.components {
            for a in &mut c.atoms {
                *a = ids[a].clone();
            }
            c.atoms.reverse();
        }
        assert!(changed.is_isomorphic_to(&target).unwrap());
        assert_eq!(structure_to_name(&changed, &opts).unwrap().name, correct);
    }
}
#[test]
fn hydroxy_and_unsaturated_halo_occurrences_compose_with_primary_amide() {
    use BondKind::*;
    let hydroxy = graph(
        &[(6, 0), (8, 0), (7, 2), (6, 1), (6, 3), (8, 1)],
        &[
            (0, 1, Double),
            (0, 2, Single),
            (0, 3, Single),
            (3, 4, Single),
            (3, 5, Single),
        ],
    );
    check(&hydroxy, "2-hydroxypropanamide");
    let unsaturated = graph(
        &[
            (6, 0),
            (8, 0),
            (7, 2),
            (6, 1),
            (6, 0),
            (6, 2),
            (8, 1),
            (17, 0),
        ],
        &[
            (0, 1, Double),
            (0, 2, Single),
            (0, 3, Single),
            (3, 4, Double),
            (4, 5, Single),
            (4, 6, Single),
            (5, 7, Single),
        ],
    );
    check(&unsaturated, "4-chloro-3-hydroxybut-2-enamide");
}
#[test]
fn both_primary_amide_endpoints_and_their_nh_hydrogens_are_preserved() {
    use BondKind::*;
    let target = graph(
        &[
            (6, 0),
            (8, 0),
            (7, 2),
            (6, 2),
            (6, 1),
            (6, 2),
            (6, 0),
            (8, 0),
            (7, 2),
            (8, 1),
        ],
        &[
            (0, 1, Double),
            (0, 2, Single),
            (0, 3, Single),
            (3, 4, Single),
            (4, 5, Single),
            (5, 6, Single),
            (6, 7, Double),
            (6, 8, Single),
            (4, 9, Single),
        ],
    );
    check(&target, "3-hydroxypentanediamide");
}

#[test]
fn actual_benzamide_ring_numbering_is_independent_of_aromatic_representation() {
    use BondKind::*;
    let mut rows = vec![(6, 1); 6];
    rows[0].1 = 0;
    rows[2].1 = 0;
    rows.extend([(6, 0), (8, 0), (7, 2), (17, 0)]);
    let mut edges = (0..6)
        .map(|i| (i, (i + 1) % 6, Aromatic))
        .collect::<Vec<_>>();
    edges.extend([
        (0, 6, Single),
        (6, 7, Double),
        (6, 8, Single),
        (2, 9, Single),
    ]);
    let aromatic = graph(&rows, &edges);
    check(&aromatic, "3-chlorobenzamide");
    for (i, e) in edges[..6].iter_mut().enumerate() {
        e.2 = if i % 2 == 0 { Double } else { Single };
    }
    // P-22.1.2: name parsing does not encode which Kekule drawing was used.
    // The inverse was checked against the independent full aromatic target
    // above; compare both forward APIs for the equivalent alternating drawing.
    let kekule = graph(&rows, &edges);
    let opts = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    assert_eq!(
        structure_to_name(&kekule, &opts).unwrap().name,
        "3-chlorobenzamide"
    );
    assert_eq!(
        EnglishIupac2013GraphV2Engine
            .name_graph_v2(&ChemicalGraphV2::from_v1(&kekule), &opts)
            .unwrap()
            .name,
        "3-chlorobenzamide"
    );
}

#[test]
fn retained_amide_properties_satisfy_pin_and_retained_requests() {
    use BondKind::*;
    let target = graph(
        &[(6, 3), (6, 0), (8, 0), (7, 2)],
        &[(0, 1, Single), (1, 2, Double), (1, 3, Single)],
    );
    check(&target, "acetamide");
    for kind in [
        NameKind::Preferred,
        NameKind::Retained,
        NameKind::Systematic,
    ] {
        let input = NameInput {
            name: "acetamide".into(),
            language: NamingLanguage::English,
            kind: Some(kind),
        };
        let analysis = analyze_name(
            &input,
            &NameAnalysisOptions {
                context: NameInterpretationContext::Molecular,
                output_request: Some(kind),
            },
        )
        .unwrap();
        assert!(analysis.input_requirement.is_ok());
        assert_eq!(
            analysis.supplied.designation,
            Some(english::general::NameDesignation::RetainedPreferred)
        );
        assert!(analysis.parsed.graph.is_isomorphic_to(&target).unwrap());
        assert_eq!(
            analysis.requested_output.unwrap().unwrap().name,
            "acetamide"
        );
    }
}

#[test]
fn two_suffix_sites_keep_citation_numbering_under_arbitrary_atom_and_bond_order() {
    use BondKind::*;
    let original = graph(
        &[
            (6, 0),
            (8, 0),
            (7, 2),
            (6, 1),
            (6, 2),
            (6, 1),
            (6, 0),
            (8, 0),
            (7, 2),
            (17, 0),
            (8, 1),
        ],
        &[
            (0, 1, Double),
            (0, 2, Single),
            (0, 3, Single),
            (3, 4, Single),
            (4, 5, Single),
            (5, 6, Single),
            (6, 7, Double),
            (6, 8, Single),
            (3, 9, Single),
            (5, 10, Single),
        ],
    );
    check(&original, "2-chloro-4-hydroxypentanediamide");
    let opts = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    for seed in 1..=16u64 {
        let mut g = original.clone();
        let mut state = seed;
        for i in (1..g.atoms.len()).rev() {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            g.atoms.swap(i, state as usize % (i + 1));
        }
        let ids = g
            .atoms
            .iter()
            .enumerate()
            .map(|(i, a)| (a.id.clone(), format!("p{seed}_{i}")))
            .collect::<std::collections::HashMap<_, _>>();
        for a in &mut g.atoms {
            a.id = ids[&a.id].clone();
        }
        for (i, b) in g.bonds.iter_mut().enumerate() {
            b.id = format!("edge{seed}_{i}");
            for id in &mut b.atoms {
                *id = ids[id].clone();
            }
            b.atoms.reverse();
        }
        g.bonds.rotate_left(seed as usize % original.bonds.len());
        for c in &mut g.components {
            for id in &mut c.atoms {
                *id = ids[id].clone();
            }
            c.atoms.reverse();
        }
        assert!(g.is_isomorphic_to(&original).unwrap());
        assert_eq!(
            structure_to_name(&g, &opts).unwrap().name,
            "2-chloro-4-hydroxypentanediamide"
        );
    }
}

#[test]
fn independent_functional_children_retain_all_oh_atoms_and_n_hydrogens() {
    use BondKind::*;
    let target = graph(
        &[
            (7, 2),
            (6, 2),
            (6, 0),
            (8, 0),
            (7, 0),
            (6, 3),
            (6, 2),
            (6, 1),
            (8, 1),
            (6, 2),
            (8, 1),
        ],
        &[
            (0, 1, Single),
            (1, 2, Single),
            (2, 3, Double),
            (2, 4, Single),
            (4, 5, Single),
            (4, 6, Single),
            (6, 7, Single),
            (7, 8, Single),
            (7, 9, Single),
            (9, 10, Single),
        ],
    );
    let plan = english::amide_plan::plan_substituted_amide(&target)
        .unwrap()
        .expect("mapped two actual N residues");
    assert_eq!(plan.nitrogen_children().len(), 2);
    assert_eq!(plan.graph(), &target);
    check(&target, "2-amino-N-(2,3-dihydroxypropyl)-N-methylacetamide");
    let simple = graph(
        &[(6, 0), (8, 0), (7, 1), (6, 3), (6, 2), (6, 2), (8, 1)],
        &[
            (0, 1, Double),
            (0, 2, Single),
            (0, 3, Single),
            (2, 4, Single),
            (4, 5, Single),
            (5, 6, Single),
        ],
    );
    check(&simple, "N-(2-hydroxyethyl)acetamide");
}

#[test]
fn the_same_functional_child_composes_under_acid_and_distinguishes_its_oh_site() {
    use BondKind::*;
    let acid = graph(
        &[
            (6, 0),
            (8, 0),
            (8, 1),
            (6, 2),
            (6, 2),
            (7, 1),
            (6, 2),
            (6, 2),
            (8, 1),
        ],
        &[
            (0, 1, Double),
            (0, 2, Single),
            (0, 3, Single),
            (3, 4, Single),
            (4, 5, Single),
            (5, 6, Single),
            (6, 7, Single),
            (7, 8, Single),
        ],
    );
    // P-100/P-103.1.1.2 (Table 10.5): the N-substituted beta-alanine
    // has a complete General construction but no overall selected PIN.
    let word = "3-[(2-hydroxyethyl)amino]propanoic acid";
    check_kind(&acid, word, NameKind::Systematic);
    let preferred = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    let input = NameInput {
        language: preferred.language,
        name: word.into(),
        kind: Some(preferred.kind),
    };
    let scope = |e: &NamingFailure| matches!(e, NamingFailure::Unsupported {rule_area,..} if rule_area.contains("P-100"));
    assert!(
        structure_to_name(&acid, &preferred)
            .as_ref()
            .is_err_and(scope)
    );
    assert!(
        EnglishIupac2013GraphV2Engine
            .name_graph_v2(&ChemicalGraphV2::from_v1(&acid), &preferred)
            .as_ref()
            .is_err_and(scope)
    );
    assert!(name_to_structure(&input).as_ref().is_err_and(scope));
    assert!(name_to_structure_v2(&input).as_ref().is_err_and(scope));
    let info = analyze_name(&input, &Default::default()).unwrap();
    assert_eq!(
        info.supplied.designation,
        Some(english::general::NameDesignation::GeneralSystematic)
    );
    assert!(info.parsed.graph.is_isomorphic_to(&acid).unwrap());
    let at_root = graph(
        &[(6, 0), (8, 0), (7, 1), (6, 3), (6, 1), (6, 3), (8, 1)],
        &[
            (0, 1, Double),
            (0, 2, Single),
            (0, 3, Single),
            (2, 4, Single),
            (4, 5, Single),
            (4, 6, Single),
        ],
    );
    check(&at_root, "N-(1-hydroxyethyl)acetamide");
}

#[test]
fn n_residue_reconnection_cannot_be_silently_cut_into_two_children() {
    use BondKind::*;
    let ring = graph(
        &[
            (6, 0),
            (8, 0),
            (6, 3),
            (7, 0),
            (6, 2),
            (6, 2),
            (6, 2),
            (6, 2),
        ],
        &[
            (0, 1, Double),
            (0, 2, Single),
            (0, 3, Single),
            (3, 4, Single),
            (4, 5, Single),
            (5, 6, Single),
            (6, 7, Single),
            (7, 3, Single),
        ],
    );
    assert!(
        english::amide_plan::plan_substituted_amide(&ring)
            .unwrap()
            .is_none()
    );
}

#[test]
fn recursive_n_children_cycle_all_three_derived_enclosing_levels() {
    use BondKind::*;
    let target = graph(
        &[
            (6, 0),
            (8, 0),
            (7, 1),
            (6, 3),
            (6, 2),
            (6, 2),
            (7, 1),
            (6, 2),
            (6, 2),
            (7, 1),
            (6, 2),
            (6, 2),
            (8, 1),
        ],
        &[
            (0, 1, Double),
            (0, 2, Single),
            (0, 3, Single),
            (2, 4, Single),
            (4, 5, Single),
            (5, 6, Single),
            (6, 7, Single),
            (7, 8, Single),
            (8, 9, Single),
            (9, 10, Single),
            (10, 11, Single),
            (11, 12, Single),
        ],
    );
    check(
        &target,
        "N-[2-({2-[(2-hydroxyethyl)amino]ethyl}amino)ethyl]acetamide",
    );
    let dmf = graph(
        &[(6, 1), (8, 0), (7, 0), (6, 3), (6, 3)],
        &[
            (0, 1, Double),
            (0, 2, Single),
            (2, 3, Single),
            (2, 4, Single),
        ],
    );
    check(&dmf, "dimethylformamide");
}

#[test]
fn repeated_recursive_children_keep_outer_multiplicity_and_actual_zero_n_h() {
    use BondKind::*;
    let target = graph(
        &[
            (6, 0),
            (8, 0),
            (7, 0),
            (6, 3),
            (6, 2),
            (6, 2),
            (7, 1),
            (6, 2),
            (6, 2),
            (8, 1),
            (6, 2),
            (6, 2),
            (7, 1),
            (6, 2),
            (6, 2),
            (8, 1),
        ],
        &[
            (0, 1, Double),
            (0, 2, Single),
            (0, 3, Single),
            (2, 4, Single),
            (4, 5, Single),
            (5, 6, Single),
            (6, 7, Single),
            (7, 8, Single),
            (8, 9, Single),
            (2, 10, Single),
            (10, 11, Single),
            (11, 12, Single),
            (12, 13, Single),
            (13, 14, Single),
            (14, 15, Single),
        ],
    );
    check(&target, "N,N-bis{2-[(2-hydroxyethyl)amino]ethyl}acetamide");
}

// P-16.5.4/P-46/P-66.1.1.1.2.1. Literal structures and derived
// enclosures are independent of both production renderers and parsers.
fn aminoethyl_arm(n:usize)->(ChemicalGraphV1,String) {
    let marks=[('(',')'),('[',']'),('{','}')];
    let enclose=|word:String,i:usize|{let (open,close)=marks[i%3];format!("{open}{word}{close}")};
    let mut arm="2-hydroxyethyl".to_string();
    for level in 1..n {
        let amino=format!("{}amino",enclose(arm,2*level-2));
        arm=format!("2-{}ethyl",enclose(amino,2*level-1));
    }
    let graph=smiles::parse_smiles(&format!("CC(=O){}O","NCC".repeat(n))).unwrap();
    (graph,format!("N-{}acetamide",enclose(arm,2*n-2)))
}
#[test]
fn deep_aminoethyl_arms_keep_every_atom_and_original_carrier() {
    let language=NamingLanguage::English;
    let kind=NameKind::Preferred;
    for n in [6,9] {
        let (mut g,name)=aminoethyl_arm(n);
        g.atoms.rotate_left(5);
        g.bonds.reverse();
        for b in &mut g.bonds {b.atoms.swap(0,1);}
        let parsed=name_to_structure(&NameInput{language,kind:Some(kind),name:name.clone()}).unwrap();
        assert!(g.is_isomorphic_to(&parsed.graph).unwrap());
        assert_eq!(structure_to_name(&g,&NamingOptions{language,kind}).unwrap().name,name);
    }
}
#[test]
fn recursive_amide_budgets_are_typed_in_each_direction(){
    let language=NamingLanguage::English;
    let kind=NameKind::Preferred;
    let (_,name)=aminoethyl_arm(10);
    let parsed=name_to_structure(&NameInput{language,kind:Some(kind),name});
    assert!(matches!(parsed,Err(NamingFailure::ResourceLimit{limit:16,..})));
    let (g,_)=aminoethyl_arm(18);
    let result=structure_to_name(&g,&NamingOptions{language,kind});
    assert!(matches!(result,Err(NamingFailure::ResourceLimit{limit:16,actual:17,..})));
}
