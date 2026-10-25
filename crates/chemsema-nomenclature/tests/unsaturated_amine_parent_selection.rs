//! Independent full targets for actual P62/P44 amine parent selection.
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
    let opts = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    let plan = english::amine_plan::plan_neutral_amine_graph(g)
        .unwrap()
        .expect("actual shared amine plan");
    assert_eq!(plan.graph(), g);
    let direct = english::parse_p62_amine(name).unwrap();
    assert!(direct.graph.is_isomorphic_to(g).unwrap());
    let direct_named = english::name_p62_amine(g).unwrap();
    assert_eq!(direct_named.name, name);
    rules::validate_decision_trace(&direct_named.decisions).unwrap();
    rules::validate_decision_trace(&direct.decisions).unwrap();
    for step in plan
        .selection_steps()
        .iter()
        .filter(|s| s.survivors_after < s.survivors_before)
    {
        assert!(
            direct_named
                .decisions
                .iter()
                .any(|d| d.rule_id == step.rule_id)
        );
    }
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
        kind: Some(NameKind::Preferred),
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
fn a_longer_saturated_parent_keeps_a_shorter_unsaturated_n_child() {
    use BondKind::*;
    let target = graph(
        &[(6, 3), (6, 2), (6, 2), (6, 2), (7, 1), (6, 1), (6, 2)],
        &[
            (0, 1, Single),
            (1, 2, Single),
            (2, 3, Single),
            (3, 4, Single),
            (4, 5, Single),
            (5, 6, Double),
        ],
    );
    check(&target, "N-ethenylbutan-1-amine");
}
#[test]
fn actual_unsaturated_parent_bonds_survive_n_substitution() {
    use BondKind::*;
    let target = graph(
        &[(6, 3), (6, 2), (7, 1), (6, 2), (6, 2), (6, 1), (6, 2)],
        &[
            (0, 1, Single),
            (1, 2, Single),
            (2, 3, Single),
            (3, 4, Single),
            (4, 5, Single),
            (5, 6, Double),
        ],
    );
    check(&target, "N-ethylbut-3-en-1-amine");
    let internal = graph(
        &[
            (6, 3),
            (7, 0),
            (6, 3),
            (6, 1),
            (6, 0),
            (6, 1),
            (6, 2),
            (6, 3),
        ],
        &[
            (0, 1, Single),
            (1, 2, Single),
            (1, 3, Single),
            (3, 4, Single),
            (4, 5, Triple),
            (3, 6, Single),
            (6, 7, Single),
        ],
    );
    check(&internal, "N,N-dimethylpent-1-yn-3-amine");
}
#[test]
fn equal_length_multiple_then_double_bond_counts_select_the_actual_parent() {
    use BondKind::*;
    // Propyl plus prop-2-en-1-yl: equal C count; the ene parent is senior.
    let target = graph(
        &[(7, 1), (6, 2), (6, 2), (6, 3), (6, 2), (6, 1), (6, 2)],
        &[
            (0, 1, Single),
            (1, 2, Single),
            (2, 3, Single),
            (0, 4, Single),
            (4, 5, Single),
            (5, 6, Double),
        ],
    );
    check(&target, "N-propylprop-2-en-1-amine");
    // Both C3 residues have one multiple bond; a double wins over a triple.
    let mixed = graph(
        &[(7, 1), (6, 2), (6, 1), (6, 2), (6, 2), (6, 0), (6, 1)],
        &[
            (0, 1, Single),
            (1, 2, Single),
            (2, 3, Double),
            (0, 4, Single),
            (4, 5, Single),
            (5, 6, Triple),
        ],
    );
    check(&mixed, "N-(prop-2-yn-1-yl)prop-2-en-1-amine");
}
#[test]
fn dinuclear_unsaturated_parent_and_locanted_child_have_distinct_omission_contexts() {
    use BondKind::*;
    let vinylamine = graph(&[(7, 2), (6, 1), (6, 2)], &[(0, 1, Single), (1, 2, Double)]);
    check(&vinylamine, "ethenamine");
    let c2 = graph(
        &[(6, 0), (8, 0), (7, 1), (6, 3), (6, 1), (6, 1), (17, 0)],
        &[
            (0, 1, Double),
            (0, 2, Single),
            (0, 3, Single),
            (2, 4, Single),
            (4, 5, Double),
            (5, 6, Single),
        ],
    );
    assert_eq!(
        structure_to_name(
            &c2,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred
            }
        )
        .unwrap()
        .name,
        "N-(2-chloroethen-1-yl)acetamide"
    );
    assert!(
        name_to_structure(&NameInput {
            name: "N-(2-chloroethen-1-yl)acetamide".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred)
        })
        .unwrap()
        .graph
        .is_isomorphic_to(&c2)
        .unwrap()
    );
    let legacy = NameInput {
        name: "N-(2-chloroethenyl)acetamide".into(),
        language: NamingLanguage::English,
        kind: None,
    };
    assert!(
        name_to_structure(&legacy)
            .unwrap()
            .graph
            .is_isomorphic_to(&c2)
            .unwrap()
    );
    assert!(
        name_to_structure(&NameInput {
            kind: Some(NameKind::Preferred),
            ..legacy
        })
        .is_err()
    );
}

#[test]
fn suffix_site_and_bond_position_criteria_are_used_after_parent_bond_counts() {
    use BondKind::*;
    let target = graph(
        &[
            (7, 1),
            (6, 2),
            (6, 2),
            (6, 1),
            (6, 2),
            (6, 3),
            (6, 1),
            (6, 1),
            (6, 2),
        ],
        &[
            (0, 1, Single),
            (1, 2, Single),
            (2, 3, Single),
            (3, 4, Double),
            (0, 6, Single),
            (5, 6, Single),
            (6, 7, Single),
            (7, 8, Double),
        ],
    );
    check(&target, "N-(but-3-en-2-yl)but-3-en-1-amine");
}

#[test]
fn general_amine_parent_methods_preserve_structure_before_pin_selection() {
    use BondKind::*;
    let target = graph(
        &[(6, 3), (6, 2), (6, 2), (6, 2), (7, 1), (6, 1), (6, 2)],
        &[
            (0, 1, Single),
            (1, 2, Single),
            (2, 3, Single),
            (3, 4, Single),
            (4, 5, Single),
            (5, 6, Double),
        ],
    );
    for name in ["butyl(ethenyl)azane", "butyl(ethenyl)amine"] {
        let input = NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        };
        assert!(
            name_to_structure(&input)
                .unwrap()
                .graph
                .is_isomorphic_to(&target)
                .unwrap()
        );
        assert!(
            name_to_structure(&NameInput {
                kind: Some(NameKind::Preferred),
                ..input
            })
            .is_err()
        );
    }
    let c2 = graph(
        &[(6, 0), (8, 0), (7, 1), (6, 3), (6, 1), (6, 1), (17, 0)],
        &[
            (0, 1, Double),
            (0, 2, Single),
            (0, 3, Single),
            (2, 4, Single),
            (4, 5, Double),
            (5, 6, Single),
        ],
    );
    assert!(
        name_to_structure(&NameInput {
            name: "N-(2-chlorovinyl)acetamide".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic)
        })
        .unwrap()
        .graph
        .is_isomorphic_to(&c2)
        .unwrap()
    );
}
#[test]
fn double_locants_break_an_equal_enyne_parent_tie_after_suffix_positions() {
    use BondKind::*;
    let target = graph(
        &[
            (7, 1),
            (6, 2),
            (6, 1),
            (6, 1),
            (6, 2),
            (6, 2),
            (6, 0),
            (6, 1),
            (6, 1),
            (6, 0),
            (6, 1),
            (6, 2),
            (6, 2),
            (6, 1),
            (6, 2),
        ],
        &[
            (0, 3, Single),
            (1, 2, Double),
            (2, 3, Single),
            (3, 4, Single),
            (4, 5, Single),
            (5, 6, Single),
            (6, 7, Triple),
            (0, 10, Single),
            (8, 9, Triple),
            (9, 10, Single),
            (10, 11, Single),
            (11, 12, Single),
            (12, 13, Single),
            (13, 14, Double),
        ],
    );
    check(&target, "N-(hept-6-en-1-yn-3-yl)hept-1-en-6-yn-3-amine");
}
#[test]
fn amine_parent_selection_does_not_follow_residue_storage_or_atom_ids() {
    use BondKind::*;
    let original = graph(
        &[(7, 1), (6, 2), (6, 1), (6, 2), (6, 2), (6, 0), (6, 1)],
        &[
            (0, 1, Single),
            (1, 2, Single),
            (2, 3, Double),
            (0, 4, Single),
            (4, 5, Single),
            (5, 6, Triple),
        ],
    );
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
            .map(|(i, a)| (a.id.clone(), format!("parent{seed}_{i}")))
            .collect::<std::collections::HashMap<_, _>>();
        for a in &mut g.atoms {
            a.id = ids[&a.id].clone();
        }
        for b in &mut g.bonds {
            for id in &mut b.atoms {
                *id = ids[id].clone();
            }
            b.atoms.reverse();
        }
        g.bonds.reverse();
        for c in &mut g.components {
            for id in &mut c.atoms {
                *id = ids[id].clone();
            }
            c.atoms.reverse();
        }
        assert!(g.is_isomorphic_to(&original).unwrap());
        assert_eq!(
            structure_to_name(&g, &opts).unwrap().name,
            "N-(prop-2-yn-1-yl)prop-2-en-1-amine"
        );
    }
}

#[test]
fn mapped_child_traces_and_shared_aminium_parent_comparison_are_registered() {
    use BondKind::*;
    let c2 = graph(
        &[(6, 0), (8, 0), (7, 1), (6, 3), (6, 1), (6, 1), (17, 0)],
        &[
            (0, 1, Double),
            (0, 2, Single),
            (0, 3, Single),
            (2, 4, Single),
            (4, 5, Double),
            (5, 6, Single),
        ],
    );
    let opts = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    rules::validate_decision_trace(&structure_to_name(&c2, &opts).unwrap().decisions).unwrap();
    let methyl = graph(
        &[(6, 0), (8, 0), (7, 1), (6, 3), (6, 3)],
        &[
            (0, 1, Double),
            (0, 2, Single),
            (0, 3, Single),
            (2, 4, Single),
        ],
    );
    rules::validate_decision_trace(&structure_to_name(&methyl, &opts).unwrap().decisions).unwrap();
    let mut ion = graph(
        &[(6, 3), (6, 2), (6, 2), (6, 2), (7, 2), (6, 1), (6, 2)],
        &[
            (0, 1, Single),
            (1, 2, Single),
            (2, 3, Single),
            (3, 4, Single),
            (4, 5, Single),
            (5, 6, Double),
        ],
    );
    ion.atoms[4].formal_charge = 1;
    let named = structure_to_name(&ion, &opts).unwrap();
    assert_eq!(named.name, "N-ethenylbutan-1-aminium");
    rules::validate_decision_trace(&named.decisions).unwrap();
    assert!(
        named
            .decisions
            .iter()
            .any(|d| d.rule_id == "en.iupac2013.p44.3.2")
    );
    assert!(
        name_to_structure(&NameInput {
            name: named.name,
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred)
        })
        .unwrap()
        .graph
        .is_isomorphic_to(&ion)
        .unwrap()
    );
}
