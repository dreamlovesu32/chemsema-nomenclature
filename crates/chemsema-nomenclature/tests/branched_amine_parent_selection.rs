//! P62/P44/P45: independently specified complete N-separated target graphs.
use chemsema_nomenclature::{graph::*, *};
type Residue = (Vec<(u8, u8)>, Vec<(usize, usize, BondKind)>);
fn butyl() -> Residue {
    use BondKind::*;
    (
        vec![(6, 2), (6, 2), (6, 2), (6, 3)],
        vec![(0, 1, Single), (1, 2, Single), (2, 3, Single)],
    )
}
fn propyl() -> Residue {
    use BondKind::*;
    (
        vec![(6, 2), (6, 2), (6, 3)],
        vec![(0, 1, Single), (1, 2, Single)],
    )
}
fn isobutyl() -> Residue {
    use BondKind::*;
    (
        vec![(6, 2), (6, 1), (6, 3), (6, 3)],
        vec![(0, 1, Single), (1, 2, Single), (1, 3, Single)],
    )
}
fn chloropropyl() -> Residue {
    use BondKind::*;
    (
        vec![(6, 2), (6, 1), (6, 3), (17, 0)],
        vec![(0, 1, Single), (1, 2, Single), (1, 3, Single)],
    )
}
fn methallyl() -> Residue {
    use BondKind::*;
    (
        vec![(6, 2), (6, 0), (6, 2), (6, 3)],
        vec![(0, 1, Single), (1, 2, Double), (1, 3, Single)],
    )
}
fn neopentyl() -> Residue {
    use BondKind::*;
    (
        vec![(6, 2), (6, 0), (6, 3), (6, 3), (6, 3)],
        vec![
            (0, 1, Single),
            (1, 2, Single),
            (1, 3, Single),
            (1, 4, Single),
        ],
    )
}
fn target(residues: Vec<Residue>, charge: i16, h: u8) -> ChemicalGraphV1 {
    let mut atoms = vec![AtomV1 {
        id: "n".into(),
        atomic_number: 7,
        implicit_hydrogens: h,
        formal_charge: charge,
        isotope: None,
        radical: RadicalState::None,
    }];
    let mut edges = Vec::new();
    for (rows, bonds) in residues {
        let offset = atoms.len();
        for (z, h) in rows {
            atoms.push(AtomV1 {
                id: format!("a{}", atoms.len()),
                atomic_number: z,
                implicit_hydrogens: h,
                formal_charge: 0,
                isotope: None,
                radical: RadicalState::None,
            });
        }
        edges.push((0, offset, BondKind::Single));
        edges.extend(
            bonds
                .into_iter()
                .map(|(a, b, k)| (a + offset, b + offset, k)),
        );
    }
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "m".into(),
            atoms: atoms.iter().map(|a| a.id.clone()).collect(),
            count: 1,
        }],
        bonds: edges
            .into_iter()
            .enumerate()
            .map(|(i, (a, b, k))| BondV1 {
                id: format!("b{i}"),
                atoms: [atoms[a].id.clone(), atoms[b].id.clone()],
                kind: k,
                dative_direction: None,
            })
            .collect(),
        atoms,
        stereo: vec![],
        assumptions: vec![],
    }
}
fn cases() -> Vec<(ChemicalGraphV1, &'static str)> {
    vec![
        (
            target(vec![butyl(), isobutyl()], 0, 1),
            "N-(2-methylpropyl)butan-1-amine",
        ),
        (
            target(vec![propyl(), isobutyl()], 0, 1),
            "2-methyl-N-propylpropan-1-amine",
        ),
        (
            target(vec![chloropropyl(), isobutyl()], 0, 1),
            "N-(2-chloropropyl)-2-methylpropan-1-amine",
        ),
        (
            target(vec![neopentyl(), methallyl(), methallyl()], 0, 0),
            "N-(2,2-dimethylpropyl)-2-methyl-N-(2-methylprop-2-en-1-yl)prop-2-en-1-amine",
        ),
        (
            target(vec![butyl(), isobutyl()], 1, 2),
            "N-(2-methylpropyl)butan-1-aminium",
        ),
        (
            target(
                vec![
                    butyl(),
                    isobutyl(),
                    (vec![(6, 3)], vec![]),
                    (vec![(6, 3)], vec![]),
                ],
                1,
                0,
            ),
            "N,N-dimethyl-N-(2-methylpropyl)butan-1-aminium",
        ),
    ]
}
#[test]
fn real_parent_competition_and_complete_n_children_join_neutral_and_cation_paths() {
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    for (g, name) in cases() {
        let named = structure_to_name(&g, &options).unwrap();
        assert_eq!(named.name, name);
        rules::validate_decision_trace(&named.decisions).unwrap();
        assert_eq!(
            EnglishIupac2013GraphV2Engine
                .name_graph_v2(&ChemicalGraphV2::from_v1(&g), &options)
                .unwrap()
                .name,
            name
        );
        let input = NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        };
        assert!(
            name_to_structure(&input)
                .unwrap()
                .graph
                .is_isomorphic_to(&g)
                .unwrap()
        );
        assert!(
            name_to_structure_v2(&input)
                .unwrap()
                .graph
                .is_isomorphic_to(&ChemicalGraphV2::from_v1(&g))
                .unwrap()
        );
    }
}
#[test]
fn general_all_prefix_construction_preserves_the_actual_whole_graph() {
    let target = target(vec![neopentyl(), methallyl(), methallyl()], 0, 0);
    for name in [
        "(2,2-dimethylpropyl)bis(2-methylprop-2-en-1-yl)azane",
        "(2,2-dimethylpropyl)bis(2-methylprop-2-en-1-yl)amine",
    ] {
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
}

// P-62.2.2.2/P-45.2.3: N locants participate in the full candidate's
// citation-order comparison; comparing carbon prefixes alone reverses this case.
#[test]
fn actual_joint_n_and_carbon_prefix_criterion_resolves_the_parent_tie() {
    let graph = target(vec![chloropropyl(), isobutyl()], 0, 1);
    let plan = english::amine_plan::plan_neutral_amine_graph(&graph)
        .unwrap()
        .unwrap();
    assert_eq!(plan.graph(), &graph);
    assert!(
        plan.selection_steps()
            .iter()
            .any(|step| step.rule_id == "en.iupac2013.p45.2.3"
                && step.survivors_before > step.survivors_after)
    );
    assert_eq!(
        plan.render().unwrap().name,
        "N-(2-chloropropyl)-2-methylpropan-1-amine"
    );
}
// P-14/P-44/P-45/P-62/P-73: chemically identical input must preserve the
// chosen whole name even when every identifier, storage order and edge direction changes.
#[test]
fn arbitrary_storage_and_identifier_permutations_preserve_complete_names() {
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    for (graph, name) in cases() {
        for seed in 1..=16u64 {
            let mut changed = graph.clone();
            let mut state = seed;
            let mut next = || {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                state
            };
            let ids: std::collections::HashMap<_, _> = graph
                .atoms
                .iter()
                .map(|atom| (atom.id.clone(), format!("permuted_{}", next())))
                .collect();
            for atom in &mut changed.atoms {
                atom.id = ids[&atom.id].clone();
            }
            for component in &mut changed.components {
                for id in &mut component.atoms {
                    *id = ids[id].clone();
                }
                component.atoms.reverse();
            }
            for bond in &mut changed.bonds {
                bond.id = format!("edge_{}", next());
                for id in &mut bond.atoms {
                    *id = ids[id].clone();
                }
                if next() % 2 == 0 {
                    bond.atoms.swap(0, 1);
                }
            }
            for i in (1..changed.atoms.len()).rev() {
                let j = next() as usize % (i + 1);
                changed.atoms.swap(i, j);
            }
            for i in (1..changed.bonds.len()).rev() {
                let j = next() as usize % (i + 1);
                changed.bonds.swap(i, j);
            }
            assert!(changed.is_isomorphic_to(&graph).unwrap());
            assert_eq!(
                structure_to_name(&changed, &options).unwrap().name,
                name,
                "seed {seed}"
            );
        }
    }
}
