//! P44/P45: independent handwritten targets, not product-parser fixtures.
use chemsema_nomenclature::{graph::*, *};
fn graph(rows: &[(u8, u8)], edges: &[(usize, usize, BondKind)]) -> ChemicalGraphV1 {
    let atoms = rows
        .iter()
        .enumerate()
        .map(|(i, (z, h))| AtomV1 {
            id: format!("a{i}"),
            atomic_number: *z,
            implicit_hydrogens: *h,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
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
fn cases() -> Vec<(ChemicalGraphV1, &'static str)> {
    use BondKind::*;
    vec![
        (
            graph(
                &[(6, 0), (8, 0), (7, 2), (6, 0), (6, 3), (6, 3), (8, 1)],
                &[
                    (0, 1, Double),
                    (0, 2, Single),
                    (0, 3, Single),
                    (3, 4, Single),
                    (3, 5, Single),
                    (3, 6, Single),
                ],
            ),
            "2-hydroxy-2-methylpropanamide",
        ),
        (
            graph(
                &[(6, 0), (7, 0), (6, 0), (6, 3), (6, 3), (17, 0)],
                &[
                    (0, 1, Triple),
                    (0, 2, Single),
                    (2, 3, Single),
                    (2, 4, Single),
                    (2, 5, Single),
                ],
            ),
            "2-chloro-2-methylpropanenitrile",
        ),
        (
            graph(
                &[(6, 0), (8, 0), (8, 1), (6, 1), (6, 3), (6, 2), (8, 1)],
                &[
                    (0, 1, Double),
                    (0, 2, Single),
                    (0, 3, Single),
                    (3, 4, Single),
                    (3, 5, Single),
                    (5, 6, Single),
                ],
            ),
            "3-hydroxy-2-methylpropanoic acid",
        ),
        (
            graph(
                &[
                    (6, 2),
                    (8, 1),
                    (6, 1),
                    (6, 2),
                    (6, 2),
                    (6, 3),
                    (6, 2),
                    (6, 3),
                ],
                &[
                    (0, 1, Single),
                    (0, 2, Single),
                    (2, 3, Single),
                    (3, 4, Single),
                    (4, 5, Single),
                    (2, 6, Single),
                    (6, 7, Single),
                ],
            ),
            "2-ethylpentan-1-ol",
        ),
        (
            graph(
                &[
                    (6, 0),
                    (8, 0),
                    (8, 1),
                    (6, 2),
                    (6, 2),
                    (6, 1),
                    (6, 2),
                    (6, 1),
                    (6, 3),
                    (6, 3),
                    (6, 2),
                    (6, 2),
                    (6, 3),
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
                    (7, 9, Single),
                    (5, 10, Single),
                    (10, 11, Single),
                    (11, 12, Single),
                ],
            ),
            "6-methyl-4-propylheptanoic acid",
        ),
    ]
}
#[test]
fn mapped_functional_parent_paths_and_public_names_preserve_independent_targets() {
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    for (g, name) in cases() {
        let plan = english::plan::plan_organic_graph(&g)
            .unwrap()
            .unwrap()
            .structure
            .unwrap();
        assert_eq!(plan.render().unwrap().name, name);
        assert_eq!(structure_to_name(&g, &options).unwrap().name, name);
        assert_eq!(
            EnglishIupac2013GraphV2Engine
                .name_graph_v2(&ChemicalGraphV2::from_v1(&g), &options)
                .unwrap()
                .name,
            name
        );
    }
}
#[test]
fn inverse_functional_carbon_branches_construct_the_full_literal_graph() {
    for (g, name) in cases() {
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
fn inferior_written_mother_keeps_the_graph_without_preferred_qualification() {
    for (index, name) in [
        (3, "2-propylbutan-1-ol"),
        (4, "4-(2-methylpropyl)heptanoic acid"),
    ] {
        let (target, _) = cases().remove(index);
        let input = NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: None,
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
#[test]
fn branch_mother_composes_with_a_separately_mapped_n_ethyl_child() {
    let (mut g, _) = cases().remove(0);
    g.atoms[2].implicit_hydrogens = 1;
    for (id, h) in [("ethyl0", 2), ("ethyl1", 3)] {
        g.atoms.push(AtomV1 {
            id: id.into(),
            atomic_number: 6,
            implicit_hydrogens: h,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
        });
        g.components[0].atoms.push(id.into());
    }
    for (i, a, b) in [(0, "a2", "ethyl0"), (1, "ethyl0", "ethyl1")] {
        g.bonds.push(BondV1 {
            id: format!("ethylbond{i}"),
            atoms: [a.into(), b.into()],
            kind: BondKind::Single,
            dative_direction: None,
        });
    }
    let name = "N-ethyl-2-hydroxy-2-methylpropanamide";
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    assert!(
        english::amide_plan::plan_substituted_amide(&g)
            .unwrap()
            .is_some()
    );
    assert_eq!(structure_to_name(&g, &options).unwrap().name, name);
    assert!(
        name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred)
        })
        .unwrap()
        .graph
        .is_isomorphic_to(&g)
        .unwrap()
    );
}
#[test]
fn prefix_count_survivors_and_all_parent_atoms_are_preserved() {
    let (g, name) = cases().remove(4);
    let plan = english::plan::plan_organic_graph(&g)
        .unwrap()
        .unwrap()
        .structure
        .unwrap();
    assert_eq!(plan.numbering().len(), 7);
    let result = plan.render().unwrap();
    assert_eq!(result.name, name);
    rules::validate_decision_trace(&result.decisions).unwrap();
    assert!(
        result
            .decisions
            .iter()
            .any(|d| d.source_section == "P-45.2.1"
                && d.summary.contains("before")
                && !d.summary.contains("0 survivors"))
    );
    assert_eq!(plan.substituents().len(), 2);
    assert!(
        plan.parent_selection_steps()
            .iter()
            .any(|s| s.rule_id == "en.iupac2013.p45.2.1" && s.survivors_after < s.survivors_before)
    );
}

#[test]
fn known_common_amino_parent_competition_cannot_be_silently_marked_pin() {
    use BondKind::*;
    let target = graph(
        &[
            (6, 0),
            (8, 0),
            (8, 1),
            (6, 1),
            (7, 2),
            (6, 1),
            (6, 3),
            (6, 3),
        ],
        &[
            (0, 1, Double),
            (0, 2, Single),
            (0, 3, Single),
            (3, 4, Single),
            (3, 5, Single),
            (5, 6, Single),
            (5, 7, Single),
        ],
    );
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    let result = structure_to_name(&target, &options);
    assert!(
        matches!(&result, Err(NamingFailure::Unresolved { .. })),
        "unproved common retained-parent choice: {:?}",
        result.as_ref().map(|n| &n.name)
    );
    let name = "2-amino-3-methylbutanoic acid";
    let general = structure_to_name(
        &target,
        &NamingOptions {
            kind: NameKind::Systematic,
            ..options
        },
    )
    .unwrap();
    assert_eq!(general.name, name);
    assert_eq!(general.kind, NameKind::Systematic);
    assert!(!matches!(
        general.iupac_designation(),
        Some(
            english::general::NameDesignation::Preferred
                | english::general::NameDesignation::RetainedPreferred
        )
    ));
    assert!(
        name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic)
        })
        .unwrap()
        .graph
        .is_isomorphic_to(&target)
        .unwrap()
    );
}

#[test]
fn two_principal_suffix_sites_keep_branch_and_multiple_bond_roles() {
    use BondKind::*;
    let targets = [
        (
            graph(
                &[(6, 0), (7, 0), (6, 1), (6, 3), (6, 0), (7, 0)],
                &[
                    (0, 1, Triple),
                    (0, 2, Single),
                    (2, 3, Single),
                    (2, 4, Single),
                    (4, 5, Triple),
                ],
            ),
            "methylpropanedinitrile",
        ),
        (
            graph(
                &[
                    (6, 2),
                    (7, 2),
                    (6, 1),
                    (6, 0),
                    (6, 3),
                    (6, 2),
                    (6, 2),
                    (7, 2),
                ],
                &[
                    (0, 1, Single),
                    (0, 2, Single),
                    (2, 3, Double),
                    (3, 4, Single),
                    (3, 5, Single),
                    (5, 6, Single),
                    (6, 7, Single),
                ],
            ),
            "3-methylpent-2-ene-1,5-diamine",
        ),
    ];
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    for (target, name) in targets {
        assert_eq!(structure_to_name(&target, &options).unwrap().name, name);
        assert_eq!(
            EnglishIupac2013GraphV2Engine
                .name_graph_v2(&ChemicalGraphV2::from_v1(&target), &options)
                .unwrap()
                .name,
            name
        );
        assert!(
            name_to_structure(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred)
            })
            .unwrap()
            .graph
            .is_isomorphic_to(&target)
            .unwrap()
        );
    }
}

#[test]
fn complete_parent_and_child_ownership_survives_arbitrary_id_storage_permutations() {
    use chemistry::FunctionalOccurrence;
    use english::plan::{GroupRole, SubstituentAttachment, SubstituentStructure};
    fn child_atoms(child: &SubstituentAttachment, out: &mut Vec<String>) {
        match &child.structure {
            SubstituentStructure::Hydrocarbyl {
                atoms, branches, ..
            } => {
                out.extend(atoms.clone());
                for b in branches {
                    child_atoms(b, out);
                }
            }
            SubstituentStructure::Hydroxy { oxygen } => out.push(oxygen.clone()),
            SubstituentStructure::Halogen { atom, .. } => out.push(atom.clone()),
            _ => panic!("unexpected class in independently written targets"),
        }
    }
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    for (original, name) in cases() {
        let plan = english::plan::plan_organic_graph(&original)
            .unwrap()
            .unwrap()
            .structure
            .unwrap();
        let mut owned = plan
            .numbering()
            .iter()
            .map(|a| a.atom.clone())
            .collect::<Vec<_>>();
        for child in plan.substituents() {
            child_atoms(child, &mut owned);
        }
        for group in plan.groups() {
            match (&group.role, &group.occurrence) {
                (GroupRole::PrincipalAcid, FunctionalOccurrence::Carboxyl { oxo, hydroxy, .. }) => {
                    owned.extend([oxo.clone(), hydroxy.clone()])
                }
                (
                    GroupRole::PrincipalAmide,
                    FunctionalOccurrence::PrimaryCarboxamide {
                        oxygen, nitrogen, ..
                    },
                ) => owned.extend([oxygen.clone(), nitrogen.clone()]),
                (GroupRole::PrincipalNitrile, FunctionalOccurrence::Nitrile { nitrogen, .. }) => {
                    owned.push(nitrogen.clone())
                }
                (GroupRole::PrincipalAlcohol, FunctionalOccurrence::Hydroxy { oxygen, .. }) => {
                    owned.push(oxygen.clone())
                }
                _ => (),
            }
        }
        let set = owned
            .iter()
            .cloned()
            .collect::<std::collections::BTreeSet<_>>();
        assert_eq!(owned.len(), set.len());
        assert_eq!(set, original.atoms.iter().map(|a| a.id.clone()).collect());
        for seed in 1..=16 {
            let mut g = original.clone();
            let ids = g
                .atoms
                .iter()
                .enumerate()
                .map(|(i, a)| (a.id.clone(), format!("x{}", seed * 997 + i * 17)))
                .collect::<std::collections::HashMap<_, _>>();
            for a in &mut g.atoms {
                a.id = ids[&a.id].clone();
            }
            for b in &mut g.bonds {
                b.atoms = [ids[&b.atoms[1]].clone(), ids[&b.atoms[0]].clone()];
            }
            for c in &mut g.components {
                for id in &mut c.atoms {
                    *id = ids[id].clone();
                }
                c.atoms.reverse();
            }
            let mut state = seed as u64;
            for i in (1..g.atoms.len()).rev() {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                g.atoms.swap(i, (state as usize) % (i + 1));
            }
            g.bonds.rotate_left(seed % original.bonds.len());
            assert!(g.is_isomorphic_to(&original).unwrap());
            assert_eq!(structure_to_name(&g, &options).unwrap().name, name);
        }
    }
}

#[test]
fn explicit_sole_position_in_dinitrile_is_general_not_preferred() {
    use BondKind::*;
    let target = graph(
        &[(6, 0), (7, 0), (6, 1), (6, 3), (6, 0), (7, 0)],
        &[
            (0, 1, Triple),
            (0, 2, Single),
            (2, 3, Single),
            (2, 4, Single),
            (4, 5, Triple),
        ],
    );
    let input = NameInput {
        name: "2-methylpropanedinitrile".into(),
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
