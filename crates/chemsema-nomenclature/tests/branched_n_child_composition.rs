//! P-46/P-66: handwritten complete targets, independent of the name parser.
use chemsema_nomenclature::{graph::*, *};
fn target(rows: &[(u8, u8)], edges: &[(usize, usize, BondKind)]) -> ChemicalGraphV1 {
    let mut atoms = vec![(6, 0), (8, 0), (7, 1), (6, 3)];
    atoms.extend_from_slice(rows);
    let mut bonds = vec![
        (0, 1, BondKind::Double),
        (0, 2, BondKind::Single),
        (0, 3, BondKind::Single),
        (2, 4, BondKind::Single),
    ];
    bonds.extend(edges.iter().map(|(a, b, k)| (a + 4, b + 4, *k)));
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "m".into(),
            atoms: (0..atoms.len()).map(|i| format!("a{i}")).collect(),
            count: 1,
        }],
        atoms: atoms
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
            .collect(),
        bonds: bonds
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
            target(
                &[(6, 2), (6, 1), (6, 3), (6, 3)],
                &[(0, 1, Single), (1, 2, Single), (1, 3, Single)],
            ),
            "N-(2-methylpropyl)acetamide",
        ),
        (
            target(
                &[(6, 2), (6, 0), (6, 3), (6, 3), (6, 3)],
                &[
                    (0, 1, Single),
                    (1, 2, Single),
                    (1, 3, Single),
                    (1, 4, Single),
                ],
            ),
            "N-(2,2-dimethylpropyl)acetamide",
        ),
        (
            target(
                &[(6, 2), (6, 1), (6, 3), (6, 2), (8, 1)],
                &[
                    (0, 1, Single),
                    (1, 2, Single),
                    (1, 3, Single),
                    (3, 4, Single),
                ],
            ),
            "N-(3-hydroxy-2-methylpropyl)acetamide",
        ),
        (
            target(
                &[(6, 2), (6, 0), (6, 3), (6, 2)],
                &[(0, 1, Single), (1, 2, Single), (1, 3, Double)],
            ),
            "N-(2-methylprop-2-en-1-yl)acetamide",
        ),
        (
            target(
                &[
                    (6, 2),
                    (6, 1),
                    (6, 2),
                    (6, 2),
                    (6, 2),
                    (6, 3),
                    (6, 2),
                    (6, 1),
                    (6, 3),
                    (6, 3),
                ],
                &[
                    (0, 1, Single),
                    (1, 2, Single),
                    (2, 3, Single),
                    (3, 4, Single),
                    (4, 5, Single),
                    (1, 6, Single),
                    (6, 7, Single),
                    (7, 8, Single),
                    (7, 9, Single),
                ],
            ),
            "N-[2-(2-methylpropyl)hexyl]acetamide",
        ),
    ]
}
#[test]
fn branched_children_use_mapped_plan_and_public_graph_paths() {
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    for (g, name) in cases() {
        assert!(
            english::amide_plan::plan_substituted_amide(&g)
                .unwrap()
                .is_some(),
            "missing plan: {name}"
        );
        assert_eq!(structure_to_name(&g, &options).unwrap().name, name);
        assert_eq!(
            EnglishIupac2013GraphV2Engine
                .name_graph_v2(&ChemicalGraphV2::from_v1(&g), &options)
                .unwrap()
                .name,
            name
        );
        let mut permuted = g.clone();
        permuted.atoms.rotate_left(3);
        permuted.bonds.reverse();
        assert_eq!(structure_to_name(&permuted, &options).unwrap().name, name);
    }
}
#[test]
fn inverse_carbon_branches_preserve_independent_complete_targets() {
    for (g, name) in cases() {
        let input = NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        };
        let parsed = name_to_structure(&input).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&g).unwrap(), "{name}");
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
fn shorter_written_principal_chain_keeps_structure_without_pin_qualification() {
    let (g, _) = cases().remove(0);
    let input = NameInput {
        name: "N-(2,2-dimethylethyl)acetamide".into(),
        language: NamingLanguage::English,
        kind: None,
    };
    assert!(
        name_to_structure(&input)
            .unwrap()
            .graph
            .is_isomorphic_to(&g)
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
#[test]
fn retained_tert_butyl_priority_has_a_complete_real_structure() {
    use BondKind::*;
    let mut g = target(
        &[(6, 0), (6, 3), (6, 3), (6, 3)],
        &[(0, 1, Single), (0, 2, Single), (0, 3, Single)],
    );
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    assert_eq!(
        structure_to_name(&g, &options).unwrap().name,
        "N-tert-butylacetamide"
    );
    for (name, kind) in [
        ("N-tert-butylacetamide", NameKind::Preferred),
        ("N-(2-methylpropan-2-yl)acetamide", NameKind::Systematic),
    ] {
        let input = NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(kind),
        };
        assert!(
            name_to_structure(&input)
                .unwrap()
                .graph
                .is_isomorphic_to(&g)
                .unwrap()
        );
        if kind == NameKind::Systematic {
            assert!(
                name_to_structure(&NameInput {
                    kind: Some(NameKind::Preferred),
                    ..input
                })
                .is_err()
            );
        }
    }
    g.atoms.reverse();
    assert_eq!(
        structure_to_name(&g, &options).unwrap().name,
        "N-tert-butylacetamide"
    );
}
#[test]
fn arbitrary_ids_and_storage_preserve_complete_branched_residue_mapping() {
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    for (original, name) in cases() {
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
            assert_eq!(structure_to_name(&g, &options).unwrap().name, name);
            assert!(g.is_isomorphic_to(&original).unwrap());
        }
    }
}

#[test]
fn mapped_children_cover_every_target_atom_exactly_once_and_have_registered_trace() {
    use english::plan::{SubstituentAttachment, SubstituentStructure};
    fn collect(child: &SubstituentAttachment, ids: &mut Vec<String>) {
        match &child.structure {
            SubstituentStructure::Hydrocarbyl {
                atoms, branches, ..
            } => {
                ids.extend(atoms.clone());
                for b in branches {
                    collect(b, ids);
                }
            }
            SubstituentStructure::Hydroxy { oxygen } => ids.push(oxygen.clone()),
            _ => panic!("unexpected class in independently specified targets"),
        }
    }
    for (g, _) in cases() {
        let plan = english::amide_plan::plan_substituted_amide(&g)
            .unwrap()
            .unwrap();
        assert!(plan.graph().is_isomorphic_to(&g).unwrap());
        let mut ids = Vec::new();
        for child in plan.nitrogen_children() {
            assert_eq!(child.parent_atom, "a2");
            assert_eq!(child.attachment_atom, "a4");
            collect(child, &mut ids);
        }
        let set = ids
            .iter()
            .cloned()
            .collect::<std::collections::BTreeSet<_>>();
        assert_eq!(ids.len(), set.len());
        assert_eq!(set, (4..g.atoms.len()).map(|i| format!("a{i}")).collect());
        let result = plan.render().unwrap();
        rules::validate_decision_trace(&result.decisions).unwrap();
        assert!(
            result
                .decisions
                .iter()
                .any(|d| d.source_section == "P-46.1.2")
        );
    }
}

#[test]
fn rooted_grammar_preserves_existing_branched_primary_amide_parent() {
    // Independent O=C(NH2)-CH(CH3)2, assembled by literal atom/bond edits.
    let mut g = target(&[(6, 3), (6, 3)], &[]);
    g.atoms[2].implicit_hydrogens = 2;
    g.atoms[3].implicit_hydrogens = 1;
    g.bonds.retain(|b| b.id != "b3");
    for (i, n) in [4, 5].into_iter().enumerate() {
        g.bonds.push(BondV1 {
            id: format!("alpha{i}"),
            atoms: ["a3".into(), format!("a{n}")],
            kind: BondKind::Single,
            dative_direction: None,
        });
    }
    g.validate().unwrap();
    assert_eq!(
        structure_to_name(
            &g,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred
            }
        )
        .unwrap()
        .name,
        "2-methylpropanamide"
    );
}
