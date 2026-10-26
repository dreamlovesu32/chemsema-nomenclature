//! P41/P64/P66: complete independently specified carbonyl combination targets.
use chemsema_nomenclature::{graph::*, *};
fn target(rows: &[(u8, u8)], edges: &[(usize, usize, BondKind)]) -> ChemicalGraphV1 {
    let atoms = rows
        .iter()
        .enumerate()
        .map(|(i, &(z, h))| AtomV1 {
            id: format!("literal{i}"),
            atomic_number: z,
            implicit_hydrogens: h,
            formal_charge: 0,
            isotope: None,
            radical: RadicalState::None,
        })
        .collect::<Vec<_>>();
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "whole".into(),
            atoms: atoms.iter().map(|a| a.id.clone()).collect(),
            count: 1,
        }],
        bonds: edges
            .iter()
            .enumerate()
            .map(|(i, &(a, b, k))| BondV1 {
                id: format!("edge{i}"),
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
    use BondKind::*;
    vec![
        (
            target(
                &[(6, 3), (6, 1), (8, 1), (6, 0), (8, 0), (6, 3)],
                &[
                    (0, 1, Single),
                    (1, 2, Single),
                    (1, 3, Single),
                    (3, 4, Double),
                    (3, 5, Single),
                ],
            ),
            "3-hydroxybutan-2-one",
        ),
        (
            target(
                &[(6, 3), (6, 0), (8, 0), (6, 0), (17, 0), (6, 3), (6, 3)],
                &[
                    (0, 1, Single),
                    (1, 2, Double),
                    (1, 3, Single),
                    (3, 4, Single),
                    (3, 5, Single),
                    (3, 6, Single),
                ],
            ),
            "3-chloro-3-methylbutan-2-one",
        ),
        (
            target(
                &[(6, 3), (6, 0), (8, 0), (6, 2), (6, 0), (8, 0), (6, 3)],
                &[
                    (0, 1, Single),
                    (1, 2, Double),
                    (1, 3, Single),
                    (3, 4, Single),
                    (4, 5, Double),
                    (4, 6, Single),
                ],
            ),
            "pentane-2,4-dione",
        ),
        (
            target(
                &[
                    (6, 3),
                    (6, 0),
                    (8, 0),
                    (6, 0),
                    (8, 0),
                    (6, 0),
                    (8, 0),
                    (6, 3),
                ],
                &[
                    (0, 1, Single),
                    (1, 2, Double),
                    (1, 3, Single),
                    (3, 4, Double),
                    (3, 5, Single),
                    (5, 6, Double),
                    (5, 7, Single),
                ],
            ),
            "pentane-2,3,4-trione",
        ),
        (
            target(
                &[(6, 3), (6, 0), (8, 0), (6, 1), (6, 1), (6, 3)],
                &[
                    (0, 1, Single),
                    (1, 2, Double),
                    (1, 3, Single),
                    (3, 4, Double),
                    (4, 5, Single),
                ],
            ),
            "pent-3-en-2-one",
        ),
        (
            target(
                &[(6, 1), (8, 0), (6, 0), (8, 0), (6, 1), (8, 1), (6, 3)],
                &[
                    (0, 1, Double),
                    (0, 2, Single),
                    (2, 3, Double),
                    (2, 4, Single),
                    (4, 5, Single),
                    (4, 6, Single),
                ],
            ),
            "3-hydroxy-2-oxobutanal",
        ),
        (
            target(
                &[
                    (6, 1),
                    (8, 0),
                    (6, 2),
                    (6, 0),
                    (8, 0),
                    (6, 2),
                    (6, 1),
                    (8, 0),
                ],
                &[
                    (0, 1, Double),
                    (0, 2, Single),
                    (2, 3, Single),
                    (3, 4, Double),
                    (3, 5, Single),
                    (5, 6, Single),
                    (6, 7, Double),
                ],
            ),
            "3-oxopentanedial",
        ),
        (
            target(
                &[(6, 1), (8, 0), (6, 0), (17, 0), (6, 3), (6, 3)],
                &[
                    (0, 1, Double),
                    (0, 2, Single),
                    (2, 3, Single),
                    (2, 4, Single),
                    (2, 5, Single),
                ],
            ),
            "2-chloro-2-methylpropanal",
        ),
        (
            target(
                &[(6, 1), (8, 0), (6, 1), (6, 1), (6, 2), (8, 1)],
                &[
                    (0, 1, Double),
                    (0, 2, Single),
                    (2, 3, Double),
                    (3, 4, Single),
                    (4, 5, Single),
                ],
            ),
            "4-hydroxybut-2-enal",
        ),
    ]
}
#[test]
fn principal_carbonyls_and_every_lower_role_share_the_actual_public_plan() {
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    let mut missing = Vec::new();
    for (g, name) in cases() {
        let plan = english::plan::plan_organic_graph(&g).unwrap();
        if plan.is_none() {
            missing.push(name);
            continue;
        }
        let plan = plan.unwrap().structure.unwrap();
        assert_eq!(plan.graph(), &g);
        assert_eq!(plan.render().unwrap().name, name);
        if name == "3-hydroxy-2-oxobutanal" || name == "3-oxopentanedial" {
            assert!(
                plan.render()
                    .unwrap()
                    .decisions
                    .iter()
                    .any(|d| d.source_section == "P-64.5.1")
            );
        }
        assert_eq!(structure_to_name(&g, &options).unwrap().name, name);
        rules::validate_decision_trace(&plan.render().unwrap().decisions).unwrap();
        assert_eq!(
            EnglishIupac2013GraphV2Engine
                .name_graph_v2(&ChemicalGraphV2::from_v1(&g), &options)
                .unwrap()
                .name,
            name
        );
    }
    assert!(
        missing.is_empty(),
        "actual shared plans missing: {missing:?}"
    );
}
#[test]
fn direct_carbonyl_ast_uses_independent_targets_before_optional_name_analysis() {
    let mut missing = Vec::new();
    for (g, name) in cases() {
        let parsed = english::organic_parser::parse_organic_name(name).unwrap();
        if parsed.is_none() {
            missing.push(name);
            continue;
        }
        assert!(parsed.unwrap().graph.is_isomorphic_to(&g).unwrap());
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
    assert!(missing.is_empty(), "direct source AST missing: {missing:?}");
}

#[test]
fn arbitrary_storage_ids_and_bond_directions_do_not_choose_carbonyl_locants() {
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    for (original, name) in cases() {
        for seed in 1..=12u64 {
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
                .map(|(i, a)| (a.id.clone(), format!("s{seed}_{i}")))
                .collect::<std::collections::HashMap<_, _>>();
            for a in &mut g.atoms {
                a.id = ids[&a.id].clone();
            }
            for (i, b) in g.bonds.iter_mut().enumerate() {
                b.id = format!("bond{seed}_{i}");
                for a in &mut b.atoms {
                    *a = ids[a].clone();
                }
                b.atoms.reverse();
            }
            g.bonds.reverse();
            for c in &mut g.components {
                for a in &mut c.atoms {
                    *a = ids[a].clone();
                }
                c.atoms.reverse();
            }
            assert!(g.is_isomorphic_to(&original).unwrap());
            assert_eq!(
                structure_to_name(&g, &options).unwrap().name,
                name,
                "seed {seed}"
            );
        }
    }
}
#[test]
fn retained_carbonyl_names_and_general_alternatives_keep_distinct_properties() {
    use BondKind::*;
    use english::general::NameDesignation as D;
    let opts = NameAnalysisOptions {
        context: NameInterpretationContext::Molecular,
        output_request: Some(NameKind::Preferred),
    };
    for (g, preferred, general) in [
        (
            target(&[(6, 2), (8, 0)], &[(0, 1, Double)]),
            "formaldehyde",
            "methanal",
        ),
        (
            target(&[(6, 3), (6, 1), (8, 0)], &[(0, 1, Single), (1, 2, Double)]),
            "acetaldehyde",
            "ethanal",
        ),
        (
            target(
                &[(6, 3), (6, 0), (8, 0), (6, 3)],
                &[(0, 1, Single), (1, 2, Double), (1, 3, Single)],
            ),
            "propan-2-one",
            "acetone",
        ),
    ] {
        let selected = structure_to_name(
            &g,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap();
        assert_eq!(selected.name, preferred);
        assert_eq!(
            english::name_oxygen_compound(&g).unwrap().kind,
            if preferred == "propan-2-one" {
                NameKind::Preferred
            } else {
                NameKind::Retained
            }
        );
        assert_eq!(
            selected.iupac_designation(),
            Some(if preferred == "propan-2-one" {
                D::Preferred
            } else {
                D::RetainedPreferred
            })
        );
        let input = NameInput {
            name: general.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        };
        let a = analyze_name(&input, &opts).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
        assert!(a.input_requirement.is_ok());
        assert_eq!(
            a.supplied.designation,
            Some(if general == "acetone" {
                D::RetainedGeneral
            } else {
                D::GeneralSystematic
            })
        );
        assert_eq!(a.requested_output.unwrap().unwrap().name, preferred);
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
fn inferior_numbering_is_analysis_information_and_invalid_valence_is_not_a_graph() {
    let g = target(
        &[(6, 3), (6, 0), (8, 0), (6, 2), (6, 2), (6, 3)],
        &[
            (0, 1, BondKind::Single),
            (1, 2, BondKind::Double),
            (1, 3, BondKind::Single),
            (3, 4, BondKind::Single),
            (4, 5, BondKind::Single),
        ],
    );
    let p = english::organic_parser::parse_organic_name("pentan-4-one")
        .unwrap()
        .unwrap();
    assert!(p.graph.is_isomorphic_to(&g).unwrap());
    assert!(p.ast.unqualified_syntax);
    let a = analyze_name(
        &NameInput {
            name: "pentan-4-one".into(),
            language: NamingLanguage::English,
            kind: None,
        },
        &NameAnalysisOptions {
            context: NameInterpretationContext::Molecular,
            output_request: Some(NameKind::Preferred),
        },
    )
    .unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
    assert_eq!(a.supplied.designation, None);
    assert_eq!(a.requested_output.unwrap().unwrap().name, "pentan-2-one");
    for bad in [
        "butan-1-one",
        "but-1-en-2-one",
        "pentane-2,2-dione",
        "pentane-2-trione",
        "2,2,2-trichloropropanal",
        "1-chloroethanal",
        "1-hydroxyethanal",
    ] {
        assert!(
            english::organic_parser::parse_organic_name(bad).is_err(),
            "{bad}"
        );
    }
}
#[test]
fn shared_seniority_keeps_amine_below_carbonyl_and_acid_above_it() {
    use BondKind::*;
    for (g, name, role) in [
        (
            target(
                &[(6, 1), (8, 0), (6, 1), (7, 2), (6, 3)],
                &[
                    (0, 1, Double),
                    (0, 2, Single),
                    (2, 3, Single),
                    (2, 4, Single),
                ],
            ),
            "2-aminopropanal",
            english::plan::GroupRole::PrincipalAldehyde,
        ),
        (
            target(
                &[(6, 3), (6, 0), (8, 0), (6, 0), (8, 0), (8, 1)],
                &[
                    (0, 1, Single),
                    (1, 2, Double),
                    (1, 3, Single),
                    (3, 4, Double),
                    (3, 5, Single),
                ],
            ),
            "2-oxopropanoic acid",
            english::plan::GroupRole::PrincipalAcid,
        ),
    ] {
        let p = english::plan::plan_organic_graph(&g)
            .unwrap()
            .unwrap()
            .structure
            .unwrap();
        assert!(p.groups().iter().any(|g| g.role == role));
        assert_eq!(p.render().unwrap().name, name);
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
            name
        );
    }
}

#[test]
fn heterone_and_external_ring_carbonyls_retain_their_own_inverse_domain() {
    for name in [
        "piperidin-2-one",
        "1,3-dioxan-2-one",
        "1-silylethan-1-one",
        "ethenone",
    ] {
        assert!(
            english::organic_parser::parse_organic_name(name)
                .unwrap()
                .is_none(),
            "{name}"
        );
    }
    let ketene = target(
        &[(6, 2), (6, 0), (8, 0)],
        &[(0, 1, BondKind::Double), (1, 2, BondKind::Double)],
    );
    assert!(
        english::plan::plan_organic_graph(&ketene)
            .unwrap()
            .is_none()
    );
}

#[test]
fn actual_phenyl_child_makes_a_chain_endpoint_a_classical_ketone() {
    let expected=smiles::parse_smiles("CCC(=O)c1ccccc1").unwrap();
    let parsed=english::organic_parser::parse_organic_name("1-phenylpropan-1-one").unwrap().unwrap();
    assert!(parsed.graph.is_isomorphic_to(&expected).unwrap());
    let result=structure_to_name(&expected,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap();
    assert_eq!(result.name,"1-phenylpropan-1-one");
    assert!(name_to_structure(&NameInput{name:result.name,language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap().graph.is_isomorphic_to(&expected).unwrap());
}
