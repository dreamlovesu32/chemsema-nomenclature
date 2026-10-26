//! P64.2.1.2/P14: retained source words and actual source locants.
use chemsema_nomenclature::{graph::*, *};
fn graph(rows: &[(u8, u8)], edges: &[(usize, usize, BondKind)]) -> ChemicalGraphV1 {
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
            .map(|(i, &(a, b, kind))| BondV1 {
                id: format!("e{i}"),
                atoms: [atoms[a].id.clone(), atoms[b].id.clone()],
                kind,
                dative_direction: None,
            })
            .collect(),
        atoms,
        stereo: vec![],
        assumptions: vec![],
    }
}
fn cases() -> Vec<(&'static str, &'static str, ChemicalGraphV1)> {
    use BondKind::*;
    vec![
        (
            "chloroacetone",
            "1-chloropropan-2-one",
            graph(
                &[(6, 2), (17, 0), (6, 0), (8, 0), (6, 3)],
                &[
                    (0, 1, Single),
                    (0, 2, Single),
                    (2, 3, Double),
                    (2, 4, Single),
                ],
            ),
        ),
        (
            "1-chloroacetone",
            "1-chloropropan-2-one",
            graph(
                &[(6, 2), (17, 0), (6, 0), (8, 0), (6, 3)],
                &[
                    (0, 1, Single),
                    (0, 2, Single),
                    (2, 3, Double),
                    (2, 4, Single),
                ],
            ),
        ),
        (
            "1,3-dichloroacetone",
            "1,3-dichloropropan-2-one",
            graph(
                &[(6, 2), (17, 0), (6, 0), (8, 0), (6, 2), (17, 0)],
                &[
                    (0, 1, Single),
                    (0, 2, Single),
                    (2, 3, Double),
                    (2, 4, Single),
                    (4, 5, Single),
                ],
            ),
        ),
        (
            "1,1-dichloroacetone",
            "1,1-dichloropropan-2-one",
            graph(
                &[(6, 1), (17, 0), (17, 0), (6, 0), (8, 0), (6, 3)],
                &[
                    (0, 1, Single),
                    (0, 2, Single),
                    (0, 3, Single),
                    (3, 4, Double),
                    (3, 5, Single),
                ],
            ),
        ),
        (
            "hydroxyacetone",
            "1-hydroxypropan-2-one",
            graph(
                &[(6, 2), (8, 1), (6, 0), (8, 0), (6, 3)],
                &[
                    (0, 1, Single),
                    (0, 2, Single),
                    (2, 3, Double),
                    (2, 4, Single),
                ],
            ),
        ),
        (
            "1-methylacetone",
            "butan-2-one",
            graph(
                &[(6, 3), (6, 2), (6, 0), (8, 0), (6, 3)],
                &[
                    (0, 1, Single),
                    (1, 2, Single),
                    (2, 3, Double),
                    (2, 4, Single),
                ],
            ),
        ),
        (
            "methylacetone",
            "butan-2-one",
            graph(
                &[(6, 3), (6, 2), (6, 0), (8, 0), (6, 3)],
                &[
                    (0, 1, Single),
                    (1, 2, Single),
                    (2, 3, Double),
                    (2, 4, Single),
                ],
            ),
        ),
    ]
}
#[test]
fn retained_general_parent_substitution_constructs_independent_targets_and_keeps_its_source_identity()
 {
    let mut missing = Vec::new();
    for (source, pin, g) in cases() {
        let p = english::organic_parser::parse_organic_name(source).unwrap();
        let Some(p) = p else {
            missing.push(source);
            continue;
        };
        assert!(p.graph.is_isomorphic_to(&g).unwrap(), "{source}");
        let input = NameInput {
            name: source.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Retained),
        };
        let a = analyze_name(
            &input,
            &NameAnalysisOptions {
                context: NameInterpretationContext::Molecular,
                output_request: Some(NameKind::Preferred),
            },
        )
        .unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
        assert!(a.input_requirement.is_ok(), "{source}");
        assert!(
            a.parsed
                .decisions
                .iter()
                .any(|d| d.source_section == "P-64.2.1")
        );
        assert_eq!(
            a.supplied.designation,
            Some(english::general::NameDesignation::RetainedGeneral),
            "{source}"
        );
        assert_eq!(a.requested_output.unwrap().unwrap().name, pin);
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
        assert!(
            name_to_structure(&NameInput {
                kind: Some(NameKind::Preferred),
                ..input
            })
            .is_err()
        );
    }
    assert!(
        missing.is_empty(),
        "missing retained source grammar: {missing:?}"
    );
}
#[test]
fn structural_locant_set_does_not_qualify_descending_suffix_citation() {
    let p = english::organic_parser::parse_organic_name("pentane-4,2-dione")
        .unwrap()
        .unwrap();
    let g = graph(
        &[(6, 3), (6, 0), (8, 0), (6, 2), (6, 0), (8, 0), (6, 3)],
        &[
            (0, 1, BondKind::Single),
            (1, 2, BondKind::Double),
            (1, 3, BondKind::Single),
            (3, 4, BondKind::Single),
            (4, 5, BondKind::Double),
            (4, 6, BondKind::Single),
        ],
    );
    assert!(p.graph.is_isomorphic_to(&g).unwrap());
    assert!(p.ast.unqualified_syntax);
    assert_eq!(
        english::general::qualified_public_name_designation(
            "pentane-4,2-dione",
            NameKind::Preferred
        ),
        None
    );
}

#[test]
fn unlocanted_multiple_modifiers_report_actual_structural_ambiguity() {
    let targets = cases();
    let same_end = &targets[3].2;
    let opposite_ends = &targets[2].2;
    assert!(!same_end.is_isomorphic_to(opposite_ends).unwrap());
    for name in ["dichloroacetone", "bromochloroacetone"] {
        assert!(
            matches!(
                english::organic_parser::parse_organic_name(name),
                Err(NamingFailure::Ambiguous { .. })
            ),
            "{name}"
        );
        assert!(
            matches!(
                name_to_structure(&NameInput {
                    name: name.into(),
                    language: NamingLanguage::English,
                    kind: None
                }),
                Err(NamingFailure::Ambiguous { .. })
            ),
            "{name}"
        );
    }
}
#[test]
fn a_retained_word_does_not_qualify_a_senior_nitrile_as_a_ketone() {
    use BondKind::*;
    let g = graph(
        &[(7, 0), (6, 0), (6, 2), (6, 0), (8, 0), (6, 3)],
        &[
            (0, 1, Triple),
            (1, 2, Single),
            (2, 3, Single),
            (3, 4, Double),
            (3, 5, Single),
        ],
    );
    let name = "1-cyanoacetone";
    let a = analyze_name(
        &NameInput {
            name: name.into(),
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
    assert_eq!(
        a.requested_output.unwrap().unwrap().name,
        "3-oxobutanenitrile"
    );
    assert!(
        name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic)
        })
        .is_err()
    );
}

#[test]
fn retained_general_does_not_override_wrong_prefix_citation_or_numbering() {
    for (name, case_index) in [("3,1-dichloroacetone", 2), ("3-chloroacetone", 0)] {
        let target = &cases()[case_index].2;
        let a = analyze_name(
            &NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: None,
            },
            &NameAnalysisOptions::default(),
        )
        .unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(target).unwrap());
        assert_eq!(a.supplied.designation, None);
        for kind in [NameKind::Retained, NameKind::Systematic] {
            assert!(
                name_to_structure(&NameInput {
                    name: name.into(),
                    language: NamingLanguage::English,
                    kind: Some(kind)
                })
                .is_err()
            );
        }
    }
}
#[test]
fn retained_source_alternatives_select_the_same_pin_from_reordered_independent_graphs() {
    for (_, pin, g) in cases() {
        let mut changed = g.clone();
        changed.atoms.rotate_left(2);
        changed.bonds.reverse();
        for b in &mut changed.bonds {
            b.atoms.reverse();
        }
        for c in &mut changed.components {
            c.atoms.reverse();
        }
        assert!(changed.is_isomorphic_to(&g).unwrap());
        assert_eq!(
            structure_to_name(
                &changed,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred
                }
            )
            .unwrap()
            .name,
            pin
        );
    }
}

#[test]
fn integer_suffix_grammar_does_not_claim_a_composite_heterocycle_locant() {
 // P-12.4/P-14.3: the carbon integer-site grammar is not applicable;
 // the existing composite indicated-H family must retain its own admission.
 assert!(chemsema_nomenclature::english::organic_parser::parse_organic_name("isoquinolin-1(2H)-one").unwrap().is_none());
}
