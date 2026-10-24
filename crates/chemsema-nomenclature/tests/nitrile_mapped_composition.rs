//! Targets are literal complete molecular graphs, never the parser under test.
use chemsema_nomenclature::{graph::*, *};
fn graph(rows: &[(u8, u8)], edges: &[(usize, usize, BondKind)]) -> ChemicalGraphV1 {
    let atoms = rows
        .iter()
        .enumerate()
        .map(|(i, (z, h))| AtomV1 {
            id: format!("t{i}"),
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
            id: "target".into(),
            atoms: atoms.iter().map(|a| a.id.clone()).collect(),
            count: 1,
        }],
        atoms,
        bonds: edges
            .iter()
            .enumerate()
            .map(|(i, (a, b, k))| BondV1 {
                id: format!("b{i}"),
                atoms: [format!("t{a}"), format!("t{b}")],
                kind: *k,
                dative_direction: None,
            })
            .collect(),
        stereo: vec![],
        assumptions: vec![],
    }
}
fn allyl_sulfanyl_nitrile() -> ChemicalGraphV1 {
    use BondKind::*;
    graph(
        &[(7, 0), (6, 0), (6, 2), (16, 0), (6, 2), (6, 1), (6, 2)],
        &[
            (0, 1, Triple),
            (1, 2, Single),
            (2, 3, Single),
            (3, 4, Single),
            (4, 5, Single),
            (5, 6, Double),
        ],
    )
}
fn check(target: &ChemicalGraphV1, name: &str) {
    let opts = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    let mut reordered = target.clone();
    reordered.atoms.rotate_left(2);
    reordered.bonds.reverse();
    for g in [target, &reordered] {
        let named = structure_to_name(g, &opts).unwrap();
        assert_eq!(named.name, name);
        let v2 = EnglishIupac2013GraphV2Engine
            .name_graph_v2(&ChemicalGraphV2::from_v1(g), &opts)
            .unwrap();
        assert_eq!(v2.name, name);
    }
    let input = NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    };
    let parsed = name_to_structure(&input).unwrap();
    assert!(parsed.graph.is_isomorphic_to(target).unwrap(), "{name}");
    let parsed = name_to_structure_v2(&input).unwrap();
    assert!(
        parsed
            .graph
            .is_isomorphic_to(&ChemicalGraphV2::from_v1(target))
            .unwrap()
    );
}
#[test]
fn actual_unsaturated_child_and_nitrile_compose_in_both_public_directions() {
    check(
        &allyl_sulfanyl_nitrile(),
        "[(prop-2-en-1-yl)sulfanyl]acetonitrile",
    );
}
#[test]
fn actual_chalcogen_element_is_part_of_the_structured_child() {
    use BondKind::*;
    for (z, word) in [(16, "sulfanyl"), (34, "selanyl"), (52, "tellanyl")] {
        let g = graph(
            &[(7, 0), (6, 0), (6, 2), (z, 0), (6, 3)],
            &[
                (0, 1, Triple),
                (1, 2, Single),
                (2, 3, Single),
                (3, 4, Single),
            ],
        );
        check(&g, &format!("(methyl{word})acetonitrile"));
    }
}
#[test]
fn one_chalcogen_node_composes_with_acid_and_alcohol_parents() {
    use BondKind::*;
    let acid = graph(
        &[(6, 0), (8, 0), (8, 1), (6, 2), (16, 0), (6, 3)],
        &[
            (0, 1, Double),
            (0, 2, Single),
            (0, 3, Single),
            (3, 4, Single),
            (4, 5, Single),
        ],
    );
    check(&acid, "(methylsulfanyl)acetic acid");
    let alcohol = graph(
        &[(8, 1), (6, 2), (6, 2), (16, 0), (6, 3)],
        &[
            (0, 1, Single),
            (1, 2, Single),
            (2, 3, Single),
            (3, 4, Single),
        ],
    );
    check(&alcohol, "2-(methylsulfanyl)ethan-1-ol");
}
#[test]
fn explicitly_locanted_general_input_does_not_become_a_pin() {
    let input = NameInput {
        name: "2-[(prop-2-en-1-yl)sulfanyl]acetonitrile".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    };
    let analysis = analyze_name(
        &input,
        &NameAnalysisOptions {
            context: NameInterpretationContext::Molecular,
            output_request: Some(NameKind::Preferred),
        },
    )
    .unwrap();
    assert!(
        analysis
            .parsed
            .graph
            .is_isomorphic_to(&allyl_sulfanyl_nitrile())
            .unwrap()
    );
    assert!(analysis.input_requirement.is_err());
    assert_eq!(
        analysis.requested_output.unwrap().unwrap().name,
        "[(prop-2-en-1-yl)sulfanyl]acetonitrile"
    );
}
#[test]
fn hydroxy_and_halo_are_subordinate_to_the_actual_nitrile() {
    use BondKind::*;
    let g = graph(
        &[(7, 0), (6, 0), (6, 1), (8, 1), (17, 0)],
        &[
            (0, 1, Triple),
            (1, 2, Single),
            (2, 3, Single),
            (2, 4, Single),
        ],
    );
    check(&g, "chlorohydroxyacetonitrile");
}
#[test]
fn senior_acid_and_alpha_oxo_class_are_not_replaced_by_a_nitrile_suffix() {
    use BondKind::*;
    let acid = graph(
        &[(7, 0), (6, 0), (6, 2), (6, 2), (6, 0), (8, 0), (8, 1)],
        &[
            (0, 1, Triple),
            (1, 2, Single),
            (2, 3, Single),
            (3, 4, Single),
            (4, 5, Double),
            (4, 6, Single),
        ],
    );
    let opts = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    assert_eq!(
        structure_to_name(&acid, &opts).unwrap().name,
        "3-cyanopropanoic acid"
    );
    let acyl = graph(
        &[(7, 0), (6, 0), (6, 0), (8, 0), (6, 3)],
        &[
            (0, 1, Triple),
            (1, 2, Single),
            (2, 3, Double),
            (2, 4, Single),
        ],
    );
    assert_eq!(
        structure_to_name(&acyl, &opts).unwrap().name,
        "acetyl cyanide"
    );
}

#[test]
fn repeated_children_preserve_outer_count_and_inner_unsaturation() {
    use BondKind::*;
    let simple = graph(
        &[(7, 0), (6, 0), (6, 1), (16, 0), (6, 3), (16, 0), (6, 3)],
        &[
            (0, 1, Triple),
            (1, 2, Single),
            (2, 3, Single),
            (3, 4, Single),
            (2, 5, Single),
            (5, 6, Single),
        ],
    );
    check(&simple, "bis(methylsulfanyl)acetonitrile");
    let nested = graph(
        &[
            (7, 0),
            (6, 0),
            (6, 1),
            (16, 0),
            (6, 2),
            (6, 1),
            (6, 2),
            (16, 0),
            (6, 2),
            (6, 1),
            (6, 2),
        ],
        &[
            (0, 1, Triple),
            (1, 2, Single),
            (2, 3, Single),
            (3, 4, Single),
            (4, 5, Single),
            (5, 6, Double),
            (2, 7, Single),
            (7, 8, Single),
            (8, 9, Single),
            (9, 10, Double),
        ],
    );
    check(&nested, "bis[(prop-2-en-1-yl)sulfanyl]acetonitrile");
}

#[test]
fn malformed_nested_prefixes_do_not_build_an_alternate_structure() {
    for name in [
        "[(prop-2-en-1-yl)sulfanyl)acetonitrile",
        "2-bis(methylsulfanyl)propanenitrile",
        "[(prop-2-en-9-yl)sulfanyl]acetonitrile",
    ] {
        let input = NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        };
        assert!(name_to_structure(&input).is_err(), "{name}");
    }
}

#[test]
fn configured_carbohydrate_name_cannot_be_a_stereo_free_graph() {
    // P-102.3.2/.3 and P-102.5.6.6.2.1. The old source row was missing
    // all configuration. Preserve the unsupported boundary until a real
    // configured carbohydrate AST exists, rather than blessing that target.
    let input = NameInput {
        name: "L-xylononitrile".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    };
    assert!(matches!(
        name_to_structure(&input),
        Err(NamingFailure::Unsupported { .. })
    ));
    assert!(matches!(
        name_to_structure_v2(&input),
        Err(NamingFailure::Unsupported { .. })
    ));
    use BondKind::*;
    let ordinary = graph(
        &[
            (7, 0),
            (6, 0),
            (6, 1),
            (8, 1),
            (6, 1),
            (8, 1),
            (6, 1),
            (8, 1),
            (6, 2),
            (8, 1),
        ],
        &[
            (0, 1, Triple),
            (1, 2, Single),
            (2, 3, Single),
            (2, 4, Single),
            (4, 5, Single),
            (4, 6, Single),
            (6, 7, Single),
            (6, 8, Single),
            (8, 9, Single),
        ],
    );
    let named = structure_to_name(
        &ordinary,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(named.name, "2,3,4,5-tetrahydroxypentanenitrile");
    assert_ne!(named.name, "L-xylononitrile");
}

#[test]
fn changing_the_actual_child_attachment_changes_the_prefix() {
    use BondKind::*;
    // Same elemental formula, different real C-S attachment topology.
    let end = graph(
        &[(7, 0), (6, 0), (6, 2), (16, 0), (6, 2), (6, 2), (6, 3)],
        &[
            (0, 1, Triple),
            (1, 2, Single),
            (2, 3, Single),
            (3, 4, Single),
            (4, 5, Single),
            (5, 6, Single),
        ],
    );
    let middle = graph(
        &[(7, 0), (6, 0), (6, 2), (16, 0), (6, 1), (6, 3), (6, 3)],
        &[
            (0, 1, Triple),
            (1, 2, Single),
            (2, 3, Single),
            (3, 4, Single),
            (4, 5, Single),
            (4, 6, Single),
        ],
    );
    check(&end, "(propylsulfanyl)acetonitrile");
    check(&middle, "[(propan-2-yl)sulfanyl]acetonitrile");
    assert!(!end.is_isomorphic_to(&middle).unwrap());
}

#[test]
fn external_cyano_carbon_is_not_lost_or_counted_in_the_senior_acid_parent() {
    use BondKind::*;
    let short = graph(
        &[(7, 0), (6, 0), (6, 2), (6, 0), (8, 0), (8, 1)],
        &[
            (0, 1, Triple),
            (1, 2, Single),
            (2, 3, Single),
            (3, 4, Double),
            (3, 5, Single),
        ],
    );
    let longer = graph(
        &[(7, 0), (6, 0), (6, 2), (6, 2), (6, 0), (8, 0), (8, 1)],
        &[
            (0, 1, Triple),
            (1, 2, Single),
            (2, 3, Single),
            (3, 4, Single),
            (4, 5, Double),
            (4, 6, Single),
        ],
    );
    check(&short, "cyanoacetic acid");
    check(&longer, "3-cyanopropanoic acid");
    assert!(!short.is_isomorphic_to(&longer).unwrap());
}

#[test]
fn retained_tert_butoxy_and_tert_butyl_child_keep_their_branched_graphs() {
    use BondKind::*;
    for (z, name) in [
        (8, "tert-butoxyacetonitrile"),
        (16, "(tert-butylsulfanyl)acetonitrile"),
    ] {
        let g = graph(
            &[
                (7, 0),
                (6, 0),
                (6, 2),
                (z, 0),
                (6, 0),
                (6, 3),
                (6, 3),
                (6, 3),
            ],
            &[
                (0, 1, Triple),
                (1, 2, Single),
                (2, 3, Single),
                (3, 4, Single),
                (4, 5, Single),
                (4, 6, Single),
                (4, 7, Single),
            ],
        );
        check(&g, name);
    }
}

#[test]
fn cyclic_child_does_not_enter_the_acyclic_residue_algorithm() {
    use BondKind::*;
    let g = graph(
        &[(7, 0), (6, 0), (6, 2), (16, 0), (6, 1), (6, 2), (6, 2)],
        &[
            (0, 1, Triple),
            (1, 2, Single),
            (2, 3, Single),
            (3, 4, Single),
            (4, 5, Single),
            (5, 6, Single),
            (6, 4, Single),
        ],
    );
    assert!(
        chemsema_nomenclature::english::plan::plan_organic_graph(&g)
            .unwrap()
            .is_none()
    );
}

#[test]
fn general_parent_cannot_qualify_a_child_with_a_higher_free_valence_locant() {
    use BondKind::*;
    let target = graph(
        &[(7, 0), (6, 0), (6, 2), (16, 0), (6, 2), (6, 2), (6, 3)],
        &[
            (0, 1, Triple),
            (1, 2, Single),
            (2, 3, Single),
            (3, 4, Single),
            (4, 5, Single),
            (5, 6, Single),
        ],
    );
    // P-29.2/P-29.3.2.2: propan-1-yl is a general method2 form of
    // propyl; propan-3-yl violates the lowest free-valence locant rule.
    for (word, allowed) in [("propan-1-yl", true), ("propan-3-yl", false)] {
        let input = NameInput {
            name: format!("2-[({word})sulfanyl]acetonitrile"),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        };
        let result = analyze_name(
            &input,
            &NameAnalysisOptions {
                context: NameInterpretationContext::Molecular,
                output_request: None,
            },
        )
        .unwrap();
        assert!(result.parsed.graph.is_isomorphic_to(&target).unwrap());
        assert_eq!(
            result.input_requirement.is_ok(),
            allowed,
            "{word}: {:?}",
            result.supplied
        );
    }
}

#[test]
fn child_chain_selection_is_not_overridden_by_general_mother_status() {
    use BondKind::*;
    // Rooted 2-methylbutyl: the source parent chain must have four atoms,
    // even though a shorter written propyl+ethyl construction is parseable.
    let target = graph(
        &[
            (7, 0),
            (6, 0),
            (6, 2),
            (16, 0),
            (6, 2),
            (6, 1),
            (6, 3),
            (6, 2),
            (6, 3),
        ],
        &[
            (0, 1, Triple),
            (1, 2, Single),
            (2, 3, Single),
            (3, 4, Single),
            (4, 5, Single),
            (5, 6, Single),
            (5, 7, Single),
            (7, 8, Single),
        ],
    );
    for (word, allowed) in [("2-methylbutan-1-yl", true), ("2-ethylpropan-1-yl", false)] {
        let input = NameInput {
            name: format!("2-[({word})sulfanyl]acetonitrile"),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        };
        let result = analyze_name(
            &input,
            &NameAnalysisOptions {
                context: NameInterpretationContext::Molecular,
                output_request: None,
            },
        )
        .unwrap();
        assert!(result.parsed.graph.is_isomorphic_to(&target).unwrap());
        assert_eq!(
            result.input_requirement.is_ok(),
            allowed,
            "{word}: {:?}",
            result.supplied
        );
    }
}

#[test]
fn mononuclear_child_locant_exception_is_not_masked_by_general_status() {
    use BondKind::*;
    let target = graph(
        &[(7, 0), (6, 0), (6, 2), (16, 0), (6, 3)],
        &[
            (0, 1, Triple),
            (1, 2, Single),
            (2, 3, Single),
            (3, 4, Single),
        ],
    );
    let input = NameInput {
        name: "2-[(methan-1-yl)sulfanyl]acetonitrile".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Systematic),
    };
    let result = analyze_name(
        &input,
        &NameAnalysisOptions {
            context: NameInterpretationContext::Molecular,
            output_request: None,
        },
    )
    .unwrap();
    assert!(result.parsed.graph.is_isomorphic_to(&target).unwrap());
    assert!(result.input_requirement.is_err());
}
