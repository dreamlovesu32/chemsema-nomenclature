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
fn subordinate_oxo_and_hydroxy_share_the_actual_nitrile_parent() {
    use BondKind::*;
    // N#C-CH2-CH(OH)-CH2-C(=O)-CH3; both O occurrences stay distinct.
    let g = graph(
        &[
            (7, 0),
            (6, 0),
            (6, 2),
            (6, 1),
            (6, 2),
            (6, 0),
            (6, 3),
            (8, 1),
            (8, 0),
        ],
        &[
            (0, 1, Triple),
            (1, 2, Single),
            (2, 3, Single),
            (3, 4, Single),
            (4, 5, Single),
            (5, 6, Single),
            (3, 7, Single),
            (5, 8, Double),
        ],
    );
    check(&g, "3-hydroxy-5-oxohexanenitrile");
}

#[test]
fn aldehyde_oxo_and_dinitrile_oxo_compose_without_losing_cn_carbons() {
    use BondKind::*;
    let unsaturated = graph(
        &[(7, 0), (6, 0), (6, 1), (6, 1), (6, 1), (8, 0)],
        &[
            (0, 1, Triple),
            (1, 2, Single),
            (2, 3, Double),
            (3, 4, Single),
            (4, 5, Double),
        ],
    );
    check(&unsaturated, "4-oxobut-2-enenitrile");
    let dinitrile = graph(
        &[
            (7, 0),
            (6, 0),
            (6, 2),
            (6, 0),
            (6, 2),
            (6, 0),
            (7, 0),
            (8, 0),
        ],
        &[
            (0, 1, Triple),
            (1, 2, Single),
            (2, 3, Single),
            (3, 4, Single),
            (4, 5, Single),
            (5, 6, Triple),
            (3, 7, Double),
        ],
    );
    check(&dinitrile, "3-oxopentanedinitrile");
}

#[test]
fn oxo_prefix_preserves_acid_ester_roles_and_excludes_senior_amide() {
    use BondKind::*;
    let acid = graph(
        &[
            (6, 0),
            (8, 0),
            (8, 1),
            (6, 2),
            (6, 0),
            (6, 2),
            (6, 3),
            (8, 0),
        ],
        &[
            (0, 1, Double),
            (0, 2, Single),
            (0, 3, Single),
            (3, 4, Single),
            (4, 5, Single),
            (5, 6, Single),
            (4, 7, Double),
        ],
    );
    check(&acid, "3-oxopentanoic acid");
    let ester = graph(
        &[
            (6, 0),
            (8, 0),
            (8, 0),
            (6, 2),
            (6, 0),
            (6, 2),
            (6, 3),
            (8, 0),
            (6, 3),
        ],
        &[
            (0, 1, Double),
            (0, 2, Single),
            (0, 3, Single),
            (3, 4, Single),
            (4, 5, Single),
            (5, 6, Single),
            (4, 7, Double),
            (2, 8, Single),
        ],
    );
    check(&ester, "methyl 3-oxopentanoate");
    // N#C-CH2-C(=O)-NH2 has a senior amide, not amino+oxo under a CN suffix.
    let amide = graph(
        &[(7, 0), (6, 0), (6, 2), (6, 0), (8, 0), (7, 2)],
        &[
            (0, 1, Triple),
            (1, 2, Single),
            (2, 3, Single),
            (3, 4, Double),
            (3, 5, Single),
        ],
    );
    let plan = english::plan::plan_organic_graph(&amide)
        .unwrap()
        .unwrap()
        .structure
        .unwrap();
    assert!(
        plan.groups()
            .iter()
            .any(|g| g.role == english::plan::GroupRole::PrincipalAmide)
    );
    assert!(
        !plan
            .groups()
            .iter()
            .any(|g| g.role == english::plan::GroupRole::PrincipalNitrile)
    );
    check(&amide, "2-cyanoacetamide");
    for name in ["1-oxobutanenitrile", "3,3-dioxopentanenitrile"] {
        assert!(
            english::organic_parser::parse_organic_name(name).is_err(),
            "{name}"
        );
    }
}

#[test]
fn alpha_oxo_general_spelling_is_qualified_without_borrowing_its_class_pin() {
    use BondKind::*;
    let target = graph(
        &[(7, 0), (6, 0), (6, 0), (8, 0), (6, 3)],
        &[
            (0, 1, Triple),
            (1, 2, Single),
            (2, 3, Double),
            (2, 4, Single),
        ],
    );
    let input = NameInput {
        name: "2-oxopropanenitrile".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Systematic),
    };
    let analysis = analyze_name(
        &input,
        &NameAnalysisOptions {
            context: NameInterpretationContext::Molecular,
            output_request: Some(NameKind::Preferred),
        },
    )
    .unwrap();
    assert!(analysis.parsed.graph.is_isomorphic_to(&target).unwrap());
    assert!(analysis.input_requirement.is_ok());
    assert_eq!(analysis.supplied.general_use, Some(true));
    assert_eq!(
        analysis.supplied.designation,
        Some(english::general::NameDesignation::GeneralSystematic)
    );
    assert_eq!(
        analysis.requested_output.unwrap().unwrap().name,
        "acetyl cyanide"
    );
    // An ether prefix cannot make a nitrile an oxygen-suffix acid class.
    assert!(english::parse_oxygen_name("methoxyacetonitrile").is_err());
}

#[test]
fn unsaturated_nitrile_parent_keeps_the_suffix_numbering_and_hydroxy_role() {
    use BondKind::*;
    // N#C-CH=CH-CH(OH)-CH3. The hydrocarbon alone would number differently.
    let target = graph(
        &[(7, 0), (6, 0), (6, 1), (6, 1), (6, 1), (6, 3), (8, 1)],
        &[
            (0, 1, Triple),
            (1, 2, Single),
            (2, 3, Double),
            (3, 4, Single),
            (4, 5, Single),
            (4, 6, Single),
        ],
    );
    check(&target, "4-hydroxypent-2-enenitrile");
    let plan = english::plan::plan_organic_graph(&target).unwrap().unwrap();
    let mapped = plan.structure.unwrap();
    assert!(
        mapped
            .groups()
            .iter()
            .any(|g| g.role == english::plan::GroupRole::PrincipalNitrile)
    );
    assert!(
        mapped
            .groups()
            .iter()
            .any(|g| g.role == english::plan::GroupRole::HydroxyPrefix)
    );
}

#[test]
fn mixed_and_repeated_parent_multiple_bonds_are_not_saturated_or_reversed() {
    use BondKind::*;
    // N#C-CH2-CH=CH-C#C-Cl: suffix1 wins over the isolated enyne numbering.
    let mixed = graph(
        &[
            (7, 0),
            (6, 0),
            (6, 2),
            (6, 1),
            (6, 1),
            (6, 0),
            (6, 0),
            (17, 0),
        ],
        &[
            (0, 1, Triple),
            (1, 2, Single),
            (2, 3, Single),
            (3, 4, Double),
            (4, 5, Single),
            (5, 6, Triple),
            (6, 7, Single),
        ],
    );
    check(&mixed, "6-chlorohex-3-en-5-ynenitrile");
    let cumulene = graph(
        &[(7, 0), (6, 0), (6, 1), (6, 0), (6, 2)],
        &[
            (0, 1, Triple),
            (1, 2, Single),
            (2, 3, Double),
            (3, 4, Double),
        ],
    );
    check(&cumulene, "buta-2,3-dienenitrile");
}

#[test]
fn unsaturated_parent_and_unsaturated_chalcogen_child_use_one_plan() {
    use BondKind::*;
    let target = graph(
        &[
            (7, 0),
            (6, 0),
            (6, 1),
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
            (2, 3, Double),
            (3, 4, Single),
            (4, 5, Single),
            (5, 6, Single),
            (6, 7, Single),
            (7, 8, Double),
        ],
    );
    check(&target, "4-[(prop-2-en-1-yl)sulfanyl]but-2-enenitrile");
}

#[test]
fn dinitrile_suffix_sites_precede_multiple_bonds_and_then_prefix_locants() {
    use BondKind::*;
    let target = graph(
        &[
            (7, 0),
            (6, 0),
            (6, 1),
            (6, 1),
            (6, 2),
            (6, 1),
            (6, 0),
            (7, 0),
            (17, 0),
        ],
        &[
            (0, 1, Triple),
            (1, 2, Single),
            (2, 3, Double),
            (3, 4, Single),
            (4, 5, Single),
            (5, 6, Single),
            (6, 7, Triple),
            (5, 8, Single),
        ],
    );
    check(&target, "5-chlorohex-2-enedinitrile");
    let small = graph(
        &[(7, 0), (6, 0), (6, 1), (6, 0), (7, 0), (8, 1)],
        &[
            (0, 1, Triple),
            (1, 2, Single),
            (2, 3, Single),
            (3, 4, Triple),
            (2, 5, Single),
        ],
    );
    check(&small, "hydroxypropanedinitrile");
    let oxalo = graph(
        &[(7, 0), (6, 0), (6, 0), (7, 0)],
        &[(0, 1, Triple), (1, 2, Single), (2, 3, Triple)],
    );
    check(&oxalo, "oxalonitrile");
    // Both directions give suffix1,8 and multiple-bond set2,6. The double
    // bond then receives2 (P-14.4e), before detachable chloro is considered.
    let tied = graph(
        &[
            (7, 0),
            (6, 0),
            (6, 1),
            (6, 1),
            (6, 1),
            (6, 2),
            (6, 0),
            (6, 0),
            (6, 0),
            (7, 0),
            (17, 0),
        ],
        &[
            (0, 1, Triple),
            (1, 2, Single),
            (2, 3, Double),
            (3, 4, Single),
            (4, 5, Single),
            (5, 6, Single),
            (6, 7, Triple),
            (7, 8, Single),
            (8, 9, Triple),
            (4, 10, Single),
        ],
    );
    check(&tied, "4-chlorooct-2-en-6-ynedinitrile");
}

#[test]
fn impossible_parent_multiple_bonds_are_rejected_without_generator_agreement() {
    for name in [
        "pent-0-enenitrile",
        "pent-5-enenitrile",
        "penta-2,2-dienenitrile",
        "pent-2-en-2-ynenitrile",
        "pent-1-enenitrile",
    ] {
        assert!(
            english::organic_parser::parse_organic_name(name).is_err(),
            "{name}"
        );
    }
}

#[test]
fn dinitrile_numbering_survives_arbitrary_storage_and_identifier_permutations() {
    use BondKind::*;
    let original = graph(
        &[
            (7, 0),
            (6, 0),
            (6, 1),
            (6, 1),
            (6, 2),
            (6, 1),
            (6, 0),
            (7, 0),
            (17, 0),
        ],
        &[
            (0, 1, Triple),
            (1, 2, Single),
            (2, 3, Double),
            (3, 4, Single),
            (4, 5, Single),
            (5, 6, Single),
            (6, 7, Triple),
            (5, 8, Single),
        ],
    );
    let opts = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    let baseline = structure_to_name(&original, &opts).unwrap();
    for seed in 1..=24u64 {
        let mut g = original.clone();
        let mut state = seed;
        for i in (1..g.atoms.len()).rev() {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            g.atoms.swap(i, (state as usize) % (i + 1));
        }
        let map = g
            .atoms
            .iter()
            .enumerate()
            .map(|(i, a)| (a.id.clone(), format!("random{seed}_{i}")))
            .collect::<std::collections::HashMap<_, _>>();
        for a in &mut g.atoms {
            a.id = map[&a.id].clone();
        }
        for (i, b) in g.bonds.iter_mut().enumerate() {
            b.id = format!("edge{seed}_{i}");
            for a in &mut b.atoms {
                *a = map[a].clone();
            }
            b.atoms.reverse();
        }
        g.bonds.rotate_left(seed as usize % original.bonds.len());
        for c in &mut g.components {
            for a in &mut c.atoms {
                *a = map[a].clone();
            }
            c.atoms.reverse();
        }
        assert!(g.is_isomorphic_to(&original).unwrap());
        let named = structure_to_name(&g, &opts).unwrap();
        assert_eq!(named.name, "5-chlorohex-2-enedinitrile");
        assert_eq!(
            named
                .decisions
                .iter()
                .map(|d| &d.source_section)
                .collect::<Vec<_>>(),
            baseline
                .decisions
                .iter()
                .map(|d| &d.source_section)
                .collect::<Vec<_>>()
        );
    }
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
    // P-16.5.1.3.2, original PDF127: enclose the second independent
    // simple prefix at the sole carbon substitution position.
    check(&g, "chloro(hydroxy)acetonitrile");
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
    // P-65.2.2: both spellings express the same C-C#N, but only
    // the preferred prefix qualifies for a PIN request.
    for (target, name, pin) in [
        (&short, "carbononitridoylacetic acid", "cyanoacetic acid"),
        (&longer, "3-carbononitridoylpropanoic acid", "3-cyanopropanoic acid"),
    ] {
        let mut input = NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        };
        let result = analyze_name(&input, &NameAnalysisOptions {
            context: NameInterpretationContext::Molecular,
            output_request: Some(NameKind::Preferred),
        }).unwrap_or_else(|err| panic!("{name}: {err:?}"));
        assert!(result.parsed.graph.is_isomorphic_to(target).unwrap());
        assert_eq!(result.supplied.general_use, Some(true));
        assert!(result.input_requirement.is_ok());
        assert_eq!(result.requested_output.unwrap().unwrap().name, pin);
        let general = structure_to_name(target, &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Systematic,
        }).unwrap();
        assert_eq!(general.name, pin);
        input.kind = Some(NameKind::Preferred);
        assert!(name_to_structure(&input).is_err());
    }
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
fn actual_cyclic_child_composes_with_the_same_nitrile_carrier_without_opening_the_ring() {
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
    let p=chemsema_nomenclature::english::plan::plan_organic_graph(&g).unwrap().unwrap().structure.unwrap();
    assert_eq!(p.graph(),&g);
    // P-14.3.4.6: carbon2 is the sole replaceable parent locant.
    let name="(cyclopropylsulfanyl)acetonitrile";
    assert_eq!(p.render().unwrap().name,name);
    assert_eq!(structure_to_name(&g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,name);
    assert!(name_to_structure(&NameInput{name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap().graph.is_isomorphic_to(&g).unwrap());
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
