//! Independent complete targets for actual unsaturated N-carbon residues.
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
        let named = structure_to_name(actual, &opts).unwrap();
        assert!(
            named
                .decisions
                .iter()
                .any(|d| d.source_section == "P-32.1.1")
        );
        assert_eq!(named.name, name);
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

// The rows specify actual remaining hydrogens after the N-C attachment.
fn amide_child(
    rows: &[(u8, u8)],
    edges: &[(usize, usize, BondKind)],
    root: usize,
) -> ChemicalGraphV1 {
    use BondKind::*;
    let mut atoms = vec![(6, 0), (8, 0), (7, 1), (6, 3)];
    atoms.extend_from_slice(rows);
    let mut bonds = vec![
        (0, 1, Double),
        (0, 2, Single),
        (0, 3, Single),
        (2, root + 4, Single),
    ];
    bonds.extend(edges.iter().map(|(a, b, k)| (a + 4, b + 4, *k)));
    graph(&atoms, &bonds)
}
#[test]
fn ene_and_yne_children_retain_actual_bonds_and_free_valence_locants() {
    use BondKind::*;
    let alkene = amide_child(
        &[(6, 2), (6, 1), (6, 2)],
        &[(0, 1, Single), (1, 2, Double)],
        0,
    );
    check(&alkene, "N-(prop-2-en-1-yl)acetamide");
    let alkyne = amide_child(
        &[(6, 2), (6, 2), (6, 0), (6, 1)],
        &[(0, 1, Single), (1, 2, Single), (2, 3, Triple)],
        0,
    );
    check(&alkyne, "N-(but-3-yn-1-yl)acetamide");
    let vinyl = amide_child(&[(6, 1), (6, 2)], &[(0, 1, Double)], 0);
    check(&vinyl, "N-ethenylacetamide");
    let ethynyl = amide_child(&[(6, 0), (6, 1)], &[(0, 1, Triple)], 0);
    check(&ethynyl, "N-ethynylacetamide");
    let cumulene = amide_child(
        &[(6, 2), (6, 1), (6, 0), (6, 2)],
        &[(0, 1, Single), (1, 2, Double), (2, 3, Double)],
        0,
    );
    check(&cumulene, "N-(buta-2,3-dien-1-yl)acetamide");
}
#[test]
fn hydroxy_and_halo_prefixes_compose_with_unsaturated_child_bonds() {
    use BondKind::*;
    let hydroxy = amide_child(
        &[(6, 2), (6, 1), (6, 1), (8, 1)],
        &[(0, 1, Single), (1, 2, Double), (2, 3, Single)],
        0,
    );
    check(&hydroxy, "N-(3-hydroxyprop-2-en-1-yl)acetamide");
    let chloro = amide_child(
        &[(6, 2), (6, 0), (6, 2), (17, 0)],
        &[(0, 1, Single), (1, 2, Double), (1, 3, Single)],
        0,
    );
    check(&chloro, "N-(2-chloroprop-2-en-1-yl)acetamide");
}
#[test]
fn root_then_all_multiple_then_double_then_prefix_locants_determine_direction() {
    use BondKind::*;
    let enyne = amide_child(
        &[
            (6, 2),
            (6, 1),
            (6, 2),
            (6, 1),
            (6, 1),
            (6, 0),
            (6, 1),
            (8, 1),
        ],
        &[
            (0, 1, Double),
            (1, 2, Single),
            (2, 3, Single),
            (3, 4, Single),
            (4, 5, Single),
            (5, 6, Triple),
            (4, 7, Single),
        ],
        3,
    );
    check(&enyne, "N-(5-hydroxyhept-1-en-6-yn-4-yl)acetamide");
    let diene = amide_child(
        &[(6, 2), (6, 0), (6, 1), (6, 1), (6, 2), (8, 1)],
        &[
            (0, 1, Double),
            (1, 2, Single),
            (2, 3, Single),
            (3, 4, Double),
            (1, 5, Single),
        ],
        2,
    );
    check(&diene, "N-(2-hydroxypenta-1,4-dien-3-yl)acetamide");
}
#[test]
fn impossible_unsaturated_attachment_capacity_is_not_normalized_away() {
    for name in [
        "N-(prop-2,2-dien-1-yl)acetamide",
        "N-(prop-2-yn-2-yl)acetamide",
        "N-(prop-4-en-1-yl)acetamide",
    ] {
        assert!(
            name_to_structure(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: None
            })
            .is_err(),
            "{name}"
        );
    }
}

#[test]
fn internal_unsaturated_attachment_and_simple_repetition_use_the_same_bond_map() {
    use BondKind::*;
    let internal = amide_child(
        &[(6, 2), (6, 0), (6, 3)],
        &[(0, 1, Double), (1, 2, Single)],
        1,
    );
    check(&internal, "N-(prop-1-en-2-yl)acetamide");
    let repeated = graph(
        &[
            (6, 0),
            (8, 0),
            (7, 0),
            (6, 3),
            (6, 2),
            (6, 1),
            (6, 2),
            (6, 2),
            (6, 1),
            (6, 2),
        ],
        &[
            (0, 1, Double),
            (0, 2, Single),
            (0, 3, Single),
            (2, 4, Single),
            (4, 5, Single),
            (5, 6, Double),
            (2, 7, Single),
            (7, 8, Single),
            (8, 9, Double),
        ],
    );
    check(&repeated, "N,N-di(prop-2-en-1-yl)acetamide");
}
#[test]
fn the_same_unsaturated_child_is_reused_under_acid_and_recursive_amino_roles() {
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
            (6, 1),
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
            (7, 8, Double),
        ],
    );
    // P-100/P-103.2.3. The explicit free beta parent PIN does not
    // establish a preferred N-substituted derivative.
    let name = "3-[(prop-2-en-1-yl)amino]propanoic acid";
    let opts = NamingOptions { language: NamingLanguage::English, kind: NameKind::Systematic };
    assert_eq!(structure_to_name(&acid, &opts).unwrap().name, name);
    let input = NameInput { name: name.into(), language: opts.language, kind: Some(opts.kind) };
    assert!(name_to_structure(&input).unwrap().graph.is_isomorphic_to(&acid).unwrap());
    assert!(name_to_structure(&NameInput { kind: Some(NameKind::Preferred), ..input }).is_err());
    assert!(structure_to_name(&acid, &NamingOptions { kind: NameKind::Preferred, ..opts }).is_err());
    let homolog = smiles::parse_smiles("C=CCNCCCC(=O)O").unwrap();
    check(&homolog, "4-[(prop-2-en-1-yl)amino]butanoic acid");
    let nested = amide_child(
        &[(6, 2), (6, 2), (7, 1), (6, 2), (6, 1), (6, 1), (8, 1)],
        &[
            (0, 1, Single),
            (1, 2, Single),
            (2, 3, Single),
            (3, 4, Single),
            (4, 5, Double),
            (5, 6, Single),
        ],
        0,
    );
    check(
        &nested,
        "N-{2-[(3-hydroxyprop-2-en-1-yl)amino]ethyl}acetamide",
    );
}
#[test]
fn exhaustive_halogen_prefix_reserves_actual_double_bond_and_external_n_valence() {
    use BondKind::*;
    let target = amide_child(
        &[(6, 0), (6, 0), (9, 0), (9, 0), (9, 0)],
        &[
            (0, 1, Double),
            (0, 2, Single),
            (1, 3, Single),
            (1, 4, Single),
        ],
        0,
    );
    check(&target, "N-(trifluoroethenyl)acetamide");
}
#[test]
fn mixed_bond_numbering_survives_arbitrary_storage_and_ids() {
    use BondKind::*;
    let original = amide_child(
        &[
            (6, 2),
            (6, 1),
            (6, 2),
            (6, 1),
            (6, 1),
            (6, 0),
            (6, 1),
            (8, 1),
        ],
        &[
            (0, 1, Double),
            (1, 2, Single),
            (2, 3, Single),
            (3, 4, Single),
            (4, 5, Single),
            (5, 6, Triple),
            (4, 7, Single),
        ],
        3,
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
            .map(|(i, a)| (a.id.clone(), format!("unsat{seed}_{i}")))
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
            "N-(5-hydroxyhept-1-en-6-yn-4-yl)acetamide"
        );
    }
}

#[test]
fn retained_unsaturated_child_words_have_general_properties_and_independent_graphs() {
    use BondKind::*;
    use english::general::NameDesignation as D;
    let cases = [
        (
            "N-allylacetamide",
            "N-(prop-2-en-1-yl)acetamide",
            amide_child(
                &[(6, 2), (6, 1), (6, 2)],
                &[(0, 1, Single), (1, 2, Double)],
                0,
            ),
        ),
        (
            "N-vinylacetamide",
            "N-ethenylacetamide",
            amide_child(&[(6, 1), (6, 2)], &[(0, 1, Double)], 0),
        ),
        (
            "N-isopropenylacetamide",
            "N-(prop-1-en-2-yl)acetamide",
            amide_child(
                &[(6, 2), (6, 0), (6, 3)],
                &[(0, 1, Double), (1, 2, Single)],
                1,
            ),
        ),
        (
            "N-(3-chloroallyl)acetamide",
            "N-(3-chloroprop-2-en-1-yl)acetamide",
            amide_child(
                &[(6, 2), (6, 1), (6, 1), (17, 0)],
                &[(0, 1, Single), (1, 2, Double), (2, 3, Single)],
                0,
            ),
        ),
    ];
    for (source, preferred, target) in cases {
        let input = NameInput {
            name: source.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        };
        let parsed = name_to_structure(&input).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&target).unwrap());
        let analysis = analyze_name(&input, &NameAnalysisOptions::default()).unwrap();
        assert_eq!(analysis.supplied.designation, Some(D::GeneralSystematic));
        assert_eq!(
            structure_to_name(
                &target,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred
                }
            )
            .unwrap()
            .name,
            preferred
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
fn a_retained_general_child_cannot_mask_invalid_n_prefix_citation_order() {
    use BondKind::*;
    let target = graph(
        &[
            (6, 0),
            (8, 0),
            (7, 0),
            (6, 3),
            (6, 2),
            (6, 1),
            (6, 2),
            (6, 3),
        ],
        &[
            (0, 1, Double),
            (0, 2, Single),
            (0, 3, Single),
            (2, 4, Single),
            (4, 5, Single),
            (5, 6, Double),
            (2, 7, Single),
        ],
    );
    let valid = NameInput {
        name: "N-allyl-N-methylacetamide".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Systematic),
    };
    assert!(
        name_to_structure(&valid)
            .unwrap()
            .graph
            .is_isomorphic_to(&target)
            .unwrap()
    );
    let invalid = NameInput {
        name: "N-methyl-N-allylacetamide".into(),
        ..valid
    };
    let analysis = analyze_name(&invalid, &NameAnalysisOptions::default()).unwrap();
    assert!(analysis.parsed.graph.is_isomorphic_to(&target).unwrap());
    assert_eq!(analysis.supplied.designation, None);
    assert!(analysis.input_requirement.is_err());
    assert!(name_to_structure(&invalid).is_err());
}
