//! Independently assembled targets for P-21/P-61 composition; no parser target factories.
use chemsema_nomenclature::english::organic_parser::{
    HomogeneousHalideAst, graph_from_homogeneous_halide_ast, parse_homogeneous_halide_name,
};
use chemsema_nomenclature::english::plan::{ParentFamily, plan_organic_graph};
use chemsema_nomenclature::english::{
    general::NameDesignation, name_p61_3_2_hetero_halogen, parse_p61_3_2_hetero_halogen,
};
use chemsema_nomenclature::graph::*;
use chemsema_nomenclature::{
    NameInput, NameKind, NamingFailure, NamingLanguage, NamingOptions, name_to_structure,
    structure_to_name,
};

// Target chemical inventory and edges are independent of the tested AST.
fn target(z: u8, n: usize, leaves: &[(usize, u8)]) -> ChemicalGraphV1 {
    let valence = if matches!(z, 14 | 32 | 50 | 82) { 4 } else { 3 };
    let mut elements = vec![z; n];
    elements.extend(leaves.iter().map(|&(_, z)| z));
    let mut edges = (1..n).map(|i| (i - 1, i)).collect::<Vec<_>>();
    edges.extend(
        leaves
            .iter()
            .enumerate()
            .map(|(j, &(parent, _))| (parent, n + j)),
    );
    let atoms = elements
        .iter()
        .enumerate()
        .map(|(i, &element)| AtomV1 {
            id: format!("w{i}"),
            atomic_number: element,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: if i < n {
                valence - edges.iter().filter(|&&(a, b)| a == i || b == i).count() as u8
            } else {
                0
            },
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
            .map(|(i, &(a, b))| BondV1 {
                id: format!("e{i}"),
                atoms: [format!("w{a}"), format!("w{b}")],
                kind: BondKind::Single,
                dative_direction: None,
            })
            .collect(),
        stereo: vec![],
        assumptions: vec![],
    }
}
fn check(name: &str, g: &ChemicalGraphV1) {
    let p = plan_organic_graph(g).unwrap().unwrap().structure.unwrap();
    assert!(matches!(
        p.parent_family(),
        ParentFamily::HomogeneousHydride { .. }
    ));
    assert_eq!(
        p.numbering().len(),
        g.atoms
            .iter()
            .filter(|a| a.atomic_number == g.atoms[0].atomic_number)
            .count()
    );
    assert_eq!(p.render().unwrap().name, name);
    assert!(
        g.is_isomorphic_to(&parse_homogeneous_halide_name(name).unwrap().unwrap().graph)
            .unwrap()
    );
    assert!(
        g.is_isomorphic_to(&parse_p61_3_2_hetero_halogen(name).unwrap().graph)
            .unwrap()
    );
    assert_eq!(name_p61_3_2_hetero_halogen(g).unwrap().name, name);
    let named = structure_to_name(
        g,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Systematic,
        },
    )
    .unwrap();
    assert_eq!(named.name, name);
    assert_eq!(
        named.iupac_designation(),
        Some(NameDesignation::Preselected)
    );
    let inverse = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Systematic),
    })
    .unwrap();
    assert!(g.is_isomorphic_to(&inverse.graph).unwrap());
    assert!(
        structure_to_name(
            g,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred
            }
        )
        .is_err()
    );
}
#[test]
fn independent_homogeneous_chain_numbering_and_composition() {
    let cases = [
        ("chlorodiphosphane", target(15, 2, &[(1, 17)])),
        ("2-chlorotrisilane", target(14, 3, &[(1, 17)])),
        (
            "2-bromo-3-chlorotetrasilane",
            target(14, 4, &[(1, 17), (2, 35)]),
        ),
        (
            "1-bromo-4,4-dichloropentasilane",
            target(14, 5, &[(1, 17), (1, 17), (4, 35)]),
        ),
        (
            "1,2-dichlorotriphosphane",
            target(15, 3, &[(0, 17), (1, 17)]),
        ),
        (
            "hexachlorodisilane",
            target(
                14,
                2,
                &[(0, 17), (0, 17), (0, 17), (1, 17), (1, 17), (1, 17)],
            ),
        ),
        (
            "tetrachlorodiphosphane",
            target(15, 2, &[(0, 17), (0, 17), (1, 17), (1, 17)]),
        ),
    ];
    if let Ok(path) = std::env::var("CHEMSEMA_HOMOGENEOUS_TARGET_EXPORT") {
        let rows = cases
            .iter()
            .map(|(name, graph)| serde_json::json!({"name":name,"graph":graph}))
            .collect::<Vec<_>>();
        std::fs::write(path, serde_json::to_vec_pretty(&rows).unwrap()).unwrap();
    }
    for (name, g) in cases {
        check(name, &g);
    }
}
#[test]
fn parent_vocabulary_reused_across_elements() {
    for (z, parent) in [
        (14, "disilane"),
        (32, "digermane"),
        (50, "distannane"),
        (82, "diplumbane"),
        (15, "diphosphane"),
        (33, "diarsane"),
        (51, "distibane"),
        (83, "dibismuthane"),
    ] {
        check(&format!("bromo{parent}"), &target(z, 2, &[(0, 35)]));
    }
}
#[test]
fn arbitrary_storage_orders_do_not_supply_chain_numbering() {
    let g = target(14, 4, &[(1, 17), (2, 35)]);
    // All 4! skeletal storage permutations plus leaves, with new ids and
    // reversed bond storage/endpoints. Most are not chain traversals.
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                for d in 0..4 {
                    let order = [a, b, c, d];
                    if (0..4).any(|i| (0..i).any(|j| order[j] == order[i])) {
                        continue;
                    }
                    let mut x = g.clone();
                    x.atoms = order
                        .into_iter()
                        .map(|i| g.atoms[i].clone())
                        .chain(g.atoms[4..].iter().cloned())
                        .collect();
                    for atom in &mut x.atoms {
                        let old = atom.id.clone();
                        atom.id = format!("renamed-{old}");
                    }
                    for bond in &mut x.bonds {
                        for id in &mut bond.atoms {
                            *id = format!("renamed-{id}")
                        }
                        bond.atoms.swap(0, 1);
                    }
                    for id in &mut x.components[0].atoms {
                        *id = format!("renamed-{id}")
                    }
                    x.bonds.reverse();
                    assert_eq!(
                        structure_to_name(
                            &x,
                            &NamingOptions {
                                language: NamingLanguage::English,
                                kind: NameKind::Systematic
                            }
                        )
                        .unwrap()
                        .name,
                        "2-bromo-3-chlorotetrasilane"
                    );
                    assert!(x.is_isomorphic_to(&g).unwrap());
                }
            }
        }
    }
}
#[test]
fn interpretation_precedes_selected_form_analysis_and_rejects_ambiguous_positions() {
    let parsed = parse_homogeneous_halide_name("3-bromo-2-chlorotetrasilane")
        .unwrap()
        .unwrap();
    assert!(
        parsed
            .graph
            .is_isomorphic_to(&target(14, 4, &[(1, 17), (2, 35)]))
            .unwrap()
    );
    let result = name_to_structure(&NameInput {
        name: "3-bromo-2-chlorotetrasilane".into(),
        language: NamingLanguage::English,
        kind: None,
    })
    .unwrap();
    assert_eq!(result.canonical_name, "2-bromo-3-chlorotetrasilane");
    assert!(!result.warnings.is_empty());
    assert!(matches!(
        parse_homogeneous_halide_name("chlorotrisilane"),
        Err(NamingFailure::Ambiguous { .. })
    ));
    for bad in [
        "0-chlorotrisilane",
        "4-chlorotrisilane",
        "1,1,1,1-tetrachlorotrisilane",
        "1,2-trichlorotrisilane",
    ] {
        assert!(parse_homogeneous_halide_name(bad).is_err(), "{bad}");
    }
    assert!(
        graph_from_homogeneous_halide_ast(&HomogeneousHalideAst {
            parent_atomic_number: 14,
            parent_atoms: 2,
            halogens: vec![(1, 8)]
        })
        .is_err()
    );
}
#[test]
fn composition_preserves_unmigrated_chemistry_boundaries() {
    let mut g = target(14, 3, &[(1, 17)]);
    g.atoms[0].isotope = Some(29);
    assert!(plan_organic_graph(&g).unwrap().is_none());
    let mut g = target(15, 2, &[(0, 17)]);
    g.atoms[1].atomic_number = 7;
    assert!(plan_organic_graph(&g).unwrap().is_none());
    let mut g = target(14, 3, &[(1, 17)]);
    g.bonds[0].kind = BondKind::Double;
    g.atoms[0].implicit_hydrogens -= 1;
    g.atoms[1].implicit_hydrogens -= 1;
    assert!(plan_organic_graph(&g).unwrap().is_none());
}

#[test]
fn parsed_structure_survives_selected_analysis_resource_limit() {
    // 256 parent atoms plus a real halo exceeds the current plan's total
    // atom cap, but is within direct grammar capacity; analysis is optional.
    let name = "1-chlorohexapentacontadictasilane";
    let parsed = parse_homogeneous_halide_name(name).unwrap().unwrap();
    assert_eq!(parsed.ast.parent_atoms, 256);
    assert_eq!(parsed.graph.atoms.len(), 257);
    let result = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: None,
    })
    .unwrap();
    assert_eq!(result.graph.atoms.len(), 257);
    assert!(
        result
            .warnings
            .iter()
            .any(|s| s.contains("ResourceLimit"))
    );
    assert!(
        graph_from_homogeneous_halide_ast(&HomogeneousHalideAst {
            parent_atomic_number: 14,
            parent_atoms: 2,
            halogens: vec![]
        })
        .is_err()
    );
}
