//! P-29.3.2/P-44.3/P-66.6.4: actual double attachment under functional mothers.
use chemsema_nomenclature::{graph::*, *};

// Independent atom/bond inventory: seven-carbon parent, one characteristic
// suffix and a real double-bonded child at carbon3 (carbon4 for the ketone).
fn target(class: u8, child: u8) -> ChemicalGraphV1 {
    let mut z = vec![6; 7];
    let mut edges = (0..6)
        .map(|i| (i, i + 1, BondKind::Single))
        .collect::<Vec<_>>();
    let suffix = z.len();
    z.push(if class == 3 { 7 } else { 8 });
    edges.push((
        if class == 4 { 1 } else { 0 },
        suffix,
        if class == 3 {
            BondKind::Triple
        } else {
            BondKind::Double
        },
    ));
    if class == 1 || class == 2 {
        let a = z.len();
        z.push(if class == 1 { 8 } else { 7 });
        edges.push((0, a, BondKind::Single));
    }
    let root = z.len();
    z.push(6);
    edges.push((if class == 4 { 3 } else { 2 }, root, BondKind::Double));
    if child > 0 {
        let a = z.len();
        z.push(6);
        edges.push((root, a, BondKind::Single));
        if child == 2 {
            let b = z.len();
            z.push(6);
            edges.push((root, b, BondKind::Single));
        }
        if child == 3 {
            let o = z.len();
            z.push(8);
            edges.push((a, o, BondKind::Single));
        }
        if child == 4 {
            let b = z.len();
            z.push(6);
            edges.push((a, b, BondKind::Single));
            let c = z.len();
            z.push(6);
            edges.push((root, c, BondKind::Single));
        }
    }
    inventory(z, edges)
}
fn inventory(z: Vec<u8>, edges: Vec<(usize, usize, BondKind)>) -> ChemicalGraphV1 {
    let atoms = z
        .iter()
        .enumerate()
        .map(|(i, &atomic_number)| {
            let used = edges
                .iter()
                .filter(|(a, b, _)| *a == i || *b == i)
                .map(|(_, _, k)| match k {
                    BondKind::Single => 1,
                    BondKind::Double => 2,
                    BondKind::Triple => 3,
                    _ => unreachable!(),
                })
                .sum::<u8>();
            let capacity = match atomic_number {
                6 => 4,
                7 => 3,
                8 => 2,
                _ => unreachable!(),
            };
            AtomV1 {
                id: format!("literal{i}"),
                atomic_number,
                implicit_hydrogens: capacity - used,
                formal_charge: 0,
                isotope: None,
                radical: RadicalState::None,
            }
        })
        .collect::<Vec<_>>();
    let g = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "whole".into(),
            atoms: atoms.iter().map(|a| a.id.clone()).collect(),
            count: 1,
        }],
        bonds: edges
            .iter()
            .enumerate()
            .map(|(i, (a, b, k))| BondV1 {
                id: format!("edge{i}"),
                atoms: [atoms[*a].id.clone(), atoms[*b].id.clone()],
                kind: *k,
                dative_direction: None,
            })
            .collect(),
        atoms,
        stereo: vec![],
        assumptions: vec![],
    };
    g.validate().unwrap();
    g
}
fn cases() -> Vec<(ChemicalGraphV1, &'static str)> {
    vec![
        (target(0, 0), "3-methylideneheptanal"),
        (target(1, 0), "3-methylideneheptanoic acid"),
        (target(2, 0), "3-methylideneheptanamide"),
        (target(3, 0), "3-methylideneheptanenitrile"),
        (target(4, 0), "4-methylideneheptan-2-one"),
        (target(0, 1), "3-ethylideneheptanal"),
        (target(0, 2), "3-(propan-2-ylidene)heptanal"),
        (target(0, 3), "3-(2-hydroxyethylidene)heptanal"),
        (target(0, 4), "3-(butan-2-ylidene)heptanal"),
        (
            inventory(
                vec![6, 6, 6, 6, 6, 6, 6, 8, 6],
                (0..6)
                    .map(|i| (i, (i + 1) % 6, BondKind::Single))
                    .chain([
                        (0, 6, BondKind::Single),
                        (6, 7, BondKind::Double),
                        (3, 8, BondKind::Double),
                    ])
                    .collect(),
            ),
            "4-methylidenecyclohexane-1-carbaldehyde",
        ),
    ]
}
#[test]
fn actual_external_bond_order_composes_with_shared_functional_mothers() {
    let mut errors = Vec::new();
    for (g, name) in cases() {
        match structure_to_name(
            &g,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        ) {
            Ok(n) if n.name == name => {
                let plan = english::plan::plan_organic_graph(&g)
                    .unwrap()
                    .unwrap()
                    .structure
                    .unwrap();
                assert_eq!(plan.graph(), &g);
                assert_eq!(plan.render().unwrap().name, name);
                assert_eq!(
                    EnglishIupac2013GraphV2Engine
                        .name_graph_v2(
                            &ChemicalGraphV2::from_v1(&g),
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
            other => errors.push(format!("{name}: {other:?}")),
        }
    }
    assert!(errors.is_empty(), "{}", errors.join("\n"));
}
#[test]
fn double_attachment_source_constructs_independent_complete_graphs() {
    let mut errors = Vec::new();
    for (g, name) in cases() {
        let direct = english::organic_parser::parse_organic_name(name)
            .unwrap()
            .unwrap_or_else(|| panic!("missing direct AST: {name}"));
        assert!(direct.graph.is_isomorphic_to(&g).unwrap(), "direct {name}");
        match name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        }) {
            Ok(p) => assert!(p.graph.is_isomorphic_to(&g).unwrap(), "{name}"),
            Err(_) => {
                let direct =
                    english::organic_parser::parse_organic_name(name).map(|p| p.map(|p| p.ast));
                errors.push(format!("{name}: direct AST {direct:?}"));
            }
        }
    }
    assert!(errors.is_empty(), "{}", errors.join("\n"));
}

#[test]
fn arbitrary_storage_and_ids_preserve_actual_polyvalent_child_selection() {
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
                .map(|(i, a)| (a.id.clone(), format!("changed{seed}_{i}")))
                .collect::<std::collections::HashMap<_, _>>();
            for a in &mut g.atoms {
                a.id = ids[&a.id].clone();
            }
            for b in &mut g.bonds {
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
            g.validate().unwrap();
            assert!(g.is_isomorphic_to(&original).unwrap());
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
                name,
                "seed{seed}"
            );
        }
    }
}

#[test]
fn inferior_written_child_keeps_structure_without_borrowing_preferred_status() {
    let a = analyze_name(
        &NameInput {
            name: "3-(1-methylpropylidene)heptanal".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        },
        &NameAnalysisOptions {
            context: NameInterpretationContext::Molecular,
            output_request: Some(NameKind::Preferred),
        },
    )
    .unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&target(0, 4)).unwrap());
    assert!(a.input_requirement.is_err());
    assert_eq!(a.supplied.designation, None);
    assert_eq!(
        a.requested_output.unwrap().unwrap().name,
        "3-(butan-2-ylidene)heptanal"
    );
    assert!(name_to_structure(&NameInput {
        name: "1-methylideneheptanal".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred)
    })
    .is_err());
}
