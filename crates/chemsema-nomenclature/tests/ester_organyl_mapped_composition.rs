//! P-65.6.3.2.1/.3.1: independent original ester sides, not parser targets.
use chemsema_nomenclature::{graph::*, *};
fn target(acid: u8, child: u8) -> ChemicalGraphV1 {
    let n = match acid {
        0 => 2,
        1 => 8,
        2 | 4 | 5 => 4,
        3 => 6,
        _ => unreachable!(),
    };
    let mut z = vec![6; n];
    let mut e = Vec::new();
    for i in 0..n - 1 {
        e.push((
            i,
            i + 1,
            if acid == 3 {
                BondKind::Aromatic
            } else if acid == 4 && i == 2 {
                BondKind::Double
            } else {
                BondKind::Single
            },
        ));
    }
    let carbon = if acid == 3 {
        e.push((n - 1, 0, BondKind::Aromatic));
        let a = z.len();
        z.push(6);
        e.push((0, a, BondKind::Single));
        let c = z.len();
        z.push(17);
        e.push((3, c, BondKind::Single));
        a
    } else {
        0
    };
    let o = z.len();
    z.push(8);
    e.push((carbon, o, BondKind::Double));
    let oxygen = z.len();
    z.push(8);
    e.push((carbon, oxygen, BondKind::Single));
    if acid == 2 {
        let o = z.len();
        z.push(8);
        e.push((2, o, BondKind::Double));
    }
    if acid == 5 {
        let c = z.len();
        z.push(6);
        e.push((1, c, BondKind::Single));
    }
    let root = z.len();
    z.push(6);
    e.push((oxygen, root, BondKind::Single));
    if child == 2 || child == 3 || child == 6 {
        for _ in 0..if child == 3 { 3 } else { 2 } {
            let c = z.len();
            z.push(6);
            e.push((root, c, BondKind::Single));
        }
        if child == 6 {
            let c = z.len();
            z.push(17);
            e.push((root, c, BondKind::Single));
        }
    } else {
        let c = z.len();
        z.push(6);
        e.push((root, c, BondKind::Single));
        if child == 0 || child == 1 {
            let a = z.len();
            z.push(if child == 0 { 17 } else { 8 });
            e.push((c, a, BondKind::Single));
        } else if child == 4 {
            let a = z.len();
            z.push(6);
            e.push((c, a, BondKind::Double));
        }
    }
    inventory(z, e)
}
fn inventory(z: Vec<u8>, e: Vec<(usize, usize, BondKind)>) -> ChemicalGraphV1 {
    let atoms = z
        .iter()
        .enumerate()
        .map(|(i, &atomic_number)| {
            let used = e
                .iter()
                .filter(|(a, b, _)| *a == i || *b == i)
                .map(|(_, _, k)| match k {
                    BondKind::Single => 2,
                    BondKind::Double => 4,
                    BondKind::Triple => 6,
                    BondKind::Aromatic => 3,
                    _ => unreachable!(),
                })
                .sum::<u8>();
            let normal = match atomic_number {
                6 | 14 => 8,
                7 => 6,
                8 => 4,
                17 => 2,
                _ => unreachable!(),
            };
            AtomV1 {
                id: format!("literal{i}"),
                atomic_number,
                implicit_hydrogens: (normal - used) / 2,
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
        bonds: e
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
        (target(0, 5), "ethyl acetate"),
        (target(0, 0), "2-chloroethyl acetate"),
        (target(0, 1), "2-hydroxyethyl acetate"),
        (target(0, 2), "propan-2-yl acetate"),
        (target(1, 3), "tert-butyl octanoate"),
        (target(0, 4), "prop-2-en-1-yl acetate"),
        (target(3, 0), "2-chloroethyl 4-chlorobenzoate"),
        (target(2, 1), "2-hydroxyethyl 3-oxobutanoate"),
        (target(4, 0), "2-chloroethyl but-3-enoate"),
        (target(5, 2), "propan-2-yl 2-methylbutanoate"),
        (target(0, 6), "2-chloropropan-2-yl acetate"),
    ]
}
#[test]
fn actual_ester_sides_share_rooted_child_and_mother_plans() {
    let mut errors = Vec::new();
    for (g, name) in cases() {
        let mapped = english::plan::plan_organic_graph(&g);
        let public = structure_to_name(
            &g,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        );
        match mapped {
            Ok(Some(p)) => {
                let p = p.structure.unwrap();
                assert_eq!(p.graph(), &g);
                match p.render() {
                    Ok(n) if n.name == name => {}
                    x => errors.push(format!("{name}: render {x:?}")),
                }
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
            x => errors.push(format!("{name}: mapped {x:?}")),
        }
        if public.as_ref().map(|n| n.name.as_str()) != Ok(name) {
            errors.push(format!("{name}: public {public:?}"));
        }
    }
    assert!(errors.is_empty(), "{}", errors.join("\n"));
}

#[test]
fn ester_organyl_source_status_is_independent_of_selected_output() {
    for (source, g, pin) in [
        ("isopropyl acetate", target(0, 2), "propan-2-yl acetate"),
        (
            "1,1-dimethylethyl octanoate",
            target(1, 3),
            "tert-butyl octanoate",
        ),
        ("ethyl ethanoate", target(0, 5), "ethyl acetate"),
    ] {
        let input = NameInput {
            name: source.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        };
        let a = analyze_name(
            &input,
            &NameAnalysisOptions {
                context: NameInterpretationContext::Molecular,
                output_request: Some(NameKind::Preferred),
            },
        )
        .unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap(), "{source}");
        assert!(a.input_requirement.is_ok(), "{source}");
        assert_eq!(
            a.supplied.designation,
            Some(english::general::NameDesignation::GeneralSystematic)
        );
        assert_eq!(a.requested_output.unwrap().unwrap().name, pin);
        assert!(name_to_structure(&NameInput {
            kind: Some(NameKind::Preferred),
            ..input
        })
        .is_err());
    }
    let mut propyl = target(0, 0);
    let c = propyl
        .atoms
        .iter_mut()
        .find(|a| a.atomic_number == 17)
        .unwrap();
    c.atomic_number = 6;
    c.implicit_hydrogens = 3;
    let a = analyze_name(
        &NameInput {
            name: "propan-3-yl ethanoate".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        },
        &NameAnalysisOptions {
            context: NameInterpretationContext::Molecular,
            output_request: Some(NameKind::Preferred),
        },
    )
    .unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&propyl).unwrap());
    assert!(a.input_requirement.is_err());
    assert_eq!(a.supplied.designation, None);
    assert_eq!(a.requested_output.unwrap().unwrap().name, "propyl acetate");
}

#[test]
fn arbitrary_storage_order_preserves_both_ester_components() {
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
fn shared_root_qualification_keeps_wrong_root_graphs_under_other_consumers() {
    // P-12.4/P-29/P-62/P-61.3: independent complete amine and silane
    // inventories test consumers of the same child construction/qualification.
    let amine = inventory(
        vec![6, 6, 6, 6, 6, 6, 6, 7],
        [(0, 1), (1, 2), (2, 3), (4, 5), (5, 6), (7, 0), (7, 4)]
            .into_iter()
            .map(|(a, b)| (a, b, BondKind::Single))
            .collect(),
    );
    let silane = inventory(
        vec![14, 6, 6, 6, 17],
        [(0, 1), (1, 2), (2, 3), (0, 4)]
            .into_iter()
            .map(|(a, b)| (a, b, BondKind::Single))
            .collect(),
    );
    for (source, g, pin) in [
        (
            "N-(propan-3-yl)butan-1-amine",
            amine,
            "N-propylbutan-1-amine",
        ),
        ("chloro(propan-3-yl)silane", silane, "chloro(propyl)silane"),
    ] {
        for kind in [NameKind::Systematic, NameKind::Preferred] {
            let a = analyze_name(
                &NameInput {
                    name: source.into(),
                    language: NamingLanguage::English,
                    kind: Some(kind),
                },
                &NameAnalysisOptions {
                    context: NameInterpretationContext::Molecular,
                    output_request: Some(NameKind::Preferred),
                },
            )
            .unwrap_or_else(|e| panic!("{source}: {e:?}"));
            assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap(), "{source}");
            assert!(a.input_requirement.is_err(), "{source}");
            assert_eq!(a.supplied.designation, None);
            assert_eq!(a.requested_output.unwrap().unwrap().name, pin);
        }
    }
}
#[test]
fn direct_organyl_ast_and_public_inverse_match_complete_literal_graphs() {
    let mut missing = Vec::new();
    for (g, name) in cases() {
        match english::organic_parser::parse_organic_name(name) {
            Ok(Some(p)) => assert!(p.graph.is_isomorphic_to(&g).unwrap(), "direct {name}"),
            x => {
                missing.push(format!("{name}: {x:?}"));
                continue;
            }
        }
        let p = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert!(p.graph.is_isomorphic_to(&g).unwrap(), "public {name}");
    }
    assert!(missing.is_empty(), "{}", missing.join("\n"));
}
