//! Independent N/C/halogen atom and bond targets; no naming parser builds them.
use chemsema_nomenclature::english::{
    amine_plan::plan_neutral_amine_graph, organic_parser::parse_organic_name,
};
use chemsema_nomenclature::{graph::*, *};
type Arm = (usize, Vec<(usize, u8)>);
fn arm(n: usize, halo: &[(usize, u8)]) -> Arm {
    (n, halo.to_vec())
}
fn target(
    arms: &[Arm],
    rings: usize,
    ring_halo: &[(usize, usize, u8)],
    charge: i16,
    kekule: bool,
    salt: bool,
) -> ChemicalGraphV1 {
    let mut elements = vec![7];
    let mut edges = Vec::new();
    for (n, halo) in arms {
        let start = elements.len();
        elements.extend(vec![6; *n]);
        edges.push((0, start, BondKind::Single));
        for i in 1..*n {
            edges.push((start + i - 1, start + i, BondKind::Single));
        }
        for &(p, z) in halo {
            edges.push((start + p - 1, elements.len(), BondKind::Single));
            elements.push(z);
        }
    }
    for ring in 0..rings {
        let start = elements.len();
        elements.extend(vec![6; 6]);
        edges.push((0, start, BondKind::Single));
        for i in 0..6 {
            edges.push((
                start + i,
                start + (i + 1) % 6,
                if kekule {
                    if i % 2 == 0 {
                        BondKind::Double
                    } else {
                        BondKind::Single
                    }
                } else {
                    BondKind::Aromatic
                },
            ));
        }
        for &(_, p, z) in ring_halo.iter().filter(|(r, _, _)| *r == ring) {
            edges.push((start + p - 1, elements.len(), BondKind::Single));
            elements.push(z);
        }
    }
    let mut atoms = elements
        .iter()
        .enumerate()
        .map(|(i, &z)| {
            let used = edges
                .iter()
                .filter(|(a, b, _)| *a == i || *b == i)
                .map(|(_, _, k)| match k {
                    BondKind::Single => 2,
                    BondKind::Double => 4,
                    BondKind::Aromatic => 3,
                    _ => unreachable!(),
                })
                .sum::<u8>();
            let valence = if i == 0 {
                2 * (3 + charge) as u8
            } else if z == 6 {
                8
            } else {
                2
            };
            assert!(valence >= used && (valence - used) % 2 == 0);
            AtomV1 {
                id: format!("a{i}"),
                atomic_number: z,
                isotope: None,
                formal_charge: if i == 0 { charge } else { 0 },
                implicit_hydrogens: (valence - used) / 2,
                radical: RadicalState::None,
            }
        })
        .collect::<Vec<_>>();
    let mut components = vec![ComponentV1 {
        id: "molecule".into(),
        atoms: atoms.iter().map(|a| a.id.clone()).collect(),
        count: 1,
    }];
    if salt {
        atoms.push(AtomV1 {
            id: "chloride".into(),
            atomic_number: 17,
            isotope: None,
            formal_charge: -1,
            implicit_hydrogens: 0,
            radical: RadicalState::None,
        });
        components.push(ComponentV1 {
            id: "anion".into(),
            atoms: vec!["chloride".into()],
            count: 1,
        });
    }
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        bonds: edges
            .into_iter()
            .enumerate()
            .map(|(i, (a, b, kind))| BondV1 {
                id: format!("b{i}"),
                atoms: [atoms[a].id.clone(), atoms[b].id.clone()],
                kind,
                dative_direction: None,
            })
            .collect(),
        atoms,
        components,
        stereo: vec![],
        assumptions: vec![],
    }
}
fn input(name: &str, kind: Option<NameKind>) -> NameInput {
    NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
    }
}
fn options(kind: NameKind) -> NamingOptions {
    NamingOptions {
        language: NamingLanguage::English,
        kind,
    }
}
fn shuffled(g: &ChemicalGraphV1, seed: usize) -> ChemicalGraphV1 {
    let mut g = g.clone();
    let names = g
        .atoms
        .iter()
        .enumerate()
        .map(|(i, a)| {
            (
                a.id.clone(),
                format!("changed-{}", (i * 43 + seed * 17) % 997),
            )
        })
        .collect::<std::collections::BTreeMap<_, _>>();
    for a in &mut g.atoms {
        a.id = names[&a.id].clone();
    }
    for b in &mut g.bonds {
        b.atoms = [names[&b.atoms[0]].clone(), names[&b.atoms[1]].clone()];
    }
    for c in &mut g.components {
        c.atoms = c.atoms.iter().rev().map(|id| names[id].clone()).collect();
    }
    let n = g.atoms.len();
    g.atoms.sort_by_key(|a| a.id.clone());
    g.atoms.rotate_left(seed % n);
    g.bonds.reverse();
    g.components.reverse();
    g
}
#[test]
fn actual_halo_n_residues_compose_with_chain_ring_and_ionic_parent_plans() {
    for (arms, rings, halos, q, salt, name) in [
        (
            vec![arm(2, &[(2, 17)]), arm(2, &[(2, 17)])],
            0,
            vec![],
            0,
            false,
            "2-chloro-N-(2-chloroethyl)ethan-1-amine",
        ),
        (
            vec![arm(2, &[(2, 17)]), arm(3, &[])],
            0,
            vec![],
            0,
            false,
            "N-(2-chloroethyl)propan-1-amine",
        ),
        (
            vec![arm(3, &[]), arm(2, &[(2, 17)]), arm(2, &[(2, 17)])],
            0,
            vec![],
            0,
            false,
            "N,N-bis(2-chloroethyl)propan-1-amine",
        ),
        (
            vec![arm(2, &[(2, 17)]), arm(2, &[(2, 17)])],
            1,
            vec![],
            0,
            false,
            "N,N-bis(2-chloroethyl)aniline",
        ),
        (
            vec![arm(3, &[(3, 35)])],
            1,
            vec![],
            0,
            false,
            "N-(3-bromopropyl)aniline",
        ),
        (
            vec![arm(1, &[(1, 17)]), arm(3, &[])],
            0,
            vec![],
            0,
            false,
            "N-(chloromethyl)propan-1-amine",
        ),
        (
            vec![arm(2, &[(2, 9), (2, 9)]), arm(4, &[])],
            0,
            vec![],
            0,
            false,
            "N-(2,2-difluoroethyl)butan-1-amine",
        ),
        (
            vec![arm(2, &[(2, 17)])],
            1,
            vec![(0, 4, 17)],
            0,
            false,
            "4-chloro-N-(2-chloroethyl)aniline",
        ),
        (
            vec![arm(2, &[(2, 35)])],
            1,
            vec![(0, 4, 9)],
            0,
            false,
            "N-(2-bromoethyl)-4-fluoroaniline",
        ),
        (
            vec![arm(2, &[(2, 53)]), arm(4, &[])],
            0,
            vec![],
            0,
            false,
            "N-(2-iodoethyl)butan-1-amine",
        ),
        (
            vec![arm(2, &[(2, 17), (2, 17)]), arm(2, &[(2, 17), (2, 17)])],
            0,
            vec![],
            0,
            false,
            "2,2-dichloro-N-(2,2-dichloroethyl)ethan-1-amine",
        ),
        (
            vec![arm(2, &[(2, 17)]), arm(2, &[(2, 17)])],
            0,
            vec![],
            1,
            false,
            "2-chloro-N-(2-chloroethyl)ethan-1-aminium",
        ),
        (
            vec![arm(2, &[(2, 17)]), arm(2, &[(2, 17)]), arm(2, &[(2, 17)])],
            1,
            vec![],
            1,
            false,
            "N,N,N-tris(2-chloroethyl)anilinium",
        ),
        (
            vec![arm(3, &[]), arm(2, &[(2, 17)]), arm(2, &[(2, 17)])],
            0,
            vec![],
            1,
            true,
            "N,N-bis(2-chloroethyl)propan-1-aminium chloride",
        ),
    ] {
        let expected = target(&arms, rings, &halos, q, false, salt);
        expected.validate().unwrap();
        let p = name_to_structure(&input(name, Some(NameKind::Preferred)))
            .unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert!(
            p.graph.is_isomorphic_to(&expected).unwrap(),
            "independent full graph {name}"
        );
        for k in [false, true] {
            let g = target(&arms, rings, &halos, q, k, salt);
            for seed in 0..6 {
                assert_eq!(
                    structure_to_name(&shuffled(&g, seed), &options(NameKind::Preferred))
                        .unwrap_or_else(|e| panic!("{name}: {e:?}"))
                        .name,
                    name
                );
            }
        }
        let v2 = name_to_structure_v2(&input(name, Some(NameKind::Preferred))).unwrap();
        assert!(
            v2.graph
                .is_isomorphic_to(&ChemicalGraphV2::from_v1(&expected))
                .unwrap()
        );
        assert_eq!(
            structure_v2_to_name(
                &ChemicalGraphV2::from_v1(&expected),
                &options(NameKind::Preferred)
            )
            .unwrap()
            .name,
            name
        );
    }
}
#[test]
fn general_n_parent_methods_interpret_complete_structures_before_separate_pin_analysis() {
    for (general, arms, rings, q, pin) in [
        (
            "bis(2-chloroethyl)azane",
            vec![arm(2, &[(2, 17)]), arm(2, &[(2, 17)])],
            0,
            0,
            "2-chloro-N-(2-chloroethyl)ethan-1-amine",
        ),
        (
            "(2-chloroethyl)(propyl)azane",
            vec![arm(2, &[(2, 17)]), arm(3, &[])],
            0,
            0,
            "N-(2-chloroethyl)propan-1-amine",
        ),
        (
            "bis(2-chloroethyl)(propyl)azane",
            vec![arm(2, &[(2, 17)]), arm(2, &[(2, 17)]), arm(3, &[])],
            0,
            0,
            "N,N-bis(2-chloroethyl)propan-1-amine",
        ),
        (
            "(2-chloroethyl)(phenyl)azane",
            vec![arm(2, &[(2, 17)])],
            1,
            0,
            "N-(2-chloroethyl)aniline",
        ),
        (
            "bis(2-chloroethyl)amine",
            vec![arm(2, &[(2, 17)]), arm(2, &[(2, 17)])],
            0,
            0,
            "2-chloro-N-(2-chloroethyl)ethan-1-amine",
        ),
        (
            "ethyl(methyl)(propyl)azane",
            vec![arm(2, &[]), arm(1, &[]), arm(3, &[])],
            0,
            0,
            "N-ethyl-N-methylpropan-1-amine",
        ),
        ("diphenylazane", vec![], 2, 0, "N-phenylaniline"),
        ("(diphenyl)amine", vec![], 2, 0, "N-phenylaniline"),
        ("methylamine", vec![arm(1, &[])], 0, 0, "methanamine"),
        (
            "bis(2-chloroethyl)azanium",
            vec![arm(2, &[(2, 17)]), arm(2, &[(2, 17)])],
            0,
            1,
            "2-chloro-N-(2-chloroethyl)ethan-1-aminium",
        ),
        (
            "bis(2-chloroethyl)(propyl)azanium",
            vec![arm(2, &[(2, 17)]), arm(2, &[(2, 17)]), arm(3, &[])],
            0,
            1,
            "N,N-bis(2-chloroethyl)propan-1-aminium",
        ),
        (
            "tris(2-chloroethyl)(phenyl)ammonium",
            vec![arm(2, &[(2, 17)]), arm(2, &[(2, 17)]), arm(2, &[(2, 17)])],
            1,
            1,
            "N,N,N-tris(2-chloroethyl)anilinium",
        ),
    ] {
        let expected = target(&arms, rings, &[], q, false, false);
        let a = analyze_name(
            &input(general, Some(NameKind::Systematic)),
            &NameAnalysisOptions {
                context: NameInterpretationContext::Molecular,
                output_request: Some(NameKind::Preferred),
            },
        )
        .unwrap_or_else(|e| panic!("{general}: {e:?}"));
        assert!(
            a.parsed.graph.is_isomorphic_to(&expected).unwrap(),
            "{general}"
        );
        assert!(a.input_requirement.is_ok(), "{general}: {:?}", a.supplied);
        assert_eq!(
            a.supplied.designation,
            Some(english::general::NameDesignation::GeneralSystematic)
        );
        assert_eq!(a.requested_output.unwrap().unwrap().name, pin);
        assert!(name_to_structure(&input(general, Some(NameKind::Preferred))).is_err());
    }
}
#[test]
fn exact_n_child_maps_include_every_halo_atom_and_the_original_neutral_zero_h_site() {
    let g = target(
        &[arm(2, &[(2, 17)]), arm(2, &[(2, 17)])],
        1,
        &[],
        0,
        false,
        false,
    );
    let p = plan_neutral_amine_graph(&g).unwrap().unwrap();
    assert_eq!(p.graph(), &g);
    assert_eq!(
        g.atoms
            .iter()
            .find(|a| a.id == p.nitrogen())
            .unwrap()
            .implicit_hydrogens,
        0
    );
    let mut ids = p
        .parent()
        .graph()
        .atoms
        .iter()
        .map(|a| a.id.clone())
        .collect::<std::collections::BTreeSet<_>>();
    for child in p.nitrogen_children() {
        let english::plan::SubstituentStructure::Hydrocarbyl {
            atoms, branches, ..
        } = &child.structure
        else {
            panic!("carbon child missing")
        };
        ids.extend(atoms.iter().cloned());
        assert_eq!(branches.len(), 1);
        for b in branches {
            let english::plan::SubstituentStructure::Halogen { atom, .. } = &b.structure else {
                panic!("halo child missing")
            };
            ids.insert(atom.clone());
            assert!(
                g.bonds
                    .iter()
                    .any(|e| e.atoms.contains(&b.parent_atom) && e.atoms.contains(atom))
            );
        }
    }
    assert_eq!(ids, g.atoms.iter().map(|a| a.id.clone()).collect());
}
#[test]
fn joint_prefix_rules_resolve_old_parent_tie_without_changing_general_source_structure() {
    let g = target(&[arm(2, &[(2, 17)]), arm(2, &[])], 0, &[], 0, false, false);
    // P-45.2.1: chloro plus N-ethyl are two prefix substituents, while
    // N-(2-chloroethyl) is one. Prefix count precedes any locant comparison.
    // The complete independent graph is unchanged from the former tie test.
    let expected="2-chloro-N-ethylethan-1-amine";
    assert_eq!(structure_to_name(&g,&options(NameKind::Preferred)).unwrap().name,expected);
    let a = analyze_name(
        &input("(2-chloroethyl)(ethyl)azane", Some(NameKind::Systematic)),
        &NameAnalysisOptions {
            context: NameInterpretationContext::Molecular,
            output_request: Some(NameKind::Preferred),
        },
    )
    .unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
    assert!(a.input_requirement.is_ok());
    assert!(a.canonical.qualification_issue.is_none());
    assert_eq!(a.requested_output.unwrap().unwrap().name,expected);
}
#[test]
fn nonqualified_order_and_deprecated_parent_names_keep_structure_without_general_status() {
    for (name, arms) in [
        ("methyl(ethyl)azane", vec![arm(1, &[]), arm(2, &[])]),
        ("ethylmethylazane", vec![arm(2, &[]), arm(1, &[])]),
        ("diethylamine", vec![arm(2, &[]), arm(2, &[])]),
    ] {
        let expected = target(&arms, 0, &[], 0, false, false);
        let a = analyze_name(
            &input(name, Some(NameKind::Systematic)),
            &NameAnalysisOptions::default(),
        )
        .unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&expected).unwrap());
        assert_eq!(a.supplied.designation, None);
        assert!(a.input_requirement.is_err(), "{name}");
    }
    for bad in [
        "N,N-tris(2-chloroethyl)aniline",
        "N,N,N-tris(2-chloroethyl)aniline",
        "tetrakis(2-chloroethyl)azane",
        "N-(2-chloroethylaniline",
    ] {
        assert!(
            parse_organic_name(bad).is_err() || parse_organic_name(bad).unwrap().is_none(),
            "{bad}"
        );
    }
}

#[test]
fn wrong_multiplier_never_inherits_general_parent_or_counterion_qualification() {
    let halo = [arm(2, &[(2, 17)]), arm(2, &[(2, 17)])];
    let mut salt = target(&halo, 1, &[], 1, false, false);
    // Independently specified methanolate, including charge and all H.
    salt.atoms.extend([
        AtomV1 {
            id: "anion-C".into(),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 3,
        },
        AtomV1 {
            id: "anion-O".into(),
            atomic_number: 8,
            isotope: None,
            formal_charge: -1,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        },
    ]);
    salt.bonds.push(BondV1 {
        id: "anion-CO".into(),
        atoms: ["anion-C".into(), "anion-O".into()],
        kind: BondKind::Single,
        dative_direction: None,
    });
    salt.components.push(ComponentV1 {
        id: "methanolate".into(),
        atoms: vec!["anion-C".into(), "anion-O".into()],
        count: 1,
    });
    for (name, expected) in [
        (
            "di(2-chloroethyl)azane",
            target(&halo, 0, &[], 0, false, false),
        ),
        (
            "di(2-chloroethyl)azanium",
            target(&halo, 0, &[], 1, false, false),
        ),
        (
            "bis(ethyl)azane",
            target(&[arm(2, &[]), arm(2, &[])], 0, &[], 0, false, false),
        ),
        (
            "N,N-di(2-chloroethyl)aniline",
            target(&halo, 1, &[], 0, false, false),
        ),
        (
            "N,N-di(2-chloroethyl)benzenamine",
            target(&halo, 1, &[], 0, false, false),
        ),
        (
            "N,N-di(2-chloroethyl)anilinium",
            target(&halo, 1, &[], 1, false, false),
        ),
        (
            "N,N-di(2-chloroethyl)benzenaminium",
            target(&halo, 1, &[], 1, false, false),
        ),
        (
            "N,N-di(2-chloroethyl)benzenaminium methanolate",
            salt.clone(),
        ),
    ] {
        let a = analyze_name(
            &input(name, Some(NameKind::Systematic)),
            &NameAnalysisOptions::default(),
        )
        .unwrap();
        assert!(
            a.parsed.graph.is_isomorphic_to(&expected).unwrap(),
            "{name}"
        );
        assert_eq!(a.supplied.designation, None, "{name}");
        assert!(
            !a.parsed
                .warnings
                .iter()
                .any(|w| w.contains("source-permitted general form")),
            "{name}"
        );
        assert!(a.input_requirement.is_err(), "{name}");
    }
    for (name, expected) in [
        (
            "diethylazane",
            target(&[arm(2, &[]), arm(2, &[])], 0, &[], 0, false, false),
        ),
        (
            "N,N-bis(2-chloroethyl)benzenamine",
            target(&halo, 1, &[], 0, false, false),
        ),
        (
            "N,N-bis(2-chloroethyl)benzenaminium",
            target(&halo, 1, &[], 1, false, false),
        ),
        ("N,N-bis(2-chloroethyl)benzenaminium methanolate", salt),
    ] {
        let a = analyze_name(
            &input(name, Some(NameKind::Systematic)),
            &NameAnalysisOptions::default(),
        )
        .unwrap();
        assert!(
            a.parsed.graph.is_isomorphic_to(&expected).unwrap(),
            "{name}"
        );
        assert_eq!(
            a.supplied.designation,
            Some(english::general::NameDesignation::GeneralSystematic),
            "{name}"
        );
        assert!(a.input_requirement.is_ok(), "{name}");
    }
}

#[test]
fn general_parent_cannot_certify_out_of_order_n_and_carbon_prefix_units() {
    let cases = [
        (
            "N-methyl-N-propylbenzenamine",
            "N-propyl-N-methylbenzenamine",
            "N-methyl-N-propylaniline",
            target(&[arm(3, &[]), arm(1, &[])], 1, &[], 0, false, false),
        ),
        (
            "N-(2-bromoethyl)-4-fluorobenzenamine",
            "4-fluoro-N-(2-bromoethyl)benzenamine",
            "N-(2-bromoethyl)-4-fluoroaniline",
            target(&[arm(2, &[(2, 35)])], 1, &[(0, 4, 9)], 0, false, false),
        ),
        (
            "N-(2-chloroethyl)-N-(2,2-difluoroethyl)benzenamine",
            "N-(2,2-difluoroethyl)-N-(2-chloroethyl)benzenamine",
            "N-(2-chloroethyl)-N-(2,2-difluoroethyl)aniline",
            target(
                &[arm(2, &[(2, 17)]), arm(2, &[(2, 9), (2, 9)])],
                1,
                &[],
                0,
                false,
                false,
            ),
        ),
        (
            "N-(1-chloroethyl)-N-(2-chloroethyl)benzenamine",
            "N-(2-chloroethyl)-N-(1-chloroethyl)benzenamine",
            "N-(1-chloroethyl)-N-(2-chloroethyl)aniline",
            target(
                &[arm(2, &[(1, 17)]), arm(2, &[(2, 17)])],
                1,
                &[],
                0,
                false,
                false,
            ),
        ),
        (
            "N-ethyl-N,N-dimethylbenzenaminium",
            "N,N-dimethyl-N-ethylbenzenaminium",
            "N-ethyl-N,N-dimethylanilinium",
            target(
                &[arm(1, &[]), arm(1, &[]), arm(2, &[])],
                1,
                &[],
                1,
                false,
                false,
            ),
        ),
        (
            "4-bromo-N-(2-chloroethyl)-2-fluorobenzenamine",
            "N-(2-chloroethyl)-4-bromo-2-fluorobenzenamine",
            "4-bromo-N-(2-chloroethyl)-2-fluoroaniline",
            target(
                &[arm(2, &[(2, 17)])],
                1,
                &[(0, 4, 35), (0, 2, 9)],
                0,
                false,
                false,
            ),
        ),
        (
            "4-bromo-2-fluorobenzenamine",
            "2-fluoro-4-bromobenzenamine",
            "4-bromo-2-fluoroaniline",
            target(&[], 1, &[(0, 4, 35), (0, 2, 9)], 0, false, false),
        ),
        (
            "N-methyl-N-propylbenzenaminium chloride",
            "N-propyl-N-methylbenzenaminium chloride",
            "N-methyl-N-propylanilinium chloride",
            target(&[arm(3, &[]), arm(1, &[])], 1, &[], 1, false, true),
        ),
    ];
    for (good, bad, pin, g) in cases {
        for (name, qualified) in [(good, true), (bad, false)] {
            let a = analyze_name(
                &input(name, Some(NameKind::Systematic)),
                &NameAnalysisOptions::default(),
            )
            .unwrap();
            assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap(), "{name}");
            assert_eq!(
                a.supplied.designation,
                qualified.then_some(english::general::NameDesignation::GeneralSystematic),
                "{name}"
            );
            assert_eq!(a.input_requirement.is_ok(), qualified, "{name}");
            assert!(
                name_to_structure(&input(name, Some(NameKind::Preferred))).is_err(),
                "{name}"
            );
        }
        for seed in [0, 1, 7] {
            assert_eq!(
                structure_to_name(&shuffled(&g, seed), &options(NameKind::Preferred))
                    .unwrap()
                    .name,
                pin
            );
        }
    }
}

#[test]
fn interpretable_missing_or_dangling_n_separators_do_not_acquire_general_status() {
    for (good, bad, g) in [
        (
            "N-ethylpentafluoro-N-methylbenzenamine",
            "N-ethyl-pentafluoro-N-methylbenzenamine",
            target(
                &[arm(2, &[]), arm(1, &[])],
                1,
                &[(0, 2, 9), (0, 3, 9), (0, 4, 9), (0, 5, 9), (0, 6, 9)],
                0,
                false,
                false,
            ),
        ),
        (
            "N-(2-bromoethyl)pentafluoro-N-methylbenzenamine",
            "N-(2-bromoethyl)-pentafluoro-N-methylbenzenamine",
            target(
                &[arm(2, &[(2, 35)]), arm(1, &[])],
                1,
                &[(0, 2, 9), (0, 3, 9), (0, 4, 9), (0, 5, 9), (0, 6, 9)],
                0,
                false,
                false,
            ),
        ),
        (
            "N-ethyl-N-methylbenzenamine",
            "N-ethylN-methylbenzenamine",
            target(&[arm(2, &[]), arm(1, &[])], 1, &[], 0, false, false),
        ),
        (
            "N-ethyl-4-fluorobenzenamine",
            "N-ethyl4-fluorobenzenamine",
            target(&[arm(2, &[])], 1, &[(0, 4, 9)], 0, false, false),
        ),
        (
            "N-methylbenzenamine",
            "N-methyl-benzenamine",
            target(&[arm(1, &[])], 1, &[], 0, false, false),
        ),
        (
            "N-(2-bromoethyl)-4-fluorobenzenamine",
            "N-(2-bromoethyl)4-fluorobenzenamine",
            target(&[arm(2, &[(2, 35)])], 1, &[(0, 4, 9)], 0, false, false),
        ),
        (
            "N-ethyl-N,N-dimethylbenzenaminium",
            "N-ethylN,N-dimethylbenzenaminium",
            target(
                &[arm(2, &[]), arm(1, &[]), arm(1, &[])],
                1,
                &[],
                1,
                false,
                false,
            ),
        ),
        (
            "N-ethyl-N-methylbenzenaminium chloride",
            "N-ethylN-methylbenzenaminium chloride",
            target(&[arm(2, &[]), arm(1, &[])], 1, &[], 1, false, true),
        ),
    ] {
        for (name, qualified) in [(good, true), (bad, false)] {
            let a = analyze_name(
                &input(name, Some(NameKind::Systematic)),
                &NameAnalysisOptions::default(),
            )
            .unwrap();
            assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap(), "{name}");
            assert_eq!(
                a.supplied.designation,
                qualified.then_some(english::general::NameDesignation::GeneralSystematic),
                "{name}"
            );
            assert_eq!(a.input_requirement.is_ok(), qualified, "{name}");
        }
    }
}

#[test]
fn uniform_omission_waits_for_all_n_attachments_and_respects_actual_n_h_capacity() {
    let f = &[(0, 2, 9), (0, 3, 9), (0, 4, 9), (0, 5, 9), (0, 6, 9)];
    for (name, explicit, arms, charge, salt) in [
        (
            "pentafluoro-N,N-dimethylbenzenamine",
            "2,3,4,5,6-pentafluoro-N,N-dimethylbenzenamine",
            vec![arm(1, &[]), arm(1, &[])],
            0,
            false,
        ),
        (
            "pentafluoro-N,N,N-trimethylbenzenaminium",
            "2,3,4,5,6-pentafluoro-N,N,N-trimethylbenzenaminium",
            vec![arm(1, &[]), arm(1, &[]), arm(1, &[])],
            1,
            false,
        ),
        (
            "pentafluoro-N,N,N-trimethylbenzenaminium chloride",
            "2,3,4,5,6-pentafluoro-N,N,N-trimethylbenzenaminium chloride",
            vec![arm(1, &[]), arm(1, &[]), arm(1, &[])],
            1,
            true,
        ),
    ] {
        let expected = target(&arms, 1, f, charge, false, salt);
        assert_eq!(
            expected
                .atoms
                .iter()
                .find(|a| a.atomic_number == 7)
                .unwrap()
                .implicit_hydrogens,
            0
        );
        for word in [name, explicit] {
            let a = analyze_name(
                &input(word, Some(NameKind::Systematic)),
                &NameAnalysisOptions::default(),
            )
            .unwrap();
            assert!(
                a.parsed.graph.is_isomorphic_to(&expected).unwrap(),
                "{word}"
            );
            assert!(a.input_requirement.is_ok(), "{word}");
            assert_eq!(
                a.supplied.designation,
                Some(english::general::NameDesignation::GeneralSystematic),
                "{word}"
            );
        }
    }
    for (omitted, explicit, arms, charge) in [
        (
            "N-ethylpentafluorobenzenamine",
            "N-ethyl-2,3,4,5,6-pentafluorobenzenamine",
            vec![arm(2, &[])],
            0,
        ),
        (
            "N-(2-bromoethyl)pentafluorobenzenamine",
            "N-(2-bromoethyl)-2,3,4,5,6-pentafluorobenzenamine",
            vec![arm(2, &[(2, 35)])],
            0,
        ),
        (
            "pentafluoro-N,N-dimethylbenzenaminium",
            "2,3,4,5,6-pentafluoro-N,N-dimethylbenzenaminium",
            vec![arm(1, &[]), arm(1, &[])],
            1,
        ),
    ] {
        let ring_five = target(&arms, 1, f, charge, false, false);
        let mut n_f = ring_five.clone();
        let n = n_f.atoms.iter().position(|a| a.atomic_number == 7).unwrap();
        assert!(n_f.atoms[n].implicit_hydrogens > 0);
        let nitrogen = n_f.atoms[n].id.clone();
        let fluorine = n_f
            .atoms
            .iter()
            .rev()
            .find(|a| a.atomic_number == 9)
            .unwrap()
            .id
            .clone();
        let bond = n_f
            .bonds
            .iter_mut()
            .find(|b| b.atoms.contains(&fluorine))
            .unwrap();
        let index = usize::from(bond.atoms[0] == fluorine);
        let carbon = bond.atoms[index].clone();
        bond.atoms[index] = nitrogen;
        n_f.atoms[n].implicit_hydrogens -= 1;
        n_f.atoms
            .iter_mut()
            .find(|a| a.id == carbon)
            .unwrap()
            .implicit_hydrogens += 1;
        ring_five.validate().unwrap();
        n_f.validate().unwrap();
        assert!(!ring_five.is_isomorphic_to(&n_f).unwrap());
        assert_eq!(
            ring_five
                .atoms
                .iter()
                .map(|a| a.implicit_hydrogens as usize)
                .sum::<usize>(),
            n_f.atoms
                .iter()
                .map(|a| a.implicit_hydrogens as usize)
                .sum::<usize>()
        );
        assert!(
            ring_five
                .atoms
                .iter()
                .zip(&n_f.atoms)
                .all(|(a, b)| a.atomic_number == b.atomic_number
                    && a.formal_charge == b.formal_charge)
        );
        let a = analyze_name(
            &input(explicit, Some(NameKind::Systematic)),
            &NameAnalysisOptions::default(),
        )
        .unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&ring_five).unwrap());
        assert!(a.input_requirement.is_ok(), "{explicit}");
        if charge == 0 {
            assert!(matches!(
                parse_organic_name(omitted),
                Err(NamingFailure::Unsupported { .. })
            ));
        } else {
            assert!(matches!(
                english::ionic_plan::parse_ionic_name(omitted),
                Err(NamingFailure::Unsupported { .. })
            ));
        }
        assert!(
            name_to_structure(&input(omitted, None)).is_err(),
            "{omitted}"
        );
    }
}

#[test]
fn one_carbon_does_not_make_carbon_and_nitrogen_hydrogens_equivalent() {
    for (omitted, explicit, halo) in [
        ("chloromethanamine", "1-chloromethanamine", vec![(1, 17)]),
        (
            "dichloromethanamine",
            "1,1-dichloromethanamine",
            vec![(1, 17), (1, 17)],
        ),
    ] {
        let g = target(&[arm(1, &halo)], 0, &[], 0, false, false);
        let mut alternative = g.clone();
        let nitrogen = alternative.atoms[0].id.clone();
        let chlorine = alternative
            .atoms
            .iter()
            .find(|a| a.atomic_number == 17)
            .unwrap()
            .id
            .clone();
        let b = alternative
            .bonds
            .iter_mut()
            .find(|b| b.atoms.contains(&chlorine))
            .unwrap();
        let carbon_index = usize::from(b.atoms[0] == chlorine);
        let carbon = b.atoms[carbon_index].clone();
        b.atoms[carbon_index] = nitrogen;
        alternative.atoms[0].implicit_hydrogens -= 1;
        alternative
            .atoms
            .iter_mut()
            .find(|a| a.id == carbon)
            .unwrap()
            .implicit_hydrogens += 1;
        alternative.validate().unwrap();
        assert!(!g.is_isomorphic_to(&alternative).unwrap());
        assert_eq!(
            g.atoms
                .iter()
                .map(|a| a.implicit_hydrogens as usize)
                .sum::<usize>(),
            alternative
                .atoms
                .iter()
                .map(|a| a.implicit_hydrogens as usize)
                .sum::<usize>()
        );
        assert!(matches!(
            parse_organic_name(omitted),
            Err(NamingFailure::Unsupported { .. })
        ));
        assert!(name_to_structure(&input(omitted, None)).is_err());
        let parsed = name_to_structure(&input(explicit, Some(NameKind::Preferred))).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&g).unwrap());
        for seed in 0..6 {
            assert_eq!(
                structure_to_name(&shuffled(&g, seed), &options(NameKind::Preferred))
                    .unwrap()
                    .name,
                explicit
            );
        }
    }
}
