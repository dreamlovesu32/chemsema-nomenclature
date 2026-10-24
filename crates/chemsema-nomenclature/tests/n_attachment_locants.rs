//! Independent N-C root positions; no expected name parser builds these targets.
use chemsema_nomenclature::english::amine_plan::plan_neutral_amine_graph;
use chemsema_nomenclature::{graph::*, *};
type Arm = (usize, usize, Vec<(usize, u8)>); // count0 is a real phenyl ring
fn target(arms: &[Arm], charge: i16) -> ChemicalGraphV1 {
    let mut elements = vec![7];
    let mut edges = Vec::new();
    for (n, root, halo) in arms {
        let start = elements.len();
        let size = if *n == 0 { 6 } else { *n };
        elements.extend(vec![6; size]);
        edges.push((0, start + root - 1, BondKind::Single));
        for i in 1..size {
            edges.push((
                start + i - 1,
                start + i,
                if *n == 0 {
                    BondKind::Aromatic
                } else {
                    BondKind::Single
                },
            ));
        }
        if *n == 0 {
            edges.push((start + 5, start, BondKind::Aromatic));
        }
        for &(p, z) in halo {
            edges.push((start + p - 1, elements.len(), BondKind::Single));
            elements.push(z);
        }
    }
    let atoms = elements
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
                .sum::<usize>();
            let valence = if i == 0 {
                2 * (3 + charge) as usize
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
                implicit_hydrogens: ((valence - used) / 2) as u8,
                radical: RadicalState::None,
            }
        })
        .collect::<Vec<_>>();
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        bonds: edges
            .iter()
            .enumerate()
            .map(|(i, (a, b, k))| BondV1 {
                id: format!("b{i}"),
                atoms: [atoms[*a].id.clone(), atoms[*b].id.clone()],
                kind: *k,
                dative_direction: None,
            })
            .collect(),
        components: vec![ComponentV1 {
            id: "molecule".into(),
            atoms: atoms.iter().map(|a| a.id.clone()).collect(),
            count: 1,
        }],
        atoms,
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
fn options() -> NamingOptions {
    NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    }
}
#[test]
fn actual_middle_carbon_is_the_n_attachment_in_the_shared_plan() {
    for (arms, name) in [
        (
            vec![(3, 2, vec![]), (1, 1, vec![])],
            "N-methylpropan-2-amine",
        ),
        (
            vec![(0, 1, vec![]), (3, 2, vec![])],
            "N-(propan-2-yl)aniline",
        ),
        (
            vec![(0, 1, vec![]), (3, 2, vec![]), (3, 2, vec![])],
            "N,N-di(propan-2-yl)aniline",
        ),
    ] {
        let g = target(&arms, 0);
        g.validate().unwrap();
        let plan = plan_neutral_amine_graph(&g)
            .unwrap_or_else(|e| panic!("{name}: {e:?}"))
            .unwrap_or_else(|| panic!("no shared plan {name}"));
        assert_eq!(plan.graph(), &g);
        assert_eq!(plan.render().unwrap().name, name);
        assert_eq!(structure_to_name(&g, &options()).unwrap().name, name);
        let parsed = name_to_structure(&input(name, Some(NameKind::Preferred))).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&g).unwrap(), "{name}");
    }
}
#[test]
fn terminal_and_internal_attachment_are_real_constitutional_isomers() {
    let terminal = target(&[(0, 1, vec![]), (3, 1, vec![])], 0);
    let middle = target(&[(0, 1, vec![]), (3, 2, vec![])], 0);
    assert!(!terminal.is_isomorphic_to(&middle).unwrap());
    assert_eq!(
        terminal
            .atoms
            .iter()
            .map(|a| a.implicit_hydrogens as usize)
            .sum::<usize>(),
        middle
            .atoms
            .iter()
            .map(|a| a.implicit_hydrogens as usize)
            .sum::<usize>()
    );
    for (g, name) in [
        (terminal, "N-propylaniline"),
        (middle, "N-(propan-2-yl)aniline"),
    ] {
        assert_eq!(structure_to_name(&g, &options()).unwrap().name, name);
    }
}

fn shuffled(g: &ChemicalGraphV1, seed: usize) -> ChemicalGraphV1 {
    let mut g = g.clone();
    let ids = g
        .atoms
        .iter()
        .enumerate()
        .map(|(i, a)| (a.id.clone(), format!("node-{}", (i * 43 + seed * 17) % 997)))
        .collect::<std::collections::BTreeMap<_, _>>();
    for a in &mut g.atoms {
        a.id = ids[&a.id].clone();
    }
    for b in &mut g.bonds {
        b.atoms = [ids[&b.atoms[1]].clone(), ids[&b.atoms[0]].clone()];
    }
    for c in &mut g.components {
        c.atoms = c.atoms.iter().rev().map(|id| ids[id].clone()).collect();
    }
    g.atoms.sort_by_key(|a| a.id.clone());
    let n = g.atoms.len();
    g.atoms.rotate_left(seed % n);
    g.bonds.reverse();
    g
}

#[test]
fn root_locants_survive_charge_halo_multiplication_and_storage_changes() {
    let cases = [
        (
            vec![(3, 2, vec![]), (1, 1, vec![])],
            1,
            "N-methylpropan-2-aminium",
        ),
        (
            vec![
                (0, 1, vec![]),
                (3, 2, vec![]),
                (1, 1, vec![]),
                (1, 1, vec![]),
            ],
            1,
            "N,N-dimethyl-N-(propan-2-yl)anilinium",
        ),
        (
            vec![(0, 1, vec![]), (4, 2, vec![])],
            0,
            "N-(butan-2-yl)aniline",
        ),
        (
            vec![(0, 1, vec![]), (5, 3, vec![])],
            0,
            "N-(pentan-3-yl)aniline",
        ),
        (
            vec![(0, 1, vec![]), (3, 2, vec![(1, 17)])],
            0,
            "N-(1-chloropropan-2-yl)aniline",
        ),
        (
            vec![(0, 1, vec![]), (3, 2, vec![(1, 17)]), (3, 2, vec![(1, 17)])],
            0,
            "N,N-bis(1-chloropropan-2-yl)aniline",
        ),
        (
            vec![
                (0, 1, vec![]),
                (2, 1, vec![(1, 9), (1, 9), (2, 9), (2, 9), (2, 9)]),
            ],
            0,
            "N-(pentafluoroethyl)aniline",
        ),
    ];
    // Export these exact independently built targets only on explicit request.
    // Never overwrite a previous external-reference denominator.
    if let Ok(path) = std::env::var("CHEMSEMA_N_ROOT_TARGET_EXPORT") {
        let rows=cases.iter().enumerate().map(|(i,(arms,q,name))|
            serde_json::json!({"id":format!("r{:02}",i+1),"name":name,"graph":target(arms,*q)}))
            .collect::<Vec<_>>();
        let file = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(path)
            .unwrap();
        serde_json::to_writer_pretty(file, &rows).unwrap();
    }
    for (arms, q, name) in cases {
        let expected = target(&arms, q);
        expected.validate().unwrap();
        for seed in 0..6 {
            assert_eq!(
                structure_to_name(&shuffled(&expected, seed), &options())
                    .unwrap_or_else(|e| panic!("{name}: {e:?}"))
                    .name,
                name
            );
        }
        let p = name_to_structure(&input(name, Some(NameKind::Preferred)))
            .unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert!(p.graph.is_isomorphic_to(&expected).unwrap(), "{name}");
        let v2 = name_to_structure_v2(&input(name, Some(NameKind::Preferred))).unwrap();
        assert!(
            v2.graph
                .is_isomorphic_to(&ChemicalGraphV2::from_v1(&expected))
                .unwrap()
        );
    }
}

#[test]
fn general_root_spellings_have_real_structures_without_becoming_pin() {
    for (name, arms, pin) in [
        (
            "N-isopropylaniline",
            vec![(0, 1, vec![]), (3, 2, vec![])],
            "N-(propan-2-yl)aniline",
        ),
        (
            "N-(propan-1-yl)aniline",
            vec![(0, 1, vec![]), (3, 1, vec![])],
            "N-propylaniline",
        ),
        ("isopropylamine", vec![(3, 2, vec![])], "propan-2-amine"),
        ("(propan-2-yl)amine", vec![(3, 2, vec![])], "propan-2-amine"),
        (
            "methyl(propan-2-yl)azane",
            vec![(1, 1, vec![]), (3, 2, vec![])],
            "N-methylpropan-2-amine",
        ),
    ] {
        let expected = target(&arms, 0);
        let a = analyze_name(
            &input(name, Some(NameKind::Systematic)),
            &NameAnalysisOptions {
                context: NameInterpretationContext::Molecular,
                output_request: Some(NameKind::Preferred),
            },
        )
        .unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert!(
            a.parsed.graph.is_isomorphic_to(&expected).unwrap(),
            "{name}"
        );
        assert!(a.input_requirement.is_ok(), "{name}: {:?}", a.supplied);
        assert_eq!(
            a.supplied.designation,
            Some(english::general::NameDesignation::GeneralSystematic)
        );
        assert_eq!(a.requested_output.unwrap().unwrap().name, pin);
        assert!(
            name_to_structure(&input(name, Some(NameKind::Preferred))).is_err(),
            "{name}"
        );
    }
}

#[test]
fn incorrect_multiplier_or_enclosure_never_gains_qualification_from_general_mother() {
    for (name, arms) in [
        (
            "N,N-bis(propan-2-yl)benzenamine",
            vec![(0, 1, vec![]), (3, 2, vec![]), (3, 2, vec![])],
        ),
        (
            "N,N-di(1-chloropropan-2-yl)benzenamine",
            vec![(0, 1, vec![]), (3, 2, vec![(1, 17)]), (3, 2, vec![(1, 17)])],
        ),
        (
            "N-propan-2-ylbenzenamine",
            vec![(0, 1, vec![]), (3, 2, vec![])],
        ),
    ] {
        let a = analyze_name(
            &input(name, Some(NameKind::Systematic)),
            &NameAnalysisOptions::default(),
        )
        .unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert!(
            a.parsed.graph.is_isomorphic_to(&target(&arms, 0)).unwrap(),
            "{name}"
        );
        assert!(a.input_requirement.is_err(), "{name}: {:?}", a.supplied);
        assert_eq!(a.supplied.general_use, None, "{name}");
    }
}

fn add_single_atom(g: &mut ChemicalGraphV1, site: &str, z: u8, h: u8) {
    let id = format!("added-{}", g.atoms.len());
    g.atoms.push(AtomV1 {
        id: id.clone(),
        atomic_number: z,
        isotope: None,
        formal_charge: 0,
        implicit_hydrogens: h,
        radical: RadicalState::None,
    });
    g.bonds.push(BondV1 {
        id: format!("extra-{}", g.bonds.len()),
        atoms: [site.into(), id.clone()],
        kind: BondKind::Single,
        dative_direction: None,
    });
    g.components[0].atoms.push(id);
}

#[test]
fn same_root_aware_residue_composes_under_senior_phenol_and_silicon_parent() {
    for (arms, name) in [
        (
            vec![(0, 1, vec![]), (3, 2, vec![])],
            "4-[(propan-2-yl)amino]phenol",
        ),
        (
            vec![(0, 1, vec![]), (3, 2, vec![]), (3, 2, vec![])],
            "4-[di(propan-2-yl)amino]phenol",
        ),
        (
            vec![(0, 1, vec![]), (0, 1, vec![]), (3, 2, vec![])],
            "4-[N-(propan-2-yl)anilino]phenol",
        ),
    ] {
        let mut g = target(&arms, 0);
        g.atoms
            .iter_mut()
            .find(|a| a.id == "a4")
            .unwrap()
            .implicit_hydrogens -= 1;
        add_single_atom(&mut g, "a4", 8, 1);
        g.validate().unwrap();
        for seed in 0..6 {
            assert_eq!(
                structure_to_name(&shuffled(&g, seed), &options())
                    .unwrap_or_else(|e| panic!("{name}: {e:?}"))
                    .name,
                name
            );
        }
        let p = name_to_structure(&input(name, Some(NameKind::Preferred)))
            .unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert!(p.graph.is_isomorphic_to(&g).unwrap(), "{name}");
    }
    for (carbons, root, order, name) in [
        (3, 2, BondKind::Single, "chloro(propan-2-yl)silane"),
        (4, 2, BondKind::Single, "(butan-2-yl)(chloro)silane"),
        (3, 2, BondKind::Double, "chloro(propan-2-ylidene)silane"),
    ] {
        let mut g = target(&[(carbons, root, vec![])], 0);
        g.atoms[0].atomic_number = 14;
        // Replacing NH2 with SiH2Cl leaves the literal carbon target unchanged.
        add_single_atom(&mut g, "a0", 17, 0);
        if order == BondKind::Double {
            g.bonds[0].kind = BondKind::Double;
            g.atoms[0].implicit_hydrogens -= 1;
            g.atoms[root].implicit_hydrogens -= 1;
        }
        g.validate().unwrap();
        assert_eq!(structure_to_name(&g, &options()).unwrap().name, name);
        let p = name_to_structure(&input(name, Some(NameKind::Preferred)))
            .unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert!(p.graph.is_isomorphic_to(&g).unwrap(), "{name}");
    }
}

#[test]
fn partial_unlocanted_or_overfilled_residue_cannot_use_exhaustion_permission() {
    for name in [
        "N-(tetrafluoroethyl)aniline",
        "N-(chloroethyl)aniline",
        "N-(1,1,1,2,2,2-hexafluoroethyl)aniline",
        "N-(2,2-dichloropropan-2-yl)aniline",
        "N-(1-chloroisopropyl)aniline",
    ] {
        assert!(name_to_structure(&input(name, None)).is_err(), "{name}");
    }
}

#[test]
fn mononuclear_general_child_spelling_and_wrong_multiplication_keep_separate_status() {
    for (name, arms, qualified, pin) in [
        (
            "chloro(isopropyl)silane",
            vec![(3, 2, vec![])],
            true,
            "chloro(propan-2-yl)silane",
        ),
        (
            "chloro(propan-1-yl)silane",
            vec![(3, 1, vec![])],
            true,
            "chloro(propyl)silane",
        ),
        (
            "chlorobis(propan-2-yl)silane",
            vec![(3, 2, vec![]), (3, 2, vec![])],
            false,
            "chlorodi(propan-2-yl)silane",
        ),
    ] {
        let mut g = target(&arms, 0);
        g.atoms[0].atomic_number = 14;
        add_single_atom(&mut g, "a0", 17, 0);
        let a = analyze_name(
            &input(name, Some(NameKind::Systematic)),
            &NameAnalysisOptions {
                context: NameInterpretationContext::Molecular,
                output_request: Some(NameKind::Preferred),
            },
        )
        .unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap(), "{name}");
        assert_eq!(
            a.input_requirement.is_ok(),
            qualified,
            "{name}: {:?}",
            a.supplied
        );
        assert_eq!(a.requested_output.unwrap().unwrap().name, pin);
        assert!(
            name_to_structure(&input(name, Some(NameKind::Preferred))).is_err(),
            "{name}"
        );
    }
}
