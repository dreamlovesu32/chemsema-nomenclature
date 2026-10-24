//! Independently specified C/N/halide connectivity; never parser-built targets.
use chemsema_nomenclature::english::ionic_plan::{
    AmineNSubstituentAst, parse_ionic_name, plan_ionic_graph,
};
use chemsema_nomenclature::graph::*;
use chemsema_nomenclature::{
    NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure, structure_to_name,
};

fn target(
    n: usize,
    site: usize,
    amino: &[usize],
    halo: &[(usize, u8)],
    counterion: Option<u8>,
) -> ChemicalGraphV1 {
    let mut elements = vec![6; n];
    let mut edges = (1..n).map(|i| (i - 1, i)).collect::<Vec<_>>();
    let charged_n = elements.len();
    elements.push(7);
    edges.push((site, charged_n));
    for &c in amino {
        edges.push((c, elements.len()));
        elements.push(7);
    }
    for &(c, z) in halo {
        edges.push((c, elements.len()));
        elements.push(z);
    }
    let organic_len = elements.len();
    if let Some(z) = counterion {
        elements.push(z);
    }
    let atoms = elements
        .iter()
        .enumerate()
        .map(|(i, &z)| {
            let degree = edges.iter().filter(|&&(a, b)| a == i || b == i).count() as u8;
            let (q, h) = if i == charged_n {
                (1, 3)
            } else if i == organic_len {
                (-1, 0)
            } else {
                (
                    0,
                    match z {
                        6 => 4 - degree,
                        7 => 3 - degree,
                        _ => 1 - degree,
                    },
                )
            };
            AtomV1 {
                id: format!("v{i}"),
                atomic_number: z,
                isotope: None,
                formal_charge: q,
                radical: RadicalState::None,
                implicit_hydrogens: h,
            }
        })
        .collect::<Vec<_>>();
    let mut components = vec![ComponentV1 {
        id: "organic-cation".into(),
        atoms: atoms[..organic_len].iter().map(|a| a.id.clone()).collect(),
        count: 1,
    }];
    if counterion.is_some() {
        components.push(ComponentV1 {
            id: "halide".into(),
            atoms: vec![format!("v{organic_len}")],
            count: 1,
        });
    }
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        components,
        bonds: edges
            .into_iter()
            .enumerate()
            .map(|(i, (a, b))| BondV1 {
                id: format!("e{i}"),
                atoms: [format!("v{a}"), format!("v{b}")],
                kind: BondKind::Single,
                dative_direction: None,
            })
            .collect(),
        stereo: vec![],
        assumptions: vec![],
    }
}
fn cases() -> Vec<(&'static str, ChemicalGraphV1)> {
    vec![
        ("methanaminium", target(1, 0, &[], &[], None)),
        ("methanaminium fluoride", target(1, 0, &[], &[], Some(9))),
        ("ethanaminium chloride", target(2, 0, &[], &[], Some(17))),
        ("propan-1-aminium bromide", target(3, 0, &[], &[], Some(35))),
        ("propan-2-aminium iodide", target(3, 1, &[], &[], Some(53))),
        (
            "2-chloroethan-1-aminium chloride",
            target(2, 0, &[], &[(1, 17)], Some(17)),
        ),
        (
            "2-aminoethan-1-aminium chloride",
            target(2, 0, &[1], &[], Some(17)),
        ),
        (
            "3-aminopropan-1-aminium bromide",
            target(3, 0, &[2], &[], Some(35)),
        ),
        (
            "2-amino-3-chloropropan-1-aminium chloride",
            target(3, 0, &[1], &[(2, 17)], Some(17)),
        ),
        ("4-aminobutan-2-aminium", target(4, 1, &[3], &[], None)),
    ]
}
#[test]
fn actual_primary_aminium_and_partial_polyamine_components_use_shared_parent_plan() {
    let rows = cases();
    if let Ok(path) = std::env::var("CHEMSEMA_AMINIUM_TARGET_EXPORT") {
        let values = rows
            .iter()
            .map(|(name, graph)| serde_json::json!({"name":name,"graph":graph}))
            .collect::<Vec<_>>();
        std::fs::write(path, serde_json::to_vec_pretty(&values).unwrap()).unwrap();
    }
    for (name, g) in rows {
        let original = g.clone();
        let plan = plan_ionic_graph(&g).unwrap().unwrap();
        assert_eq!(plan.graph(), &original);
        assert!(
            plan.cation_atoms()
                .iter()
                .any(|id| g.atoms.iter().any(|a| &a.id == id && a.formal_charge == 1))
        );
        for kind in [NameKind::Preferred, NameKind::Systematic] {
            let result = structure_to_name(
                &g,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind,
                },
            )
            .unwrap();
            assert_eq!(result.name, name);
            assert_eq!(result.kind, NameKind::Preferred);
            assert!(
                result
                    .decisions
                    .iter()
                    .any(|d| d.source_section == "P-73.1.2.1")
            );
        }
        let direct = parse_ionic_name(name).unwrap().unwrap();
        assert!(g.is_isomorphic_to(&direct.graph).unwrap(), "direct {name}");
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        assert!(g.is_isomorphic_to(&parsed.graph).unwrap(), "public {name}");
        assert_eq!(g, original);
    }
}
#[test]
fn charged_site_and_numbering_survive_arbitrary_storage_and_id_changes() {
    for (name, original) in cases() {
        for rotation in 0..original.atoms.len() {
            let mut g = original.clone();
            let ids = g
                .atoms
                .iter()
                .map(|a| {
                    (
                        a.id.clone(),
                        format!(
                            "independent_{}",
                            g.atoms.len() - g.atoms.iter().position(|x| x.id == a.id).unwrap()
                        ),
                    )
                })
                .collect::<std::collections::BTreeMap<_, _>>();
            for a in &mut g.atoms {
                a.id = ids[&a.id].clone();
            }
            for b in &mut g.bonds {
                b.atoms = [ids[&b.atoms[1]].clone(), ids[&b.atoms[0]].clone()];
            }
            for c in &mut g.components {
                for id in &mut c.atoms {
                    *id = ids[id].clone();
                }
                c.atoms.reverse();
            }
            g.atoms.rotate_left(rotation);
            g.atoms.swap(0, rotation);
            g.bonds.reverse();
            g.components.reverse();
            let result = structure_to_name(
                &g,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap();
            assert_eq!(result.name, name, "rotation{rotation}");
            let plan = plan_ionic_graph(&g).unwrap().unwrap();
            assert_eq!(plan.graph(), &g);
            for entry in plan.parent_numbering() {
                assert!(g.atoms.iter().any(|a| a.id == entry.atom));
            }
        }
    }
}
#[test]
fn ionic_attributes_and_stoichiometry_are_not_erased_by_primary_amine_recognition() {
    let original = target(2, 0, &[1], &[], Some(17));
    let mut wrong = original.clone();
    wrong.components[0].count = 2;
    assert!(plan_ionic_graph(&wrong).unwrap().is_none());
    let result = structure_to_name(
        &wrong,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    );
    assert!(
        result.is_err(),
        "unbalanced components must not reuse whole salt answer: {result:?}"
    );
    let mut isotope = original.clone();
    isotope.atoms[0].isotope = Some(13);
    assert!(plan_ionic_graph(&isotope).unwrap().is_none());
    assert!(
        structure_to_name(
            &isotope,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred
            }
        )
        .is_err()
    );
    let mut neutral = original.clone();
    neutral.atoms[2].formal_charge = 0;
    neutral.atoms[2].implicit_hydrogens = 2;
    assert!(plan_ionic_graph(&neutral).unwrap().is_none());
}

// N and every carbon/bond/H are constructed independently from arm lengths.
fn n_alkyl_target(arms: &[usize], halide: Option<u8>) -> ChemicalGraphV1 {
    let mut g = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: vec![AtomV1 {
            id: "real-N".into(),
            atomic_number: 7,
            isotope: None,
            formal_charge: 1,
            radical: RadicalState::None,
            implicit_hydrogens: 4 - arms.len() as u8,
        }],
        bonds: vec![],
        components: vec![],
        stereo: vec![],
        assumptions: vec![],
    };
    for (arm, &n) in arms.iter().enumerate() {
        let mut previous = "real-N".to_owned();
        for i in 0..n {
            let id = format!("arm-{arm}-carbon-{i}");
            g.atoms.push(AtomV1 {
                id: id.clone(),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: if i + 1 == n { 3 } else { 2 },
            });
            g.bonds.push(BondV1 {
                id: format!("arm-{arm}-bond-{i}"),
                atoms: [previous, id.clone()],
                kind: BondKind::Single,
                dative_direction: None,
            });
            previous = id;
        }
    }
    g.components.push(ComponentV1 {
        id: "actual-organic".into(),
        atoms: g.atoms.iter().map(|a| a.id.clone()).collect(),
        count: 1,
    });
    if let Some(z) = halide {
        g.atoms.push(AtomV1 {
            id: "counter-anion".into(),
            atomic_number: z,
            isotope: None,
            formal_charge: -1,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        });
        g.components.push(ComponentV1 {
            id: "actual-halide".into(),
            atoms: vec!["counter-anion".into()],
            count: 1,
        });
    }
    g
}
#[test]
fn secondary_tertiary_and_quaternary_nitrogen_preserve_actual_branches_and_parent_choice() {
    let rows = vec![
        (
            "N-methylmethanaminium chloride",
            n_alkyl_target(&[1, 1], Some(17)),
        ),
        (
            "N-methylethanaminium bromide",
            n_alkyl_target(&[1, 2], Some(35)),
        ),
        (
            "N,N-dimethylethanaminium iodide",
            n_alkyl_target(&[1, 2, 1], Some(53)),
        ),
        (
            "N,N,N-trimethylmethanaminium",
            n_alkyl_target(&[1, 1, 1, 1], None),
        ),
        (
            "N,N,N-trimethylmethanaminium iodide",
            n_alkyl_target(&[1, 1, 1, 1], Some(53)),
        ),
        ("N,N-diethylethanaminium", n_alkyl_target(&[2, 2, 2], None)),
        (
            "N-ethyl-N-propylbutan-1-aminium chloride",
            n_alkyl_target(&[2, 4, 3], Some(17)),
        ),
        (
            "N-ethyl-N-methylpropan-1-aminium bromide",
            n_alkyl_target(&[1, 3, 2], Some(35)),
        ),
        (
            "N,N,N-trimethylethanaminium chloride",
            n_alkyl_target(&[1, 1, 2, 1], Some(17)),
        ),
        (
            "N,N-di(tridecyl)tridecan-1-aminium",
            n_alkyl_target(&[13, 13, 13], None),
        ),
    ];
    if let Ok(path) = std::env::var("CHEMSEMA_N_ALKYL_TARGET_EXPORT") {
        std::fs::write(
            path,
            serde_json::to_vec_pretty(
                &rows
                    .iter()
                    .map(|(name, graph)| serde_json::json!({"name":name,"graph":graph}))
                    .collect::<Vec<_>>(),
            )
            .unwrap(),
        )
        .unwrap();
    }
    for (name, original) in rows {
        for reversed in [false, true] {
            let mut g = original.clone();
            if reversed {
                g.atoms.reverse();
                g.bonds.reverse();
                g.components.reverse();
                for b in &mut g.bonds {
                    b.atoms.swap(0, 1);
                }
            }
            let plan = plan_ionic_graph(&g).unwrap().unwrap();
            let n = g.atoms.iter().find(|a| a.atomic_number == 7).unwrap();
            assert_eq!(
                plan.nitrogen_substituents().len() + 1,
                (4 - n.implicit_hydrogens) as usize
            );
            for child in plan.nitrogen_substituents() {
                assert_eq!(child.parent_atom, n.id);
                assert!(g.bonds.iter().any(|b| b.atoms.contains(&child.parent_atom)
                    && b.atoms.contains(&child.attachment_atom)));
            }
            assert_eq!(plan.graph(), &g);
            let named = structure_to_name(
                &g,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap();
            assert_eq!(named.name, name);
            let back = name_to_structure(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap();
            assert!(g.is_isomorphic_to(&back.graph).unwrap(), "{name}");
        }
    }
}
#[test]
fn n_substitution_interpretation_does_not_require_the_supplied_parent_to_be_preferred() {
    let g = n_alkyl_target(&[1, 2], Some(17));
    let general = "N-ethylmethanaminium chloride";
    let direct = parse_ionic_name(general).unwrap().unwrap();
    assert_eq!(
        direct.nitrogen_substituents[0],
        AmineNSubstituentAst::Alkyl { carbons: 2 }
    );
    assert!(g.is_isomorphic_to(&direct.graph).unwrap());
    let result = name_to_structure(&NameInput {
        name: general.into(),
        language: NamingLanguage::English,
        kind: None,
    })
    .unwrap();
    assert!(g.is_isomorphic_to(&result.graph).unwrap());
    assert_eq!(result.canonical_name, "N-methylethanaminium chloride");
    assert!(
        name_to_structure(&NameInput {
            name: general.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred)
        })
        .is_err()
    );
    for invalid in [
        "N,N-trimethylmethanaminium",
        "N,N,N,N-tetramethylmethanaminium",
    ] {
        assert!(parse_ionic_name(invalid).is_err(), "{invalid}");
    }
}

#[test]
fn general_azanium_and_quaternary_ammonium_forms_have_direct_independent_structures() {
    use chemsema_nomenclature::english::general::NameDesignation;
    use chemsema_nomenclature::english::ionic_plan::analyze_ionic_name;
    for (name, g) in [
        ("methylazanium chloride", n_alkyl_target(&[1], Some(17))),
        (
            "ethyl(methyl)azanium bromide",
            n_alkyl_target(&[2, 1], Some(35)),
        ),
        (
            "ethyldi(methyl)azanium iodide",
            n_alkyl_target(&[2, 1, 1], Some(53)),
        ),
        (
            "tetramethylazanium iodide",
            n_alkyl_target(&[1, 1, 1, 1], Some(53)),
        ),
        (
            "tetramethylammonium iodide",
            n_alkyl_target(&[1, 1, 1, 1], Some(53)),
        ),
        ("triethylazanium", n_alkyl_target(&[2, 2, 2], None)),
        (
            "butyl(ethyl)(propyl)azanium chloride",
            n_alkyl_target(&[4, 2, 3], Some(17)),
        ),
    ] {
        let analysis = analyze_ionic_name(name).unwrap().unwrap();
        assert!(
            g.is_isomorphic_to(&analysis.parsed.graph).unwrap(),
            "{name}"
        );
        assert_eq!(
            analysis.supplied_designation,
            Some(NameDesignation::GeneralSystematic)
        );
        let back = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        })
        .unwrap();
        assert!(g.is_isomorphic_to(&back.graph).unwrap());
        assert!(
            name_to_structure(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred)
            })
            .is_err()
        );
    }
}

#[test]
fn complex_n_substitution_builds_actual_residues_without_a_false_count_error() {
    for (name, arms, halo_arms) in [
        (
            "N,N-bis(2-chloroethyl)propan-1-aminium chloride",
            vec![3, 2, 2],
            vec![1, 2],
        ),
        (
            "N,N,N-tris(2-chloroethyl)methanaminium chloride",
            vec![1, 2, 2, 2],
            vec![1, 2, 3],
        ),
    ] {
        // P-16.3.5/P-62.2.2/P-73: this formerly unsupported combination
        // now has an actual shared AST. Independently attach every C-Cl
        // bond; the supplied parent need not itself be the selected PIN.
        let mut expected = n_alkyl_target(&arms, Some(17));
        for arm in halo_arms {
            let carbon = format!("arm-{arm}-carbon-1");
            expected
                .atoms
                .iter_mut()
                .find(|a| a.id == carbon)
                .unwrap()
                .implicit_hydrogens -= 1;
            let id = format!("actual-halo-{arm}");
            expected.atoms.push(AtomV1 {
                id: id.clone(),
                atomic_number: 17,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 0,
            });
            expected.bonds.push(BondV1 {
                id: format!("actual-halo-bond-{arm}"),
                atoms: [carbon, id.clone()],
                kind: BondKind::Single,
                dative_direction: None,
            });
            expected.components[0].atoms.push(id);
        }
        let parsed = parse_ionic_name(name).unwrap().unwrap();
        assert!(expected.is_isomorphic_to(&parsed.graph).unwrap(), "{name}");
    }
}
