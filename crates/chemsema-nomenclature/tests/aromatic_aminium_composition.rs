//! Independently constructed atoms/bonds, never a name-parser target factory.
use chemsema_nomenclature::{graph::*, *};

fn target(
    halo: &[(usize, u8)],
    branches: &[usize],
    charged: bool,
    anion: Option<u8>,
    kekule: bool,
) -> ChemicalGraphV1 {
    let mut atoms = (0..6)
        .map(|i| AtomV1 {
            id: format!("ring{i}"),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            implicit_hydrogens: if i == 0 || halo.iter().any(|(p, _)| *p == i + 1) {
                0
            } else {
                1
            },
            radical: RadicalState::None,
        })
        .collect::<Vec<_>>();
    let mut bonds = (0..6)
        .map(|i| BondV1 {
            id: format!("ring-b{i}"),
            atoms: [format!("ring{i}"), format!("ring{}", (i + 1) % 6)],
            kind: if !kekule {
                BondKind::Aromatic
            } else if i % 2 == 0 {
                BondKind::Double
            } else {
                BondKind::Single
            },
            dative_direction: None,
        })
        .collect::<Vec<_>>();
    atoms.push(AtomV1 {
        id: "n".into(),
        atomic_number: 7,
        isotope: None,
        formal_charge: i16::from(charged),
        implicit_hydrogens: if charged { 3 } else { 2 } - branches.len() as u8,
        radical: RadicalState::None,
    });
    bonds.push(BondV1 {
        id: "c-n".into(),
        atoms: ["ring0".into(), "n".into()],
        kind: BondKind::Single,
        dative_direction: None,
    });
    for (index, (position, z)) in halo.iter().enumerate() {
        let id = format!("halo{index}");
        atoms.push(AtomV1 {
            id: id.clone(),
            atomic_number: *z,
            isotope: None,
            formal_charge: 0,
            implicit_hydrogens: 0,
            radical: RadicalState::None,
        });
        bonds.push(BondV1 {
            id: format!("halo-b{index}"),
            atoms: [format!("ring{}", position - 1), id],
            kind: BondKind::Single,
            dative_direction: None,
        });
    }
    for (arm, length) in branches.iter().enumerate() {
        let mut previous = "n".to_owned();
        for carbon in 0..*length {
            let id = format!("arm{arm}-{carbon}");
            atoms.push(AtomV1 {
                id: id.clone(),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                implicit_hydrogens: if carbon + 1 == *length { 3 } else { 2 },
                radical: RadicalState::None,
            });
            bonds.push(BondV1 {
                id: format!("arm-b{arm}-{carbon}"),
                atoms: [previous, id.clone()],
                kind: BondKind::Single,
                dative_direction: None,
            });
            previous = id;
        }
    }
    let mut components = vec![ComponentV1 {
        id: "organic".into(),
        atoms: atoms.iter().map(|a| a.id.clone()).collect(),
        count: 1,
    }];
    if let Some(z) = anion {
        atoms.push(AtomV1 {
            id: "counterion".into(),
            atomic_number: z,
            isotope: None,
            formal_charge: -1,
            implicit_hydrogens: 0,
            radical: RadicalState::None,
        });
        components.push(ComponentV1 {
            id: "anion".into(),
            atoms: vec!["counterion".into()],
            count: 1,
        });
    }
    let g = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        components,
        stereo: vec![],
        assumptions: vec![],
    };
    g.validate().unwrap();
    g
}
fn input(name: &str, kind: Option<NameKind>) -> NameInput {
    NameInput {
        name: name.into(),
        kind,
        language: NamingLanguage::English,
    }
}
fn options() -> NamingOptions {
    NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    }
}
fn shuffled(g: &ChemicalGraphV1) -> ChemicalGraphV1 {
    let mut g = g.clone();
    let map = g
        .atoms
        .iter()
        .enumerate()
        .map(|(i, a)| (a.id.clone(), format!("changed-{}", (i * 13 + 7) % 997)))
        .collect::<std::collections::BTreeMap<_, _>>();
    for a in &mut g.atoms {
        a.id = map[&a.id].clone();
    }
    for b in &mut g.bonds {
        b.atoms = [map[&b.atoms[0]].clone(), map[&b.atoms[1]].clone()];
    }
    for c in &mut g.components {
        c.atoms = c.atoms.iter().map(|a| map[a].clone()).collect();
        c.atoms.reverse();
    }
    g.atoms.sort_by_key(|a| a.id.clone());
    g.atoms.rotate_left(3);
    g.bonds.reverse();
    g.components.reverse();
    g
}

#[test]
fn retained_aromatic_parent_and_ionic_n_children_compose_from_real_graphs() {
    let cases: [(&str, &[(usize, u8)], &[usize], bool, Option<u8>); 9] = [
        ("aniline", &[], &[], false, None),
        ("4-chloroaniline", &[(4, 17)], &[], false, None),
        (
            "2-bromo-4-fluoroaniline",
            &[(2, 35), (4, 9)],
            &[],
            false,
            None,
        ),
        ("anilinium chloride", &[], &[], true, Some(17)),
        ("N-methylanilinium bromide", &[], &[1], true, Some(35)),
        (
            "N,N,N-trimethylanilinium iodide",
            &[],
            &[1, 1, 1],
            true,
            Some(53),
        ),
        (
            "4-chloro-N,N-dimethylanilinium chloride",
            &[(4, 17)],
            &[1, 1],
            true,
            Some(17),
        ),
        (
            "N-ethyl-4-fluoroanilinium bromide",
            &[(4, 9)],
            &[2],
            true,
            Some(35),
        ),
        ("N-icosylanilinium iodide", &[], &[20], true, Some(53)),
    ];
    for (name, halos, branches, charged, anion) in cases {
        let aromatic = target(halos, branches, charged, anion, false);
        let parsed = name_to_structure(&input(name, Some(NameKind::Preferred)))
            .unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert!(
            parsed.graph.is_isomorphic_to(&aromatic).unwrap(),
            "{name}: independent complete graph"
        );
        for kekule in [false, true] {
            let g = target(halos, branches, charged, anion, kekule);
            for g in [g.clone(), shuffled(&g)] {
                let named =
                    structure_to_name(&g, &options()).unwrap_or_else(|e| panic!("{name}: {e:?}"));
                assert_eq!(named.name, name, "{name}: k={kekule}");
                assert!(
                    named
                        .decisions
                        .iter()
                        .any(|d| d.source_section.contains("P-62")),
                    "{name}"
                );
            }
        }
    }
}

#[test]
fn general_aromatic_spelling_has_its_own_status_and_never_admits_a_pin_alias() {
    use english::general::NameDesignation as D;
    for (general, pin, branches, charged, anion) in [
        ("benzenamine", "aniline", vec![], false, None),
        (
            "4-chlorobenzenamine",
            "4-chloroaniline",
            vec![],
            false,
            None,
        ),
        (
            "benzenaminium chloride",
            "anilinium chloride",
            vec![],
            true,
            Some(17),
        ),
        (
            "methyl(phenyl)azanium bromide",
            "N-methylanilinium bromide",
            vec![1],
            true,
            Some(35),
        ),
        (
            "icosyl(phenyl)azanium iodide",
            "N-icosylanilinium iodide",
            vec![20],
            true,
            Some(53),
        ),
        (
            "trimethyl(phenyl)ammonium iodide",
            "N,N,N-trimethylanilinium iodide",
            vec![1, 1, 1],
            true,
            Some(53),
        ),
        (
            "4-chloro-N,N-dimethylbenzenaminium chloride",
            "4-chloro-N,N-dimethylanilinium chloride",
            vec![1, 1],
            true,
            Some(17),
        ),
    ] {
        let halos = if general.starts_with("4-chloro") {
            vec![(4, 17)]
        } else {
            vec![]
        };
        let g = target(&halos, &branches, charged, anion, false);
        let a = analyze_name(
            &input(general, Some(NameKind::Systematic)),
            &NameAnalysisOptions {
                context: NameInterpretationContext::Molecular,
                output_request: Some(NameKind::Preferred),
            },
        )
        .unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
        assert!(a.input_requirement.is_ok());
        assert_eq!(a.supplied.designation, Some(D::GeneralSystematic));
        assert_eq!(a.requested_output.unwrap().unwrap().name, pin);
        assert!(name_to_structure(&input(general, Some(NameKind::Preferred))).is_err());
    }
    let base = analyze_name(
        &input("aniline", Some(NameKind::Retained)),
        &NameAnalysisOptions::default(),
    )
    .unwrap();
    assert_eq!(base.supplied.designation, Some(D::RetainedPreferred));
    assert_eq!(base.supplied.is_retained, Some(true));
    assert!(base.input_requirement.is_ok());
}

#[test]
fn v2_and_standalone_cation_use_the_same_real_aromatic_component_plan() {
    let g = target(&[(4, 17)], &[1, 1], true, None, false);
    let named = structure_v2_to_name(&ChemicalGraphV2::from_v1(&g), &options()).unwrap();
    assert_eq!(named.name, "4-chloro-N,N-dimethylanilinium");
    let p = name_to_structure_v2(&input(&named.name, Some(NameKind::Preferred))).unwrap();
    assert!(
        p.graph
            .is_isomorphic_to(&ChemicalGraphV2::from_v1(&g))
            .unwrap()
    );
}

#[test]
fn ionic_mapping_keeps_the_original_zero_h_nitrogen_and_every_n_child_atom() {
    let g = target(&[(4, 17)], &[1, 1, 1], true, Some(35), false);
    let p = english::ionic_plan::plan_ionic_graph(&g).unwrap().unwrap();
    assert_eq!(p.graph(), &g);
    assert_eq!(p.parent_numbering().len(), 6);
    assert!(
        p.parent_numbering()
            .iter()
            .all(|n| n.atom.starts_with("ring"))
    );
    assert_eq!(p.nitrogen_substituents().len(), 3);
    for s in p.nitrogen_substituents() {
        assert_eq!(s.parent_atom, "n");
        assert!(
            g.bonds
                .iter()
                .any(|b| b.atoms.contains(&s.parent_atom) && b.atoms.contains(&s.attachment_atom))
        );
    }
    let n = p.graph().atoms.iter().find(|a| a.id == "n").unwrap();
    assert_eq!((n.formal_charge, n.implicit_hydrogens), (1, 0));
    assert_eq!(
        p.render(NameKind::Preferred).unwrap().name,
        "4-chloro-N,N,N-trimethylanilinium bromide"
    );
}

#[test]
fn aromatic_cation_composes_with_existing_organic_and_counted_inorganic_anions() {
    let mut acetate = target(&[], &[1, 1], true, None, false);
    for (id, z, q, h) in [
        ("ac-m", 6, 0, 3),
        ("ac-c", 6, 0, 0),
        ("ac-o", 8, 0, 0),
        ("ac-negative", 8, -1, 0),
    ] {
        acetate.atoms.push(AtomV1 {
            id: id.into(),
            atomic_number: z,
            isotope: None,
            formal_charge: q,
            implicit_hydrogens: h,
            radical: RadicalState::None,
        });
    }
    for (id, a, b, kind) in [
        ("ac-b1", "ac-m", "ac-c", BondKind::Single),
        ("ac-b2", "ac-c", "ac-o", BondKind::Double),
        ("ac-b3", "ac-c", "ac-negative", BondKind::Single),
    ] {
        acetate.bonds.push(BondV1 {
            id: id.into(),
            atoms: [a.into(), b.into()],
            kind,
            dative_direction: None,
        });
    }
    acetate.components.push(ComponentV1 {
        id: "acetate".into(),
        atoms: ["ac-m", "ac-c", "ac-o", "ac-negative"]
            .into_iter()
            .map(str::to_owned)
            .collect(),
        count: 1,
    });
    let parsed = name_to_structure(&input(
        "N,N-dimethylanilinium acetate",
        Some(NameKind::Preferred),
    ))
    .unwrap();
    assert!(parsed.graph.is_isomorphic_to(&acetate).unwrap());
    assert_eq!(
        structure_to_name(&shuffled(&acetate), &options())
            .unwrap()
            .name,
        "N,N-dimethylanilinium acetate"
    );
    let mut sulfate = target(&[], &[], true, None, false);
    sulfate.components[0].count = 2;
    for (id, z, q) in [
        ("s", 16, 0),
        ("o1", 8, 0),
        ("o2", 8, 0),
        ("o3", 8, -1),
        ("o4", 8, -1),
    ] {
        sulfate.atoms.push(AtomV1 {
            id: id.into(),
            atomic_number: z,
            isotope: None,
            formal_charge: q,
            implicit_hydrogens: 0,
            radical: RadicalState::None,
        });
    }
    for (id, kind) in [
        ("o1", BondKind::Double),
        ("o2", BondKind::Double),
        ("o3", BondKind::Single),
        ("o4", BondKind::Single),
    ] {
        sulfate.bonds.push(BondV1 {
            id: format!("s-{id}"),
            atoms: ["s".into(), id.into()],
            kind,
            dative_direction: None,
        });
    }
    sulfate.components.push(ComponentV1 {
        id: "sulfate".into(),
        atoms: ["s", "o1", "o2", "o3", "o4"]
            .into_iter()
            .map(str::to_owned)
            .collect(),
        count: 1,
    });
    assert_eq!(
        structure_to_name(&shuffled(&sulfate), &options())
            .unwrap()
            .name,
        "bis(anilinium) sulfate"
    );
    assert!(
        name_to_structure(&input("bis(anilinium) sulfate", None))
            .unwrap()
            .graph
            .is_isomorphic_to(&sulfate)
            .unwrap()
    );
}
