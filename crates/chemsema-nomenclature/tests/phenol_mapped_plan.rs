//! Literal independent graphs for a phenol mother and mapped N/C/halo children.
use chemsema_nomenclature::english::{
    organic_parser::parse_organic_name,
    plan::{ParentFamily, plan_organic_graph},
};
use chemsema_nomenclature::{graph::*, *};
type Arm = (usize, Vec<(usize, u8)>);
fn make(elements: &[u8], edges: &[(usize, usize, BondKind)]) -> ChemicalGraphV1 {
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
                    _ => panic!("independent domain"),
                })
                .sum::<usize>();
            let total = match z {
                6 => 8,
                7 => 6,
                8 => 4,
                _ => 2,
            };
            assert!(used <= total && (total - used) % 2 == 0);
            AtomV1 {
                id: format!("a{i}"),
                atomic_number: z,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: ((total - used) / 2) as u8,
            }
        })
        .collect::<Vec<_>>();
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        bonds: edges
            .iter()
            .enumerate()
            .map(|(i, (a, b, kind))| BondV1 {
                id: format!("b{i}"),
                atoms: [atoms[*a].id.clone(), atoms[*b].id.clone()],
                kind: *kind,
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
fn target(halo: &[(usize, u8)], amines: &[(usize, Vec<Arm>)], kekule: bool) -> ChemicalGraphV1 {
    let mut elements = vec![6; 6];
    elements.push(8);
    let ring_kind = |i| {
        if kekule {
            if i % 2 == 0 {
                BondKind::Double
            } else {
                BondKind::Single
            }
        } else {
            BondKind::Aromatic
        }
    };
    let mut edges = (0..6)
        .map(|i| (i, (i + 1) % 6, ring_kind(i)))
        .collect::<Vec<_>>();
    edges.push((0, 6, BondKind::Single));
    for &(p, z) in halo {
        edges.push((p - 1, elements.len(), BondKind::Single));
        elements.push(z);
    }
    for (p, arms) in amines {
        let n = elements.len();
        elements.push(7);
        edges.push((p - 1, n, BondKind::Single));
        for (size, child_halo) in arms {
            let start = elements.len();
            let count = if *size == 0 { 6 } else { *size };
            elements.extend(vec![6; count]);
            edges.push((n, start, BondKind::Single));
            for i in 1..count {
                edges.push((
                    start + i - 1,
                    start + i,
                    if *size == 0 {
                        ring_kind(i - 1)
                    } else {
                        BondKind::Single
                    },
                ));
            }
            if *size == 0 {
                edges.push((start + 5, start, ring_kind(5)));
            }
            for &(q, z) in child_halo {
                edges.push((start + q - 1, elements.len(), BondKind::Single));
                elements.push(z);
            }
        }
    }
    make(&elements, &edges)
}
fn cases() -> Vec<(&'static str, Vec<(usize, u8)>, Vec<(usize, Vec<Arm>)>)> {
    let m = (1, vec![]);
    let e = (2, vec![]);
    let ph = (0, vec![]);
    vec![
        ("phenol", vec![], vec![]),
        ("2-bromophenol", vec![(2, 35)], vec![]),
        ("3-aminophenol", vec![], vec![(3, vec![])]),
        (
            "4-(dimethylamino)phenol",
            vec![],
            vec![(4, vec![m.clone(), m.clone()])],
        ),
        (
            "3-(N-methylanilino)phenol",
            vec![],
            vec![(3, vec![ph.clone(), m.clone()])],
        ),
        ("3-anilinophenol", vec![], vec![(3, vec![ph.clone()])]),
        (
            "2-[ethyl(methyl)amino]phenol",
            vec![],
            vec![(2, vec![e.clone(), m.clone()])],
        ),
        (
            "2-[(2-chloroethyl)(methyl)amino]phenol",
            vec![],
            vec![(2, vec![(2, vec![(2, 17)]), m.clone()])],
        ),
        (
            "3-chloro-5-(methylamino)phenol",
            vec![(3, 17)],
            vec![(5, vec![m.clone()])],
        ),
        (
            "3-chloro-5-(N-methylanilino)phenol",
            vec![(3, 17)],
            vec![(5, vec![ph.clone(), m.clone()])],
        ),
        (
            "2,4-bis(methylamino)phenol",
            vec![],
            vec![(2, vec![m.clone()]), (4, vec![m.clone()])],
        ),
        (
            "2-amino-4-(dimethylamino)phenol",
            vec![],
            vec![(2, vec![]), (4, vec![m.clone(), m.clone()])],
        ),
        (
            "pentafluorophenol",
            (2..=6).map(|p| (p, 9)).collect(),
            vec![],
        ),
        (
            "2,6-dibromo-4-(N-methylanilino)phenol",
            vec![(2, 35), (6, 35)],
            vec![(4, vec![ph.clone(), m.clone()])],
        ),
        ("4-(N-ethylanilino)phenol", vec![], vec![(4, vec![ph, e])]),
        (
            "2,4-bis(dimethylamino)phenol",
            vec![],
            vec![(2, vec![m.clone(), m.clone()]), (4, vec![m.clone(), m])],
        ),
    ]
}
fn shuffled(g: &ChemicalGraphV1, seed: usize) -> ChemicalGraphV1 {
    let mut g = g.clone();
    let map = g
        .atoms
        .iter()
        .enumerate()
        .map(|(i, a)| {
            (
                a.id.clone(),
                format!("changed-{}", (i * 37 + seed * 19) % 997),
            )
        })
        .collect::<std::collections::BTreeMap<_, _>>();
    for a in &mut g.atoms {
        a.id = map[&a.id].clone();
    }
    for b in &mut g.bonds {
        b.atoms = [map[&b.atoms[0]].clone(), map[&b.atoms[1]].clone()];
    }
    for c in &mut g.components {
        c.atoms = c.atoms.iter().rev().map(|a| map[a].clone()).collect();
    }
    g.atoms.sort_by_key(|a| a.id.clone());
    let len = g.atoms.len();
    g.atoms.rotate_left(seed % len);
    g.bonds.reverse();
    g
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
#[test]
fn phenol_and_real_n_residues_use_one_mapped_parent_and_direct_inverse() {
    for (name, halo, amines) in cases() {
        let expected = target(&halo, &amines, false);
        let parsed = parse_organic_name(name)
            .unwrap_or_else(|e| panic!("direct {name}: {e:?}"))
            .unwrap_or_else(|| panic!("direct {name}"));
        assert!(
            parsed.graph.is_isomorphic_to(&expected).unwrap(),
            "direct target {name}"
        );
        let public = name_to_structure(&input(name, Some(NameKind::Preferred)))
            .unwrap_or_else(|e| panic!("public {name}: {e:?}"));
        assert!(
            public.graph.is_isomorphic_to(&expected).unwrap(),
            "public target {name}"
        );
        for kekule in [false, true] {
            for seed in 0..6 {
                let g = shuffled(&target(&halo, &amines, kekule), seed);
                g.validate().unwrap();
                let plan = plan_organic_graph(&g)
                    .unwrap()
                    .unwrap_or_else(|| panic!("mapped {name}"));
                let mapped = plan.structure.unwrap();
                assert_eq!(mapped.parent_family(), ParentFamily::PhenolParent);
                assert_eq!(mapped.graph(), &g);
                assert_eq!(mapped.render().unwrap().name, name, "mapped {name}");
                assert_eq!(
                    structure_to_name(&g, &options(NameKind::Preferred))
                        .unwrap()
                        .name,
                    name
                );
                assert_eq!(
                    structure_v2_to_name(
                        &ChemicalGraphV2::from_v1(&g),
                        &options(NameKind::Systematic)
                    )
                    .unwrap()
                    .name,
                    name
                );
            }
        }
    }
    // Explicit development export only. The provider receives structure, not
    // the expected name; default tests have no filesystem side effects.
    if let Some(path) = std::env::var_os("CHEMSEMA_PHENOL_TARGET_EXPORT") {
        assert!(
            !std::path::Path::new(&path).exists(),
            "preserve earlier target evidence"
        );
        let targets = cases().into_iter().enumerate().map(|(i,(name,halo,amines))|
            serde_json::json!({"id":format!("p{:02}",i+1),"name":name,"graph":target(&halo,&amines,false)}))
            .collect::<Vec<_>>();
        std::fs::write(path, serde_json::to_vec_pretty(&targets).unwrap()).unwrap();
    }
}
#[test]
fn supplied_phenol_prefix_status_keeps_real_graph_and_is_not_masked() {
    let m = (1, vec![]);
    let e = (2, vec![]);
    let ph = (0, vec![]);
    for (word, expected, qualified) in [
        (
            "3-[methyl(phenyl)amino]phenol",
            target(&[], &[(3, vec![m.clone(), ph.clone()])], false),
            true,
        ),
        (
            "3-(phenylamino)phenol",
            target(&[], &[(3, vec![ph.clone()])], false),
            true,
        ),
        (
            "2,4-bis(methylazanyl)phenol",
            target(&[], &[(2, vec![m.clone()]), (4, vec![m.clone()])], false),
            true,
        ),
        (
            "2,4-di(methylamino)phenol",
            target(&[], &[(2, vec![m.clone()]), (4, vec![m.clone()])], false),
            false,
        ),
        (
            "2-(ethyl(methyl)amino)phenol",
            target(&[], &[(2, vec![e, m.clone()])], false),
            false,
        ),
        (
            "5-(N-methylanilino)-3-chlorophenol",
            target(&[(3, 17)], &[(5, vec![ph, m])], false),
            false,
        ),
    ] {
        let a = analyze_name(
            &input(word, Some(NameKind::Systematic)),
            &NameAnalysisOptions::default(),
        )
        .unwrap_or_else(|e| panic!("{word}: {e:?}"));
        assert!(
            a.parsed.graph.is_isomorphic_to(&expected).unwrap(),
            "{word}"
        );
        assert_eq!(a.input_requirement.is_ok(), qualified, "{word}");
        if !qualified {
            assert!(a.supplied.designation.is_none(), "{word}");
        }
    }
}
#[test]
fn retained_preferred_phenol_and_true_aromatic_topology_are_distinct_properties() {
    use chemsema_nomenclature::english::general::NameDesignation;
    for kind in [
        NameKind::Preferred,
        NameKind::Systematic,
        NameKind::Retained,
    ] {
        let a = analyze_name(
            &input("phenol", Some(kind)),
            &NameAnalysisOptions::default(),
        )
        .unwrap();
        assert!(a.input_requirement.is_ok());
        assert_eq!(
            a.supplied.designation,
            Some(NameDesignation::RetainedPreferred)
        );
    }
    let mut edges = (1..6)
        .map(|i| (i - 1, i, BondKind::Single))
        .collect::<Vec<_>>();
    edges.push((0, 6, BondKind::Single));
    let chain = make(&[6, 6, 6, 6, 6, 6, 8], &edges);
    assert_eq!(
        plan_organic_graph(&chain)
            .unwrap()
            .unwrap()
            .structure
            .unwrap()
            .parent_family(),
        ParentFamily::SaturatedCarbonChain
    );
    assert_eq!(
        structure_to_name(&chain, &options(NameKind::Preferred))
            .unwrap()
            .name,
        "hexan-1-ol"
    );
    edges.push((5, 0, BondKind::Single));
    // P-63.1.2: saturated cyclic alcohol is now a real supported
    // consumer. Its actual family/name must remain distinct from phenol.
    let saturated=make(&[6,6,6,6,6,6,8],&edges);
    let planned=plan_organic_graph(&saturated).unwrap().unwrap().structure.unwrap();
    assert_eq!(planned.parent_family(),ParentFamily::SaturatedCarbonRing);
    assert_eq!(planned.render().unwrap().name,"cyclohexanol");
    assert_eq!(structure_to_name(&saturated,&options(NameKind::Preferred)).unwrap().name,"cyclohexanol");
}

#[test]
fn senior_acid_keeps_phenolic_oh_and_n_children_as_mapped_prefixes() {
    // Literal cross-family target: COOH at ring1, Br at3, N(Me)(Ph) at4,
    // OH at5. Neither nomenclature direction constructs the target.
    let make_target = |kekule| {
        let g = target(&[(3, 35)], &[(4, vec![(0, vec![]), (1, vec![])])], kekule);
        let mut elements = g.atoms.iter().map(|a| a.atomic_number).collect::<Vec<_>>();
        let mut edges = g
            .bonds
            .iter()
            .map(|b| {
                (
                    g.atoms.iter().position(|a| a.id == b.atoms[0]).unwrap(),
                    g.atoms.iter().position(|a| a.id == b.atoms[1]).unwrap(),
                    b.kind,
                )
            })
            .collect::<Vec<_>>();
        let oh = edges
            .iter_mut()
            .find(|(a, b, _)| (*a == 0 && *b == 6) || (*b == 0 && *a == 6))
            .unwrap();
        *oh = (4, 6, BondKind::Single);
        let acid = elements.len();
        elements.extend([6, 8, 8]);
        edges.extend([
            (0, acid, BondKind::Single),
            (acid, acid + 1, BondKind::Double),
            (acid, acid + 2, BondKind::Single),
        ]);
        make(&elements, &edges)
    };
    let name = "3-bromo-5-hydroxy-4-(N-methylanilino)benzoic acid";
    let parsed = name_to_structure(&input(name, Some(NameKind::Preferred))).unwrap();
    assert!(parsed.graph.is_isomorphic_to(&make_target(false)).unwrap());
    for kekule in [false, true] {
        for seed in 0..6 {
            let g = shuffled(&make_target(kekule), seed);
            let mapped = plan_organic_graph(&g).unwrap().unwrap().structure.unwrap();
            assert_eq!(mapped.parent_family(), ParentFamily::BenzoicParent);
            assert_eq!(mapped.graph(), &g);
            assert_eq!(
                structure_to_name(&g, &options(NameKind::Preferred))
                    .unwrap()
                    .name,
                name
            );
            assert_eq!(
                structure_v2_to_name(&ChemicalGraphV2::from_v1(&g), &options(NameKind::Preferred))
                    .unwrap()
                    .name,
                name
            );
        }
    }
}
