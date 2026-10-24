//! Source-backed independent parent/residue structures; no name parser creates targets.
use chemsema_nomenclature::english::organic_parser::parse_mononuclear_name;
use chemsema_nomenclature::english::plan::plan_organic_graph;
use chemsema_nomenclature::english::{general::NameDesignation, name_p61_3_2_hetero_halogen};
use chemsema_nomenclature::graph::*;
use chemsema_nomenclature::{
    NameInput, NameKind, NamingFailure, NamingLanguage, NamingOptions, name_to_structure,
    structure_to_name,
};

fn molecule(elements: &[u8], edges: &[(usize, usize, BondKind)]) -> ChemicalGraphV1 {
    let atoms = elements
        .iter()
        .enumerate()
        .map(|(i, &z)| {
            let capacity = match z {
                5 | 13 | 31 | 49 | 81 | 83 => 3,
                6 | 14 | 32 | 50 | 82 => 4,
                9 | 17 | 35 | 53 => 1,
                _ => panic!("target element"),
            };
            let bonded = edges
                .iter()
                .filter(|(a, b, _)| *a == i || *b == i)
                .map(|(_, _, k)| match k {
                    BondKind::Single => 2,
                    BondKind::Double => 4,
                    BondKind::Triple => 6,
                    BondKind::Aromatic => 3,
                    _ => panic!("target bond"),
                })
                .sum::<u8>();
            assert!(bonded <= 2 * capacity && (2 * capacity - bonded) % 2 == 0);
            AtomV1 {
                id: format!("a{i}"),
                atomic_number: z,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: (2 * capacity - bonded) / 2,
            }
        })
        .collect::<Vec<_>>();
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "molecule".into(),
            atoms: atoms.iter().map(|a| a.id.clone()).collect(),
            count: 1,
        }],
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
        atoms,
        stereo: vec![],
        assumptions: vec![],
    }
}

fn shuffled(graph: &ChemicalGraphV1) -> ChemicalGraphV1 {
    let mut g = graph.clone();
    for (i, a) in g.atoms.iter_mut().enumerate() {
        let old = a.id.clone();
        a.id = format!("z{}", 100 - i);
        for b in &mut g.bonds {
            for id in &mut b.atoms {
                if *id == old {
                    *id = a.id.clone();
                }
            }
        }
        for c in &mut g.components {
            for id in &mut c.atoms {
                if *id == old {
                    *id = a.id.clone();
                }
            }
        }
    }
    g.atoms.sort_by_key(|a| {
        a.id.bytes()
            .fold(0u32, |x, b| x.wrapping_mul(131).wrapping_add(u32::from(b)))
            % 13
    });
    g.bonds.reverse();
    for bond in &mut g.bonds {
        bond.atoms.swap(0, 1);
    }
    g
}

#[test]
fn parent_residues_join_without_whole_molecule_answers_or_generator_admission() {
    let s = BondKind::Single;
    let cases = [
        (
            "trichloro(iodomethyl)silane",
            molecule(
                &[14, 17, 17, 17, 6, 53],
                &[(0, 1, s), (0, 2, s), (0, 3, s), (0, 4, s), (4, 5, s)],
            ),
        ),
        (
            "difluoro(methylidene)germane",
            molecule(
                &[32, 9, 9, 6],
                &[(0, 1, s), (0, 2, s), (0, 3, BondKind::Double)],
            ),
        ),
        (
            "chloro(ethylidene)silane",
            molecule(
                &[14, 17, 6, 6],
                &[(0, 1, s), (0, 2, BondKind::Double), (2, 3, s)],
            ),
        ),
        (
            "chloro(ethylidyne)silane",
            molecule(
                &[14, 17, 6, 6],
                &[(0, 1, s), (0, 2, BondKind::Triple), (2, 3, s)],
            ),
        ),
        (
            "(2-bromoethyl)(chloro)(methyl)silane",
            molecule(
                &[14, 6, 6, 35, 17, 6],
                &[(0, 1, s), (1, 2, s), (2, 3, s), (0, 4, s), (0, 5, s)],
            ),
        ),
        (
            "bromobis(2-chloroethyl)silane",
            molecule(
                &[14, 35, 6, 6, 17, 6, 6, 17],
                &[
                    (0, 1, s),
                    (0, 2, s),
                    (2, 3, s),
                    (3, 4, s),
                    (0, 5, s),
                    (5, 6, s),
                    (6, 7, s),
                ],
            ),
        ),
    ];
    // Optional offline reference export of these exact independent graphs;
    // default tests have no external or filesystem dependency.
    if let Ok(path) = std::env::var("CHEMSEMA_MONONUCLEAR_TARGET_EXPORT") {
        let rows = cases
            .iter()
            .map(|(name, graph)| serde_json::json!({"name":name,"graph":graph}))
            .collect::<Vec<_>>();
        std::fs::write(path, serde_json::to_vec_pretty(&rows).unwrap()).unwrap();
    }
    for (name, target) in cases {
        for graph in [target.clone(), shuffled(&target)] {
            let plan = plan_organic_graph(&graph).unwrap().unwrap();
            let mapped = plan.structure.unwrap();
            assert_eq!(mapped.numbering().len(), 1);
            assert_eq!(mapped.render().unwrap().name, name);
            assert_eq!(name_p61_3_2_hetero_halogen(&graph).unwrap().name, name);
            assert_eq!(
                structure_to_name(
                    &graph,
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
        let direct = parse_mononuclear_name(name).unwrap().unwrap();
        assert!(
            target.is_isomorphic_to(&direct.graph).unwrap(),
            "{name}: direct AST"
        );
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        assert!(
            target.is_isomorphic_to(&parsed.graph).unwrap(),
            "{name}: public inverse"
        );
    }
}

#[test]
fn mononuclear_domains_distinguish_preselected_parents_general_al_family_and_organic_pin() {
    let s = BondKind::Single;
    // P-61.3.2.1 parent vocabulary, independently supplied element/valence targets.
    for (z, parent) in [
        (5, "borane"),
        (13, "alumane"),
        (31, "gallane"),
        (49, "indigane"),
        (81, "thallane"),
        (14, "silane"),
        (32, "germane"),
        (50, "stannane"),
        (82, "plumbane"),
        (83, "bismuthane"),
    ] {
        for carbon in [false, true] {
            let mut elements = vec![z, 35, 17];
            let mut edges = vec![(0, 1, s), (0, 2, s)];
            if carbon {
                elements.push(6);
                edges.push((0, 3, s));
            }
            let target = molecule(&elements, &edges);
            let name = format!(
                "bromo(chloro){}{parent}",
                if carbon { "(methyl)" } else { "" }
            );
            let designation = if !carbon {
                NameDesignation::Preselected
            } else if [13, 31, 49, 81].contains(&z) {
                NameDesignation::GeneralSystematic
            } else {
                NameDesignation::Preferred
            };
            let request = if designation == NameDesignation::Preferred {
                NameKind::Preferred
            } else {
                NameKind::Systematic
            };
            let named = structure_to_name(
                &target,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: request,
                },
            )
            .unwrap();
            assert_eq!(named.name, name);
            assert_eq!(named.iupac_designation(), Some(designation));
            let parsed = name_to_structure(&NameInput {
                name: name.clone(),
                language: NamingLanguage::English,
                kind: Some(request),
            })
            .unwrap();
            assert!(target.is_isomorphic_to(&parsed.graph).unwrap());
            assert_eq!(parsed.iupac_designation(), Some(designation));
            if designation != NameDesignation::Preferred {
                assert!(
                    structure_to_name(
                        &target,
                        &NamingOptions {
                            language: NamingLanguage::English,
                            kind: NameKind::Preferred
                        }
                    )
                    .is_err()
                );
                assert!(
                    name_to_structure(&NameInput {
                        name,
                        language: NamingLanguage::English,
                        kind: Some(NameKind::Preferred)
                    })
                    .is_err()
                );
            }
        }
    }
}

#[test]
fn mononuclear_ast_rejects_chemical_overfill_and_preserves_unsupported_graph_fields() {
    let s = BondKind::Single;
    let target = molecule(&[14, 35, 17], &[(0, 1, s), (0, 2, s)]);
    let mut labelled = target.clone();
    labelled.atoms[1].isotope = Some(81);
    assert!(plan_organic_graph(&labelled).unwrap().is_none());
    assert!(name_p61_3_2_hetero_halogen(&labelled).is_err());
    let mut extra = target.clone();
    extra.atoms.push(AtomV1 {
        id: "extra".into(),
        atomic_number: 6,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 4,
    });
    extra.components[0].atoms.push("extra".into());
    assert!(
        name_p61_3_2_hetero_halogen(&extra).is_err(),
        "a local parent must not discard another molecule"
    );
    assert!(parse_mononuclear_name("tetrachloro(methyl)silane").is_err());
    assert!(
        parse_mononuclear_name("chloro(dimethyl)borane").is_err(),
        "outer count cannot be moved inside the component"
    );
    assert!(
        matches!(
            parse_mononuclear_name("chloromethylsilane"),
            Err(NamingFailure::Ambiguous { .. })
        ),
        "group boundary is chemical semantics"
    );
    // P-16.5 permits unambiguous general omission. Parsing it is separate
    // from granting it preferred-form status under the public request.
    let general = parse_mononuclear_name("bromochlorosilane")
        .unwrap()
        .unwrap();
    assert!(target.is_isomorphic_to(&general.graph).unwrap());
    let parsed = name_to_structure(&NameInput {
        name: "bromochlorosilane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Systematic),
    })
    .unwrap();
    // P-12.2/.4: input status is stored separately from selected preselection.
    assert_eq!(
        parsed.iupac_designation(),
        Some(NameDesignation::Preselected)
    );
    let analyzed = chemsema_nomenclature::analyze_name(
        &NameInput {
            name: "bromochlorosilane".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        },
        &chemsema_nomenclature::NameAnalysisOptions::default(),
    )
    .unwrap();
    assert_eq!(
        analyzed.supplied.designation,
        Some(NameDesignation::GeneralSystematic)
    );
    assert!(analyzed.input_requirement.is_ok());
    assert!(target.is_isomorphic_to(&analyzed.parsed.graph).unwrap());
    assert!(
        name_to_structure(&NameInput {
            name: "bromochlorosilane".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred)
        })
        .is_err()
    );
}

#[test]
fn nonstandard_parent_and_descriptor_domains_are_not_flattened_into_the_standard_plan() {
    use chemsema_nomenclature::english::specialized::name_p67_1_2_borane_silane_halide;
    let s = BondKind::Single;
    let base = molecule(&[14, 17, 6], &[(0, 1, s), (0, 2, s)]);
    let mut isotope = base.clone();
    isotope.atoms[2].isotope = Some(13);
    isotope.assumptions.push(GraphAssumptionV1 {
        code: "iupac-p8-parent-selection".into(),
        detail: None,
    });
    assert!(
        name_p67_1_2_borane_silane_halide(&isotope).is_err(),
        "public helper must not drop carbon-13 through a control marker"
    );
    let mut lambda = base.clone();
    lambda.atoms[0].implicit_hydrogens = 0;
    for i in 0..4 {
        let id = format!("extra-cl{i}");
        lambda.atoms.push(AtomV1 {
            id: id.clone(),
            atomic_number: 17,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        });
        lambda.bonds.push(BondV1 {
            id: format!("extra-b{i}"),
            atoms: ["a0".into(), id.clone()],
            kind: s,
            dative_direction: None,
        });
        lambda.components[0].atoms.push(id);
    }
    lambda.validate().unwrap();
    assert!(
        plan_organic_graph(&lambda).unwrap().is_none(),
        "P-21.1.2 lambda domain is not an invalid standard-parent molecule"
    );
}

#[test]
fn actual_parent_prefix_groups_control_enclosure_and_preselected_status() {
    let s = BondKind::Single;
    for (name, target, designation) in [
        (
            "bromo(chloro)silane",
            molecule(&[14, 35, 17], &[(0, 1, s), (0, 2, s)]),
            NameDesignation::Preselected,
        ),
        (
            "chloro(methyl)silane",
            molecule(&[14, 17, 6], &[(0, 1, s), (0, 2, s)]),
            NameDesignation::Preferred,
        ),
        (
            "chlorodi(methyl)borane",
            molecule(&[5, 17, 6, 6], &[(0, 1, s), (0, 2, s), (0, 3, s)]),
            NameDesignation::Preferred,
        ),
        (
            "dichlorodi(methyl)silane",
            molecule(
                &[14, 17, 17, 6, 6],
                &[(0, 1, s), (0, 2, s), (0, 3, s), (0, 4, s)],
            ),
            NameDesignation::Preferred,
        ),
    ] {
        assert_eq!(name_p61_3_2_hetero_halogen(&target).unwrap().name, name);
        let plan = plan_organic_graph(&target)
            .unwrap()
            .unwrap_or_else(|| panic!("missing mapped parent for {name}"));
        assert_eq!(plan.structure.unwrap().render().unwrap().name, name);
        let kind = if designation == NameDesignation::Preferred {
            NameKind::Preferred
        } else {
            NameKind::Systematic
        };
        let named = structure_to_name(
            &target,
            &NamingOptions {
                language: NamingLanguage::English,
                kind,
            },
        )
        .unwrap();
        assert_eq!(named.name, name);
        assert_eq!(named.iupac_designation(), Some(designation));
        if designation == NameDesignation::Preselected {
            assert!(
                structure_to_name(
                    &target,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind: NameKind::Preferred
                    }
                )
                .is_err()
            );
        }
    }
}

#[test]
fn retained_phenyl_group_composes_in_forward_and_direct_inverse_halide_paths() {
    use chemsema_nomenclature::english::specialized::{
        name_p67_1_2_borane_silane_halide, parse_p67_1_2_borane_silane_halide,
    };
    let s = BondKind::Single;
    for (name, parent, halogens, rings) in [
        ("bromo(chloro)(phenyl)borane", 5, vec![35, 17], 1),
        ("dichlorodi(phenyl)silane", 14, vec![17, 17], 2),
    ] {
        let mut elements = vec![parent];
        let mut edges = vec![];
        for z in halogens {
            edges.push((0, elements.len(), s));
            elements.push(z);
        }
        for _ in 0..rings {
            let start = elements.len();
            elements.extend([6; 6]);
            edges.push((0, start, s));
            for i in 0..6 {
                edges.push((start + i, start + (i + 1) % 6, BondKind::Aromatic));
            }
        }
        let target = molecule(&elements, &edges);
        for graph in [target.clone(), shuffled(&target)] {
            assert_eq!(name_p67_1_2_borane_silane_halide(&graph).unwrap(), name);
            assert_eq!(
                structure_to_name(
                    &graph,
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
        assert!(
            target
                .is_isomorphic_to(&parse_p67_1_2_borane_silane_halide(name).unwrap())
                .unwrap()
        );
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        assert!(target.is_isomorphic_to(&parsed.graph).unwrap());
    }
}
