use chemsema_nomenclature::english::general::NameDesignation;
use chemsema_nomenclature::english::name_oxygen_compound;
use chemsema_nomenclature::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1,
    GraphAssumptionV1, RadicalState,
};
use chemsema_nomenclature::{
    NameInput, NameKind, NamingFailure, NamingLanguage, NamingOptions, name_to_structure,
    structure_to_name,
};

fn atom(id: &str, element: u8, charge: i16, hydrogens: u8) -> AtomV1 {
    AtomV1 {
        id: id.into(),
        atomic_number: element,
        isotope: None,
        formal_charge: charge,
        radical: RadicalState::None,
        implicit_hydrogens: hydrogens,
    }
}

fn graph(atoms: Vec<AtomV1>, edges: Vec<(usize, usize, BondKind)>) -> ChemicalGraphV1 {
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        bonds: edges
            .into_iter()
            .enumerate()
            .map(|(i, (a, b, kind))| BondV1 {
                id: format!("bond-{i}"),
                atoms: [atoms[a].id.clone(), atoms[b].id.clone()],
                kind,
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

// Independent atom/bond construction: neither naming direction creates the target graph.
fn benzene_polyol(positions: &[usize]) -> ChemicalGraphV1 {
    let mut atoms = (0..6)
        .map(|i| {
            atom(
                &format!("ring-{i}"),
                6,
                0,
                u8::from(!positions.contains(&i)),
            )
        })
        .collect::<Vec<_>>();
    let mut edges = (0..6)
        .map(|i| (i, (i + 1) % 6, BondKind::Aromatic))
        .collect::<Vec<_>>();
    for &position in positions {
        edges.push((position, atoms.len(), BondKind::Single));
        atoms.push(atom(&format!("hydroxy-{position}"), 8, 0, 1));
    }
    graph(atoms, edges)
}

fn options(kind: NameKind) -> NamingOptions {
    NamingOptions {
        language: NamingLanguage::English,
        kind,
    }
}

#[test]
fn cyclic_salt_fixture_tag_is_not_a_structure_match() {
    let mut target = graph(
        (0..7)
            .map(|i| atom(&format!("cyclo-{i}"), 6, 0, 2))
            .collect(),
        (0..7).map(|i| (i, (i + 1) % 7, BondKind::Single)).collect(),
    );
    let control = structure_to_name(&target, &options(NameKind::Preferred)).unwrap();
    target.assumptions.push(GraphAssumptionV1 {
        code: "iupac-p63-8-2-cyclic-salt-heterocycle-fixture".into(),
        detail: Some("nonchemical source metadata".into()),
    });
    assert!(chemsema_nomenclature::english::name_p63_8_2_cyclic_salt_heterocycle(&target).is_err());
    assert_eq!(
        structure_to_name(&target, &options(NameKind::Preferred))
            .unwrap()
            .name,
        control.name
    );
}

#[test]
fn cyclic_salt_source_template_requires_the_actual_germanium_spiro_graph() {
    // P-63.8.2, PDF p.548: Ge is bonded to four O atoms; each pair forms
    // O-C-C-O-Ge fused to a six-carbon benzene ring. No name parser creates this target.
    let mut atoms = vec![atom("germanium", 32, 0, 0)];
    atoms.extend((0..4).map(|i| atom(&format!("oxygen-{i}"), 8, 0, 0)));
    let mut edges = (1..=4)
        .map(|i| (0, i, BondKind::Single))
        .collect::<Vec<_>>();
    for ring in 0..2 {
        let base = atoms.len();
        atoms.extend((0..6).map(|i| atom(&format!("ring-{ring}-{i}"), 6, 0, u8::from(i > 1))));
        edges.push((1 + ring * 2, base, BondKind::Single));
        edges.push((2 + ring * 2, base + 1, BondKind::Single));
        edges.extend((0..6).map(|i| {
            (
                base + i,
                base + (i + 1) % 6,
                if i % 2 == 0 {
                    BondKind::Double
                } else {
                    BondKind::Single
                },
            )
        }));
    }
    let target = graph(atoms, edges);
    let named =
        chemsema_nomenclature::english::name_p63_8_2_cyclic_salt_heterocycle(&target).unwrap();
    assert_eq!(named.name, "2,2′-spirobi[[1,3,2]benzodioxagermole]");
    let parsed =
        chemsema_nomenclature::english::parse_p63_8_2_cyclic_salt_heterocycle_name(&named.name)
            .unwrap();
    assert!(target.is_isomorphic_to(&parsed.graph).unwrap());
    let mut changed = target.clone();
    changed.atoms[0].atomic_number = 14;
    assert!(
        chemsema_nomenclature::english::name_p63_8_2_cyclic_salt_heterocycle(&changed).is_err()
    );
}

fn visit_permutations(values: &mut [usize], start: usize, visit: &mut impl FnMut(&[usize])) {
    if start == values.len() {
        visit(values);
    } else {
        for i in start..values.len() {
            values.swap(start, i);
            visit_permutations(values, start + 1, visit);
            values.swap(start, i);
        }
    }
}

#[test]
fn benzene_diol_locants_follow_bonds_under_all_ring_storage_permutations() {
    // P-63.1.1.2, PDF p. 526: three independently drawn positional isomers.
    for (positions, expected) in [
        ([0, 1], "benzene-1,2-diol"),
        ([0, 2], "benzene-1,3-diol"),
        ([0, 3], "benzene-1,4-diol"),
    ] {
        let original = benzene_polyol(&positions);
        original.validate().unwrap();
        let mut count = 0;
        visit_permutations(&mut [0, 1, 2, 3, 4, 5], 0, &mut |order| {
            let mut changed = original.clone();
            changed.atoms = order
                .iter()
                .map(|&i| original.atoms[i].clone())
                .chain(original.atoms[6..].iter().cloned())
                .collect();
            changed.bonds.reverse();
            assert_eq!(
                name_oxygen_compound(&changed).unwrap().name,
                expected,
                "{order:?}"
            );
            count += 1;
        });
        assert_eq!(count, 720);
        let mut changed = original.clone();
        changed.atoms.swap(1, 3);
        assert_eq!(
            structure_to_name(&changed, &options(NameKind::Preferred))
                .unwrap()
                .name,
            expected
        );
    }
}

#[test]
fn parsed_tetramethylammonium_is_real_or_explicitly_unsupported() {
    let expected = graph(
        vec![
            atom("N", 7, 1, 0),
            atom("C1", 6, 0, 3),
            atom("C2", 6, 0, 3),
            atom("C3", 6, 0, 3),
            atom("C4", 6, 0, 3),
        ],
        (1..=4).map(|i| (0, i, BondKind::Single)).collect(),
    );
    expected.validate().unwrap();
    match name_to_structure(&NameInput {
        name: "N,N,N-trimethylmethanaminium".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    }) {
        Ok(parsed) => assert!(
            parsed.graph.is_isomorphic_to(&expected).unwrap(),
            "a successful parse must contain the independently specified N+ and four carbon atoms"
        ),
        Err(NamingFailure::Unsupported { .. }) => {}
        Err(other) => panic!("unexpected failure: {other:?}"),
    }
}

#[test]
fn fixture_metadata_cannot_turn_methane_into_a_cation_or_hide_its_identity() {
    let plain = graph(vec![atom("carbon", 6, 0, 4)], vec![]);
    let expected = structure_to_name(&plain, &options(NameKind::Preferred)).unwrap();
    for code in [
        "iupac-p73-1-2-1-cationic-suffix-fixture",
        "unrelated-source-tag",
    ] {
        let mut tagged = plain.clone();
        tagged.assumptions.push(GraphAssumptionV1 {
            code: code.into(),
            detail: None,
        });
        assert_eq!(
            structure_to_name(&tagged, &options(NameKind::Preferred))
                .unwrap()
                .name,
            expected.name
        );
    }
}

#[test]
fn retained_pins_satisfy_both_requests_and_preserve_independent_properties() {
    let phenol = benzene_polyol(&[0]);
    let acid = graph(
        vec![
            atom("methyl", 6, 0, 3),
            atom("carbonyl", 6, 0, 0),
            atom("oxo", 8, 0, 0),
            atom("hydroxy", 8, 0, 1),
        ],
        vec![
            (0, 1, BondKind::Single),
            (1, 2, BondKind::Double),
            (1, 3, BondKind::Single),
        ],
    );
    for (target, name) in [(phenol, "phenol"), (acid, "acetic acid")] {
        for kind in [NameKind::Preferred, NameKind::Retained] {
            let named = structure_to_name(&target, &options(kind)).unwrap();
            assert_eq!(named.name, name);
            assert_eq!(
                named.iupac_designation(),
                Some(NameDesignation::RetainedPreferred)
            );
            assert_eq!(named.is_retained_name(), Some(true));
            let parsed = name_to_structure(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(kind),
            })
            .unwrap();
            assert!(parsed.graph.is_isomorphic_to(&target).unwrap());
            assert_eq!(
                parsed.iupac_designation(),
                Some(NameDesignation::RetainedPreferred)
            );
            assert_eq!(parsed.is_retained_name(), Some(true));
        }
    }
}

#[test]
fn general_retained_ketone_is_not_promoted_to_pin() {
    // P-12.1, PDF pp. 50-51: acetone is general; propan-2-one is preferred.
    let expected = graph(
        vec![
            atom("left", 6, 0, 3),
            atom("center", 6, 0, 0),
            atom("right", 6, 0, 3),
            atom("oxygen", 8, 0, 0),
        ],
        vec![
            (0, 1, BondKind::Single),
            (1, 2, BondKind::Single),
            (1, 3, BondKind::Double),
        ],
    );
    let parsed = name_to_structure(&NameInput {
        name: "acetone".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Retained),
    })
    .unwrap();
    assert!(parsed.graph.is_isomorphic_to(&expected).unwrap());
    // The public parse result classifies its canonical name. The input
    // spelling has independent qualification in the name analysis.
    assert_eq!(parsed.canonical_name, "propan-2-one");
    assert_eq!(parsed.iupac_designation(), Some(NameDesignation::Preferred));
    let analysis = chemsema_nomenclature::analyze_name(
        &NameInput {
            name: "acetone".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Retained),
        },
        &Default::default(),
    )
    .unwrap();
    assert!(analysis.input_requirement.is_ok());
    assert_eq!(
        analysis.supplied.designation,
        Some(NameDesignation::RetainedGeneral)
    );
    assert_eq!(
        analysis.canonical.designation,
        Some(NameDesignation::Preferred)
    );
    assert!(analysis.parsed.graph.is_isomorphic_to(&expected).unwrap());
    let named = structure_to_name(&expected, &options(NameKind::Retained)).unwrap();
    assert_eq!(named.name, "acetone");
    assert_eq!(
        named.iupac_designation(),
        Some(NameDesignation::RetainedGeneral)
    );
    assert!(!NameDesignation::RetainedGeneral.satisfies(NameKind::Preferred));
    assert!(
        name_to_structure(&NameInput {
            name: "acetone".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err()
    );
}

#[test]
fn real_salt_matching_ignores_fixture_and_source_metadata() {
    // P-77.2.1, PDF p. 842: independently specified sodium and methoxide ions.
    let mut salt = graph(
        vec![
            atom("sodium", 11, 1, 0),
            atom("oxygen", 8, -1, 0),
            atom("methyl", 6, 0, 3),
        ],
        vec![(1, 2, BondKind::Single)],
    );
    salt.components = vec![
        ComponentV1 {
            id: "cation".into(),
            atoms: vec!["sodium".into()],
            count: 1,
        },
        ComponentV1 {
            id: "anion".into(),
            atoms: vec!["oxygen".into(), "methyl".into()],
            count: 1,
        },
    ];
    salt.validate().unwrap();
    let name = structure_to_name(&salt, &options(NameKind::Preferred))
        .unwrap()
        .name;
    assert_eq!(name, "sodium methoxide");
    salt.assumptions.push(GraphAssumptionV1 {
        code: "iupac-p73-1-2-1-cationic-suffix-fixture".into(),
        detail: None,
    });
    assert_eq!(
        structure_to_name(&salt, &options(NameKind::Preferred))
            .unwrap()
            .name,
        name
    );
    let parsed = name_to_structure(&NameInput {
        name,
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(parsed.graph.is_isomorphic_to(&salt).unwrap());
}

#[test]
fn isotope_metadata_without_graph_semantics_is_not_a_successful_parse() {
    for name in ["(2H1)methane", "[1-13C]ethane"] {
        assert!(
            matches!(
                name_to_structure(&NameInput {
                    name: name.into(),
                    language: NamingLanguage::English,
                    kind: Some(NameKind::Preferred),
                }),
                Err(NamingFailure::Unsupported { .. })
            ),
            "{name}"
        );
    }
    let mut methane = graph(vec![atom("carbon", 6, 0, 4)], vec![]);
    methane.assumptions.push(GraphAssumptionV1 {
        code: "iupac-p8-isotope-hydrogen".into(),
        detail: Some("2H1".into()),
    });
    assert!(matches!(
        structure_to_name(&methane, &options(NameKind::Preferred)),
        Err(NamingFailure::Unsupported { .. })
    ));
}

#[test]
fn relative_and_mixture_prefixes_require_typed_stereo_semantics() {
    for prefix in ["rac-", "rel-", "ambo-"] {
        let name = format!("{prefix}(2R)-pentan-2-ol");
        assert!(matches!(
            name_to_structure(&NameInput {
                name: name.clone(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            }),
            Err(NamingFailure::Unsupported { .. })
        ));
        assert!(matches!(
            chemsema_nomenclature::english::parse_stereochemical_name(&name),
            Err(NamingFailure::Unsupported { .. })
        ));
    }
    let mut ordinary = graph(vec![atom("carbon", 6, 0, 4)], vec![]);
    ordinary.assumptions.push(GraphAssumptionV1 {
        code: "iupac-p9-racemate".into(),
        detail: Some("rac".into()),
    });
    assert!(matches!(
        structure_to_name(&ordinary, &options(NameKind::Preferred)),
        Err(NamingFailure::Unsupported { .. })
    ));
}

#[test]
fn carbon_isotope_still_uses_a_real_atom_property() {
    let mut expected = graph(vec![atom("carbon", 6, 0, 4)], vec![]);
    expected.atoms[0].isotope = Some(13);
    let parsed = name_to_structure(&NameInput {
        name: "(13C)methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(parsed.graph.is_isomorphic_to(&expected).unwrap());
    let named = structure_to_name(&expected, &options(NameKind::Preferred)).unwrap();
    let renamed = name_to_structure(&NameInput {
        name: named.name,
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(renamed.graph.is_isomorphic_to(&expected).unwrap());
    let ordinary = graph(vec![atom("ordinary", 6, 0, 4)], vec![]);
    assert!(!ordinary.is_isomorphic_to(&expected).unwrap());
}

#[test]
fn connected_carbon_subgraph_must_be_one_simple_six_cycle() {
    let mut invalid_ring = benzene_polyol(&[0, 1]);
    // Two triangles joined by a nonaromatic bond are not a benzene parent.
    invalid_ring
        .bonds
        .retain(|bond| bond.kind != BondKind::Aromatic);
    for (i, (a, b, kind)) in [
        (0, 1, BondKind::Aromatic),
        (1, 2, BondKind::Aromatic),
        (2, 0, BondKind::Aromatic),
        (3, 4, BondKind::Aromatic),
        (4, 5, BondKind::Aromatic),
        (5, 3, BondKind::Aromatic),
        (2, 3, BondKind::Single),
    ]
    .into_iter()
    .enumerate()
    {
        invalid_ring.bonds.push(BondV1 {
            id: format!("invalid-{i}"),
            atoms: [format!("ring-{a}"), format!("ring-{b}")],
            kind,
            dative_direction: None,
        });
    }
    invalid_ring.validate().unwrap();
    assert!(name_oxygen_compound(&invalid_ring).is_err());
}

#[test]
fn diol_numbering_survives_full_atom_shuffle_and_id_renaming() {
    use std::collections::HashMap;
    for (positions, expected) in [
        ([0, 1], "benzene-1,2-diol"),
        ([0, 2], "benzene-1,3-diol"),
        ([0, 3], "benzene-1,4-diol"),
    ] {
        let original = benzene_polyol(&positions);
        for seed in 1_u64..=16 {
            let mut changed = original.clone();
            let mapping = original
                .atoms
                .iter()
                .enumerate()
                .map(|(i, atom)| (atom.id.clone(), format!("renamed-{seed}-{}", 100 - i)))
                .collect::<HashMap<_, _>>();
            for atom in &mut changed.atoms {
                atom.id = mapping[&atom.id].clone();
            }
            let mut state = seed;
            for i in (1..changed.atoms.len()).rev() {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                changed.atoms.swap(i, state as usize % (i + 1));
            }
            changed.bonds.reverse();
            for (i, bond) in changed.bonds.iter_mut().enumerate() {
                bond.id = format!("renamed-bond-{seed}-{i}");
                bond.atoms = [
                    mapping[&bond.atoms[1]].clone(),
                    mapping[&bond.atoms[0]].clone(),
                ];
            }
            for component in &mut changed.components {
                component.id = format!("renamed-component-{seed}");
                component.atoms = component
                    .atoms
                    .iter()
                    .rev()
                    .map(|id| mapping[id].clone())
                    .collect();
            }
            changed.validate().unwrap();
            assert!(original.is_isomorphic_to(&changed).unwrap());
            assert_eq!(name_oxygen_compound(&changed).unwrap().name, expected);
            if seed == 1 {
                assert_eq!(
                    structure_to_name(&changed, &options(NameKind::Preferred))
                        .unwrap()
                        .name,
                    expected
                );
            }
        }
    }
}

#[test]
fn retained_preselected_parent_does_not_become_an_organic_pin() {
    // P-12.2/P-12.3: hydrazine is retained and preselected, not a complete PIN.
    let target = graph(
        vec![
            atom("left-nitrogen", 7, 0, 2),
            atom("right-nitrogen", 7, 0, 2),
        ],
        vec![(0, 1, BondKind::Single)],
    );
    for kind in [NameKind::Retained, NameKind::Systematic] {
        let parsed = name_to_structure(&NameInput {
            name: "hydrazine".into(),
            language: NamingLanguage::English,
            kind: Some(kind),
        })
        .unwrap();
        assert!(parsed.graph.is_isomorphic_to(&target).unwrap());
        assert_eq!(
            parsed.iupac_designation(),
            Some(NameDesignation::Preselected)
        );
        assert_eq!(parsed.is_retained_name(), Some(true));
    }
    assert!(
        name_to_structure(&NameInput {
            name: "hydrazine".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err()
    );
    assert!(structure_to_name(&target, &options(NameKind::Preferred)).is_err());
}

#[test]
fn alias_input_qualification_is_separate_from_canonical_designation() {
    // P-22.1.3, PDF p.145: o-xylene is a general alias; the locanted form
    // is PIN. Canonicalization cannot grant PIN status to the supplied alias.
    let mut expected = benzene_polyol(&[0, 1]);
    for atom in &mut expected.atoms {
        if atom.atomic_number == 8 {
            atom.atomic_number = 6;
            atom.implicit_hydrogens = 3;
        }
    }
    // The inverse retained-parent vocabulary emits a Kekule graph; exact
    // attributed isomorphism does not normalize aromatic and Kekule bond kinds.
    for (index, bond) in expected.bonds.iter_mut().take(6).enumerate() {
        bond.kind = if index % 2 == 0 {
            BondKind::Double
        } else {
            BondKind::Single
        };
    }
    let requested = NameInput {
        name: "o-xylene".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    };
    assert!(name_to_structure(&requested).is_err());
    let a = chemsema_nomenclature::analyze_name(
        &requested,
        &chemsema_nomenclature::NameAnalysisOptions::default(),
    )
    .unwrap();
    assert_eq!(
        a.supplied.designation,
        Some(NameDesignation::RetainedGeneral)
    );
    assert_eq!(a.supplied.is_retained, Some(true));
    assert!(a.input_requirement.is_err());
    assert!(a.parsed.graph.is_isomorphic_to(&expected).unwrap());
    let parsed = name_to_structure(&NameInput {
        kind: None,
        ..requested
    })
    .unwrap();
    assert_eq!(parsed.canonical_name, "1,2-xylene");
    assert!(parsed.graph.is_isomorphic_to(&expected).unwrap());
    assert_eq!(
        parsed.iupac_designation(),
        Some(NameDesignation::RetainedPreferred)
    );
}

#[test]
fn p62_source_tag_cannot_name_methane_as_an_amine() {
    let mut methane = graph(vec![atom("carbon", 6, 0, 4)], vec![]);
    methane.assumptions.push(GraphAssumptionV1 {
        code: "p62.2.1.source.p62.2.2.source.N-phenylaniline".into(),
        detail: None,
    });
    assert!(chemsema_nomenclature::english::name_p62_amine(&methane).is_err());
    assert_eq!(
        structure_to_name(
            &methane,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            }
        )
        .unwrap()
        .name,
        "methane"
    );
}

#[test]
fn p62_source_inverse_must_return_the_actual_n_substituted_structure() {
    // Frozen PDF pp. 511–513: two phenyl rings linked by NH, and H3Si-NH-SiH3.
    // These targets are independent of both nomenclature directions.
    let mut atoms = vec![atom("nitrogen", 7, 0, 1)];
    let mut edges = vec![];
    for ring in 0..2 {
        let first = atoms.len();
        for i in 0..6 {
            atoms.push(atom(&format!("r{ring}-{i}"), 6, 0, u8::from(i != 0)));
        }
        for i in 0..6 {
            edges.push((first + i, first + (i + 1) % 6, BondKind::Aromatic));
        }
        edges.push((0, first, BondKind::Single));
    }
    let phenyl = graph(atoms, edges);
    let silyl = graph(
        vec![
            atom("nh", 7, 0, 1),
            atom("si1", 14, 0, 3),
            atom("si2", 14, 0, 3),
        ],
        vec![(0, 1, BondKind::Single), (0, 2, BondKind::Single)],
    );
    for (name, expected) in [("N-phenylaniline", phenyl), ("N-silylsilanamine", silyl)] {
        match chemsema_nomenclature::english::parse_p62_amine(name) {
            Ok(parsed) => assert!(
                expected.is_isomorphic_to(&parsed.graph).unwrap(),
                "{name}: representative graphs are not chemical inverses"
            ),
            Err(NamingFailure::Unsupported { .. }) => (),
            Err(other) => {
                panic!("{name} must be a real inverse or explicit Unsupported, got {other:?}")
            }
        }
        match name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: None,
        }) {
            Ok(parsed) => {
                assert!(
                    expected.is_isomorphic_to(&parsed.graph).unwrap(),
                    "public inverse: {name}"
                );
                // Frozen P-62.2.2.1 explicitly calls the carbon-free silane
                // derivative preselected, not a preferred organic name.
                if name == "N-silylsilanamine" {
                    assert_ne!(parsed.kind, NameKind::Preferred);
                }
            }
            Err(NamingFailure::Unsupported { .. }) => (),
            Err(other) => {
                panic!("public {name} must supply chemistry or explicit Unsupported: {other:?}")
            }
        }
    }
}

#[test]
fn small_amine_does_not_acquire_a_replacement_pin_from_route_order() {
    // Independent CH3-NH2; P-51.4.1 has a necessary four-heterounit threshold.
    let molecule = graph(
        vec![atom("methyl", 6, 0, 3), atom("amino", 7, 0, 2)],
        vec![(0, 1, BondKind::Single)],
    );
    assert_eq!(
        structure_to_name(
            &molecule,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            }
        )
        .unwrap()
        .name,
        "methanamine"
    );
}

#[test]
fn public_names_do_not_accept_internal_selection_flags_as_chemical_input() {
    use chemsema_nomenclature::graph::{StereoElementV1, StereoReferenceV1, TetrahedralParityV1};
    let mut isotope = graph(vec![atom("c", 6, 0, 4)], vec![]);
    isotope.atoms[0].isotope = Some(13);
    let mut chiral = graph(
        vec![
            atom("c1", 6, 0, 3),
            atom("c2", 6, 0, 1),
            atom("c3", 6, 0, 2),
            atom("c4", 6, 0, 3),
            atom("o", 8, 0, 1),
        ],
        vec![
            (0, 1, BondKind::Single),
            (1, 2, BondKind::Single),
            (2, 3, BondKind::Single),
            (1, 4, BondKind::Single),
        ],
    );
    chiral.stereo.push(StereoElementV1::Tetrahedral {
        id: "center".into(),
        center: "c2".into(),
        references: [
            StereoReferenceV1::Atom("c1".into()),
            StereoReferenceV1::Atom("c3".into()),
            StereoReferenceV1::Atom("o".into()),
            StereoReferenceV1::ImplicitHydrogen,
        ],
        parity: TetrahedralParityV1::Clockwise,
    });
    for chemical in [isotope, chiral] {
        let baseline = structure_to_name(&chemical, &options(NameKind::Preferred)).unwrap();
        assert!(
            baseline.name.starts_with('('),
            "chemical descriptor must actually be present: {}",
            baseline.name
        );
        for flag in [
            "iupac-p8-preserve-isotopes-for-base-selection",
            "iupac-p9-preserve-stereo-for-base-selection",
        ] {
            let mut marked = chemical.clone();
            marked.assumptions.push(GraphAssumptionV1 {
                code: flag.into(),
                detail: None,
            });
            let named = structure_to_name(&marked, &options(NameKind::Preferred)).unwrap();
            assert_eq!(named.name, baseline.name, "external control flag {flag}");
            let v2 = chemsema_nomenclature::graph_v2::ChemicalGraphV2::from_v1(&marked);
            let named_v2 =
                chemsema_nomenclature::structure_v2_to_name(&v2, &options(NameKind::Preferred))
                    .unwrap();
            assert_eq!(
                named_v2.name, baseline.name,
                "V2 external control flag {flag}"
            );
        }
    }
}

#[test]
fn public_hydrocarbon_helpers_do_not_erase_isotopes_via_a_control_flag() {
    let mut labelled = graph(vec![atom("c", 6, 0, 4)], vec![]);
    labelled.atoms[0].isotope = Some(13);
    assert!(chemsema_nomenclature::english::name_alkane(&labelled).is_err());
    assert!(chemsema_nomenclature::english::name_hydrocarbon(&labelled).is_err());
    labelled.assumptions.push(GraphAssumptionV1 {
        code: "iupac-p8-preserve-isotopes-for-base-selection".into(),
        detail: None,
    });
    assert!(
        chemsema_nomenclature::english::name_alkane(&labelled).is_err(),
        "public alkane helper must not return an unlabelled molecule"
    );
    assert!(
        chemsema_nomenclature::english::name_hydrocarbon(&labelled).is_err(),
        "public hydrocarbon helper must not return an unlabelled molecule"
    );
}

#[test]
fn public_oxygen_helper_does_not_erase_descriptors_via_a_control_flag() {
    let mut labelled = graph(
        vec![atom("c1", 6, 0, 3), atom("c2", 6, 0, 2), atom("o", 8, 0, 1)],
        vec![(0, 1, BondKind::Single), (1, 2, BondKind::Single)],
    );
    labelled.atoms[0].isotope = Some(13);
    assert!(name_oxygen_compound(&labelled).is_err());
    labelled.assumptions.push(GraphAssumptionV1 {
        code: "iupac-p8-preserve-isotopes-for-base-selection".into(),
        detail: None,
    });
    assert!(
        name_oxygen_compound(&labelled).is_err(),
        "public helper returned an unlabelled name for carbon-13 ethanol"
    );
}

#[test]
fn public_family_helpers_reject_unrepresented_chemical_composition_markers() {
    let methane = graph(vec![atom("c", 6, 0, 4)], vec![]);
    let ethanol = graph(
        vec![atom("c1", 6, 0, 3), atom("c2", 6, 0, 2), atom("o", 8, 0, 1)],
        vec![(0, 1, BondKind::Single), (1, 2, BondKind::Single)],
    );
    let amine = graph(
        vec![atom("c", 6, 0, 3), atom("n", 7, 0, 2)],
        vec![(0, 1, BondKind::Single)],
    );
    assert!(chemsema_nomenclature::english::name_p62_amine(&amine).is_ok());
    assert!(name_oxygen_compound(&ethanol).is_ok());
    for code in [
        "iupac-p8-isotope-label",
        "iupac-p9-racemate",
        "chemsema.polymer-repeat.v1",
    ] {
        let mark = |mut g: ChemicalGraphV1| {
            g.assumptions.push(GraphAssumptionV1 {
                code: code.into(),
                detail: None,
            });
            g
        };
        assert!(matches!(
            chemsema_nomenclature::english::name_alkane(&mark(methane.clone())),
            Err(NamingFailure::Unsupported { .. })
        ));
        assert!(matches!(
            chemsema_nomenclature::english::name_hydrocarbon(&mark(methane.clone())),
            Err(NamingFailure::Unsupported { .. })
        ));
        assert!(matches!(
            chemsema_nomenclature::english::name_organic(&mark(ethanol.clone())),
            Err(NamingFailure::Unsupported { .. })
        ));
        assert!(matches!(
            name_oxygen_compound(&mark(ethanol.clone())),
            Err(NamingFailure::Unsupported { .. })
        ));
        assert!(matches!(
            chemsema_nomenclature::english::name_p62_amine(&mark(amine.clone())),
            Err(NamingFailure::Unsupported { .. })
        ));
    }
}

#[test]
fn recognized_isotope_front_owns_its_unsupported_error() {
    for name in [
        "(1-13C,2-2H1)ethan-1-ol",
        "[13C]methane",
        "(13C)notarealparent",
    ] {
        let error = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: None,
        })
        .unwrap_err();
        match error {
            NamingFailure::Unsupported { rule_area, .. } => {
                assert_eq!(rule_area, "P-8 isotope nomenclature", "{name}")
            }
            other => panic!("{name}: isotope host failure was replaced: {other:?}"),
        }
    }
    // Independent chemical identity for the successful branch.
    let mut carbon13 = graph(vec![atom("c", 6, 0, 4)], vec![]);
    carbon13.atoms[0].isotope = Some(13);
    let parsed = name_to_structure(&NameInput {
        name: "(13C)methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(parsed.graph.is_isomorphic_to(&carbon13).unwrap());
    // Parentheses and brackets alone do not grant isotope grammar ownership.
    assert!(
        name_to_structure(&NameInput {
            name: "(2R)-butan-2-ol".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred)
        })
        .is_ok()
    );
    assert!(
        name_to_structure(&NameInput {
            name: "[10]annulene".into(),
            language: NamingLanguage::English,
            kind: None
        })
        .is_ok()
    );
}

#[test]
fn compulsory_halogen_oxo_names_have_real_neutral_oxo_graphs() {
    use chemsema_nomenclature::english::{
        name_p61_3_2_hetero_halogen, parse_p61_3_2_hetero_halogen,
    };
    for (z, count, name) in [(17, 3, "perchlorylbenzene"), (53, 1, "iodosylbenzene")] {
        // Frozen P-61.3.2.3: Ph-ClO3 and Ph-IO, with no O-H or charge.
        // Independent classical covalent form: each terminal neutral O has
        // bonding number two; the X bonding numbers are seven and three.
        let mut atoms = (0..6)
            .map(|i| atom(&format!("ring{i}"), 6, 0, u8::from(i != 0)))
            .collect::<Vec<_>>();
        atoms.push(atom("halogen", z, 0, 0));
        let mut bonds = (0..6)
            .map(|i| (i, (i + 1) % 6, BondKind::Aromatic))
            .collect::<Vec<_>>();
        bonds.push((0, 6, BondKind::Single));
        for i in 0..count {
            bonds.push((6, atoms.len(), BondKind::Double));
            atoms.push(atom(&format!("oxo{i}"), 8, 0, 0));
        }
        let expected = graph(atoms, bonds);
        let parsed = parse_p61_3_2_hetero_halogen(name).unwrap();
        assert!(
            expected.is_isomorphic_to(&parsed.graph).unwrap(),
            "{name}: terminal neutral O is not a one-bond atom"
        );
        let public = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        assert!(
            expected.is_isomorphic_to(&public.graph).unwrap(),
            "public {name}: graph={} trace={:?}",
            serde_json::to_string(&public.graph).unwrap(),
            public
                .decisions
                .iter()
                .map(|d| d.source_section.as_str())
                .collect::<Vec<_>>()
        );
        assert_eq!(
            structure_to_name(&expected, &options(NameKind::Preferred))
                .unwrap()
                .name,
            name
        );
        let mut malformed = expected.clone();
        malformed
            .bonds
            .iter_mut()
            .find(|b| b.kind == BondKind::Double)
            .unwrap()
            .kind = BondKind::Single;
        assert!(
            name_p61_3_2_hetero_halogen(&malformed).is_err(),
            "must not recognize the former zero-charge underbonded oxygen template"
        );
    }
}

#[test]
fn halogen_acid_prefixes_account_for_full_independent_structure() {
    use chemsema_nomenclature::english::{name_p67_1_4_acid_prefix, parse_p67_1_4_acid_prefix};
    use chemsema_nomenclature::graph::{
        FreeValenceOrderV1, FreeValenceSiteV1, FreeValenceTopologyV1,
    };
    // P-67.1.4.5/Table 5.1 and P-14.1.2. Independently specify atoms,
    // double bonds and the single free valence; neither parser builds targets.
    for (halogen, stem) in [(9, "fluor"), (17, "chlor"), (35, "brom"), (53, "iod")] {
        for (chalcogen, modifier) in [(8, ""), (16, "thio"), (34, "seleno"), (52, "telluro")] {
            let printed = format!("{modifier}{stem}osyl");
            let mut target = graph(
                vec![atom("x", halogen, 0, 0), atom("ch", chalcogen, 0, 0)],
                vec![(0, 1, BondKind::Double)],
            );
            target
                .set_free_valence_topology(FreeValenceTopologyV1 {
                    sites: vec![FreeValenceSiteV1 {
                        atom: "x".into(),
                        order: FreeValenceOrderV1::Single,
                    }],
                })
                .unwrap();
            let parsed = parse_p67_1_4_acid_prefix(&printed).unwrap();
            assert!(target.is_isomorphic_to(&parsed).unwrap(), "{printed}");
            assert_eq!(name_p67_1_4_acid_prefix(&target).unwrap(), printed);

            let mut marked = target.clone();
            marked.assumptions.push(GraphAssumptionV1 {
                code: "iupac-p8-isotope-label".into(),
                detail: None,
            });
            assert!(
                name_p67_1_4_acid_prefix(&marked).is_err(),
                "{printed}: labeling composition discarded"
            );

            let mut underbonded = target.clone();
            underbonded.bonds[0].kind = BondKind::Single;
            assert!(
                name_p67_1_4_acid_prefix(&underbonded).is_err(),
                "{printed}: neutral single-bond chalcogen"
            );
            let mut charged = target.clone();
            charged.atoms[1].formal_charge = -1;
            assert!(
                name_p67_1_4_acid_prefix(&charged).is_err(),
                "{printed}: charge discarded"
            );
            let mut isotopic = target.clone();
            isotopic.atoms[1].isotope = Some(match chalcogen {
                8 => 18,
                16 => 34,
                34 => 80,
                _ => 130,
            });
            assert!(
                name_p67_1_4_acid_prefix(&isotopic).is_err(),
                "{printed}: isotope discarded"
            );
            let mut disconnected = target.clone();
            disconnected.atoms.push(atom("extra-c", 6, 0, 4));
            disconnected.components.push(ComponentV1 {
                id: "methane".into(),
                atoms: vec!["extra-c".into()],
                count: 1,
            });
            assert!(
                name_p67_1_4_acid_prefix(&disconnected).is_err(),
                "{printed}: methane component discarded"
            );
        }
    }
}
