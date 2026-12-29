use chemsema_nomenclature::{graph::*, *};

// Literal independent constitution/H/charge, never a name parser or production class template.
fn target(c: usize, ring: bool, classes: &[&str], extra: &[(usize, u8)]) -> ChemicalGraphV1 {
    let n = if ring { 7 } else { c };
    let mut atoms = (0..n)
        .map(|i| AtomV1 {
            id: format!("c{i}"),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            implicit_hydrogens: 0,
            radical: RadicalState::None,
        })
        .collect::<Vec<_>>();
    let mut bonds = Vec::new();
    let mut bond = |a: String, b: String, kind: BondKind| {
        bonds.push(BondV1 {
            id: format!("b{}", bonds.len()),
            atoms: [a, b],
            kind,
            dative_direction: None,
        })
    };
    if ring {
        bond("c0".into(), "c1".into(), BondKind::Single);
        for i in 1..7 {
            bond(
                format!("c{i}"),
                format!("c{}", if i == 6 { 1 } else { i + 1 }),
                BondKind::Aromatic,
            );
        }
    } else {
        for i in 1..n {
            bond(format!("c{}", i - 1), format!("c{i}"), BondKind::Single);
        }
    }
    for (k, name) in classes.iter().enumerate() {
        let root = if k == 0 { 0 } else { n - 1 };
        let oid = format!("o{k}");
        atoms.push(AtomV1 {
            id: oid.clone(),
            atomic_number: 8,
            isotope: None,
            formal_charge: 0,
            implicit_hydrogens: 0,
            radical: RadicalState::None,
        });
        bond(format!("c{root}"), oid, BondKind::Double);
        let spec: &[(u8, i16, Option<BondKind>)] = match *name {
            "fluoride" => &[(9, 0, None)],
            "chloride" => &[(17, 0, None)],
            "bromide" => &[(35, 0, None)],
            "iodide" => &[(53, 0, None)],
            "azide" => &[
                (7, 0, None),
                (7, 1, Some(BondKind::Double)),
                (7, -1, Some(BondKind::Double)),
            ],
            "cyanide" => &[(6, 0, None), (7, 0, Some(BondKind::Triple))],
            "isocyanide" => &[(7, 1, None), (6, -1, Some(BondKind::Triple))],
            "isocyanate" => &[
                (7, 0, None),
                (6, 0, Some(BondKind::Double)),
                (8, 0, Some(BondKind::Double)),
            ],
            "isothiocyanate" => &[
                (7, 0, None),
                (6, 0, Some(BondKind::Double)),
                (16, 0, Some(BondKind::Double)),
            ],
            "isoselenocyanate" => &[
                (7, 0, None),
                (6, 0, Some(BondKind::Double)),
                (34, 0, Some(BondKind::Double)),
            ],
            "isotellurocyanate" => &[
                (7, 0, None),
                (6, 0, Some(BondKind::Double)),
                (52, 0, Some(BondKind::Double)),
            ],
            _ => panic!(),
        };
        for (i, (z, q, kind)) in spec.iter().enumerate() {
            let id = format!("l{k}/{i}");
            atoms.push(AtomV1 {
                id: id.clone(),
                atomic_number: *z,
                isotope: None,
                formal_charge: *q,
                implicit_hydrogens: 0,
                radical: RadicalState::None,
            });
            bond(
                if i == 0 {
                    format!("c{root}")
                } else {
                    format!("l{k}/{}", i - 1)
                },
                id,
                kind.unwrap_or(BondKind::Single),
            );
        }
    }
    for (i, (pos, z)) in extra.iter().enumerate() {
        let id = format!("x{i}");
        atoms.push(AtomV1 {
            id: id.clone(),
            atomic_number: *z,
            isotope: None,
            formal_charge: 0,
            implicit_hydrogens: if *z == 8 {
                1
            } else if *z == 7 {
                2
            } else {
                0
            },
            radical: RadicalState::None,
        });
        bond(format!("c{pos}"), id, BondKind::Single);
    }
    for a in atoms.iter_mut().take(n) {
        let used: u8 = bonds
            .iter()
            .filter(|b| b.atoms.contains(&a.id))
            .map(|b| match b.kind {
                BondKind::Single => 2,
                BondKind::Double => 4,
                BondKind::Aromatic => 3,
                _ => panic!(),
            })
            .sum();
        assert!(used <= 8 && (8 - used) % 2 == 0);
        a.implicit_hydrogens = (8 - used) / 2;
    }
    let g = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "m".into(),
            atoms: atoms.iter().map(|a| a.id.clone()).collect(),
            count: 1,
        }],
        atoms,
        bonds,
        stereo: vec![],
        assumptions: vec![],
    };
    g.validate().unwrap();
    g
}
fn opts(kind: NameKind) -> NamingOptions {
    NamingOptions {
        language: NamingLanguage::English,
        kind,
    }
}
fn input(s: &str, kind: Option<NameKind>) -> NameInput {
    NameInput {
        name: s.into(),
        language: NamingLanguage::English,
        kind,
    }
}

#[test]
fn actual_acyl_and_leaving_group_patterns_compose_cross_features() {
    for (name, c, ring, classes, extra) in [
        (
            "3-bromopropanoyl isocyanate",
            3,
            false,
            vec!["isocyanate"],
            vec![(2, 35)],
        ),
        (
            "4-chlorobenzoyl azide",
            7,
            true,
            vec!["azide"],
            vec![(4, 17)],
        ),
        (
            "2-hydroxybutanoyl isothiocyanate",
            4,
            false,
            vec!["isothiocyanate"],
            vec![(1, 8)],
        ),
        (
            "3-aminopentanoyl chloride",
            5,
            false,
            vec!["chloride"],
            vec![(2, 7)],
        ),
        (
            "butanedioyl bromide chloride",
            4,
            false,
            vec!["chloride", "bromide"],
            vec![],
        ),
        (
            "pentanedioyl isocyanate isocyanide",
            5,
            false,
            vec!["isocyanate", "isocyanide"],
            vec![],
        ),
        (
            "oxalyl diisothiocyanate",
            2,
            false,
            vec!["isothiocyanate", "isothiocyanate"],
            vec![],
        ),
    ] {
        let g = target(c, ring, &classes, &extra);
        assert_eq!(
            structure_to_name_with_context(
                &g,
                &opts(NameKind::Preferred),
                NameInterpretationContext::Molecular
            )
            .unwrap_or_else(|e| panic!("{name}: {e:?}"))
            .name,
            name
        );
        let p = name_to_structure_with_context(
            &input(name, Some(NameKind::Preferred)),
            NameInterpretationContext::Molecular,
        )
        .unwrap();
        assert!(p.graph.is_isomorphic_to(&g).unwrap(), "{name}");
        let v2 = name_to_structure_v2_with_context(
            &input(name, Some(NameKind::Preferred)),
            NameInterpretationContext::Molecular,
        )
        .unwrap();
        assert!(
            v2.graph
                .is_isomorphic_to(&ChemicalGraphV2::from_v1(&g))
                .unwrap()
        );
    }
}

#[test]
fn all_eleven_classes_retain_actual_atoms_charges_and_bond_roles() {
    use english::acyl_class_plan::{parse_acyl_class_structure, plan_acyl_class};
    for class in [
        "fluoride",
        "chloride",
        "bromide",
        "iodide",
        "azide",
        "cyanide",
        "isocyanide",
        "isocyanate",
        "isothiocyanate",
        "isoselenocyanate",
        "isotellurocyanate",
    ] {
        let g = target(4, false, &[class], &[]);
        let plan = plan_acyl_class(&g).unwrap().unwrap();
        assert_eq!(plan.graph(), &g);
        assert_eq!(plan.occurrences().len(), 1);
        let o = &plan.occurrences()[0];
        assert_eq!(o.class_word(), class);
        assert_eq!(o.carbonyl_carbon, "c0");
        assert_eq!(o.carbonyl_oxygen, "o0");
        assert_eq!(o.proximal, "l0/0");
        let bond = g.bonds.iter().find(|b| b.id == o.attachment_bond).unwrap();
        assert_eq!(bond.kind, BondKind::Single);
        assert!(bond.atoms.contains(&o.carbonyl_carbon) && bond.atoms.contains(&o.proximal));
        assert!(o.atoms.iter().all(|a| a.starts_with("l0/")));
        assert!(
            plan.parent()
                .numbering()
                .iter()
                .all(|a| g.atoms.iter().any(|n| n.id == a.atom))
        );
        for a in &plan.fragment().atoms {
            assert!(g.atoms.contains(a));
        }
        assert_eq!(
            g.atoms.iter().map(|a| a.formal_charge as i32).sum::<i32>(),
            0
        );
        let name = format!("butanoyl {class}");
        let parsed = parse_acyl_class_structure(&name).unwrap().unwrap();
        assert_eq!(parsed.occurrences.len(), 1);
        assert_eq!(parsed.occurrences[0].class_word(), class);
        assert!(parsed.graph.is_isomorphic_to(&g).unwrap());
    }
}

#[test]
fn source_order_and_general_acyl_word_are_not_selected_output_properties() {
    for (name, c, classes, valid) in [
        ("ethanoyl chloride", 2, vec!["chloride"], true),
        ("butyryl cyanide", 4, vec!["cyanide"], true),
        (
            "ethanedioyl dichloride",
            2,
            vec!["chloride", "chloride"],
            true,
        ),
        (
            "hexanedioyl fluoride chloride",
            6,
            vec!["fluoride", "chloride"],
            false,
        ),
    ] {
        let result = analyze_name(
            &input(name, Some(NameKind::Systematic)),
            &NameAnalysisOptions {
                context: NameInterpretationContext::Molecular,
                output_request: Some(NameKind::Preferred),
            },
        )
        .unwrap();
        assert!(
            result
                .parsed
                .graph
                .is_isomorphic_to(&target(c, false, &classes, &[]))
                .unwrap()
        );
        assert_eq!(result.input_requirement.is_ok(), valid);
        assert_eq!(result.supplied.general_use == Some(true), valid);
        assert!(result.requested_output.unwrap().is_ok());
        assert!(
            name_to_structure_with_context(
                &input(name, Some(NameKind::Preferred)),
                NameInterpretationContext::Molecular
            )
            .is_err()
        );
    }
    let g = target(3, false, &["azide"], &[(1, 7)]);
    let name = "2-aminopropanoyl azide";
    let a = analyze_name(
        &input(name, Some(NameKind::Systematic)),
        &NameAnalysisOptions {
            context: NameInterpretationContext::Molecular,
            output_request: Some(NameKind::Preferred),
        },
    )
    .unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
    assert!(a.input_requirement.is_ok());
    assert_eq!(a.supplied.designation,Some(english::general::NameDesignation::GeneralSystematic));
    assert_eq!(a.supplied.general_use, Some(true));
    assert_eq!(a.canonical.designation,Some(english::general::NameDesignation::GeneralSystematic));
    assert_eq!(a.canonical.general_use, Some(true));
    assert!(matches!(
        a.requested_output.unwrap(),
        Err(NamingFailure::Unsupported {rule_area,..}) if rule_area.contains("P-100")
    ));
    assert_eq!(
        structure_to_name_with_context(
            &g,
            &opts(NameKind::Systematic),
            NameInterpretationContext::Molecular
        )
        .unwrap()
        .name,
        name
    );
}

#[test]
fn id_storage_and_component_order_do_not_choose_the_acyl_class_name() {
    for g in [
        target(7, true, &["isocyanide"], &[(4, 17)]),
        target(5, false, &["isocyanate", "isocyanide"], &[]),
    ] {
        let reference = structure_to_name_with_context(
            &g,
            &opts(NameKind::Preferred),
            NameInterpretationContext::Molecular,
        )
        .unwrap()
        .name;
        for seed in 0..6 {
            let mut current = g.clone();
            // Equivalent Kekule input, before arbitrary storage/ID changes.
            if seed % 2 == 1 {
                for (i, b) in current
                    .bonds
                    .iter_mut()
                    .filter(|b| b.kind == BondKind::Aromatic)
                    .enumerate()
                {
                    b.kind = if i % 2 == 0 {
                        BondKind::Double
                    } else {
                        BondKind::Single
                    };
                }
            }
            let ids = current
                .atoms
                .iter()
                .enumerate()
                .map(|(i, a)| (a.id.clone(), format!("s{seed}/{}", 91 - i * 3)))
                .collect::<std::collections::BTreeMap<_, _>>();
            for a in &mut current.atoms {
                a.id = ids[&a.id].clone();
            }
            for b in &mut current.bonds {
                b.atoms = b.atoms.clone().map(|a| ids[&a].clone());
                b.atoms.reverse();
                b.id = format!("s{seed}/{}", b.id);
            }
            for c in &mut current.components {
                c.atoms = c.atoms.iter().rev().map(|a| ids[a].clone()).collect();
                c.id = format!("s{seed}/{}", c.id);
            }
            current.atoms.rotate_left(seed);
            current.bonds.reverse();
            current.assumptions.push(GraphAssumptionV1 {
                code: "nonchemical-source".into(),
                detail: Some("acetyl chloride".into()),
            });
            let plan = english::acyl_class_plan::plan_acyl_class(&current)
                .unwrap()
                .unwrap();
            assert_eq!(plan.graph(), &current);
            assert_eq!(
                structure_to_name_with_context(
                    &current,
                    &opts(NameKind::Preferred),
                    NameInterpretationContext::Molecular
                )
                .unwrap()
                .name,
                reference
            );
        }
    }
    let mut g = target(3, false, &["isocyanide"], &[]);
    g.atoms
        .iter_mut()
        .find(|a| a.id == "l0/0")
        .unwrap()
        .formal_charge = 0;
    assert!(
        english::acyl_class_plan::plan_acyl_class(&g)
            .unwrap()
            .is_none()
    );
    let g = target(4, false, &["chloride", "fluoride"], &[(1, 8)]);
    assert!(matches!(
        english::acyl_class_plan::plan_acyl_class(&g),
        Err(NamingFailure::Unresolved { .. })
    ));
    assert!(matches!(
        english::acyl_class_plan::parse_acyl_class_structure("acetyl dichloride"),
        Err(NamingFailure::InvalidInput { .. })
    ));
    let mut repeated = target(3, false, &["azide"], &[]);
    repeated.components[0].count = 2;
    assert!(
        english::acyl_class_plan::plan_acyl_class(&repeated)
            .unwrap()
            .is_none()
    );
    let mut isotope = target(3, false, &["azide"], &[]);
    isotope.atoms[0].isotope = Some(13);
    assert!(
        english::acyl_class_plan::plan_acyl_class(&isotope)
            .unwrap()
            .is_none()
    );
}

#[test]
fn site_seniority_is_distinct_from_alphabetical_citation_and_principal_class() {
    for (left, right, first) in [
        ("fluoride", "chloride", "fluoride"),
        ("bromide", "chloride", "chloride"),
        ("isocyanate", "isocyanide", "isocyanide"),
        ("azide", "iodide", "iodide"),
    ] {
        let g = target(4, false, &[left, right], &[]);
        let p = english::acyl_class_plan::plan_acyl_class(&g)
            .unwrap()
            .unwrap();
        let senior = p
            .occurrences()
            .iter()
            .find(|o| o.class_word() == first)
            .unwrap();
        assert_eq!(p.parent().numbering()[0].atom, senior.carbonyl_carbon);
        let mut cited = [left, right];
        cited.sort();
        assert_eq!(
            p.render(NameKind::Preferred).unwrap().name,
            format!("butanedioyl {} {}", cited[0], cited[1])
        );
    }
    // A literal real free carboxy group on the chain is senior. It must
    // not erase the two other class occurrences or be hidden as their prefix.
    let mut g = target(5, false, &["chloride", "fluoride"], &[(2, 6)]);
    for (id, h) in [("acid-oxo", 0), ("acid-oh", 1)] {
        g.atoms.push(AtomV1 {
            id: id.into(),
            atomic_number: 8,
            isotope: None,
            formal_charge: 0,
            implicit_hydrogens: h,
            radical: RadicalState::None,
        });
        g.components[0].atoms.push(id.into());
        g.bonds.push(BondV1 {
            id: format!("b-{id}"),
            atoms: ["x0".into(), id.into()],
            kind: if h == 0 {
                BondKind::Double
            } else {
                BondKind::Single
            },
            dative_direction: None,
        });
    }
    g.validate().unwrap();
    assert_eq!(
        english::acyl_class_plan::acyl_class_occurrences(&g)
            .unwrap()
            .len(),
        2
    );
    assert!(
        english::acyl_class_plan::plan_acyl_class(&g)
            .unwrap()
            .is_none()
    );
}

#[test]
fn benzene_diacyl_general_roots_follow_both_attachment_sites() {
    let context = NameInterpretationContext::Molecular;
    for (smi, general, pin) in [
        ("FC(=O)c1ccccc1C(=O)F", "phthaloyl difluoride", "benzene-1,2-dicarbonyl difluoride"),
        ("BrC(=O)c1cccc(C(=O)Br)c1", "isophthaloyl dibromide", "benzene-1,3-dicarbonyl dibromide"),
        ("ClC(=O)c1ccc(C(=O)Cl)cc1", "terephthaloyl dichloride", "benzene-1,4-dicarbonyl dichloride"),
    ] {
        let mut g = smiles::parse_smiles(smi).unwrap();
        g.atoms.rotate_left(3);
        g.bonds.reverse();
        for (name, kind) in [(general, NameKind::Systematic), (pin, NameKind::Preferred)] {
            let got = structure_to_name_with_context(&g, &opts(kind), context).unwrap();
            assert_eq!(got.name, name);
            let parsed = name_to_structure_with_context(&input(name, Some(kind)), context).unwrap();
            assert!(parsed.graph.is_isomorphic_to(&g).unwrap());
        }
        assert!(name_to_structure_with_context(&input(general, Some(NameKind::Preferred)), context).is_err());
    }
}

#[test]
fn functional_halides_map_the_real_ligand_and_only_the_acyl_halogen() {
    use english::acyl_class_plan::{parse_acyl_class_structure, plan_acyl_class};
    let language = NamingLanguage::English;
    for (sm, pin, z) in [
        ("C1CCCCC1C(=N)Cl", "cyclohexanecarboximidoyl chloride", 7),
        ("C1CCCCC1C(=S)Cl", "cyclohexanecarbothioyl chloride", 16),
        ("C1CCCC1C(=N)Br", "cyclopentanecarboximidoyl bromide", 7),
        ("C1CCC1C(=S)F", "cyclobutanecarbothioyl fluoride", 16),
        ("c1ccccc1C(=N)I", "benzenecarboximidoyl iodide", 7),
        ("c1ccccc1C(=S)Br", "benzenecarbothioyl bromide", 16),
        ("ClCCC(=N)Br", "3-chloropropanimidoyl bromide", 7),
        ("ClCCC(=S)F", "3-chloropropanethioyl fluoride", 16),
        ("CC(=N)Cl", "ethanimidoyl chloride", 7),
        ("CC(=S)Cl", "ethanethioyl chloride", 16),
    ] {
        let mut g = smiles::parse_smiles(sm).unwrap();
        g.atoms.rotate_left(2);
        g.bonds.reverse();
        for b in &mut g.bonds {
            b.atoms.swap(0, 1);
        }
        let plan = plan_acyl_class(&g).unwrap_or_else(|err| panic!("{pin} {err:?}")).expect(pin);
        assert!(plan.occurrences().is_empty());
        let site = plan.functional_halide().unwrap();
        assert_eq!(site.kind.atomic_number(), z);
        assert!(g.atoms.iter().any(|a| a.id == site.ligand && a.atomic_number == z));
        assert!(g.bonds.iter().any(|b| b.id == site.attachment_bond &&
            b.atoms.contains(&site.carbon) && b.atoms.contains(&site.halogen)));
        assert_eq!(plan.fragment().atoms.len()+1, g.atoms.len());
        assert!(plan.fragment().atoms.iter().all(|a| a.atomic_number != 8));
        let named = structure_to_name(&g, &NamingOptions { language, kind: NameKind::Preferred })
            .unwrap_or_else(|err| panic!("{pin} {err:?}"));
        assert_eq!(named.name, pin);
        let parsed = parse_acyl_class_structure(pin).unwrap_or_else(|err| panic!("{pin} {err:?}")).expect(pin);
        assert_eq!(parsed.functional_halide.unwrap().kind, site.kind);
        assert!(parsed.graph.is_isomorphic_to(&g).unwrap());
        let input = NameInput { name:pin.into(), language, kind:Some(NameKind::Preferred) };
        let read = name_to_structure_with_context(&input, NameInterpretationContext::Molecular)
            .unwrap_or_else(|err| panic!("{pin} {err:?}"));
        assert!(read.graph.is_isomorphic_to(&g).unwrap());
        assert_eq!(read.canonical_name, pin);
    }
    for sm in ["ClC(=S)Cl", "ClC(=N)Br", "N=C(Cl)N", "ClCCC=N", "ClCC(=S)C"] {
        let g = smiles::parse_smiles(sm).unwrap();
        assert!(plan_acyl_class(&g).unwrap().is_none(), "{sm}");
    }
    assert!(parse_acyl_class_structure("cyclopentanecarboximidoyl dibromide").is_err());
}

#[test]
fn retained_imidoyl_stems_cannot_qualify_as_preferred_halides() {
    for (sm, source, pin) in [
        ("CC(=N)Cl", "acetimidoyl chloride", "ethanimidoyl chloride"),
        ("c1ccccc1C(=N)I", "benzimidoyl iodide", "benzenecarboximidoyl iodide"),
    ] {
        let mut input = NameInput {
            name: source.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        };
        let context = NameInterpretationContext::Molecular;
        let parsed = name_to_structure_with_context(&input, context)
            .unwrap_or_else(|err| panic!("{source} {err:?}"));
        assert_eq!(parsed.canonical_name, pin);
        assert!(parsed.graph.is_isomorphic_to(&smiles::parse_smiles(sm).unwrap()).unwrap());
        input.kind = Some(NameKind::Preferred);
        assert!(name_to_structure_with_context(&input, context).is_err());
    }
}

#[test]
fn subordinate_and_cyanic_halides_distinguish_real_sites_and_name_methods() {
    let language = NamingLanguage::English;
    for (sm, pin, alt) in [
        ("N#CCl", "carbononitridic chloride", "cyanic chloride"),
        ("N#CN=[N+]=[N-]", "carbononitridic azide", "cyanic azide"),
        ("N#CBr", "carbononitridic bromide", "cyanic bromide"),
        ("OC(=O)CC(=O)Cl", "3-chloro-3-oxopropanoic acid", "carbonochloridoylacetic acid"),
        ("OC(=O)CCC(=O)Br", "4-bromo-4-oxobutanoic acid", "3-carbonobromidoylpropanoic acid"),
        ("OC(=O)c1ccccc1C(=O)Cl", "2-carbonochloridoylbenzoic acid", "2-(chlorocarbonyl)benzoic acid"),
        ("OC(=O)c1ccc(C(=O)F)cc1", "4-carbonofluoridoylbenzoic acid", "4-(fluorocarbonyl)benzoic acid"),
        ("OC(=O)C1CC(C(=O)Br)CC1", "3-carbonobromidoylcyclopentane-1-carboxylic acid", "3-(bromocarbonyl)cyclopentane-1-carboxylic acid"),
    ] {
        let mut g = smiles::parse_smiles(sm).unwrap();
        g.atoms.rotate_left(2);
        g.bonds.reverse();
        for (word, kind) in [(pin, NameKind::Preferred), (alt, NameKind::Systematic)] {
            let n = structure_to_name(&g, &NamingOptions { language, kind })
                .unwrap_or_else(|err| panic!("{word} {err:?}"));
            assert_eq!(n.name, word);
            let mut input = NameInput { name:word.into(), language, kind:Some(kind) };
            let read = name_to_structure_with_context(&input, NameInterpretationContext::Molecular)
                .unwrap_or_else(|err| panic!("{word} {err:?}"));
            assert!(read.graph.is_isomorphic_to(&g).unwrap(), "{word}");
            assert_eq!(read.canonical_name, pin);
            if kind == NameKind::Systematic {
                input.kind = Some(NameKind::Preferred);
                assert!(name_to_structure(&input).is_err(), "{word}");
            }
        }
    }
}

#[test]
fn nonpreferred_acid_halide_locants_do_not_borrow_the_canonical_designation() {
    for (sm, word) in [
        ("OC(=O)c1ccccc1C(=O)Cl", "6-carbonochloridoylbenzoic acid"),
        ("OC(=O)c1ccccc1C(=O)Cl", "02-carbonochloridoylbenzoic acid"),
        ("OC(=O)CC(=O)Cl", "2-carbonochloridoylacetic acid"),
    ] {
        let mut input = NameInput { name:word.into(), language:NamingLanguage::English, kind:None };
        let read = name_to_structure(&input).unwrap_or_else(|err| panic!("{word} {err:?}"));
        assert!(read.graph.is_isomorphic_to(&smiles::parse_smiles(sm).unwrap()).unwrap());
        input.kind = Some(NameKind::Preferred);
        assert!(name_to_structure(&input).is_err());
        input.kind = Some(NameKind::Systematic);
        assert!(name_to_structure(&input).is_err());
    }
}

#[test]
fn cyanoacyl_ring_compares_both_orientations_after_class_priority() {
    let language = NamingLanguage::English;
    for (sm, pin, alt) in [
        ("O=C(Cl)c1ccccc1C(=S)C#N", "2-carbonocyanidothioylbenzoyl chloride", "2-(cyanocarbonothioyl)benzoyl chloride"),
        ("O=C(Cl)c1c(C(=O)C#N)ccc(C)c1", "2-carbonocyanidoyl-5-methylbenzoyl chloride", "2-(cyanocarbonyl)-5-methylbenzoyl chloride"),
        ("O=C(N=C=O)Cc1ccc(C(=S)C#N)cc1", "(4-carbonocyanidothioylphenyl)acetyl isocyanate", "[4-(cyanocarbonothioyl)phenyl]acetyl isocyanate"),
        ("O=C(Br)c1cccc(C(=O)C#N)c1", "3-carbonocyanidoylbenzoyl bromide", "3-(cyanocarbonyl)benzoyl bromide"),
        ("O=C(F)c1c(C)ccc(C(=S)C#N)c1", "5-carbonocyanidothioyl-2-methylbenzoyl fluoride", "5-(cyanocarbonothioyl)-2-methylbenzoyl fluoride"),
    ] {
        let mut g = smiles::parse_smiles(sm).unwrap();
        g.atoms.rotate_left(2);
        g.bonds.reverse();
        for (word, kind) in [(pin, NameKind::Preferred), (alt, NameKind::Systematic)] {
            let n = structure_to_name(&g, &NamingOptions { language, kind })
                .unwrap_or_else(|err| panic!("{word} {err:?}"));
            assert_eq!(n.name, word);
            let mut input = NameInput { name:word.into(), language, kind:Some(kind) };
            let read = name_to_structure_with_context(&input, NameInterpretationContext::Molecular)
                .unwrap_or_else(|err| panic!("{word} {err:?}"));
            assert!(read.graph.is_isomorphic_to(&g).unwrap(), "{word}");
            assert_eq!(read.canonical_name, pin);
            if kind == NameKind::Systematic {
                input.kind = Some(NameKind::Preferred);
                assert!(name_to_structure(&input).is_err(), "{word}");
            }
        }
    }
}
