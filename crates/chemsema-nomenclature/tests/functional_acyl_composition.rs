use chemsema_nomenclature::{graph::*, *};
#[path = "support/multiacyl_targets.rs"]
mod multiacyl_targets;
#[path = "support/polyacid_targets.rs"]
mod polyacid_targets;

fn target(
    n: usize,
    sites: &[usize],
    external: bool,
    extra: &[(usize, u8)],
    kinds: &[u8],
    molecular: bool,
) -> ChemicalGraphV1 {
    let (mut g, _) = multiacyl_targets::target(n, sites, external, extra, molecular);
    let c = sites
        .iter()
        .enumerate()
        .map(|(i, &loc)| {
            if external {
                format!("a{}", n + 3 * i)
            } else {
                format!("a{}", loc - 1)
            }
        })
        .collect::<Vec<_>>();
    for (carbon, &z) in c.iter().zip(kinds) {
        let oid = g
            .bonds
            .iter()
            .find(|b| b.kind == BondKind::Double && b.atoms.contains(carbon))
            .unwrap()
            .atoms
            .iter()
            .find(|a| *a != carbon)
            .unwrap()
            .clone();
        let a = g.atoms.iter_mut().find(|a| a.id == oid).unwrap();
        a.atomic_number = z;
        a.implicit_hydrogens = u8::from(z == 7);
    }
    g.validate().unwrap();
    g
}
fn opts(kind: NameKind) -> NamingOptions {
    NamingOptions {
        language: NamingLanguage::English,
        kind,
    }
}
fn input(name: &str, kind: Option<NameKind>) -> NameInput {
    NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
    }
}

#[test]
fn functional_and_mixed_sites_compose_through_actual_public_roles() {
    for (name, n, sites, external, extra, kinds) in [
        (
            "1-imino-22-oxodocosane-1,22-diyl",
            22,
            vec![1, 22],
            false,
            vec![],
            vec![7, 8],
        ),
        ("methanethioyl", 1, vec![1], false, vec![], vec![16]),
        ("ethaneselenoyl", 2, vec![1], false, vec![], vec![34]),
        ("propanetelluroyl", 3, vec![1], false, vec![], vec![52]),
        ("ethanimidoyl", 2, vec![1], false, vec![], vec![7]),
        (
            "1-imino-12-selanylidenedodecane-1,12-diyl",
            12,
            vec![1, 12],
            false,
            vec![],
            vec![7, 34],
        ),
        (
            "hydroxyethanethioyl",
            2,
            vec![1],
            false,
            vec![(2, 8)],
            vec![16],
        ),
        ("methanimidoyl", 1, vec![1], false, vec![], vec![7]),
        ("propanimidoyl", 3, vec![1], false, vec![], vec![7]),
        ("ethanediimidoyl", 2, vec![1, 2], false, vec![], vec![7, 7]),
        ("butanediimidoyl", 4, vec![1, 4], false, vec![], vec![7, 7]),
        (
            "butanebis(thioyl)",
            4,
            vec![1, 4],
            false,
            vec![],
            vec![16, 16],
        ),
        (
            "ethanebis(thioyl)",
            2,
            vec![1, 2],
            false,
            vec![],
            vec![16, 16],
        ),
        (
            "butanebis(selenoyl)",
            4,
            vec![1, 4],
            false,
            vec![],
            vec![34, 34],
        ),
        ("propanediimidoyl", 3, vec![1, 3], false, vec![], vec![7, 7]),
        (
            "hexane-2,3,5-tricarbothioyl",
            6,
            vec![2, 3, 5],
            true,
            vec![],
            vec![16, 16, 16],
        ),
        (
            "2-hydroxypropanethioyl",
            3,
            vec![1],
            false,
            vec![(2, 8)],
            vec![16],
        ),
        (
            "1-oxo-4-sulfanylidenebutane-1,4-diyl",
            4,
            vec![1, 4],
            false,
            vec![],
            vec![8, 16],
        ),
        (
            "1-imino-2-selanylideneethane-1,2-diyl",
            2,
            vec![1, 2],
            false,
            vec![],
            vec![7, 34],
        ),
        (
            "2-bromo-5-oxo-1-sulfanylidenepentane-1,5-diyl",
            5,
            vec![1, 5],
            false,
            vec![(2, 35)],
            vec![16, 8],
        ),
    ] {
        for context in [
            NameInterpretationContext::Molecular,
            NameInterpretationContext::Substituent,
        ] {
            let g = target(
                n,
                &sites,
                external,
                &extra,
                &kinds,
                context == NameInterpretationContext::Molecular,
            );
            let plan = english::acyl_role::plan_acyl_role(&g, false)
                .unwrap()
                .unwrap_or_else(|| panic!("no actual plan: {name}"));
            assert_eq!(plan.graph(), &g);
            assert_eq!(plan.sites().len(), sites.len());
            for (_, id) in plan.sites() {
                assert!(
                    g.atoms
                        .iter()
                        .any(|a| &a.id == id && kinds.contains(&a.atomic_number))
                );
            }
            if sites.len() == 1 && kinds[0] != 8 {
                assert_eq!(plan.oxygen(), None);
            }
            let named = structure_to_name_with_context(&g, &opts(NameKind::Preferred), context)
                .unwrap_or_else(|e| panic!("{name}/{context:?}: {e:?}"));
            assert_eq!(named.name, name);
            let direct = english::functional_acyl::parse_functional_acyl_structure(name)
                .unwrap()
                .unwrap();
            assert!(
                direct.graph().is_isomorphic_to(&g_attachment(&g)).unwrap(),
                "direct: {name}"
            );
            assert_eq!(
                direct
                    .kinds()
                    .iter()
                    .map(|k| k.atomic_number())
                    .collect::<Vec<_>>(),
                kinds
            );
            let parsed =
                name_to_structure_with_context(&input(name, Some(NameKind::Preferred)), context)
                    .unwrap_or_else(|e| panic!("inverse {name}: {e:?}"));
            assert!(parsed.graph.is_isomorphic_to(&g).unwrap(), "{name}");
            let v2 =
                name_to_structure_v2_with_context(&input(name, Some(NameKind::Preferred)), context)
                    .unwrap();
            assert!(
                v2.graph
                    .is_isomorphic_to(&ChemicalGraphV2::from_v1(&g))
                    .unwrap()
            );
        }
    }
}
fn g_attachment(g: &ChemicalGraphV1) -> ChemicalGraphV1 {
    let mut g = g.clone();
    let mut sites = g.free_valence_topology().unwrap().sites;
    for a in &mut g.atoms {
        if a.radical == RadicalState::Doublet {
            sites.push(FreeValenceSiteV1 {
                atom: a.id.clone(),
                order: FreeValenceOrderV1::Single,
            });
            a.radical = RadicalState::None;
        }
    }
    g.set_free_valence_topology(FreeValenceTopologyV1 { sites })
        .unwrap();
    g
}

fn aromatic_target(z: u8, molecular: bool) -> ChemicalGraphV1 {
    let mut atoms = (0..8)
        .map(|i| AtomV1 {
            id: format!("r{i}"),
            atomic_number: if i == 7 { z } else { 6 },
            isotope: None,
            formal_charge: 0,
            implicit_hydrogens: if i == 7 {
                u8::from(z == 7)
            } else {
                u8::from(i >= 2)
            },
            radical: if i == 0 && molecular {
                RadicalState::Doublet
            } else {
                RadicalState::None
            },
        })
        .collect::<Vec<_>>();
    atoms[0].implicit_hydrogens = 0;
    let mut edges = vec![(0, 1, BondKind::Single), (0, 7, BondKind::Double)];
    for i in 1..=6 {
        edges.push((i, if i == 6 { 1 } else { i + 1 }, BondKind::Aromatic));
    }
    let mut g = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "ar".into(),
            count: 1,
            atoms: atoms.iter().map(|a| a.id.clone()).collect(),
        }],
        atoms,
        bonds: edges
            .into_iter()
            .enumerate()
            .map(|(i, (a, b, k))| BondV1 {
                id: format!("e{i}"),
                atoms: [format!("r{a}"), format!("r{b}")],
                kind: k,
                dative_direction: None,
            })
            .collect(),
        stereo: vec![],
        assumptions: vec![],
    };
    if !molecular {
        g.set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: "r0".into(),
                order: FreeValenceOrderV1::Single,
            }],
        })
        .unwrap();
    }
    g.validate().unwrap();
    g
}
#[test]
fn aromatic_functional_suffixes_use_the_same_actual_parent() {
    for (z, name) in [(16, "benzenecarbothioyl"), (7, "benzenecarboximidoyl")] {
        for context in [
            NameInterpretationContext::Molecular,
            NameInterpretationContext::Substituent,
        ] {
            let g = aromatic_target(z, context == NameInterpretationContext::Molecular);
            assert_eq!(
                structure_to_name_with_context(&g, &opts(NameKind::Preferred), context)
                    .unwrap()
                    .name,
                name
            );
            assert!(
                name_to_structure_with_context(&input(name, Some(NameKind::Preferred)), context)
                    .unwrap()
                    .graph
                    .is_isomorphic_to(&g)
                    .unwrap()
            );
        }
    }
}
#[test]
fn mixed_plan_retains_the_winning_actual_numbering() {
    let g = target(4, &[1, 4], false, &[], &[16, 8], false);
    let p = english::acyl_role::plan_acyl_role(&g, false)
        .unwrap()
        .unwrap();
    assert_eq!(p.acid_reference().numbering()[0].atom, "a3");
    assert_eq!(
        p.render(NameKind::Preferred).unwrap().name,
        "1-oxo-4-sulfanylidenebutane-1,4-diyl"
    );
}

#[test]
fn mixed_source_qualification_does_not_borrow_selected_output() {
    for (word, kinds, extra) in [
        ("4-sulfanylidene-1-oxobutane-1,4-diyl", vec![8, 16], vec![]),
        ("1-oxo-4-sulfanylidenebutane-4,1-diyl", vec![8, 16], vec![]),
        (
            "4-bromo-1-oxo-5-sulfanylidenepentane-1,5-diyl",
            vec![8, 16],
            vec![(4, 35)],
        ),
    ] {
        let n = if extra.is_empty() { 4 } else { 5 };
        let g = target(n, &[1, n], false, &extra, &kinds, false);
        let direct = english::functional_acyl::parse_functional_acyl_structure(word)
            .unwrap()
            .unwrap();
        assert!(!direct.source_qualified());
        assert!(direct.graph().is_isomorphic_to(&g).unwrap());
        let a = analyze_name(
            &input(word, None),
            &NameAnalysisOptions {
                context: NameInterpretationContext::Substituent,
                output_request: Some(NameKind::Preferred),
            },
        )
        .unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
        assert_eq!(a.supplied.designation, None);
        assert!(a.requested_output.unwrap().is_ok());
    }
    let general = "1-oxo-4-thioxobutane-1,4-diyl";
    let g = target(4, &[1, 4], false, &[], &[8, 16], false);
    let a = analyze_name(
        &input(general, Some(NameKind::Systematic)),
        &NameAnalysisOptions {
            context: NameInterpretationContext::Substituent,
            output_request: Some(NameKind::Preferred),
        },
    )
    .unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
    assert!(a.input_requirement.is_ok());
    assert_eq!(
        a.supplied.designation,
        Some(english::general::NameDesignation::GeneralSystematic)
    );
    assert_eq!(
        a.requested_output.unwrap().unwrap().name,
        "1-oxo-4-sulfanylidenebutane-1,4-diyl"
    );
}

#[test]
fn actual_types_and_every_typed_reference_survive_arbitrary_storage() {
    use std::collections::BTreeMap;
    for molecular in [false, true] {
        let base = target(5, &[1, 5], false, &[(2, 35)], &[16, 8], molecular);
        let context = if molecular {
            NameInterpretationContext::Molecular
        } else {
            NameInterpretationContext::Substituent
        };
        for seed in 1..=12 {
            let mut g = base.clone();
            let ids = base
                .atoms
                .iter()
                .enumerate()
                .map(|(i, a)| (a.id.clone(), format!("q{seed}-{}", base.atoms.len() - i)))
                .collect::<BTreeMap<_, _>>();
            let mut free = g.free_valence_topology().unwrap();
            for a in &mut g.atoms {
                a.id = ids[&a.id].clone();
            }
            for b in &mut g.bonds {
                b.atoms = [ids[&b.atoms[1]].clone(), ids[&b.atoms[0]].clone()];
            }
            for c in &mut g.components {
                for a in &mut c.atoms {
                    *a = ids[a].clone();
                }
                c.atoms.reverse();
            }
            for s in &mut free.sites {
                s.atom = ids[&s.atom].clone();
            }
            free.sites.reverse();
            g.set_free_valence_topology(free).unwrap();
            let mut state = seed as u64;
            for i in (1..g.atoms.len()).rev() {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                g.atoms.swap(i, (state % (i + 1) as u64) as usize);
            }
            g.bonds.reverse();
            assert!(g.is_isomorphic_to(&base).unwrap());
            let p = english::acyl_role::plan_acyl_role(&g, false)
                .unwrap()
                .unwrap();
            assert_eq!(p.graph(), &g);
            for ((_, id), kind) in p.sites().iter().zip(p.site_kinds()) {
                assert_eq!(
                    g.atoms.iter().find(|a| &a.id == id).unwrap().atomic_number,
                    kind.atomic_number()
                );
            }
            assert_eq!(
                structure_to_name_with_context(&g, &opts(NameKind::Preferred), context)
                    .unwrap()
                    .name,
                "2-bromo-5-oxo-1-sulfanylidenepentane-1,5-diyl"
            );
        }
    }
}

#[test]
fn projected_reference_cannot_erase_descriptors_or_unrepresented_n_substitution() {
    let mut isotope = target(2, &[1], false, &[], &[16], false);
    isotope
        .atoms
        .iter_mut()
        .find(|a| a.atomic_number == 16)
        .unwrap()
        .isotope = Some(34);
    assert!(
        english::acyl_role::plan_acyl_role(&isotope, false)
            .unwrap()
            .is_none()
    );
    let mut substituted = target(2, &[1], false, &[], &[7], false);
    let id = substituted
        .atoms
        .iter()
        .find(|a| a.atomic_number == 7)
        .unwrap()
        .id
        .clone();
    substituted
        .atoms
        .iter_mut()
        .find(|a| a.id == id)
        .unwrap()
        .implicit_hydrogens = 0;
    substituted.atoms.push(AtomV1 {
        id: "n-methyl".into(),
        atomic_number: 6,
        isotope: None,
        formal_charge: 0,
        implicit_hydrogens: 3,
        radical: RadicalState::None,
    });
    substituted.components[0].atoms.push("n-methyl".into());
    substituted.bonds.push(BondV1 {
        id: "n-branch".into(),
        atoms: [id, "n-methyl".into()],
        kind: BondKind::Single,
        dative_direction: None,
    });
    substituted.validate().unwrap();
    assert!(
        english::acyl_role::plan_acyl_role(&substituted, false)
            .unwrap()
            .is_none()
    );
    let mixed = target(4, &[1, 2, 4], true, &[], &[8, 16, 34], false);
    assert!(matches!(
        english::acyl_role::plan_acyl_role(&mixed, false),
        Err(NamingFailure::Unresolved { .. })
    ));
}

#[test]
fn omitted_carbon_locant_is_independent_of_reference_name_category() {
    let expected = polyacid_targets::target(2, &[1], false, &[(2, 8)]);
    let a = name_to_structure_with_context(
        &input("hydroxyethanoic acid", Some(NameKind::Systematic)),
        NameInterpretationContext::Molecular,
    )
    .unwrap();
    assert!(a.graph.is_isomorphic_to(&expected).unwrap());
    let g = target(1, &[1], false, &[], &[16], false);
    let n = structure_to_name_with_context(
        &g,
        &opts(NameKind::Preferred),
        NameInterpretationContext::Substituent,
    )
    .unwrap();
    assert!(
        n.decisions
            .iter()
            .any(|d| d.source_section == "P-66.6.3/Table 6.4")
    );
}

#[test]
fn remaining_carboxy_group_retains_existing_real_partial_acyl_route() {
    let name = "carboxymethanethioyl";
    assert!(
        english::functional_acyl::parse_functional_acyl_structure(name)
            .unwrap()
            .is_none()
    );
    let mut expected = polyacid_targets::target(2, &[1, 2], false, &[]);
    // Literal builder IDs: first intact COOH is C0/O2/OH3; C1/O4 loses OH5.
    expected.atoms.retain(|a| a.id != "a5");
    expected.bonds.retain(|b| !b.atoms.contains(&"a5".into()));
    expected.components[0].atoms.retain(|a| a != "a5");
    expected
        .atoms
        .iter_mut()
        .find(|a| a.id == "a4")
        .unwrap()
        .atomic_number = 16;
    expected
        .atoms
        .iter_mut()
        .find(|a| a.id == "a1")
        .unwrap()
        .radical = RadicalState::Doublet;
    expected
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: "a1".into(),
                order: FreeValenceOrderV1::Single,
            }],
        })
        .unwrap();
    expected.validate().unwrap();
    let parsed = name_to_structure(&input(name, Some(NameKind::Preferred))).unwrap();
    assert!(parsed.graph.is_isomorphic_to(&expected).unwrap());
    assert_eq!(
        structure_to_name(&expected, &opts(NameKind::Preferred))
            .unwrap()
            .name,
        name
    );
}

#[test]
fn forbidden_formyl_hydrogen_substitution_is_not_promoted_to_general_use() {
    for word in ["chloroformyl", "bromomethanethioyl", "aminomethanethioyl"] {
        assert!(
            name_to_structure_with_context(
                &input(word, Some(NameKind::Systematic)),
                NameInterpretationContext::Substituent
            )
            .is_err(),
            "excluded General source accepted: {word}"
        );
    }
    let g = target(1, &[1], false, &[(1, 35)], &[16], false);
    let a = analyze_name(
        &input("bromomethanethioyl", None),
        &NameAnalysisOptions {
            context: NameInterpretationContext::Substituent,
            output_request: None,
        },
    )
    .unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
    assert_ne!(a.supplied.general_use, Some(true));
    assert!(
        matches!(a.supplied.qualification_issue,Some(NamingFailure::Unsupported{ref rule_area,..}) if rule_area.contains("P-65.1.8"))
    );
}
