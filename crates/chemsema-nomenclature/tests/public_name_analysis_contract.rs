//! P12 input spelling and selected output are independently tested chemical facts.
use chemsema_nomenclature::{graph::*, *};
fn graph(
    rows: &[(u8, i16, u8, RadicalState)],
    edges: &[(usize, usize, BondKind)],
) -> ChemicalGraphV1 {
    let atoms: Vec<_> = rows
        .iter()
        .enumerate()
        .map(|(i, (z, q, h, r))| AtomV1 {
            id: format!("a{i}"),
            atomic_number: *z,
            isotope: None,
            formal_charge: *q,
            implicit_hydrogens: *h,
            radical: r.clone(),
        })
        .collect();
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "m".into(),
            atoms: atoms.iter().map(|a| a.id.clone()).collect(),
            count: 1,
        }],
        atoms,
        bonds: edges
            .iter()
            .enumerate()
            .map(|(i, (a, b, k))| BondV1 {
                id: format!("b{i}"),
                atoms: [format!("a{a}"), format!("a{b}")],
                kind: *k,
                dative_direction: None,
            })
            .collect(),
        stereo: vec![],
        assumptions: vec![],
    }
}
fn target(which: u8) -> ChemicalGraphV1 {
    use BondKind::{Double as D, Single as S};
    use RadicalState::None as N;
    match which {
        0 => {
            let mut rows = vec![(6, 0, 1, N); 6];
            rows[0].2 = 0;
            rows.push((8, 0, 1, N));
            let mut e = (0..6)
                .map(|i| (i, (i + 1) % 6, BondKind::Aromatic))
                .collect::<Vec<_>>();
            e.push((0, 6, S));
            graph(&rows, &e)
        }
        1 => graph(
            &[(6, 0, 3, N), (6, 0, 0, N), (8, 0, 0, N), (8, 0, 1, N)],
            &[(0, 1, S), (1, 2, D), (1, 3, S)],
        ),
        2 => graph(
            &[(6, 0, 3, N), (6, 0, 0, N), (6, 0, 3, N), (8, 0, 0, N)],
            &[(0, 1, S), (1, 2, S), (1, 3, D)],
        ),
        3 => {
            let mut rows = vec![(6, 0, 1, N); 6];
            rows[0].2 = 0;
            rows[1].2 = 0;
            rows.extend([(6, 0, 3, N), (6, 0, 3, N)]);
            let mut e = (0..6)
                .map(|i| (i, (i + 1) % 6, if i % 2 == 0 { D } else { S }))
                .collect::<Vec<_>>();
            e.extend([(0, 6, S), (1, 7, S)]);
            graph(&rows, &e)
        }
        _ => graph(&[(6, 1, 2, RadicalState::Doublet)], &[]),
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
fn source_permitted_pin_and_input_alias_requirements_are_consistent() {
    let cases = [
        ("phenol", NameKind::Systematic, true, 0),
        ("acetic acid", NameKind::Systematic, true, 1),
        ("acetone", NameKind::Preferred, false, 2),
        ("ethanoic acid", NameKind::Retained, false, 1),
        ("o-xylene", NameKind::Preferred, false, 3),
        ("methyliumyl", NameKind::Systematic, true, 4),
    ];
    let mut mismatches = vec![];
    for (name, kind, allowed, which) in cases {
        let parsed = name_to_structure(&input(name, Some(kind)));
        println!("{name} {kind:?}: accepted={}", parsed.is_ok());
        if let Ok(p) = &parsed {
            assert!(p.graph.is_isomorphic_to(&target(which)).unwrap(), "{name}");
        }
        if parsed.is_ok() != allowed {
            mismatches.push(format!(
                "{name} {kind:?}: expected accepted={allowed}, actual={}",
                parsed.is_ok()
            ));
        }
    }
    assert!(mismatches.is_empty(), "{}", mismatches.join("\n"));
}

fn options(output: Option<NameKind>) -> NameAnalysisOptions {
    NameAnalysisOptions {
        context: NameInterpretationContext::Molecular,
        output_request: output,
    }
}

#[test]
fn input_qualification_failure_preserves_structure_and_separate_output() {
    use english::general::NameDesignation as D;
    for (name, request, which, supplied, retained, output_name) in [
        (
            "ethanoic acid",
            NameKind::Retained,
            1,
            D::GeneralSystematic,
            false,
            "acetic acid",
        ),
        (
            "acetone",
            NameKind::Preferred,
            2,
            D::RetainedGeneral,
            true,
            "propan-2-one",
        ),
        (
            "o-xylene",
            NameKind::Preferred,
            3,
            D::RetainedGeneral,
            true,
            "1,2-xylene",
        ),
    ] {
        let i = input(name, Some(request));
        let a = analyze_name(&i, &options(Some(NameKind::Preferred))).unwrap();
        assert!(
            a.parsed.graph.is_isomorphic_to(&target(which)).unwrap(),
            "{name}"
        );
        assert_eq!(a.supplied.name, name);
        assert_eq!(a.supplied.designation, Some(supplied));
        assert_eq!(a.supplied.is_retained, Some(retained));
        assert!(a.input_requirement.is_err(), "{name}");
        assert_eq!(a.requested_output.unwrap().unwrap().name, output_name);
        let b = analyze_name_v2(&i, &options(Some(NameKind::Preferred))).unwrap();
        assert!(
            b.parsed
                .graph
                .is_isomorphic_to(&ChemicalGraphV2::from_v1(&target(which)))
                .unwrap()
        );
        assert_eq!(a.supplied, b.supplied);
        assert_eq!(a.input_requirement, b.input_requirement);
        assert!(name_to_structure(&i).is_err());
        assert!(name_to_structure_v2(&i).is_err());
    }
}

#[test]
fn general_request_accepts_retained_pin_without_relabelling() {
    use english::general::NameDesignation as D;
    for (name, which) in [("phenol", 0), ("acetic acid", 1)] {
        let i = input(name, Some(NameKind::Systematic));
        let a = analyze_name(&i, &options(Some(NameKind::Systematic))).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&target(which)).unwrap());
        assert!(a.input_requirement.is_ok());
        assert_eq!(a.supplied.designation, Some(D::RetainedPreferred));
        assert_eq!(a.supplied.is_retained, Some(true));
        let n = a.requested_output.unwrap().unwrap();
        assert_eq!(n.iupac_designation(), Some(D::RetainedPreferred));
        assert_eq!(n.name, name);
        let p = name_to_structure(&i).unwrap();
        let q = name_to_structure_v2(&i).unwrap();
        assert_eq!(p.canonical_name, q.canonical_name);
        assert_eq!(p.kind, q.kind);
    }
}

#[test]
fn canonical_properties_and_trace_are_independent_of_general_input_request() {
    use english::general::NameDesignation as D;
    let i = input("ethanoic acid", Some(NameKind::Systematic));
    let a = analyze_name(&i, &options(None)).unwrap();
    assert_eq!(a.supplied.designation, Some(D::GeneralSystematic));
    assert_eq!(a.canonical.designation, Some(D::RetainedPreferred));
    assert_eq!(a.canonical.name, "acetic acid");
    let p = name_to_structure(&i).unwrap();
    let q = name_to_structure_v2(&i).unwrap();
    assert_eq!(p.canonical_name, "acetic acid");
    assert_eq!(p.canonical_name, q.canonical_name);
    assert_eq!(p.decisions, q.decisions);
    assert_eq!(p.kind, q.kind);
}

#[test]
fn general_yl_suffix_status_is_carried_by_its_own_ast() {
    use english::general::NameDesignation as D;
    let target = graph(
        &[
            (6, 0, 2, RadicalState::Doublet),
            (6, 0, 2, RadicalState::None),
            (6, 0, 3, RadicalState::None),
        ],
        &[(0, 1, BondKind::Single), (1, 2, BondKind::Single)],
    );
    let i = input("propan-1-yl", Some(NameKind::Systematic));
    let a = analyze_name(&i, &options(None)).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());
    assert_eq!(a.supplied.designation, Some(D::GeneralSystematic));
    assert_eq!(a.canonical.name, "propyl");
    assert!(a.input_requirement.is_ok());
    for p in [
        name_to_structure_with_context(&i, NameInterpretationContext::Molecular).unwrap(),
        name_to_structure(&i).unwrap(),
    ] {
        // Legacy deliberately adds attachment semantics; the explicit Molecular
        // analysis above proves the actual radical target independently.
        assert_eq!(p.canonical_name, "propyl");
    }
    assert!(
        name_to_structure_with_context(
            &input("propan-1-yl", Some(NameKind::Preferred)),
            NameInterpretationContext::Molecular
        )
        .is_err()
    );
}

#[test]
fn unavailable_whole_salt_qualification_and_output_preserve_actual_components() {
    let mut target = graph(
        &[
            (6, 1, 2, RadicalState::None),
            (6, 0, 3, RadicalState::None),
            (17, -1, 0, RadicalState::None),
        ],
        &[(0, 1, BondKind::Single)],
    );
    target.components = vec![
        ComponentV1 {
            id: "c".into(),
            atoms: vec!["a0".into(), "a1".into()],
            count: 1,
        },
        ComponentV1 {
            id: "a".into(),
            atoms: vec!["a2".into()],
            count: 1,
        },
    ];
    let i = input("ethan-1-ylium chloride", Some(NameKind::Preferred));
    let a = analyze_name(&i, &options(Some(NameKind::Preferred))).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());
    assert_eq!(a.supplied.designation, None);
    assert!(a.supplied.qualification_issue.is_some());
    assert!(a.input_requirement.is_err());
    assert!(a.requested_output.unwrap().is_err());
    assert!(a.canonical.qualification_issue.is_some());
    let b = analyze_name_v2(&i, &options(Some(NameKind::Preferred))).unwrap();
    assert!(
        b.parsed
            .graph
            .is_isomorphic_to(&ChemicalGraphV2::from_v1(&target))
            .unwrap()
    );
    assert!(b.input_requirement.is_err());
    assert!(b.requested_output.unwrap().is_err());
}

#[test]
fn v2_owning_parser_preserves_structure_when_pin_output_is_unavailable() {
    use english::general::NameDesignation as D;
    let target = ChemicalGraphV2::from_v1(&graph(
        &[
            (26, 0, 0, RadicalState::None),
            (6, 0, 2, RadicalState::None),
            (6, 0, 2, RadicalState::None),
            (6, 0, 2, RadicalState::None),
            (6, 0, 2, RadicalState::None),
        ],
        &[
            (0, 1, BondKind::Single),
            (1, 2, BondKind::Single),
            (2, 3, BondKind::Single),
            (3, 4, BondKind::Single),
            (4, 0, BondKind::Single),
        ],
    ));
    let i = input("ferrolane", Some(NameKind::Preferred));
    let a = analyze_name_v2(&i, &options(Some(NameKind::Preferred))).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());
    assert_eq!(a.supplied.designation, Some(D::GeneralSystematic));
    assert!(a.input_requirement.is_err());
    assert!(
        matches!(a.requested_output.unwrap(), Err(NamingFailure::Unsupported { ref rule_area, .. }) if rule_area.contains("P-69.4"))
    );
    assert!(name_to_structure_v2(&i).is_err());
    let general = analyze_name_v2(
        &input("ferrolane", Some(NameKind::Systematic)),
        &options(None),
    )
    .unwrap();
    assert!(general.input_requirement.is_ok());
    assert!(general.parsed.graph.is_isomorphic_to(&target).unwrap());
}

#[test]
fn source_selected_ketone_and_preselected_noncarbon_form_keep_distinct_status() {
    use english::general::NameDesignation as D;
    let ketone = analyze_name(
        &input("propan-2-one", Some(NameKind::Preferred)),
        &options(None),
    )
    .unwrap();
    assert!(ketone.parsed.graph.is_isomorphic_to(&target(2)).unwrap());
    assert_eq!(ketone.supplied.designation, Some(D::Preferred));
    assert_eq!(ketone.supplied.is_retained, Some(false));
    assert!(ketone.input_requirement.is_ok());
    let target = graph(
        &[
            (14, 0, 1, RadicalState::None),
            (17, 0, 0, RadicalState::None),
            (17, 0, 0, RadicalState::None),
            (17, 0, 0, RadicalState::None),
        ],
        &[
            (0, 1, BondKind::Single),
            (0, 2, BondKind::Single),
            (0, 3, BondKind::Single),
        ],
    );
    let i = input("trichlorosilane", Some(NameKind::Systematic));
    let a = analyze_name(&i, &options(Some(NameKind::Systematic))).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());
    assert_eq!(a.supplied.designation, Some(D::Preselected));
    assert!(a.input_requirement.is_ok());
    assert_eq!(
        a.requested_output.unwrap().unwrap().iupac_designation(),
        Some(D::Preselected)
    );
    let p = analyze_name(
        &input("trichlorosilane", Some(NameKind::Preferred)),
        &options(None),
    )
    .unwrap();
    assert!(p.input_requirement.is_err());
    assert!(p.parsed.graph.is_isomorphic_to(&target).unwrap());
}

#[test]
fn homogeneous_large_multiplier_keeps_real_structure_and_preselected_properties() {
    let mut rows = vec![(14, 0, 0, RadicalState::None); 12];
    let mut edges = (0..11)
        .map(|i| (i, i + 1, BondKind::Single))
        .collect::<Vec<_>>();
    for silicon in 0..12 {
        let chlorine_count = if silicon == 0 || silicon == 11 { 3 } else { 2 };
        for _ in 0..chlorine_count {
            edges.push((silicon, rows.len(), BondKind::Single));
            rows.push((17, 0, 0, RadicalState::None));
        }
    }
    let target = graph(&rows, &edges);
    // P-14.3.4.5/P-21.2.2: complete uniform substitution gives this actual
    // Si12Cl26 structure. The generic multiplier now renders this actual name.
    let i = input("hexacosachlorododecasilane", None);
    let a = analyze_name(&i, &options(Some(NameKind::Systematic))).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());
    assert!(a.canonical.qualification_issue.is_none(),"{:?}",a.canonical);
    assert_eq!(a.canonical.name,"hexacosachlorododecasilane");
    assert_eq!(a.canonical.designation,Some(english::general::NameDesignation::Preselected));
    assert_eq!(a.requested_output.unwrap().unwrap().name,"hexacosachlorododecasilane");
    assert!(
        name_to_structure(&i)
            .unwrap()
            .graph
            .is_isomorphic_to(&target)
            .unwrap()
    );
    let b = analyze_name_v2(&i, &options(Some(NameKind::Systematic))).unwrap();
    assert!(
        b.parsed
            .graph
            .is_isomorphic_to(&ChemicalGraphV2::from_v1(&target))
            .unwrap()
    );
    assert!(b.canonical.qualification_issue.is_none());
    assert_eq!(b.canonical.designation,Some(english::general::NameDesignation::Preselected));
    assert_eq!(b.requested_output.unwrap().unwrap().name,"hexacosachlorododecasilane");
    let preferred=analyze_name(&input("hexacosachlorododecasilane",Some(NameKind::Preferred)),&options(None)).unwrap();
    assert!(preferred.parsed.graph.is_isomorphic_to(&target).unwrap());assert!(preferred.input_requirement.is_err());
}

#[test]
fn conflicting_frozen_pin_sources_preserve_the_complete_organometallic_structure() {
    use graph_v2::*;
    let mut rows = vec![(76, 2, 0, RadicalState::None)];
    for i in 0..10 {
        rows.push((
            6,
            if i % 5 == 0 { -1 } else { 0 },
            if i == 0 { 0 } else { 1 },
            RadicalState::None,
        ));
    }
    rows.extend([
        (6, 0, 2, RadicalState::None),
        (6, 0, 2, RadicalState::None),
        (8, 0, 1, RadicalState::None),
    ]);
    let mut edges = vec![
        (1, 11, BondKind::Single),
        (11, 12, BondKind::Single),
        (12, 13, BondKind::Single),
    ];
    for start in [1, 6] {
        for i in 0..5 {
            edges.push((start + i, start + (i + 1) % 5, BondKind::Aromatic));
        }
    }
    let mut target = ChemicalGraphV2::from_v1(&graph(&rows, &edges));
    target.interactions = [1, 6]
        .into_iter()
        .map(|start| MultiCenterInteractionV2 {
            id: format!("eta{start}"),
            kind: InteractionKindV2::Coordination,
            centers: vec![
                InteractionCenterV2 {
                    role: InteractionRoleV2::Donor,
                    atoms: (start..start + 5).map(|i| format!("a{i}")).collect(),
                },
                InteractionCenterV2 {
                    role: InteractionRoleV2::Acceptor,
                    atoms: vec!["a0".into()],
                },
            ],
        })
        .collect();
    target.validate().unwrap();
    let i = input("2-(osmocen-1-yl)ethanol", Some(NameKind::Preferred));
    let a = analyze_name_v2(&i, &options(Some(NameKind::Preferred))).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());
    assert_eq!(a.supplied.designation, None);
    assert!(
        matches!(a.supplied.qualification_issue,Some(NamingFailure::Unresolved{ref rule_area,..}) if rule_area.contains("conflict"))
    );
    assert!(a.input_requirement.is_err());
    assert!(
        matches!(a.requested_output.unwrap(), Err(NamingFailure::Unresolved { ref rule_area, .. }) if rule_area.contains("P-69.2.7"))
    );
    assert!(name_to_structure_v2(&i).is_err());
    for (index, mut g) in [target.clone(), target].into_iter().enumerate() {
        g.atoms.rotate_left(3 + index);
        g.atoms.swap(2, 9);
        g.bonds.rotate_left(4);
        g.interactions.reverse();
        assert!(
            structure_v2_to_name(
                &g,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred
                }
            )
            .is_err_and(|e| matches!(e, NamingFailure::Unresolved { ref rule_area, .. } if rule_area.contains("P-69.2.7")))
        );
    }
    let p = name_to_structure_v2(&input("2-(osmocen-1-yl)ethanol", None)).unwrap();
    assert_eq!(p.kind, NameKind::Systematic);
    assert!(p.warnings.iter().any(|w| w.contains("conflict")));
}

#[test]
fn explicit_selection_budget_keeps_independently_built_structure_and_typed_reason() {
    // Independently construct Si256H513Cl: a single Si chain with terminal Cl.
    // This is inside the direct grammar, beyond the existing total-atom planner cap.
    let mut rows = vec![(14, 0, 2, RadicalState::None); 256];
    rows[255].2 = 3;
    rows.push((17, 0, 0, RadicalState::None));
    let mut edges = (0..255)
        .map(|i| (i, i + 1, BondKind::Single))
        .collect::<Vec<_>>();
    edges.push((0, 256, BondKind::Single));
    let target = graph(&rows, &edges);
    let i = input("1-chlorohexapentacontadictasilane", None);
    for v2 in [false, true] {
        let (actual, issue) = if v2 {
            let a = analyze_name_v2(&i, &options(None)).unwrap();
            (
                a.parsed.graph.try_into_v1().unwrap(),
                a.canonical.qualification_issue,
            )
        } else {
            let a = analyze_name(&i, &options(None)).unwrap();
            (a.parsed.graph, a.canonical.qualification_issue)
        };
        assert!(actual.is_isomorphic_to(&target).unwrap());
        assert!(matches!(
            issue,
            Some(NamingFailure::ResourceLimit {
                limit: 256,
                actual: 257,
                ..
            })
        ));
    }
}

#[test]
fn unrelated_legacy_nonmatches_do_not_claim_a_fullerene_failure() {
    let e = name_to_structure(&input("notachemicalname", None)).unwrap_err();
    assert!(
        matches!(e, NamingFailure::Unsupported { ref rule_area, ref feature }
        if rule_area == "P-12.4 legacy parsing applicability" && feature.contains("diagnostics"))
    );
}

#[test]
fn recognized_locanted_eta6_ligand_keeps_its_family_rendering_boundary() {
    use graph_v2::*;
    // Independent graph in the current V2 neutral carbonyl bond convention:
    // eta-six 1,3-dichlorobenzene + Cr(CO)3, not a source-name parser target.
    let mut rows = vec![(6, 0, 1, RadicalState::None); 6];
    rows[0].2 = 0;
    rows[2].2 = 0;
    rows.extend([
        (17, 0, 0, RadicalState::None),
        (17, 0, 0, RadicalState::None),
        (24, 0, 0, RadicalState::None),
    ]);
    let mut edges = (0..6)
        .map(|i| (i, (i + 1) % 6, BondKind::Aromatic))
        .collect::<Vec<_>>();
    edges.extend([(0, 6, BondKind::Single), (2, 7, BondKind::Single)]);
    for _ in 0..3 {
        let c = rows.len();
        rows.extend([(6, 0, 0, RadicalState::None), (8, 0, 0, RadicalState::None)]);
        edges.extend([(8, c, BondKind::Single), (c, c + 1, BondKind::Triple)]);
    }
    let mut target = ChemicalGraphV2::from_v1(&graph(&rows, &edges));
    target.interactions.push(MultiCenterInteractionV2 {
        id: "eta".into(),
        kind: InteractionKindV2::Coordination,
        centers: vec![
            InteractionCenterV2 {
                role: InteractionRoleV2::Donor,
                atoms: (0..6).map(|i| format!("a{i}")).collect(),
            },
            InteractionCenterV2 {
                role: InteractionRoleV2::Acceptor,
                atoms: vec!["a8".into()],
            },
        ],
    });
    target.validate().unwrap();
    for mut g in [target.clone(), target] {
        g.atoms.rotate_left(4);
        g.bonds.reverse();
        let e = structure_v2_to_name(
            &g,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Systematic,
            },
        )
        .unwrap_err();
        assert!(
            matches!(e, NamingFailure::Unsupported { ref rule_area, ref feature } if rule_area.contains("P-69.2.6") && feature.contains("locanted-ligand ordering")),
            "{e:?}"
        );
    }
}
