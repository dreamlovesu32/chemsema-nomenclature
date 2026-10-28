use chemsema_nomenclature::{graph::*, *};
#[path = "support/acyl_n_targets.rs"]
mod acyl_targets;
use acyl_targets::target;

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
fn n_anion(
    c: usize,
    ring: bool,
    extra: &[(usize, u8)],
    radical: bool,
    count: u32,
) -> ChemicalGraphV1 {
    let mut g = target(c, ring, extra);
    if !radical {
        let n = g.atoms.iter_mut().find(|a| a.formal_charge == -1).unwrap();
        n.radical = RadicalState::None;
        n.implicit_hydrogens = 1;
    }
    g.components[0].count = count;
    g
}
fn add_atomic(mut g: ChemicalGraphV1, ions: &[(u8, i16, u32)]) -> ChemicalGraphV1 {
    for (i, &(z, q, count)) in ions.iter().enumerate() {
        let id = format!("metal-{i}");
        g.atoms.push(AtomV1 {
            id: id.clone(),
            atomic_number: z,
            isotope: None,
            formal_charge: q,
            implicit_hydrogens: 0,
            radical: RadicalState::None,
        });
        g.components.push(ComponentV1 {
            id: format!("counterion-{i}"),
            atoms: vec![id],
            count,
        });
    }
    g.validate().unwrap();
    g
}
fn join(mut left: ChemicalGraphV1, mut right: ChemicalGraphV1) -> ChemicalGraphV1 {
    for a in &mut right.atoms {
        a.id = format!("right/{}", a.id);
    }
    for b in &mut right.bonds {
        b.id = format!("right/{}", b.id);
        for id in &mut b.atoms {
            *id = format!("right/{id}");
        }
    }
    for c in &mut right.components {
        c.id = format!("right/{}", c.id);
        for id in &mut c.atoms {
            *id = format!("right/{id}");
        }
    }
    left.atoms.extend(right.atoms);
    left.bonds.extend(right.bonds);
    left.components.extend(right.components);
    left.validate().unwrap();
    left
}
fn aminium(poly: bool, count: u32) -> ChemicalGraphV1 {
    let (atoms, edges) = if poly {
        (
            vec![(6, 0, 2), (6, 0, 2), (7, 1, 3), (7, 1, 3)],
            vec![(0, 1), (0, 2), (1, 3)],
        )
    } else {
        (
            vec![(7, 1, 0), (6, 0, 3), (6, 0, 3), (6, 0, 3), (6, 0, 3)],
            vec![(0, 1), (0, 2), (0, 3), (0, 4)],
        )
    };
    let atoms = atoms
        .iter()
        .enumerate()
        .map(|(i, &(z, q, h))| AtomV1 {
            id: format!("c{i}"),
            atomic_number: z,
            isotope: None,
            formal_charge: q,
            implicit_hydrogens: h,
            radical: RadicalState::None,
        })
        .collect::<Vec<_>>();
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "cation".into(),
            atoms: atoms.iter().map(|a| a.id.clone()).collect(),
            count,
        }],
        atoms,
        bonds: edges
            .iter()
            .enumerate()
            .map(|(i, (a, b))| BondV1 {
                id: format!("cb{i}"),
                atoms: [format!("c{a}"), format!("c{b}")],
                kind: BondKind::Single,
                dative_direction: None,
            })
            .collect(),
        stereo: vec![],
        assumptions: vec![],
    }
}

fn permuted(graph: &ChemicalGraphV1, seed: usize) -> ChemicalGraphV1 {
    let mut g = graph.clone();
    let rename = |id: &str| format!("perm{seed}/{id}");
    g.atoms.reverse();
    let n = g.atoms.len();
    g.atoms.rotate_left(seed % n);
    for a in &mut g.atoms {
        a.id = rename(&a.id);
    }
    g.bonds.reverse();
    for b in &mut g.bonds {
        b.id = rename(&b.id);
        b.atoms = [rename(&b.atoms[1]), rename(&b.atoms[0])];
    }
    g.components.reverse();
    for c in &mut g.components {
        c.id = rename(&c.id);
        c.atoms.reverse();
        for id in &mut c.atoms {
            *id = rename(id);
        }
    }
    g
}

#[test]
fn atomic_salt_interpretation_keeps_actual_n_state_and_independent_counts() {
    for (name, g) in [
        (
            "sodium acetylazanide",
            add_atomic(n_anion(2, false, &[], false, 1), &[(11, 1, 1)]),
        ),
        (
            "potassium (3-bromopropanoyl)azanidyl",
            add_atomic(n_anion(3, false, &[(2, 35)], true, 1), &[(19, 1, 1)]),
        ),
        (
            "calcium bis(acetylazanide)",
            add_atomic(n_anion(2, false, &[], false, 2), &[(20, 2, 1)]),
        ),
        (
            "disodium bis(acetylazanidyl)",
            add_atomic(n_anion(2, false, &[], true, 2), &[(11, 1, 2)]),
        ),
        (
            "lithium sodium bis(benzoylazanide)",
            add_atomic(n_anion(0, true, &[], false, 2), &[(3, 1, 1), (11, 1, 1)]),
        ),
    ] {
        let result = analyze_name(
            &input(name, None),
            &NameAnalysisOptions {
                context: NameInterpretationContext::Molecular,
                output_request: Some(NameKind::Preferred),
            },
        )
        .unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert!(result.parsed.graph.is_isomorphic_to(&g).unwrap(), "{name}");
        assert!(result.requested_output.unwrap().is_err());
        assert_eq!(result.supplied.designation, None);
        assert_ne!(result.supplied.general_use, Some(true));
        let v2 = name_to_structure_v2_with_context(
            &input(name, None),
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
fn base_cation_and_acyl_n_anion_share_the_binary_public_naming_path() {
    for (name, g) in [
        (
            "N,N,N-trimethylmethanaminium acetylazanide",
            join(aminium(false, 1), n_anion(2, false, &[], false, 1)),
        ),
        (
            "N,N,N-trimethylmethanaminium (3-bromopropanoyl)azanidyl",
            join(aminium(false, 1), n_anion(3, false, &[(2, 35)], true, 1)),
        ),
        (
            "ethane-1,2-bis(aminium) bis(acetylazanide)",
            join(aminium(true, 1), n_anion(2, false, &[], false, 2)),
        ),
        (
            "ethane-1,2-bis(aminium) bis[(3-bromopropanoyl)azanidyl]",
            join(aminium(true, 1), n_anion(3, false, &[(2, 35)], true, 2)),
        ),
    ] {
        for seed in 0..4 {
            let current = permuted(&g, seed);
            let named = structure_to_name_with_context(
                &current,
                &options(NameKind::Preferred),
                NameInterpretationContext::Molecular,
            )
            .unwrap_or_else(|e| panic!("{name}: {e:?}"));
            assert_eq!(named.name, name);
            assert!(
                named
                    .decisions
                    .iter()
                    .any(|d| d.source_section == "P-77.1.1")
            );
            let plan = english::ionic_plan::plan_ionic_graph(&current)
                .unwrap()
                .unwrap();
            assert_eq!(plan.graph(), &current);
        }
        let parsed = name_to_structure_with_context(
            &input(name, Some(NameKind::Preferred)),
            NameInterpretationContext::Molecular,
        )
        .unwrap();
        assert!(parsed.graph.is_isomorphic_to(&g).unwrap());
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
fn actual_bindings_and_source_ast_survive_anion_id_prefixing() {
    use english::{
        acyl_nitrogen::AcylNitrogenOperation,
        ionic_plan::{IonicComponentAst, parse_ionic_name},
    };
    for name in [
        "potassium (3-bromopropanoyl)azanidyl",
        "ethane-1,2-bis(aminium) bis[(3-bromopropanoyl)azanidyl]",
    ] {
        let parsed = parse_ionic_name(name).unwrap().unwrap();
        let (ast, bindings, atoms, count) = parsed
            .component_asts
            .iter()
            .find_map(|a| match a {
                IonicComponentAst::AcylNitrogen {
                    ast,
                    bindings,
                    atoms,
                    count,
                } => Some((ast, bindings, atoms, *count)),
                _ => None,
            })
            .unwrap();
        assert_eq!(ast.operation, AcylNitrogenOperation::RadicalAnion);
        assert_eq!(ast.acid.carbons, 3);
        assert!(ast.syntax_qualified);
        assert!(!ast.general_form);
        let n = parsed
            .graph
            .atoms
            .iter()
            .find(|a| a.id == bindings.nitrogen)
            .unwrap();
        assert_eq!(
            (n.atomic_number, n.formal_charge, n.implicit_hydrogens),
            (7, -1, 0)
        );
        assert_eq!(n.radical, RadicalState::Doublet);
        let c = parsed
            .graph
            .atoms
            .iter()
            .find(|a| a.id == bindings.carbonyl_carbon)
            .unwrap();
        let o = parsed
            .graph
            .atoms
            .iter()
            .find(|a| a.id == bindings.carbonyl_oxygen)
            .unwrap();
        assert_eq!((c.atomic_number, o.atomic_number), (6, 8));
        assert!(parsed.graph.bonds.iter().any(|b| b.kind == BondKind::Double
            && b.atoms.contains(&c.id)
            && b.atoms.contains(&o.id)));
        assert!(parsed.graph.bonds.iter().any(|b| b.kind == BondKind::Single
            && b.atoms.contains(&c.id)
            && b.atoms.contains(&n.id)));
        let component = parsed
            .graph
            .components
            .iter()
            .find(|c| c.atoms.contains(&n.id))
            .unwrap();
        assert_eq!(component.count, count);
        assert_eq!(component.atoms, *atoms);
        assert!(
            atoms
                .iter()
                .all(|id| parsed.graph.atoms.iter().any(|a| &a.id == id))
        );
        if name.starts_with("ethane") {
            assert!(n.id.starts_with("anion/"));
            assert_eq!(count, 2);
        }
    }
}

#[test]
fn source_general_use_and_unresolved_pin_are_independent_for_the_complete_salt() {
    let name = "N,N,N-trimethylmethanaminium (2-aminopropanoyl)azanidyl";
    let expected = join(aminium(false, 1), n_anion(3, false, &[(1, 7)], true, 1));
    let result = analyze_name(
        &input(name, Some(NameKind::Systematic)),
        &NameAnalysisOptions {
            context: NameInterpretationContext::Molecular,
            output_request: Some(NameKind::Preferred),
        },
    )
    .unwrap();
    assert!(result.parsed.graph.is_isomorphic_to(&expected).unwrap());
    assert!(result.input_requirement.is_ok());
    assert_eq!(result.supplied.designation,Some(english::general::NameDesignation::GeneralSystematic));
    assert_eq!(result.supplied.general_use, Some(true));
    assert!(matches!(
        result.supplied.qualification_issue,
        Some(NamingFailure::Unsupported {rule_area,..}) if rule_area.contains("P-100")
    ));
    assert!(matches!(
        result.requested_output.unwrap(),
        Err(NamingFailure::Unsupported {rule_area,..}) if rule_area.contains("P-100")
    ));
    let named = structure_to_name_with_context(
        &expected,
        &options(NameKind::Systematic),
        NameInterpretationContext::Molecular,
    )
    .unwrap();
    assert_eq!(named.name, name);
    assert_eq!(named.kind, NameKind::Systematic);
    let v2 = analyze_name_v2(
        &input(name, Some(NameKind::Systematic)),
        &NameAnalysisOptions {
            context: NameInterpretationContext::Molecular,
            output_request: Some(NameKind::Preferred),
        },
    )
    .unwrap();
    assert!(v2.input_requirement.is_ok());
    assert_eq!(v2.supplied.designation,Some(english::general::NameDesignation::GeneralSystematic));
    assert_eq!(v2.supplied.general_use, Some(true));
    assert!(
        v2.parsed
            .graph
            .is_isomorphic_to(&ChemicalGraphV2::from_v1(&expected))
            .unwrap()
    );
}

#[test]
fn incorrect_child_frame_cannot_borrow_general_permission_from_its_stem() {
    let expected = join(aminium(false, 1), n_anion(2, false, &[], false, 1));
    for (name, valid_general) in [
        ("N,N,N-trimethylmethanaminium ethanoylazanide", true),
        ("N,N,N-trimethylmethanaminium (ethanoyl)azanide", false),
    ] {
        let result = analyze_name(
            &input(name, Some(NameKind::Systematic)),
            &NameAnalysisOptions {
                context: NameInterpretationContext::Molecular,
                output_request: Some(NameKind::Preferred),
            },
        )
        .unwrap();
        assert!(result.parsed.graph.is_isomorphic_to(&expected).unwrap());
        assert_eq!(result.input_requirement.is_ok(), valid_general);
        assert_eq!(result.supplied.general_use == Some(true), valid_general);
        assert_eq!(
            result.requested_output.unwrap().unwrap().name,
            "N,N,N-trimethylmethanaminium acetylazanide"
        );
        assert!(
            name_to_structure_v2_with_context(
                &input(name, Some(NameKind::Preferred)),
                NameInterpretationContext::Molecular
            )
            .is_err()
        );
    }
}

#[test]
fn repeated_formula_and_outer_counts_never_become_internal_acyl_multiplication() {
    let name = "bis(N,N,N-trimethylmethanaminium) bis(acetylazanide)";
    let expected = join(aminium(false, 2), n_anion(2, false, &[], false, 2));
    let result = analyze_name(
        &input(name, Some(NameKind::Systematic)),
        &NameAnalysisOptions {
            context: NameInterpretationContext::Molecular,
            output_request: Some(NameKind::Preferred),
        },
    )
    .unwrap();
    assert!(result.parsed.graph.is_isomorphic_to(&expected).unwrap());
    assert!(result.input_requirement.is_ok());
    assert!(result.requested_output.unwrap().is_err());
    assert_eq!(
        structure_to_name_with_context(
            &expected,
            &options(NameKind::Systematic),
            NameInterpretationContext::Molecular
        )
        .unwrap()
        .name,
        name
    );
    assert!(result.parsed.graph.components.iter().all(|c| c.count == 2));
    assert!(matches!(
        english::ionic_plan::parse_ionic_name("dilithium tris(acetylazanide)"),
        Err(NamingFailure::InvalidInput { .. })
    ));
    assert!(matches!(
        english::ionic_plan::parse_ionic_name("calcium acetylazanide"),
        Err(NamingFailure::Unsupported { .. })
    ));
    assert!(matches!(
        english::ionic_plan::parse_ionic_name("calcium diacetylazanide"),
        Err(NamingFailure::Unsupported { .. })
    ));
    // One difluoroacetyl child is not two fluoroacetyl groups on N.
    let fluorinated = join(
        aminium(false, 1),
        n_anion(2, false, &[(1, 9), (1, 9)], false, 1),
    );
    let parsed = name_to_structure_with_context(
        &input(
            "N,N,N-trimethylmethanaminium (difluoroacetyl)azanide",
            Some(NameKind::Preferred),
        ),
        NameInterpretationContext::Molecular,
    )
    .unwrap();
    assert!(parsed.graph.is_isomorphic_to(&fluorinated).unwrap());
}
