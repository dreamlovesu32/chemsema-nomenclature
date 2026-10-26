//! P12/P14/P21-P24/P31: independent targets, interpretation is not PIN admission.
use chemsema_nomenclature::english::{general::NameDesignation, parse_hydrocarbon_name};
use chemsema_nomenclature::{graph::*, *};
fn target(hydrogens: &[u8], edges: &[(usize, usize, BondKind)]) -> ChemicalGraphV1 {
    let atoms = hydrogens
        .iter()
        .enumerate()
        .map(|(i, &h)| AtomV1 {
            id: format!("literal{i}"),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: h,
        })
        .collect::<Vec<_>>();
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "whole".into(),
            atoms: atoms.iter().map(|a| a.id.clone()).collect(),
            count: 1,
        }],
        bonds: edges
            .iter()
            .enumerate()
            .map(|(i, &(a, b, k))| BondV1 {
                id: format!("edge{i}"),
                atoms: [atoms[a].id.clone(), atoms[b].id.clone()],
                kind: k,
                dative_direction: None,
            })
            .collect(),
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
#[test]
fn nonminimal_written_locants_keep_the_actual_graph_without_general_or_pin_credit() {
    use BondKind::*;
    for (name, graph, canonical) in [
        (
            "3-methylbutane",
            target(
                &[3, 2, 1, 3, 3],
                &[
                    (0, 1, Single),
                    (1, 2, Single),
                    (2, 3, Single),
                    (2, 4, Single),
                ],
            ),
            "2-methylbutane",
        ),
        (
            "but-3-ene",
            target(
                &[3, 2, 1, 2],
                &[(0, 1, Single), (1, 2, Single), (2, 3, Double)],
            ),
            "but-1-ene",
        ),
    ] {
        let direct = parse_hydrocarbon_name(name).unwrap();
        assert!(direct.graph.is_isomorphic_to(&graph).unwrap());
        let analysis = analyze_name(
            &input(name, Some(NameKind::Preferred)),
            &NameAnalysisOptions::default(),
        )
        .unwrap();
        assert!(analysis.parsed.graph.is_isomorphic_to(&graph).unwrap());
        assert_eq!(analysis.parsed.canonical_name, canonical);
        assert!(analysis.input_requirement.is_err());
        assert_eq!(analysis.supplied.designation, None);
        assert!(
            name_to_structure(&input(name, None))
                .unwrap()
                .graph
                .is_isomorphic_to(&graph)
                .unwrap()
        );
        assert!(name_to_structure(&input(name, Some(NameKind::Preferred))).is_err());
        assert!(name_to_structure(&input(name, Some(NameKind::Systematic))).is_err());
    }
}
#[test]
fn systematic_ethyne_and_retained_acetylene_have_independent_input_properties() {
    let graph = target(&[1, 1], &[(0, 1, BondKind::Triple)]);
    let a = analyze_name(
        &input("ethyne", Some(NameKind::Systematic)),
        &NameAnalysisOptions {
            context: NameInterpretationContext::Molecular,
            output_request: Some(NameKind::Preferred),
        },
    )
    .unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&graph).unwrap());
    assert!(a.input_requirement.is_ok());
    assert_eq!(
        a.supplied.designation,
        Some(NameDesignation::GeneralSystematic)
    );
    assert_eq!(a.supplied.is_retained, Some(false));
    assert_eq!(
        a.canonical.designation,
        Some(NameDesignation::RetainedPreferred)
    );
    assert_eq!(a.requested_output.unwrap().unwrap().name, "acetylene");
    assert!(
        name_to_structure(&input("ethyne", Some(NameKind::Systematic)))
            .unwrap()
            .graph
            .is_isomorphic_to(&graph)
            .unwrap()
    );
    assert!(name_to_structure(&input("ethyne", Some(NameKind::Preferred))).is_err());
}
#[test]
fn real_large_ring_has_preferred_name_and_survives_unavailable_retained_output() {
    // P-22.1.1/P-12: the generic ring kernel now names C21; absence of a
    // retained alternative must still not erase a successfully interpreted graph.
    let graph = target(
        &[2; 21],
        &(0..21).map(|i| (i, (i + 1) % 21, BondKind::Single)).collect::<Vec<_>>(),
    );
    assert!(parse_hydrocarbon_name("cyclohenicosane").unwrap().graph.is_isomorphic_to(&graph).unwrap());
    for request in [NameKind::Preferred, NameKind::Retained] {
        let options = NameAnalysisOptions {
            context: NameInterpretationContext::Molecular,
            output_request: Some(request),
        };
        let source = input("cyclohenicosane", Some(NameKind::Preferred));
        let a = analyze_name(&source, &options).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&graph).unwrap());
        assert!(a.input_requirement.is_ok());
        assert_eq!(a.supplied.designation, Some(NameDesignation::Preferred));
        let output = a.requested_output.unwrap();
        if request == NameKind::Preferred {
            assert_eq!(output.unwrap().name, "cyclohenicosane");
        } else {
            assert!(matches!(output, Err(NamingFailure::Unsupported { .. })));
        }
        let b = analyze_name_v2(&source, &options).unwrap();
        assert!(b.parsed.graph.is_isomorphic_to(&ChemicalGraphV2::from_v1(&graph)).unwrap());
        assert!(b.input_requirement.is_ok());
        let output = b.requested_output.unwrap();
        if request == NameKind::Preferred {
            assert_eq!(output.unwrap().name, "cyclohenicosane");
        } else {
            assert!(matches!(output, Err(NamingFailure::Unsupported { .. })));
        }
    }
    assert!(name_to_structure(&input("cyclohenicosane", Some(NameKind::Preferred))).unwrap().graph.is_isomorphic_to(&graph).unwrap());
    assert!(name_to_structure_v2(&input("cyclohenicosane", Some(NameKind::Preferred))).unwrap().graph.is_isomorphic_to(&ChemicalGraphV2::from_v1(&graph)).unwrap());
}
#[test]
fn ambiguous_omissions_and_impossible_graphs_never_become_structural_success() {
    for name in [
        "butene",
        "butyne",
        "2,2,2-trimethylpropane",
        "eth-2-ene",
        "bicyclo[0.0.0]ethane",
        "bicyclo[1.2.3]octane",
        "spiro[5.4]decane",
    ] {
        assert!(parse_hydrocarbon_name(name).is_err(), "{name}");
        assert!(name_to_structure(&input(name, None)).is_err(), "{name}");
    }
}

#[test]
fn structural_bond_maps_and_independently_qualified_bare_parents_cover_all_four_ast_families() {
    use BondKind::*;
    let bicyclo = target(
        &[1, 1, 2, 2, 2, 2, 2],
        &[
            (0, 2, Single),
            (2, 3, Single),
            (3, 1, Single),
            (0, 4, Single),
            (4, 5, Single),
            (5, 1, Single),
            (0, 6, Single),
            (6, 1, Single),
        ],
    );
    let spiro = target(
        &[0, 2, 2, 2, 2],
        &[
            (0, 1, Single),
            (1, 2, Single),
            (2, 0, Single),
            (0, 3, Single),
            (3, 4, Single),
            (4, 0, Single),
        ],
    );
    for (name, graph) in [
        (
            "hexane",
            target(
                &[3, 2, 2, 2, 2, 3],
                &[
                    (0, 1, Single),
                    (1, 2, Single),
                    (2, 3, Single),
                    (3, 4, Single),
                    (4, 5, Single),
                ],
            ),
        ),
        (
            "cyclopentane",
            target(
                &[2; 5],
                &[
                    (0, 1, Single),
                    (1, 2, Single),
                    (2, 3, Single),
                    (3, 4, Single),
                    (4, 0, Single),
                ],
            ),
        ),
        ("bicyclo[2.2.1]heptane", bicyclo),
        ("spiro[2.2]pentane", spiro),
    ] {
        let direct = parse_hydrocarbon_name(name).unwrap();
        assert!(direct.graph.is_isomorphic_to(&graph).unwrap());
        rules::validate_decision_trace(&direct.decisions).unwrap();
        assert!(
            !direct
                .decisions
                .iter()
                .any(|d| d.source_section.starts_with("P-44")
                    || d.source_section.starts_with("P-45"))
        );
        for kind in [NameKind::Preferred, NameKind::Systematic] {
            let parsed = name_to_structure(&input(name, Some(kind))).unwrap();
            assert!(parsed.graph.is_isomorphic_to(&graph).unwrap());
            rules::validate_decision_trace(&parsed.decisions).unwrap();
        }
    }
}
#[test]
fn source_retention_and_numeric_overflow_are_not_inferred_from_successful_graph_interpretation() {
    let source = name_to_structure(&input("acetylene", Some(NameKind::Retained))).unwrap();
    assert_eq!(
        source.iupac_designation(),
        Some(NameDesignation::RetainedPreferred)
    );
    assert_eq!(source.is_retained_name(), Some(true));
    assert!(name_to_structure(&input("ethyne", Some(NameKind::Retained))).is_err());
    let unknown = NameParseResult {
        canonical_name: "3-methylbutane".into(),
        kind: NameKind::Systematic,
        ..source
    };
    assert_eq!(unknown.iupac_designation(), None);
    for name in [
        "bicyclo[18446744073709551615.1.1]ethane",
        "spiro[1.18446744073709551615]propane",
    ] {
        assert!(matches!(
            parse_hydrocarbon_name(name),
            Err(NamingFailure::InvalidInput { .. })
        ));
    }
}

#[test]
fn a_source_permitted_cyclic_systematic_alternative_is_general_without_borrowing_retained_pin_status()
 {
    use BondKind::*;
    // Frozen PDF335/P31.2.4.1: full independent C6H4 ring with two
    // double bonds and one triple bond; no source parser supplied this graph.
    let graph = target(
        &[1, 1, 1, 1, 0, 0],
        &[
            (0, 1, Double),
            (1, 2, Single),
            (2, 3, Double),
            (3, 4, Single),
            (4, 5, Triple),
            (5, 0, Single),
        ],
    );
    let name = "cyclohexa-1,3-dien-5-yne";
    let a = analyze_name(
        &input(name, Some(NameKind::Systematic)),
        &NameAnalysisOptions {
            context: NameInterpretationContext::Molecular,
            output_request: Some(NameKind::Preferred),
        },
    )
    .unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&graph).unwrap());
    assert!(a.input_requirement.is_ok());
    assert_eq!(
        a.supplied.designation,
        Some(NameDesignation::GeneralSystematic)
    );
    assert_eq!(
        a.requested_output.unwrap().unwrap().name,
        "1,2-didehydrobenzene"
    );
    assert!(name_to_structure(&input(name, Some(NameKind::Preferred))).is_err());
    rules::validate_decision_trace(&a.parsed.decisions).unwrap();
    // Correct morphology alone does not permit nonminimal numbering.
    let wrong = analyze_name(
        &input("cyclohexa-3,5-dien-1-yne", Some(NameKind::Systematic)),
        &NameAnalysisOptions::default(),
    )
    .unwrap();
    assert!(wrong.parsed.graph.is_isomorphic_to(&graph).unwrap());
    assert!(wrong.input_requirement.is_err());
}
