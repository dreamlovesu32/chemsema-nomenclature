use super::*;

fn diacid() -> ChemicalGraphV1 {
    let z = [6, 6, 6, 6, 8, 8, 8, 8];
    let h = [0, 2, 2, 0, 0, 1, 0, 1];
    let atoms = z
        .iter()
        .enumerate()
        .map(|(i, &atomic_number)| crate::graph::AtomV1 {
            id: format!("x{i}"),
            atomic_number,
            isotope: None,
            formal_charge: 0,
            implicit_hydrogens: h[i],
            radical: crate::graph::RadicalState::None,
        })
        .collect::<Vec<_>>();
    let e = [
        (0, 1, crate::graph::BondKind::Single),
        (1, 2, crate::graph::BondKind::Single),
        (2, 3, crate::graph::BondKind::Single),
        (0, 4, crate::graph::BondKind::Double),
        (0, 5, crate::graph::BondKind::Single),
        (3, 6, crate::graph::BondKind::Double),
        (3, 7, crate::graph::BondKind::Single),
    ];
    let g = ChemicalGraphV1 {
        schema: crate::graph::CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![crate::graph::ComponentV1 {
            id: "independent-acid".into(),
            atoms: atoms.iter().map(|a| a.id.clone()).collect(),
            count: 1,
        }],
        atoms,
        bonds: e
            .into_iter()
            .enumerate()
            .map(|(i, (a, b, kind))| crate::graph::BondV1 {
                id: format!("e{i}"),
                atoms: [format!("x{a}"), format!("x{b}")],
                kind,
                dative_direction: None,
            })
            .collect(),
        stereo: vec![],
        assumptions: vec![],
    };
    g.validate().unwrap();
    g
}
fn unresolved(_: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    Err(NamingFailure::Unresolved {
        message: "owned candidate comparison pending".into(),
        rule_area: "P-12.1 test route protocol".into(),
        causes: vec![],
    })
}
fn limited(_: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    Err(NamingFailure::ResourceLimit {
        resource: "candidate states".into(),
        limit: 0,
        actual: 1,
        rule_area: "P-12.1 test route protocol".into(),
    })
}
fn internal(_: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    Err(NamingFailure::Internal {
        message: "owned route internal failure".into(),
    })
}
fn unsupported(_: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    Err(NamingFailure::Unsupported {
        feature: "nonmatch".into(),
        rule_area: "legacy route probe".into(),
    })
}
#[test]
fn a_real_general_name_cannot_mask_the_later_preferred_construction() {
    let g = diacid();
    assert_eq!(
        name_p65_1_1_retained_general(&g).unwrap().name,
        "succinic acid"
    );
    assert_eq!(name_organic(&g).unwrap().name, "butanedioic acid");
    let named = select_legacy_preferred_route(
        &g,
        &[
            route("general", "P-65.1.1.2", name_p65_1_1_retained_general),
            route("preferred", "P-65.1.2", name_organic),
        ],
    )
    .unwrap();
    assert_eq!(named.name, "butanedioic acid");
    // The same literal chemistry remains correct through both public graph boundaries.
    let options = crate::NamingOptions {
        language: crate::NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    assert_eq!(
        crate::structure_to_name(&g, &options).unwrap().name,
        "butanedioic acid"
    );
    assert_eq!(
        crate::structure_v2_to_name(&crate::ChemicalGraphV2::from_v1(&g), &options)
            .unwrap()
            .name,
        "butanedioic acid"
    );
    let parsed = crate::name_to_structure(&crate::NameInput {
        name: "succinic acid".into(),
        language: crate::NamingLanguage::English,
        kind: Some(NameKind::Retained),
    })
    .unwrap();
    assert!(parsed.graph.is_isomorphic_to(&g).unwrap());
}
#[test]
fn terminal_candidate_reports_are_not_hidden_by_later_real_names() {
    let g = diacid();
    for (f, expected) in [
        (unresolved as GraphNameRoute, "unresolved"),
        (limited as GraphNameRoute, "resource-limit"),
        (internal as GraphNameRoute, "internal"),
    ] {
        let error = select_legacy_preferred_route(
            &g,
            &[
                route("owned-error", "P-12.1", f),
                route("later", "P-65.1.2", name_organic),
            ],
        )
        .unwrap_err();
        assert_eq!(failure_status(&error), expected);
    }
}
#[test]
fn nonmatches_still_allow_a_verified_preferred_candidate() {
    let g = diacid();
    let named = select_legacy_preferred_route(
        &g,
        &[
            route("nonmatch", "legacy", unsupported),
            route("preferred", "P-65.1.2", name_organic),
        ],
    )
    .unwrap();
    assert_eq!(named.name, "butanedioic acid");
    assert!(
        select_legacy_preferred_route(
            &g,
            &[route(
                "general",
                "P-65.1.1.2",
                name_p65_1_1_retained_general
            )]
        )
        .is_err()
    );
}
#[test]
fn a_broad_primary_nonmatch_cannot_replace_a_terminal_fallback_reason() {
    let g = diacid();
    let primary = unsupported(&g).unwrap_err();
    let selected = preferred_graph_failure(primary, unresolved(&g).unwrap_err());
    assert!(matches!(selected, NamingFailure::Unresolved { .. }));
}
