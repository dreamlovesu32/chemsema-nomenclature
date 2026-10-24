use std::collections::BTreeMap;

use chemsema_nomenclature::english::parse_p67_2_5_product;
use chemsema_nomenclature::english::parse_p67_3_2_disulfurous_resolution;
use chemsema_nomenclature::rules::validate_decision_trace;
use chemsema_nomenclature::{
    name_to_structure, structure_to_name, ChemicalGraphV1, NameInput, NameKind, NamingLanguage,
    NamingOptions,
};

fn relabel_and_reverse(graph: &ChemicalGraphV1) -> ChemicalGraphV1 {
    let mut changed = graph.clone();
    let mapping: BTreeMap<String, String> = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| {
            (
                atom.id.clone(),
                format!("x{}", graph.atoms.len().saturating_sub(index)),
            )
        })
        .collect();
    changed.atoms.reverse();
    for atom in &mut changed.atoms {
        atom.id = mapping[&atom.id].clone();
    }
    changed.bonds.reverse();
    for (index, bond) in changed.bonds.iter_mut().enumerate() {
        bond.id = format!("y{}", index + 1);
        bond.atoms = [
            mapping[&bond.atoms[1]].clone(),
            mapping[&bond.atoms[0]].clone(),
        ];
    }
    for component in &mut changed.components {
        component.atoms.reverse();
        for atom in &mut component.atoms {
            *atom = mapping[atom].clone();
        }
    }
    changed
}

#[test]
fn p67_3_2_printed_substitutive_names_are_public_and_bidirectional() {
    for name in [
        "1,3-dihydroxy-1λ4,3λ4-dithioxane-1,3-dione",
        "1,3-dimethoxy-1λ4,3λ4-dithioxane-1,3-dione",
        "1,3-dimethoxy-1λ4,3λ4-dithioxane-1,3-diimine",
        "1,3-bis[(propan-2-yl)oxy]-1λ4,3λ4-dithioxane-1,3-dione",
    ] {
        let direct = parse_p67_3_2_disulfurous_resolution(name).unwrap();
        validate_decision_trace(&direct.decisions).unwrap();
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        assert!(parsed.graph.is_isomorphic_to(&direct.graph).unwrap());
        assert_eq!(
            structure_to_name(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap()
            .name,
            name
        );
    }
}

#[test]
fn p67_3_2_assigns_disulfurous_acid_only_to_the_asymmetric_graph() {
    let direct = parse_p67_3_2_disulfurous_resolution("disulfurous acid").unwrap();
    let public = name_to_structure(&NameInput {
        name: "disulfurous acid".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(public.graph.is_isomorphic_to(&direct.graph).unwrap());
    assert_eq!(
        structure_to_name(
            &public.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap()
        .name,
        "disulfurous acid"
    );

    let symmetric =
        parse_p67_3_2_disulfurous_resolution("1,3-dihydroxy-1λ4,3λ4-dithioxane-1,3-dione").unwrap();
    assert!(!direct.graph.is_isomorphic_to(&symmetric.graph).unwrap());
}

#[test]
fn p67_3_2_normal_alkoxy_homologues_are_public_and_bidirectional() {
    for name in [
        "1,3-diethoxy-1λ4,3λ4-dithioxane-1,3-dione",
        "1,3-diicosyloxy-1λ4,3λ4-dithioxane-1,3-dione",
        "1,3-diethoxy-1λ4,3λ4-dithioxane-1,3-diimine",
        "1-ethoxy-3-methoxy-1λ4,3λ4-dithioxane-1,3-dione",
        "1-decyloxy-3-ethoxy-1λ4,3λ4-dithioxane-1,3-diimine",
    ] {
        let direct = parse_p67_3_2_disulfurous_resolution(name)
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        validate_decision_trace(&direct.decisions).unwrap();
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public parse failed for {name}: {error:?}"));
        assert!(parsed.graph.is_isomorphic_to(&direct.graph).unwrap());
        assert_eq!(
            structure_to_name(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public naming failed for {name}: {error:?}"))
            .name,
            name
        );
    }
}

#[test]
fn p67_3_2_assigns_locant_one_to_the_alphabetically_first_alkoxy_prefix() {
    assert!(parse_p67_3_2_disulfurous_resolution(
        "1-methoxy-3-ethoxy-1λ4,3λ4-dithioxane-1,3-dione"
    )
    .is_err());
    assert!(name_to_structure(&NameInput {
        name: "1-methoxy-3-ethoxy-1λ4,3λ4-dithioxane-1,3-dione".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .is_err());
}

#[test]
fn p67_3_2_normal_monoesters_are_public_and_bidirectional() {
    for name in [
        "1-ethoxy-3-hydroxy-1λ4,3λ4-dithioxane-1,3-dione",
        "1-hydroxy-3-methoxy-1λ4,3λ4-dithioxane-1,3-dione",
        "1-hydroxy-3-icosyloxy-1λ4,3λ4-dithioxane-1,3-dione",
    ] {
        let direct = parse_p67_3_2_disulfurous_resolution(name)
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public parse failed for {name}: {error:?}"));
        assert!(parsed.graph.is_isomorphic_to(&direct.graph).unwrap());
        assert_eq!(
            structure_to_name(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public naming failed for {name}: {error:?}"))
            .name,
            name
        );
    }
}

#[test]
fn p67_3_2_monoesters_reject_reversed_prefix_locants_and_unreviewed_diimines() {
    for name in [
        "1-hydroxy-3-ethoxy-1λ4,3λ4-dithioxane-1,3-dione",
        "1-methoxy-3-hydroxy-1λ4,3λ4-dithioxane-1,3-dione",
        "1-hydroxy-3-methoxy-1λ4,3λ4-dithioxane-1,3-diimine",
    ] {
        assert!(
            parse_p67_3_2_disulfurous_resolution(name).is_err(),
            "unexpectedly accepted {name}"
        );
        assert!(
            name_to_structure(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .is_err(),
            "public path unexpectedly accepted {name}"
        );
    }
}

#[test]
fn p67_3_2_higher_normal_alkoxy_profiles_are_name_and_graph_directed() {
    for name in [
        "1,3-dihenicosyloxy-1λ4,3λ4-dithioxane-1,3-dione",
        "1,3-dihenicosyloxy-1λ4,3λ4-dithioxane-1,3-diimine",
        "1-ethoxy-3-henicosyloxy-1λ4,3λ4-dithioxane-1,3-dione",
        "1-henicosyloxy-3-hydroxy-1λ4,3λ4-dithioxane-1,3-dione",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(
            structure_to_name(
                &relabel_and_reverse(&parsed.graph),
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("{name} forward: {error:?}"))
            .name,
            name
        );
    }
    assert!(parse_p67_3_2_disulfurous_resolution(
        "1,3-diheneicosyloxy-1λ4,3λ4-dithioxane-1,3-dione"
    )
    .is_err());
    assert!(parse_p67_3_2_disulfurous_resolution(
        "1-hydroxy-3-henicosyloxy-1λ4,3λ4-dithioxane-1,3-dione"
    )
    .is_err());
}

#[test]
fn p67_3_2_printed_branched_diester_does_not_use_the_p67_2_5_static_route() {
    let name = "1,3-bis[(propan-2-yl)oxy]-1λ4,3λ4-dithioxane-1,3-dione";
    assert!(parse_p67_2_5_product(name).is_err());
    let direct = parse_p67_3_2_disulfurous_resolution(name).unwrap();
    assert!(direct
        .decisions
        .iter()
        .all(|decision| decision.source_section == "P-67.3.2"));
    let public = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(public.graph.is_isomorphic_to(&direct.graph).unwrap());
}

#[test]
fn p67_3_2_mixed_oxo_imido_di_esters_are_public_and_bidirectional() {
    for name in [
        "1,3-diethoxy-3-imino-1λ4,3λ4-dithioxan-1-one",
        "3-imino-1,3-dimethoxy-1λ4,3λ4-dithioxan-1-one",
        "1-ethoxy-3-imino-3-methoxy-1λ4,3λ4-dithioxan-1-one",
        "3-ethoxy-3-imino-1-methoxy-1λ4,3λ4-dithioxan-1-one",
        "1,3-dihenicosyloxy-3-imino-1λ4,3λ4-dithioxan-1-one",
    ] {
        let direct = parse_p67_3_2_disulfurous_resolution(name)
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        validate_decision_trace(&direct.decisions).unwrap();
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public parse failed for {name}: {error:?}"));
        assert!(parsed.graph.is_isomorphic_to(&direct.graph).unwrap());
        assert_eq!(
            structure_to_name(
                &relabel_and_reverse(&parsed.graph),
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public naming failed for {name}: {error:?}"))
            .name,
            name
        );
    }
}

#[test]
fn p67_3_2_mixed_oxo_imido_rejects_noncanonical_and_unreviewed_names() {
    for name in [
        "3-imino-1,3-diethoxy-1λ4,3λ4-dithioxan-1-one",
        "1,3-dimethoxy-3-imino-1λ4,3λ4-dithioxan-1-one",
        "1,3-diethoxy-1-imino-1λ4,3λ4-dithioxan-3-one",
        "1,3-diethoxy-3-imino-1λ4,3λ4-dithioxane-1-one",
        "1-hydroxy-3-imino-3-methoxy-1λ4,3λ4-dithioxan-1-one",
    ] {
        assert!(
            parse_p67_3_2_disulfurous_resolution(name).is_err(),
            "unexpectedly accepted {name}"
        );
        assert!(
            name_to_structure(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .is_err(),
            "public path unexpectedly accepted {name}"
        );
    }
}
