use chemsema_nomenclature::english::{
    name_p61_5_3_aci_nitro, name_p67_1_6_general_aci_nitro, parse_p61_5_3_aci_nitro,
    parse_p67_1_6_general_aci_nitro,
};
use chemsema_nomenclature::rules::validate_decision_trace;
use chemsema_nomenclature::{
    ChemicalGraphV1, NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure,
    structure_to_name,
};

#[test]
fn p61_5_3_azinic_acid_source_example_is_bidirectional() {
    let section = "P-61.5.3";
    assert_eq!(section, "P-61.5.3");
    let name = "ethylideneazinic acid";
    assert_p61_5_3_roundtrip(name);
}

#[test]
fn p61_5_3_constructed_senior_suffix_prefix_route_is_bidirectional() {
    let section = "P-61.5.3";
    assert_eq!(section, "P-61.5.3");
    let name = "2-[hydroxy(oxo)-λ5-azanylidene]propanoic acid";
    assert_p61_5_3_roundtrip(name);
}

#[test]
fn p67_1_6_printed_aci_nitro_examples_are_bidirectional() {
    for name in [
        "methylideneazinic acid",
        "cyano-N,N-dimethylmethanamine N-oxide",
        "4-[hydroxy(oxo)-λ5-azanylidene]cyclohexane-1-carboxylic acid",
    ] {
        assert_p61_5_3_roundtrip(name);
        let parsed = parse_p61_5_3_aci_nitro(name).unwrap();
        let named = name_p61_5_3_aci_nitro(&parsed.graph).unwrap();
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-67.1.6")
        );
    }
}

#[test]
fn p67_1_6_printed_general_names_share_the_preferred_graphs() {
    for (preferred, general) in [
        ("methylideneazinic acid", "aci-nitromethane"),
        ("ethylideneazinic acid", "aci-nitroethane"),
        (
            "cyano-N,N-dimethylmethanamine N-oxide",
            "(dimethylazinoyl)acetonitrile",
        ),
        (
            "4-[hydroxy(oxo)-λ5-azanylidene]cyclohexane-1-carboxylic acid",
            "4-aci-nitrocyclohexane-1-carboxylic acid",
        ),
    ] {
        let preferred_graph = parse_p61_5_3_aci_nitro(preferred).unwrap().graph;
        let general_graph = parse_p67_1_6_general_aci_nitro(general).unwrap().graph;
        validate_decision_trace(&parse_p67_1_6_general_aci_nitro(general).unwrap().decisions)
            .unwrap();
        assert!(preferred_graph.is_isomorphic_to(&general_graph).unwrap());
        assert_eq!(
            name_p67_1_6_general_aci_nitro(&preferred_graph)
                .unwrap()
                .name,
            general
        );

        let parsed_public = name_to_structure(&NameInput {
            name: general.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        })
        .unwrap();
        assert_eq!(parsed_public.canonical_name, general);
        assert_eq!(parsed_public.kind, NameKind::Systematic);
        assert!(
            parsed_public
                .graph
                .is_isomorphic_to(&preferred_graph)
                .unwrap()
        );
        assert_eq!(
            structure_to_name(
                &parsed_public.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Systematic,
                },
            )
            .unwrap()
            .name,
            general
        );
    }
}

#[test]
fn p67_1_6_normal_aci_nitro_chains_are_generated_bidirectionally() {
    for (preferred, general) in [
        ("propylideneazinic acid", "aci-nitropropane"),
        ("decylideneazinic acid", "aci-nitrodecane"),
        ("icosylideneazinic acid", "aci-nitroicosane"),
    ] {
        assert_p61_5_3_roundtrip(preferred);
        let preferred_graph = parse_p61_5_3_aci_nitro(preferred).unwrap().graph;
        let general_parse = name_to_structure(&NameInput {
            name: general.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        })
        .unwrap_or_else(|error| panic!("{general}: {error:?}"));
        assert!(
            preferred_graph
                .is_isomorphic_to(&general_parse.graph)
                .unwrap()
        );
        assert_eq!(
            structure_to_name(
                &preferred_graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Systematic,
                },
            )
            .unwrap()
            .name,
            general
        );
    }
}

#[test]
fn p67_1_6_normal_dialkyl_azinoyl_prefixes_are_generated_bidirectionally() {
    for (preferred, general) in [
        (
            "cyano-N,N-diethylmethanamine N-oxide",
            "(diethylazinoyl)acetonitrile",
        ),
        (
            "cyano-N-ethyl-N-methylmethanamine N-oxide",
            "(ethyl(methyl)azinoyl)acetonitrile",
        ),
        (
            "cyano-N-icosyl-N-methylmethanamine N-oxide",
            "(icosyl(methyl)azinoyl)acetonitrile",
        ),
    ] {
        assert_p61_5_3_roundtrip(preferred);
        let preferred_graph = parse_p61_5_3_aci_nitro(preferred).unwrap().graph;
        let general_direct = parse_p67_1_6_general_aci_nitro(general).unwrap();
        assert!(
            preferred_graph
                .is_isomorphic_to(&general_direct.graph)
                .unwrap()
        );
        assert_eq!(
            name_p67_1_6_general_aci_nitro(&preferred_graph)
                .unwrap()
                .name,
            general
        );

        let general_public = name_to_structure(&NameInput {
            name: general.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        })
        .unwrap_or_else(|error| panic!("{general}: {error:?}"));
        assert_eq!(general_public.canonical_name, general);
        assert!(
            preferred_graph
                .is_isomorphic_to(&general_public.graph)
                .unwrap()
        );
        assert_eq!(
            structure_to_name(
                &preferred_graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Systematic,
                },
            )
            .unwrap()
            .name,
            general
        );

        let reordered = reversed_storage_order(preferred_graph);
        assert_eq!(name_p61_5_3_aci_nitro(&reordered).unwrap().name, preferred);
        assert_eq!(
            name_p67_1_6_general_aci_nitro(&reordered).unwrap().name,
            general
        );
    }
}

#[test]
fn p67_1_6_rejects_the_explicitly_deprecated_nitroryl_forms() {
    for name in [
        "(dimethylnitroryl)acetonitrile",
        "(ethyl(methyl)nitroryl)acetonitrile",
        "hydroxynitroryl",
    ] {
        assert!(matches!(
            parse_p67_1_6_general_aci_nitro(name),
            Err(chemsema_nomenclature::NamingFailure::InvalidInput { .. })
        ));
    }
}

fn assert_p61_5_3_roundtrip(name: &str) {
    let parsed_direct = parse_p61_5_3_aci_nitro(name).unwrap();
    assert_eq!(parsed_direct.canonical_name, name);

    let named_direct = name_p61_5_3_aci_nitro(&parsed_direct.graph).unwrap();
    assert_eq!(named_direct.name, name);
    assert!(
        named_direct
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-61.5.3")
    );
    validate_decision_trace(&named_direct.decisions).unwrap();

    let parsed_public = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(parsed_public.canonical_name, name);
    assert!(
        parsed_public
            .graph
            .is_isomorphic_to(&parsed_direct.graph)
            .unwrap()
    );

    let named_public = structure_to_name(
        &parsed_public.graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(named_public.name, name);
    assert!(named_public.warnings.is_empty());
}

#[test]
fn p61_5_3_rejects_general_aci_nitro_name_as_preferred() {
    let section = "P-61.5.3";
    assert_eq!(section, "P-61.5.3");
    assert!(parse_p61_5_3_aci_nitro("aci-nitroethane").is_err());
    assert!(parse_p61_5_3_aci_nitro("aci-nitromethane").is_err());
    assert!(parse_p61_5_3_aci_nitro("2-(aci-nitro)propanoic acid").is_err());
    assert!(parse_p61_5_3_aci_nitro(" ethylideneazinic acid").is_err());
}

#[test]
fn p61_5_3_structure_to_name_is_storage_order_invariant() {
    let section = "P-61.5.3";
    assert_eq!(section, "P-61.5.3");
    for name in [
        "methylideneazinic acid",
        "ethylideneazinic acid",
        "cyano-N,N-dimethylmethanamine N-oxide",
        "2-[hydroxy(oxo)-λ5-azanylidene]propanoic acid",
        "4-[hydroxy(oxo)-λ5-azanylidene]cyclohexane-1-carboxylic acid",
    ] {
        let graph = parse_p61_5_3_aci_nitro(name).unwrap().graph;
        let reordered = reversed_storage_order(graph.clone());
        assert!(graph.is_isomorphic_to(&reordered).unwrap());
        assert_eq!(name_p61_5_3_aci_nitro(&reordered).unwrap().name, name);
        assert_eq!(
            structure_to_name(
                &reordered,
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

fn reversed_storage_order(mut graph: ChemicalGraphV1) -> ChemicalGraphV1 {
    graph.atoms.reverse();
    graph.bonds.reverse();
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph
}
