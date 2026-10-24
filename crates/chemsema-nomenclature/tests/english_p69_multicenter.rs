use chemsema_nomenclature::english::specialized::{
    P69OrganometallicGraphRoute, classify_p69_organometallic_graph_v2,
};
use chemsema_nomenclature::english::{
    name_p69_2_4_graph_v2, name_p69_2_5_graph_v2, name_p69_2_6_graph_v2, p69_2_4_source_names,
    p69_2_6_source_names, parse_p69_2_4_name_v2, parse_p69_2_5_name_v2, parse_p69_2_6_name_v2,
    render_p69_eta_descriptor, render_p69_kappa_descriptor, render_p69_mu_ligand,
};
use chemsema_nomenclature::{
    EnglishIupac2013GraphV2Engine, NameInput, NameKind, NamingLanguage, NamingOptions,
    NomenclatureEngineV2,
};

#[test]
fn p69_2_4_every_printed_name_has_a_real_graph_v2_inverse() {
    let names = p69_2_4_source_names();
    let canonical_by_group = [names[0], names[1], names[2], names[5]];
    let groups = [&names[0..1], &names[1..2], &names[2..5], &names[5..7]];
    for (group, canonical) in groups.into_iter().zip(canonical_by_group) {
        for name in group {
            let parsed = parse_p69_2_4_name_v2(name)
                .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
            parsed.graph.validate().unwrap();
            let named = name_p69_2_4_graph_v2(&parsed.graph)
                .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"));
            assert_eq!(named.name, canonical);
            assert_eq!(named.kind, NameKind::Systematic);
            assert!(named.decisions.iter().any(|decision| {
                decision.rule_id == "en.iupac2013.p-69.2.4.eta"
                    && decision.source_section == "P-69.2.4"
            }));
        }
    }
}

#[test]
fn p69_2_4_eta_renderer_distinguishes_full_and_locanted_hapticity() {
    assert_eq!(render_p69_eta_descriptor(5, &[]).unwrap(), "η⁵");
    assert_eq!(
        render_p69_eta_descriptor(4, &["2", "3", "5", "6"]).unwrap(),
        "(2,3,5,6-η)"
    );
    assert!(render_p69_eta_descriptor(1, &[]).is_err());
}

#[test]
fn p69_2_4_eta_allyl_complexes_are_generated_from_interactions() {
    // P-69.2.4, PDF p. 777: each η³ value is the actual number of contiguous
    // donor atoms, while bis/tris/tetrakis counts distinct ligand interactions.
    for (name, ligand_count) in [
        ("(η³-allyl)iron", 1),
        ("bis(η³-allyl)iron", 2),
        ("tetrakis(η³-allyl)molybdenum", 4),
        ("tris(η³-allyl)scandium", 3),
        ("bis(η³-allyl)gold", 2),
        ("(η³-allyl)copernicium", 1),
    ] {
        let parsed = parse_p69_2_4_name_v2(name)
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        assert_eq!(parsed.graph.interactions.len(), ligand_count);
        assert!(parsed.graph.interactions.iter().all(|interaction| {
            interaction.centers.len() == 2 && interaction.centers[0].atoms.len() == 3
        }));
        let named = name_p69_2_4_graph_v2(&parsed.graph)
            .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"));
        assert_eq!(named.name, name);
    }
}

#[test]
fn p69_2_4_kappa_renderer_requires_an_element_symbol() {
    assert_eq!(render_p69_kappa_descriptor("N").unwrap(), "κN");
    assert_eq!(render_p69_kappa_descriptor("Cl").unwrap(), "κCl");
    assert!(render_p69_kappa_descriptor("nitrogen").is_err());
}

#[test]
fn p69_2_5_source_name_round_trips_through_distinct_bridging_interactions() {
    let name = "{μ-[2(1–3,3a,8a-η):1(4–6-η)]azulene}-(pentacarbonyl-1κ³C,2κ²C)diiron(Fe–Fe)";
    let parsed = parse_p69_2_5_name_v2(name).unwrap();
    parsed.graph.validate().unwrap();
    assert_eq!(parsed.graph.interactions.len(), 2);
    assert_ne!(
        parsed.graph.interactions[0].centers[0].atoms,
        parsed.graph.interactions[1].centers[0].atoms
    );
    assert_eq!(
        classify_p69_organometallic_graph_v2(&parsed.graph)
            .unwrap()
            .unwrap()
            .route,
        P69OrganometallicGraphRoute::BridgingMulticenterCarbonBonding
    );
    let named = name_p69_2_5_graph_v2(&parsed.graph).unwrap();
    assert_eq!(named.name, name);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.rule_id == "en.iupac2013.p-69.2.5.direct-metal-bond")
    );
}

#[test]
fn p69_2_5_mu_renderer_preserves_colon_separated_metal_positions() {
    assert_eq!(
        render_p69_mu_ligand(&["2(1–3,3a,8a-η)", "1(4–6-η)"], "azulene").unwrap(),
        "{μ-[2(1–3,3a,8a-η):1(4–6-η)]azulene}-"
    );
    assert!(render_p69_mu_ligand(&["1(1–3-η)"], "allyl").is_err());
}

#[test]
fn p69_2_6_all_printed_names_round_trip_through_substitutively_named_ligands() {
    let names = p69_2_6_source_names();
    for (index, name) in names.iter().enumerate() {
        let parsed = parse_p69_2_6_name_v2(name)
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        parsed.graph.validate().unwrap();
        let named = name_p69_2_6_graph_v2(&parsed.graph)
            .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"));
        let expected = if index == 2 { names[1] } else { *name };
        assert_eq!(named.name, expected);
        assert!(
            named.decisions.iter().any(|decision| {
                decision.rule_id == "en.iupac2013.p-69.2.6.substitutive-ligand"
            })
        );
    }
}

#[test]
fn p69_2_6_public_v2_path_uses_the_ordinary_ligand_namer_and_alphabetical_order() {
    let engine = EnglishIupac2013GraphV2Engine;
    for name in [
        "(η⁶-benzene)tricarbonylchromium",
        "tricarbonyl(η⁶-phenol)chromium",
    ] {
        let direct = parse_p69_2_6_name_v2(name)
            .unwrap_or_else(|error| panic!("direct P-69.2.6 parse failed for {name}: {error:?}"));
        name_p69_2_6_graph_v2(&direct.graph)
            .unwrap_or_else(|error| panic!("direct P-69.2.6 name failed for {name}: {error:?}"));
        let parsed = engine
            .parse_name_v2(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Systematic),
            })
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        assert_eq!(parsed.canonical_name, name);
        assert_eq!(parsed.graph.interactions.len(), 1);
        assert_eq!(parsed.graph.interactions[0].centers[0].atoms.len(), 6);
        let named = engine
            .name_graph_v2(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Systematic,
                },
            )
            .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"));
        assert_eq!(named.name, name);
        assert!(
            named.decisions.iter().any(|decision| {
                decision.rule_id == "en.iupac2013.p-69.2.2.alphabetical-ligands"
            })
        );
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| !decision.rule_id.starts_with("en.iupac2013.p-69"))
        );
    }
}

#[test]
fn p69_2_6_parser_rejects_noncanonical_ligand_order() {
    for name in [
        "tricarbonyl(η⁶-benzene)chromium",
        "(η⁶-phenol)tricarbonylchromium",
    ] {
        assert!(parse_p69_2_6_name_v2(name).is_err(), "accepted {name}");
    }
}
