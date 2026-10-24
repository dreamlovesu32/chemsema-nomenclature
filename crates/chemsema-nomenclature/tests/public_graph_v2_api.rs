use chemsema_nomenclature::english::{
    p69_2_4_source_names, p69_2_6_source_names, p69_2_7_source_names, p69_3_source_names,
    p69_4_source_names, p69_5_source_names,
};
use chemsema_nomenclature::{
    NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure_v2, structure_v2_to_name,
};

fn all_graph_v2_source_names() -> Vec<&'static str> {
    let mut names = Vec::new();
    names.extend(p69_2_4_source_names());
    names.push("{μ-[2(1–3,3a,8a-η):1(4–6-η)]azulene}-(pentacarbonyl-1κ³C,2κ²C)diiron(Fe–Fe)");
    names.extend(p69_2_6_source_names());
    names.extend([
        "(η⁶-benzene)tricarbonylchromium",
        "tricarbonyl(η⁶-phenol)chromium",
    ]);
    names.extend(p69_2_7_source_names());
    names.extend([
        "1-(ferrocen-1-yl)nickelocene",
        "1-(ferrocen-1-yl)cobaltocene",
        "1-(vanadocen-1-yl)chromocene",
    ]);
    names.extend(p69_3_source_names());
    names.extend(p69_4_source_names());
    names.extend([
        "ferrolane",
        "1-titanacyclohexane",
        "iridocane",
        "1-platinacyclodecane",
        "ferrine",
        "1-titanacyclopenta-2,4-diene",
        "iridecine",
        "1-platinacycloprop-2-ene",
    ]);
    names.extend(p69_5_source_names());
    names
}

#[test]
fn every_p69_graph_v2_source_name_uses_the_unified_bidirectional_api() {
    for source_name in all_graph_v2_source_names() {
        // P-69.3: the source catalogue also includes the explicit unsupported
        // polymer forms; do not count their old marker roundtrip as structure.
        if source_name.starts_with("poly(") || source_name.starts_with("poly[") {
            assert!(matches!(
                name_to_structure_v2(&NameInput {
                    name: source_name.into(),
                    language: NamingLanguage::English,
                    kind: None,
                }),
                Err(chemsema_nomenclature::NamingFailure::Unsupported { .. })
            ));
            continue;
        }
        let parsed = name_to_structure_v2(&NameInput {
            name: source_name.into(),
            language: NamingLanguage::English,
            kind: None,
        })
        .unwrap_or_else(|error| panic!("unified parse failed for {source_name}: {error:?}"));

        let named = structure_v2_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: parsed.kind,
            },
        )
        .unwrap_or_else(|error| panic!("unified naming failed for {source_name}: {error:?}"));
        assert_eq!(named.name, parsed.canonical_name, "{source_name}");

        let reparsed = name_to_structure_v2(&NameInput {
            name: named.name,
            language: NamingLanguage::English,
            kind: Some(named.kind),
        })
        .unwrap_or_else(|error| panic!("canonical reparse failed for {source_name}: {error:?}"));
        assert!(
            reparsed.graph.is_isomorphic_to(&parsed.graph).unwrap(),
            "{source_name}"
        );
    }
}

#[test]
fn graph_v2_api_preserves_the_existing_v1_surface_without_interactions() {
    let parsed = name_to_structure_v2(&NameInput {
        name: "ethane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .expect("V1 name must lift into GraphV2");
    assert!(parsed.graph.interactions.is_empty());

    let named = structure_v2_to_name(
        &parsed.graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .expect("interaction-free GraphV2 must fall back losslessly");
    assert_eq!(named.name, "ethane");
}
