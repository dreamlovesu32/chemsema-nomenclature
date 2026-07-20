use chemsema_nomenclature::smiles::parse_smiles;
use chemsema_nomenclature::{
    NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure, structure_to_name,
};

#[test]
fn public_graph_and_name_entry_points_close_the_supported_roundtrip() {
    let graph = parse_smiles("CCCCCC").unwrap();
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    let named = structure_to_name(&graph, &options).unwrap();
    assert_eq!(named.name, "hexane");

    let parsed = name_to_structure(&NameInput {
        name: named.name,
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(parsed.canonical_name, "hexane");
    assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
}

#[test]
fn public_name_entry_point_preserves_language_isolation() {
    let error = name_to_structure(&NameInput {
        name: "己烷".into(),
        language: NamingLanguage::Chinese,
        kind: None,
    })
    .unwrap_err();
    assert!(matches!(
        error,
        chemsema_nomenclature::NamingFailure::Unsupported { .. }
    ));
}
