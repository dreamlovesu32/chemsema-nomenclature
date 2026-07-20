use chemsema_nomenclature::english::{name_p61_prefix_compound, parse_p61_prefix_name};
use chemsema_nomenclature::rules::validate_decision_trace;
use chemsema_nomenclature::{
    NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure, structure_to_name,
};

#[test]
fn p61_7_azido_prefix_public_slice_is_bidirectional() {
    assert_p61_prefix_roundtrip("P-61.7", "azidomethane");
    assert_p61_prefix_roundtrip("P-61.7", "azidobenzene");
}

#[test]
fn p61_8_isocyanato_prefix_public_slice_is_bidirectional() {
    assert_p61_prefix_roundtrip("P-61.8", "isocyanatomethane");
    assert_p61_prefix_roundtrip("P-61.8", "isocyanatobenzene");
}

#[test]
fn p61_9_isocyano_prefix_public_slice_is_bidirectional() {
    assert_p61_prefix_roundtrip("P-61.9", "isocyanomethane");
    assert_p61_prefix_roundtrip("P-61.9", "isocyanobenzene");
}

#[test]
fn p61_prefix_slice_rejects_adjacent_or_older_functional_class_names() {
    assert!(parse_p61_prefix_name("diazomethane").is_err());
    assert!(parse_p61_prefix_name("methyl azide").is_err());
    assert!(parse_p61_prefix_name("phenyl isocyanide").is_err());
    assert!(parse_p61_prefix_name("phenyl isocyanate").is_err());
}

#[test]
fn p61_prefix_slice_boundary_is_not_whole_leaf_completion() {
    let named = structure_to_name(
        &parse_p61_prefix_name("azidobenzene").unwrap().graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert!(
        named
            .warnings
            .iter()
            .any(|warning| warning.contains("not whole-leaf completion"))
    );
    assert!(parse_p61_prefix_name("4-azido-1-fluoro-2-nitrobenzene").is_err());
}

fn assert_p61_prefix_roundtrip(section: &str, name: &str) {
    let parsed_direct = parse_p61_prefix_name(name).unwrap();
    assert_eq!(parsed_direct.canonical_name, name);

    let named_direct = name_p61_prefix_compound(&parsed_direct.graph).unwrap();
    assert_eq!(named_direct.name, name);
    assert!(
        named_direct
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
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
}
