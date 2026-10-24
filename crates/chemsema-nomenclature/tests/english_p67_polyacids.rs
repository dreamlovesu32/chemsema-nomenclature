use chemsema_nomenclature::english::parse_p67_2_1_polyacid;
use chemsema_nomenclature::rules::validate_decision_trace;
use chemsema_nomenclature::{
    NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure, structure_to_name,
};

const PRESELECTED: &[&str] = &[
    "diboric acid",
    "hypodiboric acid",
    "disilicic acid",
    "diphosphonic acid",
    "hypodiphosphonic acid",
    "diphosphonous acid",
    "hypodiphosphonous acid",
    "diphosphoric acid",
    "hypodiphosphoric acid",
    "diphosphorous acid",
    "hypodiphosphorous acid",
    "diarsonic acid",
    "hypodiarsonic acid",
    "diarsonous acid",
    "hypodiarsonous acid",
    "diarsoric acid",
    "hypodiarsoric acid",
    "diarsorous acid",
    "hypodiarsorous acid",
    "distibonic acid",
    "hypodistibonic acid",
    "distibonous acid",
    "hypodistibonous acid",
    "distiboric acid",
    "hypodistiboric acid",
    "distiborous acid",
    "hypodistiborous acid",
    "disulfuric acid",
    "dithionic acid",
    "dithionous acid",
    "triphosphonic acid",
    "triphosphoric acid",
    "trisulfuric acid",
];

#[test]
fn every_finite_p67_2_1_preselected_structure_is_public_and_bidirectional() {
    for name in PRESELECTED {
        let direct = parse_p67_2_1_polyacid(name).unwrap();
        assert_eq!(direct.kind, NameKind::Preferred, "{name}");
        validate_decision_trace(&direct.decisions).unwrap();

        let parsed = name_to_structure(&NameInput {
            name: (*name).into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        assert_eq!(parsed.canonical_name, *name);
        assert!(parsed.graph.is_isomorphic_to(&direct.graph).unwrap());

        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap();
        assert_eq!(named.name, *name);
    }
}

#[test]
fn higher_oxygen_bridged_polyacid_names_are_generated_from_chain_length() {
    for (name, center_atomic_number, centers) in [
        ("tetraphosphonic acid", 15, 4),
        ("pentaphosphoric acid", 15, 5),
        ("hexasulfuric acid", 16, 6),
    ] {
        let direct = parse_p67_2_1_polyacid(name)
            .unwrap_or_else(|error| panic!("{name} direct inverse failed: {error:?}"));
        assert_eq!(
            direct
                .graph
                .atoms
                .iter()
                .filter(|atom| atom.atomic_number == center_atomic_number)
                .count(),
            centers
        );
        let public = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{name} public inverse failed: {error:?}"));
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
            name
        );
    }
    assert!(parse_p67_2_1_polyacid("henphosphoric acid").is_err());
}

#[test]
fn printed_arsenic_synonyms_are_general_names_of_the_same_graph() {
    for (preferred, general) in [
        ("diarsoric acid", "diarsenic acid"),
        ("hypodiarsoric acid", "hypodiarsenic acid"),
        ("diarsorous acid", "diarsenous acid"),
        ("hypodiarsorous acid", "hypodiarsenous acid"),
    ] {
        let preferred_graph = parse_p67_2_1_polyacid(preferred).unwrap().graph;
        let general_graph = parse_p67_2_1_polyacid(general).unwrap().graph;
        assert!(preferred_graph.is_isomorphic_to(&general_graph).unwrap());
        assert_eq!(
            structure_to_name(
                &general_graph,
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
fn meta_acids_are_explicit_repeat_units_and_bidirectional_general_names() {
    for name in [
        "metaarsoric acid",
        "metaarsorous acid",
        "metaboric acid",
        "metaphosphoric acid",
        "metaphosphorous acid",
        "metasilicic acid",
        "metastiboric acid",
        "metastiborous acid",
    ] {
        let direct = parse_p67_2_1_polyacid(name).unwrap();
        assert_eq!(direct.kind, NameKind::Systematic, "{name}");
        let topology = direct.graph.free_valence_topology().unwrap();
        assert_eq!(topology.sites.len(), 2, "{name}");

        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        })
        .unwrap();
        assert!(
            parsed.graph.is_isomorphic_to(&direct.graph).unwrap(),
            "{name}"
        );
        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Systematic,
            },
        )
        .unwrap();
        assert_eq!(named.name, name);
    }
}
