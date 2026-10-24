use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

fn parse(name: &str, kind: NameKind) -> chemsema_nomenclature::NameParseResult {
    EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(kind),
        })
        .unwrap_or_else(|error| panic!("{name}: {error:?}"))
}

#[test]
fn p662_all_displayed_pins_round_trip_through_public_apis() {
    for name in [
        "pyrrolidine-2,5-dione",
        "1H-pyrrole-2,5-dione",
        "1-bromopyrrolidine-2,5-dione",
        "hexahydro-1H-isoindole-1,3(2H)-dione",
        "2-phenyl-1H-isoindole-1,3(2H)-dione",
        "1,3-oxazetidine-2,4-dione",
        "7-(1,3-dioxo-1,3-dihydro-2H-isoindol-2-yl)naphthalene-1-carboxylic acid",
    ] {
        let parsed = parse(name, NameKind::Preferred);
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section.starts_with("P-66.2"))
        );
    }
}

#[test]
fn p662_general_names_reconstruct_the_same_source_graphs() {
    for (general, preferred) in [
        ("succinimide", "pyrrolidine-2,5-dione"),
        ("pyrrole-2,5-dione", "1H-pyrrole-2,5-dione"),
        (
            "hexahydro-2H-isoindole-1,3-dione",
            "hexahydro-1H-isoindole-1,3(2H)-dione",
        ),
        (
            "cyclohexane-1,2-dicarboximide",
            "hexahydro-1H-isoindole-1,3(2H)-dione",
        ),
        (
            "2-phenyl-2H-isoindole-1,3-dione",
            "2-phenyl-1H-isoindole-1,3(2H)-dione",
        ),
        ("N-phenylphthalimide", "2-phenyl-1H-isoindole-1,3(2H)-dione"),
        (
            "7-phthalimido-1-naphthoic acid",
            "7-(1,3-dioxo-1,3-dihydro-2H-isoindol-2-yl)naphthalene-1-carboxylic acid",
        ),
    ] {
        let general_graph = parse(general, NameKind::Systematic).graph;
        let preferred_graph = parse(preferred, NameKind::Preferred).graph;
        assert!(
            general_graph
                .is_isomorphic_to(&preferred_graph)
                .unwrap_or_else(|error| panic!("{general}: {error}"))
        );
    }
}

#[test]
fn p662_imide_prefix_is_an_open_nitrogen_valence_and_round_trips() {
    for (name, kind) in [
        ("2,5-dioxopyrrolidin-1-yl", NameKind::Preferred),
        ("succinimido", NameKind::Systematic),
    ] {
        let parsed = parse(name, kind);
        let topology = parsed.graph.free_valence_topology().unwrap();
        assert_eq!(topology.sites.len(), 1);
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind,
                },
            )
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-66.2.2")
        );
    }
}

#[test]
fn p662_rejects_the_source_prohibited_n_succinimide_substitution_name() {
    for kind in [NameKind::Preferred, NameKind::Systematic] {
        let error = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: "N-bromosuccinimide".into(),
                language: NamingLanguage::English,
                kind: Some(kind),
            })
            .unwrap_err();
        assert!(format!("{error:?}").contains("P-66.2.1"));
    }
}

#[test]
fn p662_generated_acyclic_and_cyclic_families_use_the_public_engine() {
    // P-66.2.1: acyclic imides are N-acyl primary amides. This example is
    // reviewer-created rather than copied from the displayed source set.
    let acyclic = "N-propanoylpentanamide";
    let parsed = parse(acyclic, NameKind::Preferred);
    let named = EnglishIupac2013Engine
        .name_graph(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap();
    assert_eq!(named.name, acyclic);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section.starts_with("P-66.2.1"))
    );

    // P-66.2.1-.2: the same pseudoketone vocabulary controls the cyclic
    // imide and its N-dehydrogenated prefix.
    for name in [
        "piperidine-2,6-dione",
        "2,6-dioxopiperidin-1-yl",
        "azonane-2,9-dione",
        "2,10-dioxoazecan-1-yl",
        "1-chloroazepane-2,7-dione",
        // P-66.2.1/P-29: reviewer-created generalizations of the source's
        // numbered ring-N substitution rule.  These exercise both an
        // aromatic and a branched acyclic P-29 substituent graph.
        "1-phenylpyrrolidine-2,5-dione",
        "1-(propan-2-yl)piperidine-2,6-dione",
    ] {
        let parsed = parse(name, NameKind::Preferred);
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap();
        assert_eq!(named.name, name);
    }
}
