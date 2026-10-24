use chemsema_nomenclature::smiles::parse_smiles;
use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

#[test]
fn p661111_generated_branched_primary_monoamides_are_publicly_bidirectional() {
    for name in ["3-methylbutanamide", "2-propylpentanamide"] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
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
        assert!(named.decisions.iter().any(|decision| {
            decision.source_section.contains("P-66.1.1.1.1.1")
                && decision.source_section.contains("P-44.1.1")
        }));
    }
}

#[test]
fn p661111_generated_branched_primary_diamides_maximize_both_suffix_sites() {
    for name in ["2-methylbutanediamide", "3-propylpentanediamide"] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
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
                .any(|decision| decision.rule_id.contains("branched-diamide"))
        );
    }
}

#[test]
fn p6611112_generated_unbranched_polycarboxamides_use_all_suffix_locants() {
    for name in [
        "butane-1,2,3-tricarboxamide",
        "pentane-1,2,3,4-tetracarboxamide",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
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
                .any(|decision| decision.rule_id.contains("generated-polycarboxamide"))
        );
    }
}

#[test]
fn p6611113_generated_saturated_monocycle_carboxamides_number_suffix_sites() {
    for name in [
        "cyclopentanecarboxamide",
        "cyclohexane-1,3-dicarboxamide",
        "cyclohexane-1,2,4-tricarboxamide",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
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
                .any(|decision| decision.rule_id.contains("saturated-monocycle"))
        );
    }
}

#[test]
fn p6611113_external_primary_carboxamides_reuse_complete_aldehyde_parents() {
    // P-66.1.1.1.1.3: these are deliberately not source-table lookups.  Each
    // graph is built by the public name parser, and graph-to-name must recover
    // the same parent, locants, and subordinate prefixes.  The benzene case
    // also exercises the retained-benzamide exception in P-66.1.1.1.2.1.
    for (name, smiles) in [
        (
            "3-bromo-2-methylcyclohexanecarboxamide",
            "NC(=O)C1C(C)C(Br)CCC1",
        ),
        (
            "3-bromo-5-(hydroxymethyl)furan-2-carboxamide",
            "NC(=O)c1c(Br)cc(CO)o1",
        ),
        (
            "2-amino-5-methylfuran-3-carboxamide",
            "o1c(N)c(C(=O)N)cc(C)1",
        ),
        (
            "3-amino-5-nitrobenzamide",
            "NC(=O)c1cc(N)cc([N+](=O)[O-])c1",
        ),
        ("arsanecarboxamide", "[AsH2]C(=O)N"),
        ("stibanecarboxamide", "[SbH2]C(=O)N"),
    ] {
        let source_graph = parse_smiles(smiles).unwrap_or_else(|error| panic!("{name}: {error}"));
        let named = EnglishIupac2013Engine
            .name_graph(
                &source_graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(named.name, name);
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert!(source_graph.is_isomorphic_to(&parsed.graph).unwrap());
        assert!(
            named.decisions.iter().any(|decision| {
                decision.rule_id.contains("external-via-aldehyde-parent")
                    && decision.source_section.contains("P-66.1.1.1.1.3")
            }),
            "{name}: {:?}",
            named.decisions
        );
    }
}

fn parse(name: &str, kind: NameKind) -> chemsema_nomenclature::ChemicalGraphV1 {
    EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(kind),
        })
        .unwrap_or_else(|error| panic!("{name}: {error:?}"))
        .graph
}

#[test]
fn p66111_p66112_all_reviewed_pins_are_publicly_bidirectional() {
    for name in [
        "hexanamide",
        "pentanediamide",
        "propane-1,2,3-tricarboxamide",
        "phosphanecarboxamide",
        "hydrazinecarboxamide",
        "thiophene-2-carboxamide",
        "piperidine-1-carboxamide",
        "acetamide",
        "benzamide",
        "oxamide",
        "cyanamide",
        "formamide",
        "carbonochloridic amide",
        "benzene-1,2-dicarboxamide",
        "benzene-1,4-dicarboxamide",
        "prop-2-enamide",
        "N-methylprop-2-enamide",
        "2-hydroxypropanamide",
        "2-hydroxy-N-methylpropanamide",
        "methanesulfonamide",
        "butane-2-sulfinamide",
        "furan-2-seleninamide",
        "pyrrolidine-1-sulfonamide",
    ] {
        let graph = parse(name, NameKind::Preferred);
        let named = EnglishIupac2013Engine
            .name_graph(
                &graph,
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
                .any(|decision| decision.source_section.starts_with("P-66.1")),
            "{name}: {:?}",
            named.decisions
        );
    }
}

#[test]
fn p661112_retained_general_names_share_the_systematic_pin_graph() {
    for (preferred, general) in [
        ("benzene-1,2-dicarboxamide", "phthalamide"),
        ("benzene-1,4-dicarboxamide", "terephthalamide"),
        ("prop-2-enamide", "acrylamide"),
        ("2-hydroxypropanamide", "lactamide"),
    ] {
        assert!(
            parse(preferred, NameKind::Preferred)
                .is_isomorphic_to(&parse(general, NameKind::Systematic))
                .unwrap()
        );
    }
}

#[test]
fn p661112_source_rejections_are_not_accepted_as_preferred_names() {
    for name in [
        "1-chloroformamide",
        "N-methylacrylamide",
        "N-methyllactamide",
    ] {
        assert!(
            EnglishIupac2013Engine
                .parse_name(&NameInput {
                    name: name.into(),
                    language: NamingLanguage::English,
                    kind: Some(NameKind::Preferred),
                })
                .is_err()
        );
    }
}

#[test]
fn p661111_generated_unbranched_primary_amides_are_publicly_bidirectional() {
    for name in [
        "propanamide",
        "butanamide",
        "decanamide",
        "propanediamide",
        "butanediamide",
        "hexanediamide",
    ] {
        let graph = parse(name, NameKind::Preferred);
        let named = EnglishIupac2013Engine
            .name_graph(
                &graph,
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
                .any(|decision| { decision.source_section.contains("P-66.1.1.1") })
        );
    }
}

#[test]
fn p66112_generated_chalcogen_primary_amides_reuse_acid_parent_numbering() {
    for name in [
        "propane-1-sulfonamide",
        "pentane-2-sulfinamide",
        "propane-1-selenonamide",
        "butane-2-seleninamide",
        "cyclohexanetelluronamide",
        "cyclopentanetellurinamide",
    ] {
        let graph = parse(name, NameKind::Preferred);
        let named = EnglishIupac2013Engine
            .name_graph(
                &graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(named.name, name);
        assert!(
            named.decisions.iter().any(|decision| {
                decision
                    .rule_id
                    .contains("generated-chalcogen-primary-amide")
                    && decision.source_section.contains("P-66.1.1.2")
            }),
            "{name}: {:?}",
            named.decisions
        );
    }
}
