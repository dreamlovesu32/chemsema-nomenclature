use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

fn graph(name: &str, kind: NameKind) -> chemsema_nomenclature::ChemicalGraphV1 {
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
fn p661143_p661145_source_pins_are_publicly_bidirectional() {
    for name in [
        "4-formamidobenzoic acid",
        "(4-acetamido-3-methylphenyl)arsonic acid",
        "4-benzamidobenzene-1-sulfonic acid",
        "3-(methanesulfonamido)propanoic acid",
        "(1-cyclohexylmethanesulfonamido)acetic acid",
        "(N-cyclopropylmethanesulfonamido)acetic acid",
        "2-(4-aminobenzene-1-sulfonamido)-1,3-thiazole-5-carboxylic acid",
        "2-(N-methylpropanamido)benzene-1-sulfonic acid",
        "4,4′-butanediamidodibenzoic acid",
        "N-methyl-N-(quinolin-4-yl)acetamide",
        "N-(dibenzo[b,d]furan-1-yl)acetamide",
        "4,4′-(acetylazanediyl)dibenzoic acid",
        "methyl 4-[(methanesulfonyl)imino]cyclohexane-1-carboxylate",
        "3-(oxamoylimino)propanoic acid",
        "N¹,N²-bis(cyanomethyl)oxamide",
    ] {
        let parsed = graph(name, NameKind::Preferred);
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(named.name, name);
    }
}

#[test]
fn p661143_general_acylamino_forms_share_the_pin_graph() {
    for (preferred, general) in [
        ("4-formamidobenzoic acid", "4-(formylamino)benzoic acid"),
        (
            "(4-acetamido-3-methylphenyl)arsonic acid",
            "[4-(acetylamino)-3-methylphenyl]arsonic acid",
        ),
        (
            "4-benzamidobenzene-1-sulfonic acid",
            "4-(benzoylamino)benzene-1-sulfonic acid",
        ),
        (
            "3-(methanesulfonamido)propanoic acid",
            "3-[(methanesulfonyl)amino]propanoic acid",
        ),
        (
            "(1-cyclohexylmethanesulfonamido)acetic acid",
            "[(cyclohexylmethyl)sulfonyl]aminoacetic acid",
        ),
        (
            "(N-cyclopropylmethanesulfonamido)acetic acid",
            "[cyclopropyl(methanesulfonyl)amino]acetic acid",
        ),
        (
            "2-(N-methylpropanamido)benzene-1-sulfonic acid",
            "2-[methyl(propanoyl)amino]benzene-1-sulfonic acid",
        ),
        (
            "4,4′-butanediamidodibenzoic acid",
            "4,4′-[butanedioylbis(azanediyl)]dibenzoic acid",
        ),
        (
            "3-(oxamoylimino)propanoic acid",
            "3-{[amino(oxo)acetyl]imino}propanoic acid",
        ),
    ] {
        assert!(
            graph(preferred, NameKind::Preferred)
                .is_isomorphic_to(&graph(general, NameKind::Systematic))
                .unwrap()
        );
    }
}

#[test]
fn p661143_p661145_source_rejections_are_hard_failures() {
    for name in [
        "2-sulfanilamido-1,3-thiazole-5-carboxylic acid",
        "4-(N-methylacetamido)quinoline",
        "4-[acetyl(methyl)amino]quinoline",
        "1-acetamidodibenzofuran",
        "1-(acetylamino)dibenzofuran",
        "2,2′-[oxalylbis(azanediyl)]diacetonitrile",
        "2,2′-[ethanedioylbis(azanediyl)]diacetonitrile",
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
fn p661143_generated_amido_and_acylamino_fragments_are_bidirectional() {
    for (preferred, general) in [
        ("formamido", "formylamino"),
        ("pentanamido", "pentanoylamino"),
        ("cyclopropanecarboxamido", "cyclopropanecarbonylamino"),
        ("cyclodecanecarboxamido", "cyclodecanecarbonylamino"),
    ] {
        let preferred_graph = graph(preferred, NameKind::Preferred);
        let general_graph = graph(general, NameKind::Systematic);
        assert!(preferred_graph.free_valence_topology().is_ok());
        assert!(preferred_graph.is_isomorphic_to(&general_graph).unwrap());
        for (kind, expected) in [
            (NameKind::Preferred, preferred),
            (NameKind::Systematic, general),
        ] {
            let named = EnglishIupac2013Engine
                .name_graph(
                    &preferred_graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind,
                    },
                )
                .unwrap_or_else(|error| panic!("{expected}: {error:?}"));
            assert_eq!(named.name, expected);
            assert!(named.decisions.iter().any(|decision| {
                decision.source_section == "P-66.1.1.4.3" && decision.rule_id.contains("generated")
            }));
        }
    }
}

#[test]
fn p661145_connectivity_specific_oxamide_fragments_are_bidirectional() {
    for name in [
        "oxamoylamino",
        "oxamoylimino",
        "oxamoylazanediyl",
        "oxalylbis(azanediyl)",
        "oxalyldinitrilo",
        "oxalylbis(azanylylidene)",
    ] {
        let input = graph(name, NameKind::Preferred);
        let named = EnglishIupac2013Engine
            .name_graph(
                &input,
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
                .any(|decision| decision.source_section.starts_with("P-66.1.1.4.5")),
            "{name}: {:?}",
            named.decisions
        );
    }

    // P-66.1.1.4.5.2 distinguishes two single valences on one N from one
    // double valence, and from the symmetric two-nitrogen arrangements.
    let graphs = [
        graph("oxamoylamino", NameKind::Preferred),
        graph("oxamoylimino", NameKind::Preferred),
        graph("oxamoylazanediyl", NameKind::Preferred),
        graph("oxalylbis(azanediyl)", NameKind::Preferred),
        graph("oxalyldinitrilo", NameKind::Preferred),
        graph("oxalylbis(azanylylidene)", NameKind::Preferred),
    ];
    for left in 0..graphs.len() {
        for right in left + 1..graphs.len() {
            assert!(!graphs[left].is_isomorphic_to(&graphs[right]).unwrap());
        }
    }
}
