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
fn p661611_p661612_displayed_pins_are_publicly_bidirectional() {
    for name in [
        "urea",
        "N,N'-dimethylurea",
        "N-(propan-2-ylidene)urea",
        "N-[1-cyano-3-(methylsulfanyl)propyl]-N'-methylurea",
        "2-[(methylcarbamoyl)amino]naphthalene-1-carboxylic acid",
        "7,7'-[carbonylbis(azanediyl)]di(naphthalene-2-sulfonic acid)",
        "N-carbamoylbenzamide",
        "N-carbamoylbenzenesulfonamide",
        "N-carbamoyl-2-phenylacetamide",
        "carbamoylcarbamic acid",
        "N-carbamoylglycine",
        "N-[2-(carbamoylamino)ethyl]acetamide",
        "N-[3-(carbamoylamino)propyl]formamide",
        "carbamimidic acid",
        "ethyl N'-methyl-N,N-diphenylcarbamimidate",
        "ethyl N,N-diphenylcarbamimidate",
        "ethyl N-phenylcarbamimidate",
        "7-{[(dimethylamino)ethoxymethylidene]amino}naphthalene-2-carboxylic acid",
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
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section.starts_with("P-66.1.6.1"))
        );
    }
}

#[test]
fn p661611_p661612_open_prefixes_preserve_attachment_topology() {
    for (name, kind, sites) in [
        ("carbamoylamino", NameKind::Preferred, 1),
        ("(aminocarbonyl)amino", NameKind::Systematic, 1),
        ("carbonylbis(azanediyl)", NameKind::Preferred, 2),
        ("carbamoylcarbamoyl", NameKind::Preferred, 1),
        ("(C-hydroxycarbonimidoyl)amino", NameKind::Preferred, 1),
        ("[hydroxy(imino)methyl]amino", NameKind::Systematic, 1),
        ("[amino(hydroxy)methylidene]amino", NameKind::Preferred, 1),
    ] {
        let parsed = graph(name, kind);
        assert_eq!(
            parsed.free_valence_topology().unwrap().sites.len(),
            sites,
            "{name}"
        );
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind,
                },
            )
            .unwrap();
        assert_eq!(named.name, name);
    }
}

#[test]
fn p661611_p661612_obsolete_source_names_are_hard_failures() {
    for name in [
        "1,3-dimethylurea",
        "ureido",
        "ureylene",
        "2-(3-methylureido)naphthalene-1-carboxylic acid",
        "7,7'-ureylenedi(naphthalene-2-sulfonic acid)",
        "allophanic acid",
        "hydantoic acid",
        "N-(3-formamidopropyl)urea",
        "N-[3-(formylamino)propyl]urea",
        "isourea",
        "O-ethyl-N''-methyl-N,N-diphenylisourea",
        "O-ethyl-N,N-diphenylisourea",
        "O-ethyl-N-phenylisourea",
        "1-isoureido",
        "3-isoureido",
        "7-(2-ethyl-1,1-dimethyl-3-isoureido)naphthalene-2-carboxylic acid",
    ] {
        assert!(
            EnglishIupac2013Engine
                .parse_name(&NameInput {
                    name: name.into(),
                    language: NamingLanguage::English,
                    kind: Some(NameKind::Preferred),
                })
                .is_err(),
            "{name}"
        );
    }
}

#[test]
fn p6616112_n_alkyl_ureas_are_graph_generated_and_bidirectional() {
    for (smiles, preferred, general) in [
        (
            "CCNC(=O)NC",
            "N-ethyl-N'-methylurea",
            "N-ethyl-N'-methylcarbonic diamide",
        ),
        (
            "CN(C)C(=O)NC",
            "N,N,N'-trimethylurea",
            "N,N,N'-trimethylcarbonic diamide",
        ),
        (
            "CC(C)NC(=O)N",
            "N-(propan-2-yl)urea",
            "N-(propan-2-yl)carbonic diamide",
        ),
    ] {
        let input = chemsema_nomenclature::smiles::parse_smiles(smiles)
            .unwrap_or_else(|error| panic!("{smiles}: {error:?}"));
        for (kind, expected) in [
            (NameKind::Preferred, preferred),
            (NameKind::Systematic, general),
        ] {
            let named = EnglishIupac2013Engine
                .name_graph(
                    &input,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind,
                    },
                )
                .unwrap_or_else(|error| panic!("{smiles}: {error:?}"));
            assert_eq!(named.name, expected, "{smiles}");
            assert!(graph(expected, kind).is_isomorphic_to(&input).unwrap());
        }
    }
}

#[test]
fn p6616112_saturated_cyclic_urea_substitution_reuses_p29() {
    let smiles = "C1CCCCC1NC(=O)N";
    let input = chemsema_nomenclature::smiles::parse_smiles(smiles).unwrap();
    for (kind, expected) in [
        (NameKind::Preferred, "N-cyclohexylurea"),
        (NameKind::Systematic, "N-cyclohexylcarbonic diamide"),
    ] {
        let named = EnglishIupac2013Engine
            .name_graph(
                &input,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind,
                },
            )
            .unwrap_or_else(|error| panic!("{expected}: {error:?}"));
        assert_eq!(named.name, expected);
        assert!(graph(expected, kind).is_isomorphic_to(&input).unwrap());
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section.contains("P-29"))
        );
    }
}

#[test]
fn p6616121_alkyl_carbamimidates_are_generated_without_isourea_names() {
    for (smiles, expected) in [
        ("CCOC(=N)N", "ethyl carbamimidate"),
        ("CCOC(=NC)NC", "ethyl N,N'-dimethylcarbamimidate"),
        ("CC(C)OC(=N)N", "propan-2-yl carbamimidate"),
        ("CCOC(=N)NC(C)C", "ethyl N-(propan-2-yl)carbamimidate"),
    ] {
        let input = chemsema_nomenclature::smiles::parse_smiles(smiles)
            .unwrap_or_else(|error| panic!("{smiles}: {error:?}"));
        let named = EnglishIupac2013Engine
            .name_graph(
                &input,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("{smiles}: {error:?}"));
        assert_eq!(named.name, expected, "{smiles}");
        assert!(!named.name.contains("isourea"));
        assert!(
            graph(expected, NameKind::Preferred)
                .is_isomorphic_to(&input)
                .unwrap()
        );
    }
}
