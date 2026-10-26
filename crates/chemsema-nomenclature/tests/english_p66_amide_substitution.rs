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
fn p661133_p661135_all_source_pins_are_publicly_bidirectional() {
    for name in [
        "10-amino-10-oxodecanoic acid",
        "3-amino-3-oxopropanoic acid",
        "N-phenylformamide",
        "N-phenylacetamide",
        "N-phenylhexanamide",
        "N-methyl-N-phenylbenzamide",
        "N,4-dimethyl-N-(3-methylphenyl)benzamide",
        "3-chloro-N-(2-chlorophenyl)naphthalene-2-sulfonamide",
        "3-chloropropanamide",
        "4-chloro-N,N-dimethylbutanamide",
        "4-(pyridin-4-yl)benzamide",
        "2-chloropyridine-3-carboxamide",
        "4-methylbenzene-1,2-dicarboxamide",
        "2-hydroxybenzamide",
        "3,5-diamino-6-chloropyrazine-2-carboxamide",
        "2,2′-[ethane-1,2-diylbis(azanediyl)]di(cyclohexane-1-carboxamide)",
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
fn p661133_p661134_general_forms_share_the_pin_graph() {
    for (preferred, general) in [
        ("10-amino-10-oxodecanoic acid", "9-carbamoylnonanoic acid"),
        (
            "10-amino-10-oxodecanoic acid",
            "9-(aminocarbonyl)nonanoic acid",
        ),
        ("3-amino-3-oxopropanoic acid", "malonamic acid"),
        ("N-phenylformamide", "formanilide"),
        ("N-phenylacetamide", "acetanilide"),
        ("N-phenylhexanamide", "hexanilide"),
        ("N-methyl-N-phenylbenzamide", "N-methylbenzanilide"),
        (
            "N,4-dimethyl-N-(3-methylphenyl)benzamide",
            "N,3′,4-trimethylbenzanilide",
        ),
        (
            "3-chloro-N-(2-chlorophenyl)naphthalene-2-sulfonamide",
            "2′,3-dichloronaphthalene-2-sulfonanilide",
        ),
    ] {
        // P-12.4: a direct aromatic AST and a historical alternating
        // benzene graph retain the same complete chemical structure.
        assert!(chemsema_nomenclature::chemistry::same_benzene_core_representation(
            &graph(preferred, NameKind::Preferred),&graph(general, NameKind::Systematic)
        ).unwrap(),"{preferred} / {general}");
    }
}

#[test]
fn p661135_source_rejected_shortcuts_are_not_pins() {
    for name in [
        "3-chloropropionamide",
        "4-chloro-N,N-dimethylbutyramide",
        "4-(4-pyridyl)benzamide",
        "2-chloronicotinamide",
        "salicylamide",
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
