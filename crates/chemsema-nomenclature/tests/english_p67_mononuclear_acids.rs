use chemsema_nomenclature::english::specialized::{
    parse_p67_1_1_multiplicative_acid, parse_p67_1_1_organyl_substituted_acid,
};
use chemsema_nomenclature::{
    NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure, structure_to_name,
};

const P67_1_1_PRESELECTED_ACIDS: &[&str] = &[
    "arsinic acid",
    "arsinous acid",
    "arsonic acid",
    "arsonous acid",
    "arsoric acid",
    "arsorous acid",
    "azinic acid",
    "azonic acid",
    "azonous acid",
    "nitroric acid",
    "azorous acid",
    "nitric acid",
    "nitrous acid",
    "boric acid",
    "borinic acid",
    "boronic acid",
    "perfluoric acid",
    "hypofluorous acid",
    "perchloric acid",
    "chloric acid",
    "chlorous acid",
    "hypochlorous acid",
    "perbromic acid",
    "bromic acid",
    "bromous acid",
    "hypobromous acid",
    "periodic acid",
    "iodic acid",
    "iodous acid",
    "hypoiodous acid",
    "phosphinic acid",
    "phosphinous acid",
    "phosphonic acid",
    "phosphonous acid",
    "phosphoric acid",
    "phosphorous acid",
    "selenic acid",
    "selenous acid",
    "silicic acid",
    "stibinic acid",
    "stibinous acid",
    "stibonic acid",
    "stibonous acid",
    "stiboric acid",
    "stiborous acid",
    "sulfuric acid",
    "sulfurous acid",
    "telluric acid",
    "tellurous acid",
];

#[test]
fn p67_1_1_complete_preselected_parent_table_is_public_and_bidirectional() {
    for name in P67_1_1_PRESELECTED_ACIDS {
        let parsed = name_to_structure(&NameInput {
            name: (*name).into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{name} inverse failed: {error:?}"));
        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|error| panic!("{name} forward failed: {error:?}"));
        assert_eq!(named.name, *name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-67.1.1"),
            "{name} did not execute P-67.1.1: {:?}",
            named.decisions
        );
    }
}

#[test]
fn p67_1_1_nonpreferred_table_synonyms_do_not_replace_the_preselected_parent() {
    for name in [
        "arsenic acid",
        "antimonic acid",
        "antimonous acid",
        "orthosilicic acid",
        "ethanephosphonic acid",
        "P-ethylethanephosphinic acid",
    ] {
        assert!(
            name_to_structure(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .is_err(),
            "{name} must not be accepted as the P-67.1.1 preferred parent"
        );
    }
}

#[test]
fn p67_1_1_defers_h2noh_to_the_cross_chapter_hydroxylamine_parent() {
    // P-12.3 explicitly lists hydroxylamine as retained/preselected,
    // rather than a complete organic PIN. Keep the P-67 route check
    // without changing the public request/qualification contract.
    let parsed = name_to_structure(&NameInput {
        name: "hydroxylamine".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Systematic),
    })
    .expect("P-34/P-68 hydroxylamine inverse route");
    let named = structure_to_name(
        &parsed.graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Systematic,
        },
    )
    .expect("P-34/P-68 hydroxylamine forward route");
    assert_eq!(named.name, "hydroxylamine");
    let target=chemsema_nomenclature::smiles::parse_smiles("NO").unwrap();
    assert!(parsed.graph.is_isomorphic_to(&target).unwrap());
    assert_eq!(named.iupac_designation(),Some(chemsema_nomenclature::english::general::NameDesignation::Preselected));
    assert!(name_to_structure(&NameInput {name:"hydroxylamine".into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).is_err());
    assert!(structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).is_err());
    assert!(
        named
            .decisions
            .iter()
            .all(|decision| decision.source_section != "P-67.1.1"),
        "P-67 must not override the preselected hydroxylamine route"
    );
}

#[test]
fn p67_1_1_2_source_organyl_substitution_examples_are_public_and_bidirectional() {
    for name in [
        "ethylphosphonic acid",
        "diethylphosphinic acid",
        "diphenylarsinous acid",
        "phenylstibonous acid",
    ] {
        parse_p67_1_1_organyl_substituted_acid(name)
            .unwrap_or_else(|error| panic!("{name} direct P-67.1.1.2 inverse failed: {error:?}"));
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{name} inverse failed: {error:?}"));
        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|error| panic!("{name} forward failed: {error:?}"));
        assert_eq!(named.name, name);
        for section in ["P-67.1.1", "P-67.1.1.2"] {
            assert!(
                named
                    .decisions
                    .iter()
                    .any(|decision| decision.source_section == section),
                "{name} did not execute {section}: {:?}",
                named.decisions
            );
        }
    }

    let name = "(naphthalene-2,6-diyl)bis(phosphonous acid)";
    parse_p67_1_1_multiplicative_acid(name)
        .unwrap_or_else(|error| panic!("{name} direct multiplicative inverse failed: {error:?}"));
    let parsed = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap_or_else(|error| panic!("{name} inverse failed: {error:?}"));
    let named = structure_to_name(
        &parsed.graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap_or_else(|error| panic!("{name} forward failed: {error:?}"));
    assert_eq!(named.name, name);
    for section in ["P-67.1.1.2", "P-45.1.1"] {
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == section),
            "{name} did not execute {section}: {:?}",
            named.decisions
        );
    }
}
