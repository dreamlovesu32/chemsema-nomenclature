use chemsema_nomenclature::english::{
    P6421RetainedKetoneStatus, P64221AcyclicKetoneMethod, name_oxygen_compound,
    p64_2_1_retained_ketone_name_status, p64_2_2_1_acyclic_ketone_name_method,
    p64_5_1_carbonyl_prefix_kind, p64_7_1_carbonyl_seniority_key,
    p65_1_1_retained_carboxylic_acid_status, p65_1_2_1_carboxylic_acid_suffix_kind,
    p65_1_2_4_substituted_acid_prefix_class, p66_6_1_aldehyde_name_method,
    p66_6_4_polyfunctional_aldehyde_prefix_class, parse_oxygen_name,
};
use chemsema_nomenclature::rules::rule_record;
use chemsema_nomenclature::smiles::parse_smiles;
use chemsema_nomenclature::{
    NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure, structure_to_name,
};

#[test]
fn evidence_v2_p_64_2_1_retained_ketone_names_are_bounded_by_pin_status() {
    let section = "P-64.2.1";
    let _p64_2_1_retained_ketone_name_status = p64_2_1_retained_ketone_name_status;
    let _name_oxygen_compound = name_oxygen_compound;
    let _parse_oxygen_name = parse_oxygen_name;
    let _structure_to_name = structure_to_name;
    let _name_to_structure = name_to_structure;

    let chalcone = p64_2_1_retained_ketone_name_status("chalcone").unwrap();
    assert_eq!(chalcone.status, P6421RetainedKetoneStatus::PreferredPin);
    assert_eq!(chalcone.preferred_name, "chalcone");

    let acetone = p64_2_1_retained_ketone_name_status("acetone").unwrap();
    assert_eq!(acetone.status, P6421RetainedKetoneStatus::GeneralOnly);
    assert_eq!(acetone.preferred_name, "propan-2-one");

    let graph = parse_smiles("CC(=O)C").unwrap();
    let named = structure_to_name(
        &graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(named.name, "propan-2-one");
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section
                || decision.source_section == "P-64.2.2.1")
    );

    let parsed = name_to_structure(&NameInput {
        name: named.name.clone(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());

    assert_eq!(
        p64_2_1_retained_ketone_name_status("benzil")
            .unwrap()
            .status,
        P6421RetainedKetoneStatus::ObsoleteRejected
    );
    assert!(p64_2_1_retained_ketone_name_status("methyl ethyl ketone").is_err());
    assert!(
        name_to_structure(&NameInput {
            name: "acetone".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err()
    );
    assert_eq!(
        rule_record("en.iupac2013.p-64.2.1").unwrap().source_section,
        section
    );
}

#[test]
fn evidence_v2_p_64_2_2_1_acyclic_ketones_prefer_substitutive_one_names() {
    let section = "P-64.2.2.1";
    let _p64_2_2_1_acyclic_ketone_name_method = p64_2_2_1_acyclic_ketone_name_method;
    let _name_oxygen_compound = name_oxygen_compound;
    let _parse_oxygen_name = parse_oxygen_name;
    let _structure_to_name = structure_to_name;
    let _name_to_structure = name_to_structure;

    let preferred = p64_2_2_1_acyclic_ketone_name_method("heptan-3-one").unwrap();
    assert_eq!(
        preferred.method,
        P64221AcyclicKetoneMethod::PreferredSubstitutive
    );
    assert_eq!(preferred.preferred_name, "heptan-3-one");

    let functional = p64_2_2_1_acyclic_ketone_name_method("butyl ethyl ketone").unwrap();
    assert_eq!(
        functional.method,
        P64221AcyclicKetoneMethod::GeneralFunctionalClass
    );
    assert_eq!(functional.preferred_name, "heptan-3-one");
    assert_eq!(
        functional.functional_class_name.as_deref(),
        Some("butyl ethyl ketone")
    );
    assert!(p64_2_2_1_acyclic_ketone_name_method("ethyl butyl ketone").is_err());

    let graph = parse_smiles("CCC(=O)CCCC").unwrap();
    let named = structure_to_name(
        &graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(named.name, "heptan-3-one");
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section),
        "{section} not cited: {:?}",
        named.decisions
    );

    let parsed = name_to_structure(&NameInput {
        name: named.name.clone(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
    assert!(
        name_to_structure(&NameInput {
            name: "butyl ethyl ketone".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err()
    );
    assert_eq!(
        rule_record("en.iupac2013.p-64.2.2.1")
            .unwrap()
            .source_section,
        section
    );
}

#[test]
fn evidence_v2_p_64_5_1_ketone_carbonyl_prefixes_are_selected_below_suffix_groups() {
    let section = "P-64.5.1";
    let _p64_5_1_carbonyl_prefix_kind = p64_5_1_carbonyl_prefix_kind;
    let _name_oxygen_compound = name_oxygen_compound;
    let _parse_oxygen_name = parse_oxygen_name;
    let _structure_to_name = structure_to_name;
    let _name_to_structure = name_to_structure;

    assert_eq!(
        format!("{:?}", p64_5_1_carbonyl_prefix_kind("oxo").unwrap()),
        "Oxo"
    );
    assert_eq!(
        format!("{:?}", p64_5_1_carbonyl_prefix_kind("acetyl").unwrap()),
        "Acyl"
    );
    assert_eq!(
        format!("{:?}", p64_5_1_carbonyl_prefix_kind("acetonyl").unwrap()),
        "GeneralOnlyAcetonyl"
    );
    assert_eq!(
        format!(
            "{:?}",
            p64_5_1_carbonyl_prefix_kind("acetonylidene").unwrap()
        ),
        "NotRecommended"
    );

    let graph = parse_smiles("CC(=O)CC(=O)O").unwrap();
    let named = structure_to_name(
        &graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(named.name, "3-oxobutanoic acid");
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section),
        "{section} not cited: {:?}",
        named.decisions
    );
    let parsed = name_to_structure(&NameInput {
        name: named.name.clone(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
    assert!(
        name_to_structure(&NameInput {
            name: "acetylacetic acid".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err()
    );
    assert_eq!(
        rule_record("en.iupac2013.p-64.5.1").unwrap().source_section,
        section
    );
}

#[test]
fn evidence_v2_p_64_7_1_carbonyl_seniority_controls_prefix_or_suffix_route() {
    let section = "P-64.7.1";
    let _p64_7_1_carbonyl_seniority_key = p64_7_1_carbonyl_seniority_key;
    let _name_oxygen_compound = name_oxygen_compound;
    let _parse_oxygen_name = parse_oxygen_name;
    let _structure_to_name = structure_to_name;
    let _name_to_structure = name_to_structure;

    assert!(
        p64_7_1_carbonyl_seniority_key("oxo").unwrap()
            < p64_7_1_carbonyl_seniority_key("thioxo").unwrap()
    );
    assert!(
        p64_7_1_carbonyl_seniority_key("thioxo").unwrap()
            < p64_7_1_carbonyl_seniority_key("selenoxo").unwrap()
    );
    assert!(
        p64_7_1_carbonyl_seniority_key("selenoxo").unwrap()
            < p64_7_1_carbonyl_seniority_key("telluroxo").unwrap()
    );
    assert!(
        p64_7_1_carbonyl_seniority_key("oxo").unwrap()
            < p64_7_1_carbonyl_seniority_key("hydroxy").unwrap()
    );
    assert!(
        p64_7_1_carbonyl_seniority_key("oxo").unwrap()
            < p64_7_1_carbonyl_seniority_key("amino").unwrap()
    );
    assert!(p64_7_1_carbonyl_seniority_key("madeup").is_err());

    let graph = parse_smiles("CC(=O)CC(=O)O").unwrap();
    let named = structure_to_name(
        &graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(named.name, "3-oxobutanoic acid");
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section),
        "{section} not cited: {:?}",
        named.decisions
    );
    let parsed = name_to_structure(&NameInput {
        name: named.name.clone(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
    assert_eq!(
        rule_record("en.iupac2013.p-64.7.1").unwrap().source_section,
        section
    );
}

#[test]
fn evidence_v2_p_65_1_1_retained_carboxylic_acids_are_status_bounded() {
    let section = "P-65.1.1";
    let _p65_1_1_retained_carboxylic_acid_status = p65_1_1_retained_carboxylic_acid_status;
    let _name_oxygen_compound = name_oxygen_compound;
    let _parse_oxygen_name = parse_oxygen_name;
    let _structure_to_name = structure_to_name;
    let _name_to_structure = name_to_structure;

    assert_eq!(
        format!(
            "{:?}",
            p65_1_1_retained_carboxylic_acid_status("acetic acid").unwrap()
        ),
        "PreferredPin"
    );
    assert_eq!(
        format!(
            "{:?}",
            p65_1_1_retained_carboxylic_acid_status("phthalic acid").unwrap()
        ),
        "GeneralSubstitutionAllowed"
    );
    assert_eq!(
        format!(
            "{:?}",
            p65_1_1_retained_carboxylic_acid_status("butyric acid").unwrap()
        ),
        "GeneralFunctionalizationOnly"
    );
    assert_eq!(
        format!(
            "{:?}",
            p65_1_1_retained_carboxylic_acid_status("glycolic acid").unwrap()
        ),
        "ObsoleteRejected"
    );

    let graph = parse_smiles("CC(=O)O").unwrap();
    let named = structure_to_name(
        &graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Retained,
        },
    )
    .unwrap();
    assert_eq!(named.name, "acetic acid");
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section),
        "{section} not cited: {:?}",
        named.decisions
    );
    let parsed = name_to_structure(&NameInput {
        name: named.name.clone(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Retained),
    })
    .unwrap();
    assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
    assert!(
        name_to_structure(&NameInput {
            name: "glycolic acid".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err()
    );
    assert_eq!(
        rule_record("en.iupac2013.p-65.1.1").unwrap().source_section,
        section
    );
}

#[test]
fn evidence_v2_p_65_1_2_1_systematic_carboxylic_acid_suffixes_are_preferred() {
    let section = "P-65.1.2.1";
    let _p65_1_2_1_carboxylic_acid_suffix_kind = p65_1_2_1_carboxylic_acid_suffix_kind;
    let _name_oxygen_compound = name_oxygen_compound;
    let _parse_oxygen_name = parse_oxygen_name;
    let _structure_to_name = structure_to_name;
    let _name_to_structure = name_to_structure;

    assert_eq!(
        format!(
            "{:?}",
            p65_1_2_1_carboxylic_acid_suffix_kind("butanoic acid").unwrap()
        ),
        "OicAcid"
    );
    assert_eq!(
        format!(
            "{:?}",
            p65_1_2_1_carboxylic_acid_suffix_kind("cyclopentanecarboxylic acid").unwrap()
        ),
        "CarboxylicAcid"
    );
    assert_eq!(
        format!(
            "{:?}",
            p65_1_2_1_carboxylic_acid_suffix_kind("acetic acid").unwrap()
        ),
        "RetainedPinException"
    );

    let graph = parse_smiles("CCCC(=O)O").unwrap();
    let named = structure_to_name(
        &graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(named.name, "butanoic acid");
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section),
        "{section} not cited: {:?}",
        named.decisions
    );
    let parsed = name_to_structure(&NameInput {
        name: named.name.clone(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
    assert!(
        name_to_structure(&NameInput {
            name: "butyric acid".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err()
    );
    assert_eq!(
        rule_record("en.iupac2013.p-65.1.2.1")
            .unwrap()
            .source_section,
        section
    );
}

#[test]
fn evidence_v2_p_65_1_2_4_polyfunctional_acids_use_systematic_prefixes() {
    let section = "P-65.1.2.4";
    let _p65_1_2_4_substituted_acid_prefix_class = p65_1_2_4_substituted_acid_prefix_class;
    let _name_oxygen_compound = name_oxygen_compound;
    let _parse_oxygen_name = parse_oxygen_name;
    let _structure_to_name = structure_to_name;
    let _name_to_structure = name_to_structure;

    for prefix in ["amino", "bromo", "hydroxy", "nitro", "oxo"] {
        assert!(p65_1_2_4_substituted_acid_prefix_class(prefix).is_ok());
    }
    assert!(p65_1_2_4_substituted_acid_prefix_class("methylthio").is_err());
    assert!(p65_1_2_4_substituted_acid_prefix_class("anthranilic").is_err());

    let graph = parse_smiles("OC(=O)CC(=O)O").unwrap();
    let named = structure_to_name(
        &graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(named.name, "propanedioic acid");
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section),
        "{section} not cited: {:?}",
        named.decisions
    );
    let parsed = name_to_structure(&NameInput {
        name: named.name.clone(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
    assert!(
        name_to_structure(&NameInput {
            name: "malonic acid".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err()
    );
    assert_eq!(
        rule_record("en.iupac2013.p-65.1.2.4")
            .unwrap()
            .source_section,
        section
    );
}

#[test]
fn evidence_v2_p_66_6_1_aldehyde_systematic_and_retained_methods_are_bounded() {
    let section = "P-66.6.1";
    let _p66_6_1_aldehyde_name_method = p66_6_1_aldehyde_name_method;
    let _name_oxygen_compound = name_oxygen_compound;
    let _parse_oxygen_name = parse_oxygen_name;
    let _structure_to_name = structure_to_name;
    let _name_to_structure = name_to_structure;

    assert_eq!(
        format!("{:?}", p66_6_1_aldehyde_name_method("butanal").unwrap()),
        "AlSuffix"
    );
    assert_eq!(
        format!(
            "{:?}",
            p66_6_1_aldehyde_name_method("cyclohexanecarbaldehyde").unwrap()
        ),
        "CarbaldehydeSuffix"
    );
    assert_eq!(
        format!(
            "{:?}",
            p66_6_1_aldehyde_name_method("acetaldehyde").unwrap()
        ),
        "RetainedPin"
    );
    assert_eq!(
        format!(
            "{:?}",
            p66_6_1_aldehyde_name_method("propionaldehyde").unwrap()
        ),
        "RetainedGeneralNonSubstitutable"
    );

    let graph = parse_smiles("CCCC=O").unwrap();
    let named = structure_to_name(
        &graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(named.name, "butanal");
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section),
        "{section} not cited: {:?}",
        named.decisions
    );
    let parsed = name_to_structure(&NameInput {
        name: named.name.clone(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
    assert!(
        name_to_structure(&NameInput {
            name: "propionaldehyde".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err()
    );
    assert_eq!(
        rule_record("en.iupac2013.p-66.6.1").unwrap().source_section,
        section
    );
}

#[test]
fn evidence_v2_p_66_6_4_polyfunctional_aldehydes_route_lower_groups_to_prefixes() {
    let section = "P-66.6.4";
    let _p66_6_4_polyfunctional_aldehyde_prefix_class =
        p66_6_4_polyfunctional_aldehyde_prefix_class;
    let _name_oxygen_compound = name_oxygen_compound;
    let _parse_oxygen_name = parse_oxygen_name;
    let _structure_to_name = structure_to_name;
    let _name_to_structure = name_to_structure;

    for prefix in [
        "oxo",
        "hydroxy",
        "amino",
        "imino",
        "formyl",
        "methylidene",
        "hydroxymethyl",
        "phenoxy",
        "fluoro",
        "nitro",
    ] {
        assert!(p66_6_4_polyfunctional_aldehyde_prefix_class(prefix).is_ok());
    }
    assert!(p66_6_4_polyfunctional_aldehyde_prefix_class("salicylaldehyde").is_err());
    assert!(p66_6_4_polyfunctional_aldehyde_prefix_class("furfural").is_err());

    let graph = parse_smiles("O=CCCC=O").unwrap();
    let named = structure_to_name(
        &graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(named.name, "butanedial");
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section),
        "{section} not cited: {:?}",
        named.decisions
    );
    let parsed = name_to_structure(&NameInput {
        name: named.name.clone(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
    assert!(
        name_to_structure(&NameInput {
            name: "succinaldehyde".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err()
    );
    assert_eq!(
        rule_record("en.iupac2013.p-66.6.4").unwrap().source_section,
        section
    );
}
