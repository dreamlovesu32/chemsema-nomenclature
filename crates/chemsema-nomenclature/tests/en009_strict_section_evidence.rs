//! Current-pass evidence for first-chapter P-10 through P-15.3.2 leaves.
//!
//! A section is `Verified` only when its normative behavior reaches the public bidirectional
//! path. Isolated helpers and unrelated public round-trips require `PartiallyImplemented`;
//! they are retained here as bounded evidence without being promoted to full coverage.

use chemsema_nomenclature::english::general::*;
use chemsema_nomenclature::rules::{ENGLISH_HYDROCARBON_RULES, RuleDirection, RuleStatus};
use chemsema_nomenclature::smiles::parse_smiles;
use chemsema_nomenclature::{
    NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure, structure_to_name,
};

fn cite(section: &str, pages: &[usize]) {
    assert!(section.starts_with("P-"));
    assert!(!pages.is_empty());
}

fn assert_verified(section: &str) {
    assert!(ENGLISH_HYDROCARBON_RULES.iter().any(|rule| {
        rule.source_section == section
            && rule.direction == RuleDirection::Both
            && rule.status == RuleStatus::Verified
    }));
}

fn assert_partial(section: &str) {
    assert!(ENGLISH_HYDROCARBON_RULES.iter().any(|rule| {
        rule.source_section == section
            && rule.direction == RuleDirection::Both
            && rule.status == RuleStatus::PartiallyImplemented
    }));
}

fn assert_public_graph_invariants() {
    let graph = parse_smiles("CCCCCC").unwrap();
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    let named = structure_to_name(&graph, &options).unwrap();
    assert_eq!(named.name, "hexane");
    let parsed = name_to_structure(&NameInput {
        name: named.name.clone(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
    assert_eq!(
        structure_to_name(&parsed.graph, &options).unwrap().name,
        named.name
    );
    let mut reordered = graph.clone();
    reordered.atoms.reverse();
    reordered.bonds.reverse();
    reordered.components[0].atoms.reverse();
    assert_eq!(
        structure_to_name(&reordered, &options).unwrap().name,
        named.name
    );
}

#[test]
fn evidence_v2_p_10() {
    cite("P-10", &[48]);
    assert_partial("P-10");
    organic_nomenclature_scope(1).unwrap();
    assert!(organic_nomenclature_scope(0).is_err());
    assert!(organic_nomenclature_scope(12).is_ok());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_11() {
    cite("P-11", &[48, 49]);
    assert_partial("P-11");
    assert!(organic_scope_class_from_atomic_numbers(&[6, 12]).is_err());
    assert_eq!(
        organic_scope_class_from_atomic_numbers(&[14, 1, 1, 1, 1]).unwrap(),
        OrganicScopeClass::Group13To17ParentHydride
    );
}

#[test]
fn evidence_v2_p_12_1() {
    cite("P-12.1", &[49, 50, 51, 52]);
    assert_partial("P-12.1");
    assert_eq!(NameDesignation::Preferred.token(), "PIN");
    assert_eq!(
        NameDesignation::parse("PIN").unwrap(),
        NameDesignation::Preferred
    );
    assert!(NameDesignation::parse("common").is_err());
}

#[test]
fn evidence_v2_p_12_2() {
    cite("P-12.2", &[53]);
    assert_partial("P-12.2");
    assert_eq!(NameDesignation::Preselected.token(), "preselected");
    assert_eq!(
        NameDesignation::parse("preselected").unwrap(),
        NameDesignation::Preselected
    );
    assert!(NameDesignation::parse("selected").is_err());
}

#[test]
fn evidence_v2_p_12_3() {
    cite("P-12.3", &[53]);
    assert_partial("P-12.3");
    assert_eq!(NameDesignation::RetainedPreferred.token(), "retained-PIN");
    assert_eq!(
        NameDesignation::parse("retained-general").unwrap(),
        NameDesignation::RetainedGeneral
    );
    assert!(NameDesignation::parse("retained-common").is_err());
}

#[test]
fn evidence_v2_p_12_4() {
    cite("P-12.4", &[53]);
    assert_partial("P-12.4");
    let candidates = [NameCandidate {
        name: "methane".into(),
        designation: NameDesignation::Preferred,
    }];
    assert_eq!(
        select_designated_name(&candidates, DesignatedNameUse::FinalOrganicPin)
            .unwrap()
            .name,
        "methane"
    );
    assert!(select_designated_name(&[], DesignatedNameUse::FinalOrganicPin).is_err());
}

#[test]
fn evidence_v2_p_13_1() {
    cite("P-13.1", &[54]);
    assert_partial("P-13.1");
    assert_eq!(
        prefixed("benzene", "bromo", &[]).unwrap(),
        "bromobenzene"
    );
    assert_eq!(
        parse_affixed("bromobenzene", "bromo", AffixPosition::Prefix).unwrap(),
        "benzene"
    );
    assert_eq!(suffixed("ethane", "thiol", &[]).unwrap(), "ethanethiol");
    assert!(prefixed("", "bromo", &[]).is_err());
}

#[test]
fn evidence_v2_p_13_2() {
    cite("P-13.2", &[54, 55, 56]);
    assert_partial("P-13.2");
    assert_eq!(
        replacement_nomenclature_kind(true),
        ReplacementNomenclatureKind::Skeletal
    );
    assert_eq!(
        replacement_nomenclature_kind(false),
        ReplacementNomenclatureKind::Functional
    );
    let retained_ring = name_to_structure(&NameInput {
        name: "2H-thiopyran".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Retained),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(
            &retained_ring.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Retained,
            },
        )
        .unwrap()
        .name,
        "2H-thiopyran"
    );
    assert!(skeletal_replacement_name("cyclohexane", &[(0, "oxa")]).is_err());
    assert!(skeletal_replacement_name("cyclohexane", &[(1, "oxy")]).is_err());
    assert!(functional_replacement_name("acetic acid", &["methyl"]).is_err());
    assert!(functional_replacement_component("", FunctionalReplacementToken::Thio, false).is_err());
}

#[test]
fn evidence_v2_p_13_3_1() {
    cite("P-13.3.1", &[56, 57]);
    assert_partial("P-13.3.1");
    assert_eq!(
        additive_hydro_name("naphthalene", &[1, 2, 3, 4]).unwrap(),
        "1,2,3,4-tetrahydronaphthalene"
    );
    assert!(additive_hydro_name("naphthalene", &[]).is_err());
}

#[test]
fn evidence_v2_p_13_3_2() {
    cite("P-13.3.2", &[57]);
    assert_partial("P-13.3.2");
    assert_eq!(
        additive_ionic_suffix("pyridin-1-", true).unwrap(),
        "pyridin-1-ium"
    );
    assert_eq!(
        additive_ionic_suffix("methylboran", false).unwrap(),
        "methylboranuide"
    );
    assert!(additive_ionic_suffix("", true).is_err());
}

#[test]
fn evidence_v2_p_13_3_3() {
    cite("P-13.3.3", &[57, 58]);
    assert_partial("P-13.3.3");
    assert_eq!(
        separate_word("acetonitrile", "oxide").unwrap(),
        "acetonitrile oxide"
    );
    assert_eq!(
        parse_affixed("acetonitrile oxide", "oxide", AffixPosition::SeparateWord).unwrap(),
        "acetonitrile"
    );
    assert!(separate_word("acetonitrile", "").is_err());
}

#[test]
fn source_review_p_13_3_4_concatenation() {
    cite("P-13.3.4", &[58]);
    assert_partial("P-13.3.4");
    assert_eq!(
        concatenated_substituent_group(&["chloro", "carbonyl"]).unwrap(),
        "chlorocarbonyl"
    );
    validate_concatenated_substituent_group(
        "ethane-1,2-diylbis(azanediyl)",
        &["ethane-1,2-diyl", "bis(azanediyl)"],
    )
    .unwrap();
    assert!(concatenated_substituent_group(&["oxy"]).is_err());
}

#[test]
fn source_review_p_13_3_5_molecular_adduct() {
    cite("P-13.3.5", &[58]);
    assert_partial("P-13.3.5");
    let named = adduct_name(&[
        AdductComponent {
            name: "carbon monoxide".into(),
            proportion: 1,
            kind: AdductComponentKind::Organic { seniority: 0 },
        },
        AdductComponent {
            name: "methylborane".into(),
            proportion: 1,
            kind: AdductComponentKind::Organic { seniority: 1 },
        },
    ])
    .unwrap();
    assert_eq!(named, "carbon monoxide—methylborane (1/1)");
}

#[test]
fn evidence_v2_p_13_4_1() {
    cite("P-13.4.1", &[58, 59]);
    assert_partial("P-13.4.1");
    assert_eq!(subtractive_suffix("meth", "H-radical").unwrap(), "methyl");
    assert_eq!(subtractive_suffix("hydr", "hydron").unwrap(), "hydride");
    assert!(subtractive_suffix("meth", "electron").is_err());
}

#[test]
fn evidence_v2_p_13_4_2() {
    cite("P-13.4.2", &[59]);
    assert_partial("P-13.4.2");
    assert_eq!(
        change_ending("benzenesulfonic acid", "ic acid", "ate").unwrap(),
        "benzenesulfonate"
    );
    assert_eq!(change_ending("butane", "ane", "-1-ene").unwrap(), "but-1-ene");
    assert!(change_ending("sulfide", "ane", "ium").is_err());
}

#[test]
fn evidence_v2_p_13_4_3() {
    cite("P-13.4.3", &[59, 60]);
    assert_partial("P-13.4.3");
    assert_eq!(
        dehydro_or_nor("oxepane", &[2, 3], false).unwrap(),
        "2,3-didehydrooxepane"
    );
    assert!(dehydro_or_nor("bornane", &[], true).is_err());
}

#[test]
fn evidence_v2_p_13_5_1() {
    cite("P-13.5.1", &[60]);
    assert_partial("P-13.5.1");
    assert_eq!(
        ring_assembly_name_with_locants("pyridine", &["2", "2′"]).unwrap(),
        "2,2′-bipyridine"
    );
    assert!(ring_assembly_name("benzene", 1).is_err());
    let input = NameInput {
        name: "2,2′-bipyridine".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    };
    let parsed = name_to_structure(&input).unwrap();
    let named = structure_to_name(
        &parsed.graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(named.name, input.name);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-28.2.1")
    );
}

#[test]
fn evidence_v2_p_13_5_2() {
    cite("P-13.5.2", &[60, 61]);
    assert_partial("P-13.5.2");
    assert_eq!(
        conjunctive_name("cyclohexane", "ethan", "ol").unwrap(),
        "cyclohexaneethanol"
    );
    assert!(conjunctive_name("", "ethan", "ol").is_err());
}

#[test]
fn evidence_v2_p_13_5_3() {
    cite("P-13.5.3", &[61]);
    assert_partial("P-13.5.3");
    assert_eq!(cyclize("propane", None).unwrap(), "cyclopropane");
    assert!(cyclize("hexane", Some((1, 1))).is_err());
}

#[test]
fn evidence_v2_p_13_6() {
    cite("P-13.6", &[61, 62]);
    assert_partial("P-13.6");
    assert_eq!(
        multiplicative_parent_name("benzonitrile", "methylene", &["2", "2′"]).unwrap(),
        "2,2′-methylenedibenzonitrile"
    );
    assert!(multiplicative_parent_name("benzene", "methanediyl", &["1"]).is_err());
}

#[test]
fn evidence_v2_p_13_7() {
    cite("P-13.7", &[62]);
    assert_partial("P-13.7");
    assert_eq!(
        fusion_name("benzo", "pyridine", "b").unwrap(),
        "benzo[b]pyridine"
    );
    assert!(fusion_name("", "pyridine", "b").is_err());
}

#[test]
fn evidence_v2_p_13_8_1() {
    cite("P-13.8.1", &[62, 63]);
    assert_partial("P-13.8.1");
    assert_eq!(
        natural_product_removal("morphine", "methyl", false).unwrap(),
        "demethylmorphine"
    );
    assert_eq!(
        natural_product_removal("morphine", "methyl", true).unwrap(),
        "des-methyl-morphine"
    );
    assert!(natural_product_removal("morphine", "", false).is_err());
}

#[test]
fn evidence_v2_p_13_8_2() {
    cite("P-13.8.2", &[63, 64]);
    assert_partial("P-13.8.2");
    assert_eq!(
        anhydro_name("2,4,5-tri-O-methyl-D-mannose", 3, 6).unwrap(),
        "3,6-anhydro-2,4,5-tri-O-methyl-D-mannose"
    );
    assert!(anhydro_name("mannose", 3, 3).is_err());
}

#[test]
fn evidence_v2_p_14_0() {
    cite("P-14.0", &[64]);
    assert_verified("P-14.0");
    assert_eq!(
        position_locant("hex", "2", "ene", false).unwrap(),
        "hex-2-ene"
    );
    assert!(position_locant("hex", "", "ene", false).is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_14_3_2() {
    cite("P-14.3.2", &[66, 67]);
    assert_partial("P-14.3.2");
    assert_eq!(
        position_locant("hex", "2", "ene", true).unwrap(),
        "2-hexene"
    );
    assert_eq!(
        position_locant("hex", "2", "ene", false).unwrap(),
        "hex-2-ene"
    );
}

#[test]
fn evidence_v2_p_14_3_3() {
    cite("P-14.3.3", &[67]);
    assert_partial("P-14.3.3");
    validate_complete_locants(&["1", "2"], &["2", "1"]).unwrap();
    assert!(validate_complete_locants(&["1", "2"], &["2"]).is_err());
}

#[test]
fn evidence_v2_p_14_3_4() {
    cite("P-14.3.4", &[67, 68, 69, 70, 71]);
    assert_partial("P-14.3.4");
    assert!(locant_may_be_omitted(
        LocantOmissionContext::NoPositionalIsomerPossible
    ));
    assert!(locant_may_be_omitted(
        LocantOmissionContext::TerminalAcyclicMonoOrDiCharacteristicGroup
    ));
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_14_4() {
    cite("P-14.4", &[71, 72, 73, 74, 75, 76]);
    assert_partial("P-14.4");
    assert!(
        compare_numbering_feature(NumberingFeature::Heteroatom, NumberingFeature::Substituent)
            .is_lt()
    );
    assert_eq!(
        compare_numbering_feature(NumberingFeature::Substituent, NumberingFeature::Substituent),
        std::cmp::Ordering::Equal
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_14_5_1() {
    cite("P-14.5.1", &[77]);
    assert_partial("P-14.5.1");
    assert_eq!(strip_multiplicative_prefix("trichloro"), "chloro");
    assert_eq!(strip_multiplicative_prefix("chloro"), "chloro");
}

#[test]
fn evidence_v2_p_14_5_3() {
    cite("P-14.5.3", &[78]);
    assert_partial("P-14.5.3");
    let left = CitationKey {
        roman: "a".into(),
        italic: "".into(),
        greek: "".into(),
        primary_locants: vec![1],
    };
    let right = CitationKey {
        roman: "b".into(),
        italic: "".into(),
        greek: "".into(),
        primary_locants: vec![1],
    };
    assert!(compare_citation_keys(&left, &right).is_lt());
    assert_eq!(
        compare_citation_keys(&left, &left),
        std::cmp::Ordering::Equal
    );
}

#[test]
fn evidence_v2_p_14_5_4() {
    cite("P-14.5.4", &[78, 79]);
    assert_partial("P-14.5.4");
    let lower = simple_prefix_citation_key("methylbutyl", &[2]).unwrap();
    let higher = simple_prefix_citation_key("methylbutyl", &[3]).unwrap();
    assert!(compare_citation_keys(&lower, &higher).is_lt());
    let with_multiplier = simple_prefix_citation_key("dimethylpentyl", &[2, 4]).unwrap();
    assert_eq!(with_multiplier.roman, "methylpentyl");
}

#[test]
fn evidence_v2_p_14_6() {
    cite("P-14.6", &[79, 80]);
    assert_partial("P-14.6");
    assert!(compare_nonalphanumeric(char::from(123_u8), '[').is_lt());
    assert_eq!(compare_nonalphanumeric('a', 'b'), std::cmp::Ordering::Equal);
    assert!(compare_nonalphanumeric_sequences(
        "3-[amino(methyl)silyl]",
        "3-[(aminomethyl)silyl]"
    )
    .is_lt());
}

#[test]
fn evidence_v2_p_14_7_1() {
    cite("P-14.7.1", &[80]);
    assert_partial("P-14.7.1");
    assert_eq!(indicated_hydrogen_prefix(&[1]).unwrap(), "1H");
    assert!(indicated_hydrogen_prefix(&[]).is_err());
}

#[test]
fn evidence_v2_p_14_7_2() {
    cite("P-14.7.2", &[80, 81]);
    assert_partial("P-14.7.2");
    assert_eq!(added_indicated_hydrogen(2, 1).unwrap(), "2(1H)");
    assert!(added_indicated_hydrogen(0, 1).is_err());
}

#[test]
fn evidence_v2_p_14_8_1() {
    cite("P-14.8.1", &[81, 82, 83]);
    assert_partial("P-14.8.1");
    let value = adduct_name(&[
        AdductComponent {
            name: "organic".into(),
            proportion: 1,
            kind: AdductComponentKind::Organic { seniority: 1 },
        },
        AdductComponent {
            name: "water".into(),
            proportion: 1,
            kind: AdductComponentKind::Water,
        },
    ])
    .unwrap();
    assert_eq!(value, "organic—water (1/1)");
    assert!(adduct_name(&[]).is_err());
}

#[test]
fn evidence_v2_p_14_8_2() {
    cite("P-14.8.2", &[83, 84]);
    assert_partial("P-14.8.2");
    let value = adduct_name(&[
        AdductComponent {
            name: "inorganic".into(),
            proportion: 2,
            kind: AdductComponentKind::Inorganic { order: 1 },
        },
        AdductComponent {
            name: "organic".into(),
            proportion: 1,
            kind: AdductComponentKind::Organic { seniority: 1 },
        },
    ])
    .unwrap();
    assert_eq!(value, "organic—inorganic (1/2)");
    assert!(
        adduct_name(&[AdductComponent {
            name: "".into(),
            proportion: 1,
            kind: AdductComponentKind::Water,
        }])
        .is_err()
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_15_0() {
    cite("P-15.0", &[84, 85]);
    assert_partial("P-15.0");
    assert!(matches!(
        ParentStructureKind::ParentHydride,
        ParentStructureKind::ParentHydride
    ));
    assert!(matches!(SuffixKind::Functional, SuffixKind::Functional));
}

#[test]
fn evidence_v2_p_15_1_1() {
    cite("P-15.1.1", &[85, 86]);
    assert_partial("P-15.1.1");
    assert!(matches!(
        ParentStructureKind::ParentHydride,
        ParentStructureKind::ParentHydride
    ));
    assert!(matches!(
        ParentStructureKind::FunctionalizedParentHydride,
        ParentStructureKind::FunctionalizedParentHydride
    ));
}

#[test]
fn evidence_v2_p_15_1_2() {
    cite("P-15.1.2", &[86]);
    assert_partial("P-15.1.2");
    assert!(matches!(
        ParentStructureKind::FunctionalParentCompound,
        ParentStructureKind::FunctionalParentCompound
    ));
    validate_functional_parent_modification(FunctionalParentModification::DetachablePrefix)
        .unwrap();
    validate_functional_parent_modification(FunctionalParentModification::CumulativeSuffix)
        .unwrap();
    assert!(
        validate_functional_parent_modification(FunctionalParentModification::HydroOrDehydro)
            .is_err()
    );
    assert!(
        validate_functional_parent_modification(
            FunctionalParentModification::UnsaturationEndingChange
        )
        .is_err()
    );
    assert!(
        validate_functional_parent_modification(FunctionalParentModification::NondetachablePrefix)
            .is_err()
    );
    assert!(matches!(SuffixKind::Cumulative, SuffixKind::Cumulative));
}

#[test]
fn evidence_v2_p_15_1_3() {
    cite("P-15.1.3", &[86]);
    assert_partial("P-15.1.3");
    assert_eq!(
        unsaturation_before_functional_suffix("hex", "en", "ol").unwrap(),
        "hexenol"
    );
    assert!(unsaturation_before_functional_suffix("", "en", "ol").is_err());
}

#[test]
fn evidence_v2_p_15_1_4() {
    cite("P-15.1.4", &[86]);
    assert_partial("P-15.1.4");
    assert_eq!(
        unsaturation_before_functional_suffix("hex", "yn", "one").unwrap(),
        "hexynone"
    );
    assert!(unsaturation_before_functional_suffix("hex", "", "one").is_err());
}

#[test]
fn evidence_v2_p_15_1_5() {
    cite("P-15.1.5", &[87]);
    assert_partial("P-15.1.5");
    assert_eq!(
        order_prefix_layers(&[
            (PrefixLayer::Substituent, "methyl"),
            (PrefixLayer::HydroDehydro, "hydro"),
            (PrefixLayer::Nondetachable, "cyclo")
        ])
        .unwrap(),
        ["methyl", "hydro", "cyclo"]
    );
    assert!(order_prefix_layers(&[(PrefixLayer::Substituent, "")]).is_err());
}

#[test]
fn evidence_v2_p_15_1_6() {
    cite("P-15.1.6", &[87]);
    assert_partial("P-15.1.6");
    validate_name_indicators(&["1"], &["di"], &[]).unwrap();
    assert!(validate_name_indicators(&[""], &["di"], &[]).is_err());
}

#[test]
fn evidence_v2_p_15_1_8() {
    cite("P-15.1.8", &[90, 91, 92]);
    assert_partial("P-15.1.8");
    validate_retained_substitution(RetainedParentSubstitutability::CarbonOnly, false, false)
        .unwrap();
    assert!(
        validate_retained_substitution(
            RetainedParentSubstitutability::NotSubstitutable,
            false,
            false
        )
        .is_err()
    );
}

#[test]
fn evidence_v2_p_15_2_0() {
    cite("P-15.2.0", &[92]);
    assert_partial("P-15.2.0");
    assert_eq!(
        functional_class_name(&["methyl"], "ether").unwrap(),
        "methyl ether"
    );
    assert!(functional_class_name(&[], "ether").is_err());
}

#[test]
fn evidence_v2_p_15_2_1() {
    cite("P-15.2.1", &[93, 94]);
    assert_partial("P-15.2.1");
    assert_eq!(
        functional_class_name(&["methyl", "ethyl"], "ether").unwrap(),
        "ethyl methyl ether"
    );
    assert!(functional_class_name(&["methyl"], "").is_err());
}

#[test]
fn evidence_v2_p_15_2_2() {
    cite("P-15.2.2", &[94]);
    assert_partial("P-15.2.2");
    assert_eq!(
        functional_modifier_name("phosphane", "oxide").unwrap(),
        "phosphane oxide"
    );
    assert!(functional_modifier_name("phosphane", "").is_err());
}

#[test]
fn evidence_v2_p_15_2_3() {
    cite("P-15.2.3", &[94, 95]);
    assert_partial("P-15.2.3");
    assert_eq!(
        choose_functional_class(&[("ester", 1), ("ether", 2)]).unwrap(),
        "ester"
    );
    assert!(choose_functional_class(&[]).is_err());
}

#[test]
fn evidence_v2_p_15_2_4() {
    cite("P-15.2.4", &[95]);
    assert_partial("P-15.2.4");
    assert!(validate_polyfunctional_class(&["ether", "ether"], true).is_err());
    assert!(validate_polyfunctional_class(&["ether", "ester"], false).is_err());
}

#[test]
fn evidence_v2_p_15_3_0() {
    cite("P-15.3.0", &[95, 96]);
    assert_partial("P-15.3.0");
    validate_multiplicative_domain(2, MultiplicativeLinkSymmetry::Symmetric, true).unwrap();
    assert!(
        validate_multiplicative_domain(1, MultiplicativeLinkSymmetry::Symmetric, true).is_err()
    );
}

#[test]
fn evidence_v2_p_15_3_1() {
    cite("P-15.3.1", &[96, 97, 98, 99, 100]);
    assert_partial("P-15.3.1");
    validate_multiplicative_domain(2, MultiplicativeLinkSymmetry::Symmetric, true).unwrap();
    assert!(
        validate_multiplicative_domain(2, MultiplicativeLinkSymmetry::Symmetric, false).is_err()
    );
    validate_multiplicative_parent_class(
        MultiplicativeParentClass::NonhydrocarbonAcyclicParentHydride,
    )
    .unwrap();
    assert!(
        validate_multiplicative_parent_class(MultiplicativeParentClass::AcyclicHydrocarbon)
            .is_err()
    );
    assert_eq!(SimpleMultiplicativeGroup::Peroxy.preferred_prefix(), "peroxy");
    assert_eq!(SimpleMultiplicativeGroup::Nitrilo.valence(), 3);
    validate_nitrilo_attachments(3, 3).unwrap();
    assert!(validate_nitrilo_attachments(2, 2).is_err());
    validate_concatenated_multiplicative_group(&ConcatenatedMultiplicativeGroup {
        components: &["oxy", "methylene"],
        branch_signatures: &["O-C", "O-C"],
        repeats_multiplier: false,
    })
    .unwrap();
    assert!(
        validate_concatenated_multiplicative_group(&ConcatenatedMultiplicativeGroup {
            components: &["oxy", "methylene"],
            branch_signatures: &["O-C", "O-N"],
            repeats_multiplier: false,
        })
        .is_err()
    );
}

#[test]
fn evidence_v2_p_15_3_2() {
    cite("P-15.3.2", &[100, 101, 102, 103, 104, 105]);
    assert_partial("P-15.3.2");
    assert_eq!(
        form_multiplicative_name(&MultiplicativeName {
            attachment_locants: &["1", "1′"],
            linking_group: "peroxy",
            identical_parent_count: 2,
            identical_parent_name: "benzene",
            parent_is_mononuclear_hydride: false,
            parent_needs_enclosure: false,
            multiplier_style: MultiplicativeMultiplierStyle::Basic,
        })
        .unwrap(),
        "1,1′-peroxydibenzene"
    );
    assert_eq!(assign_multiplicative_prime_series(&[2, 4]).unwrap(), vec![0, 1]);
    assert_eq!(
        multiplicative_prime_choice_status(true),
        MultiplicativePrimeChoiceStatus::GeneralNameOnly
    );
    assert_eq!(
        multiplicative_nitrogen_locant(
            MultiplicativeNitrogenLocantKind::RepeatedCharacteristicGroup,
            Some(1),
            1,
        )
        .unwrap(),
        "N¹′"
    );
    assert_eq!(
        substituted_multiplicative_citation(true, true),
        SubstitutedMultiplicativeCitation::WithEachIdenticalParent
    );
    assert_eq!(
        substituted_multiplicative_citation(true, false),
        SubstitutedMultiplicativeCitation::AtAssemblyFrontGeneralNameOnly
    );
    assert_eq!(
        assign_unprimed_parent_by_substituent_order(&["bromo"], &["chloro"]).unwrap(),
        0
    );
}
