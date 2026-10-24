//! Strict evidence-v2 completion for the remaining first-chapter leaves.

use chemsema_nomenclature::english::fundamentals::Element;
use chemsema_nomenclature::english::general::*;
use chemsema_nomenclature::english::orthography::{
    Enclosure, EnclosureContext, enclose, enclosure_for, parse_enclosed,
};
use chemsema_nomenclature::rules::{ENGLISH_HYDROCARBON_RULES, RuleDirection, RuleStatus};

fn assert_partial(section: &str) {
    assert!(ENGLISH_HYDROCARBON_RULES.iter().any(|rule| {
        rule.source_section == section
            && rule.direction == RuleDirection::Both
            && rule.status == RuleStatus::PartiallyImplemented
    }));
}

#[test]
fn evidence_v2_p_14_5_2() {
    // Blue Book 2013 V3 PDF page 78, P-14.5.2.
    assert_partial("P-14.5.2");
    assert_eq!(
        complete_substituent_prefix_key("(1,2-difluorobutyl)").unwrap(),
        "difluorobutyl"
    );
    assert!(
        compare_complete_substituent_prefix_names("(1,2-difluorobutyl)", "ethyl")
            .unwrap()
            .is_lt()
    );
    assert!(
        compare_complete_substituent_prefix_names("(2,4-dimethylpentyl)", "ethyl")
            .unwrap()
            .is_lt()
    );
    assert!(complete_substituent_prefix_key("1,2-").is_err());
}

#[test]
fn evidence_v2_p_15_1_7() {
    // Blue Book 2013 V3 PDF pages 87-90, P-15.1.7.
    assert_partial("P-15.1.7");
    let name = construct_substitutive_name(
        "tridecane",
        &[
            SubstitutivePrefix {
                locants: vec!["5".into()],
                citation_locants: vec![],
                prefix: "ethyl".into(),
            },
            SubstitutivePrefix {
                locants: vec!["7".into()],
                citation_locants: vec!["1".into(), "2".into()],
                prefix: "(1,2-difluorobutyl)".into(),
            },
        ],
    )
    .unwrap();
    assert_eq!(name, "7-(1,2-difluorobutyl)-5-ethyltridecane");
    assert_eq!(
        construct_substitutive_name("pentane", &[]).unwrap(),
        "pentane"
    );
    let simple_prefix_order = construct_substitutive_name(
        "naphthalene",
        &[
            SubstitutivePrefix {
                locants: vec!["1,4".into()],
                citation_locants: vec!["1".into(), "4".into()],
                prefix: "dimethyl".into(),
            },
            SubstitutivePrefix {
                locants: vec!["2,5,8".into()],
                citation_locants: vec!["2".into(), "5".into(), "8".into()],
                prefix: "trichloro".into(),
            },
        ],
    )
    .unwrap();
    assert_eq!(
        simple_prefix_order,
        "2,5,8-trichloro-1,4-dimethylnaphthalene"
    );
    let identical_roman_letters = construct_substitutive_name(
        "aniline",
        &[
            SubstitutivePrefix {
                locants: vec!["N".into()],
                citation_locants: vec!["3".into()],
                prefix: "(3-methylbutyl)".into(),
            },
            SubstitutivePrefix {
                locants: vec!["4".into()],
                citation_locants: vec!["2".into()],
                prefix: "(2-methylbutyl)".into(),
            },
        ],
    )
    .unwrap();
    assert_eq!(
        identical_roman_letters,
        "4-(2-methylbutyl)-N-(3-methylbutyl)aniline"
    );
    assert!(construct_substitutive_name("", &[]).is_err());
    assert!(
        construct_substitutive_name(
            "pentane",
            &[SubstitutivePrefix {
                locants: vec!["".into()],
                citation_locants: vec![],
                prefix: "methyl".into(),
            }],
        )
        .is_err()
    );
}

#[test]
fn evidence_v2_p_15_3_3() {
    // Blue Book 2013 V3 PDF page 105 begins P-15.3.3; current-pass review continues on 106.
    assert_partial("P-15.3.3");
    validate_unsymmetrical_central_multiplicative_group(2, 4, true).unwrap();
    assert!(validate_unsymmetrical_central_multiplicative_group(2, 2, false).is_err());
    assert_eq!(
        choose_multiplicative_name_by_identical_parent_count(&[
            ("dibenzene candidate", 2),
            ("tribenzoic acid candidate", 3),
        ])
        .unwrap(),
        "tribenzoic acid candidate"
    );
    assert_eq!(
        choose_multiplicative_parent_by_class_seniority(&[
            ("benzene component", 30),
            ("diazene component", 20),
            ("ketone parent", 10),
        ])
        .unwrap(),
        "ketone parent"
    );
    assert_eq!(
        choose_multiplicative_name_by_identical_parent_count(&[("left", 2), ("right", 2)]).unwrap(),
        "left"
    );
}

#[test]
fn evidence_v2_p_15_3_4() {
    // Blue Book 2013 V3 PDF pages 106-107, P-15.3.4.
    assert_partial("P-15.3.4");
    validate_multiplicative_nomenclature_limit(None).unwrap();
    assert!(
        validate_multiplicative_nomenclature_limit(Some(
            MultiplicativeNomenclatureLimitation::UnitsNotIdentical
        ))
        .is_err()
    );
    assert!(
        validate_multiplicative_nomenclature_limit(Some(
            MultiplicativeNomenclatureLimitation::AlkaneUnitsNotAllowedAsIdenticalUnits
        ))
        .is_err()
    );
    for group in [
        UnsymmetricalMultiplicativeGroup::TwoDifferentComponents,
        UnsymmetricalMultiplicativeGroup::DifferentTerminalFreeValencies,
        UnsymmetricalMultiplicativeGroup::UnsymmetricallySubstitutedUnit,
    ] {
        assert!(
            validate_unsymmetrical_multiplicative_group(2, group, &["left", "right"]).is_err()
        );
    }
}

#[test]
fn evidence_v2_p_15_4_0() {
    // Blue Book 2013 V3 PDF page 108, P-15.4.0.
    assert_partial("P-15.4.0");
    assert_eq!(
        replacement_nomenclature_kind(true),
        ReplacementNomenclatureKind::Skeletal
    );
    assert_eq!(
        replacement_nomenclature_kind(false),
        ReplacementNomenclatureKind::Functional
    );
}

#[test]
fn evidence_v2_p_15_4_1() {
    // Blue Book 2013 V3 PDF pages 108-109, P-15.4.1.
    assert_partial("P-15.4.1");
    assert_eq!(skeletal_replacement_prefix(Element::O), "oxa");
    assert_eq!(skeletal_replacement_prefix(Element::P), "phospha");
    assert!(compare_skeletal_replacement_seniority(Element::O, Element::Si).is_lt());
    assert_eq!(standard_skeletal_bonding_number(Element::P), 3);
    assert_eq!(render_skeletal_replacement_site(6, Element::P, 5).unwrap(), "6λ5-phospha");
}

#[test]
fn evidence_v2_p_15_4_2() {
    // Blue Book 2013 V3 PDF page 109, P-15.4.2.
    assert_partial("P-15.4.2");
    assert_eq!(
        skeletal_replacement_name("pentane", &[(2, "oxa"), (4, "thia")]).unwrap(),
        "2-oxa-4-thiapentane"
    );
    assert!(skeletal_replacement_name("pentane", &[(2, "oxy")]).is_err());
    assert!(skeletal_replacement_name("pentane", &[]).is_err());
}

#[test]
fn evidence_v2_p_15_4_3() {
    // Blue Book 2013 V3 PDF pages 109-110; current-pass review continues on 111.
    assert_partial("P-15.4.3");
    validate_acyclic_skeletal_replacement_parent(&[2, 4, 6, 8], true).unwrap();
    assert!(validate_acyclic_skeletal_replacement_parent(&[], true).is_err());
    assert!(validate_acyclic_skeletal_replacement_parent(&[2, 0], true).is_err());
    assert!(validate_acyclic_skeletal_replacement_parent(&[2, 4], false).is_err());
    let chain = [
        HeteroChainAtom { element: Element::C, bonding_number: 4 },
        HeteroChainAtom { element: Element::Si, bonding_number: 4 },
        HeteroChainAtom { element: Element::C, bonding_number: 4 },
        HeteroChainAtom { element: Element::Si, bonding_number: 4 },
        HeteroChainAtom { element: Element::C, bonding_number: 4 },
        HeteroChainAtom { element: Element::Si, bonding_number: 4 },
        HeteroChainAtom { element: Element::C, bonding_number: 4 },
        HeteroChainAtom { element: Element::S, bonding_number: 2 },
        HeteroChainAtom { element: Element::C, bonding_number: 4 },
        HeteroChainAtom { element: Element::C, bonding_number: 4 },
    ];
    assert_eq!(
        choose_heteroacyclic_numbering(&chain).unwrap(),
        HeteroChainNumberingDirection::Forward
    );
    assert_eq!(
        heteroacyclic_locant(10, 10, HeteroChainNumberingDirection::Forward).unwrap(),
        10
    );
}

#[test]
fn evidence_v2_p_15_5_1() {
    // Blue Book 2013 V3 PDF page 111, P-15.5.1.
    assert_partial("P-15.5.1");
    validate_functional_replacement_scope(
        FunctionalReplacementTarget::Suffix,
        FunctionalReplacementToken::Thio,
    )
    .unwrap();
    assert_eq!(
        replacement_nomenclature_kind(false),
        ReplacementNomenclatureKind::Functional
    );
}

#[test]
fn evidence_v2_p_15_5_2() {
    // Blue Book 2013 V3 PDF page 111 begins P-15.5.2; Table 1.6 continues on 112.
    assert_partial("P-15.5.2");
    assert_eq!(
        functional_replacement_component("acetic acid", FunctionalReplacementToken::Thio, false)
            .unwrap(),
        "thioacetic acid"
    );
    assert_eq!(
        functional_replacement_component("acid", FunctionalReplacementToken::Imido, true).unwrap(),
        "acidimido"
    );
    assert!(functional_replacement_component("", FunctionalReplacementToken::Thio, false).is_err());
}

#[test]
fn evidence_v2_p_15_5_3() {
    // Blue Book 2013 V3 PDF pages 111-113, P-15.5.3.
    assert_partial("P-15.5.3");
    validate_functional_replacement_scope(
        FunctionalReplacementTarget::Prefix,
        FunctionalReplacementToken::Thio,
    )
    .unwrap();
    assert!(
        validate_functional_replacement_scope(
            FunctionalReplacementTarget::Prefix,
            FunctionalReplacementToken::Chloro,
        )
        .is_err()
    );
    assert_eq!(
        functional_replacement_name("acetic acid", &["thio"]).unwrap(),
        "thioacetic acid"
    );
    assert!(functional_replacement_name("acetic acid", &["methyl"]).is_err());
}

#[test]
fn evidence_v2_p_15_6_0() {
    // Blue Book 2013 V3 PDF page 113, P-15.6.0.
    assert_partial("P-15.6.0");
    assert_eq!(conjunctive_name_status(), ConjunctiveNameStatus::GeneralNameOnly);
}

#[test]
fn evidence_v2_p_15_6_1() {
    // Blue Book 2013 V3 PDF page 114 begins P-15.6.1; current pass continues.
    assert_partial("P-15.6.1");
    validate_conjunctive_nomenclature("benzene", "acetic acid", None).unwrap();
    assert_eq!(
        conjunctive_name("benzene", "acetic", "acid").unwrap(),
        "benzeneaceticacid"
    );
    assert!(validate_conjunctive_nomenclature("", "acetic acid", None).is_err());
}

#[test]
fn evidence_v2_p_15_6_2() {
    // Blue Book 2013 V3 PDF pages 116-117, P-15.6.2.
    assert_partial("P-15.6.2");
    validate_conjunctive_nomenclature("benzene", "propanol", None).unwrap();
    assert!(
        validate_conjunctive_nomenclature(
            "benzene",
            "ethenol",
            Some(ConjunctiveNameLimitation::SideChainContainsDoubleBondOrHeteroatom)
        )
        .is_err()
    );
    assert!(
        validate_conjunctive_nomenclature(
            "benzene",
            "ethyl",
            Some(ConjunctiveNameLimitation::HigherPriorityPrincipalGroupOnRing)
        )
        .is_err()
    );
}

#[test]
fn evidence_v2_p_15_6_3() {
    // Blue Book 2013 V3 PDF page 117, P-15.6.3.
    assert_partial("P-15.6.3");
    let value = conjunctive_name("benzene", "propano", "ic acid").unwrap();
    assert_eq!(
        analyze_conjunctive_name(&value, "benzene", "propano", "ic acid").unwrap(),
        ("benzene", "propano", "ic acid")
    );
    assert!(
        analyze_conjunctive_name("phenylpropanoic acid", "benzene", "propano", "ic acid").is_err()
    );
}

#[test]
fn evidence_v2_p_16_5_1() {
    // Blue Book 2013 V3 PDF pages 125-129, P-16.5.1.
    assert_partial("P-16.5.1");
    assert_eq!(
        enclosure_for(EnclosureContext::CompoundOrComplexPrefix),
        Enclosure::Round
    );
    let value = enclose("chloromethyl", Enclosure::Round).unwrap();
    assert_eq!(value, "(chloromethyl)");
    assert_eq!(
        parse_enclosed(&value, Enclosure::Round).unwrap(),
        "chloromethyl"
    );
    assert!(parse_enclosed("[chloromethyl]", Enclosure::Round).is_err());
}
