use chemsema_nomenclature::english::orthography::{
    Enclosure, EnclosureContext, MultiplicativeStyle, MultipliedComponent, NestingMarkRole,
    SpaceContext, StyledToken, TextStyle, adduct_name, benzene_relative_descriptor,
    comma_separated, enclose, enclosure_for, full_stop_separated, fusion_descriptor,
    fusion_letter_sequence, fusion_site_letter, italic_roman_hyphen, iupac_element_names,
    locanted_fragment, mono_prefix, multiplicative_style, multiply_component, nested_enclose,
    nested_enclose_with_roles, normalize_element_spelling, parse_adduct_name,
    parse_benzene_relative_descriptor, parse_comma_separated, parse_enclosed,
    parse_full_stop_separated, parse_fusion_descriptor, parse_fusion_letter_sequence,
    parse_fusion_site_letter, parse_italic_roman_hyphen, parse_iupac_element_name,
    parse_locanted_fragment, parse_mono_prefix, parse_multiplied_component, parse_name_initial,
    parse_nested_enclose, parse_nested_enclose_with_roles, parse_related_locant_sets,
    parse_ring_assembly_prefix, parse_spaced_components, parse_stereodescriptor,
    related_locant_sets, render_name_initial, render_ring_assembly_prefix, requires_parentheses,
    spaced_components, stereodescriptor, validate_balanced_enclosures, validate_numerical_term,
};
use chemsema_nomenclature::rules::{ENGLISH_HYDROCARBON_RULES, RuleDirection, RuleStatus};
use chemsema_nomenclature::smiles::parse_smiles;
use chemsema_nomenclature::{
    NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure, structure_to_name,
};

fn assert_verified(section: &str) {
    assert!(ENGLISH_HYDROCARBON_RULES.iter().any(|rule| {
        rule.source_section == section
            && rule.direction == RuleDirection::Both
            && rule.status == RuleStatus::Verified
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
fn evidence_v2_p_16_0() {
    // Blue Book 2013 V3 PDF page 118, P-16.0.
    assert_verified("P-16.0");
    assert_eq!(render_name_initial("ethane", false).unwrap(), "ethane");
    assert_eq!(render_name_initial("ethane", true).unwrap(), "Ethane");
    assert_eq!(parse_name_initial("Ethane", true).unwrap(), "ethane");
    assert_eq!(parse_name_initial("ethane", false).unwrap(), "ethane");
    assert!(parse_name_initial("Ethane", false).is_err());
    assert!(render_name_initial("", false).is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_16_1() {
    // Blue Book 2013 V3 PDF page 118, P-16.1.
    assert_verified("P-16.1");
    let names = iupac_element_names().collect::<Vec<_>>();
    assert_eq!(names.len(), 118);
    for spelling in &names {
        assert_eq!(parse_iupac_element_name(spelling).unwrap(), *spelling);
    }
    for spelling in ["sulfur", "aluminium", "caesium"] {
        assert_eq!(normalize_element_spelling(spelling).unwrap(), spelling);
    }
    for rejected in ["sulphur", "aluminum", "cesium"] {
        assert!(normalize_element_spelling(rejected).is_err());
    }
    assert_eq!(names.first(), Some(&"hydrogen"));
    assert_eq!(names.last(), Some(&"oganesson"));
    assert!(parse_iupac_element_name("oxygun").is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_16_2_1() {
    // Blue Book 2013 V3 PDF page 118, P-16.2.1, including both fusion-letter cases.
    assert_verified("P-16.2.1");
    assert_eq!(comma_separated(&[1, 2, 4]).unwrap(), "1,2,4");
    assert_eq!(parse_comma_separated("1,2,4").unwrap(), ["1", "2", "4"]);
    assert_eq!(fusion_letter_sequence(&['c', 'g'], true).unwrap(), "c,g");
    assert_eq!(
        parse_fusion_letter_sequence("c,g", true).unwrap(),
        ['c', 'g']
    );
    assert_eq!(fusion_letter_sequence(&['d', 'e'], false).unwrap(), "de");
    assert_eq!(
        parse_fusion_letter_sequence("de", false).unwrap(),
        ['d', 'e']
    );
    assert!(parse_comma_separated("1,,2").is_err());
    assert!(parse_fusion_letter_sequence("d,e", false).is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_16_2_2() {
    // Blue Book 2013 V3 PDF page 118, P-16.2.2.
    assert_verified("P-16.2.2");
    for descriptor in [&[3, 2, 1][..], &[4, 5][..], &[4, 1, 0][..]] {
        let rendered = full_stop_separated(descriptor).unwrap();
        assert_eq!(parse_full_stop_separated(&rendered).unwrap(), descriptor);
    }
    assert!(full_stop_separated(&[3]).is_err());
    assert!(parse_full_stop_separated("03.2.1").is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_16_2_3() {
    // Blue Book 2013 V3 PDF pages 118-119, P-16.2.3.
    assert_verified("P-16.2.3");
    let groups = vec![
        vec!["1,2".into(), "2,3".into()],
        vec!["4".into(), "5".into()],
    ];
    let rendered = related_locant_sets(&groups).unwrap();
    assert_eq!(rendered, "1,2:2,3;4:5");
    assert_eq!(parse_related_locant_sets(&rendered).unwrap(), groups);
    assert!(parse_related_locant_sets("1::2").is_err());
    assert!(related_locant_sets(&[]).is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_16_2_4() {
    // Blue Book 2013 V3 PDF page 119, P-16.2.4, plus the 2024 N² correction.
    assert_verified("P-16.2.4");
    let locanted = locanted_fragment("N²", "trimethylethane-1,2-diamine").unwrap();
    assert_eq!(locanted, "N²-trimethylethane-1,2-diamine");
    assert_eq!(parse_locanted_fragment(&locanted).unwrap().0, "N²");
    assert_eq!(
        locanted_fragment("(chloromethyl)", "4-nitrobenzene").unwrap(),
        "(chloromethyl)-4-nitrobenzene"
    );
    assert_eq!(
        locanted_fragment("1", "(3,4-dihydroquinolin-1-yl)ethan-1-one").unwrap(),
        "1-(3,4-dihydroquinolin-1-yl)ethan-1-one"
    );
    let italic = StyledToken {
        text: "as".into(),
        style: TextStyle::Italic,
    };
    let roman = StyledToken {
        text: "indacene".into(),
        style: TextStyle::Roman,
    };
    let styled_boundary = italic_roman_hyphen(&italic, &roman).unwrap();
    assert_eq!(
        parse_italic_roman_hyphen(&styled_boundary).unwrap(),
        (italic, roman)
    );
    let fusion = fusion_descriptor("1,2", "a").unwrap();
    assert_eq!(
        parse_fusion_descriptor(&fusion).unwrap(),
        ("1,2".into(), "a".into())
    );
    let stereo = stereodescriptor("2E", "but-2-ene").unwrap();
    assert_eq!(
        parse_stereodescriptor(&stereo).unwrap(),
        ("2E".into(), "but-2-ene".into())
    );
    let adduct = adduct_name(&["carbon monoxide", "methylborane"]).unwrap();
    assert_eq!(
        parse_adduct_name(&adduct).unwrap(),
        ["carbon monoxide", "methylborane"]
    );
    assert!(parse_adduct_name("carbon monoxide-methylborane").is_err());
    assert!(parse_stereodescriptor("(2E)but-2-ene").is_err());
    let no_hyphen = multiply_component(
        2,
        "4-chlorophenyl",
        MultipliedComponent::CompoundOrComplexPrefix,
    )
    .unwrap();
    assert_eq!(no_hyphen, "bis(4-chlorophenyl)");
    assert_eq!(
        parse_multiplied_component(&no_hyphen, MultipliedComponent::CompoundOrComplexPrefix,)
            .unwrap()
            .component,
        "4-chlorophenyl"
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_16_2_5() {
    // Blue Book 2013 V3 PDF pages 119-120, P-16.2.5.
    assert_verified("P-16.2.5");
    for (context, components) in [
        (SpaceContext::AcidOrSalt, &["acetic", "acid"][..]),
        (SpaceContext::FunctionalClass, &["ethyl", "acetate"][..]),
        (
            SpaceContext::FunctionalModifier,
            &["pentan-2-one", "oxime"][..],
        ),
        (SpaceContext::AdditiveName, &["ethene", "oxide"][..]),
    ] {
        let value = spaced_components(context, components).unwrap();
        assert_eq!(
            parse_spaced_components(context, &value).unwrap(),
            components
        );
    }
    assert_eq!(
        parse_spaced_components(SpaceContext::SubstitutiveName, "ethylbenzene").unwrap(),
        ["ethylbenzene"]
    );
    assert!(parse_spaced_components(SpaceContext::AcidOrSalt, "acetic  acid").is_err());
    assert!(spaced_components(SpaceContext::SubstitutiveName, &["ethyl", "benzene"]).is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_16_3_1() {
    // Blue Book 2013 V3 PDF page 120, P-16.3.1.
    assert_verified("P-16.3.1");
    let kind = MultipliedComponent::FunctionalOrCumulativeSuffix;
    let value = multiply_component(2, "ol", kind).unwrap();
    assert_eq!(value, "diol");
    let parsed = parse_multiplied_component(&value, kind).unwrap();
    assert_eq!((parsed.count, parsed.component.as_str()), (2, "ol"));
    assert!(multiply_component(1, "ol", kind).is_err());
    assert!(multiply_component(2, "", kind).is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_16_3_2() {
    // Blue Book 2013 V3 PDF page 120, P-16.3.2.
    assert_verified("P-16.3.2");
    let cases = [
        (
            MultipliedComponent::SimpleSubstituent { has_locants: false },
            MultiplicativeStyle::Basic,
        ),
        (
            MultipliedComponent::CompoundOrComplexPrefix,
            MultiplicativeStyle::Complex,
        ),
        (
            MultipliedComponent::SubstitutedParentCompound,
            MultiplicativeStyle::Complex,
        ),
        (
            MultipliedComponent::AmbiguousMononuclearGroup,
            MultiplicativeStyle::Complex,
        ),
    ];
    for (kind, style) in cases {
        assert_eq!(multiplicative_style(kind), style);
        let value = multiply_component(2, "methyl", kind).unwrap();
        assert_eq!(parse_multiplied_component(&value, kind).unwrap().kind, kind);
    }
    assert!(
        parse_multiplied_component("dimethyl", MultipliedComponent::CompoundOrComplexPrefix)
            .is_err()
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_16_3_3() {
    // Blue Book 2013 V3 PDF pages 120-121, P-16.3.3.
    assert_verified("P-16.3.3");
    let kinds = [
        MultipliedComponent::FunctionalOrCumulativeSuffix,
        MultipliedComponent::SimpleSubstituent { has_locants: false },
        MultipliedComponent::SkeletalReplacementPrefix,
        MultipliedComponent::RetainedOrSystematicComponent,
        MultipliedComponent::SimpleFunctionalModifier,
    ];
    for kind in kinds {
        assert_eq!(multiplicative_style(kind), MultiplicativeStyle::Basic);
        let value = multiply_component(3, "oxa", kind).unwrap();
        assert_eq!(parse_multiplied_component(&value, kind).unwrap().count, 3);
    }
    assert!(
        multiply_component(9999, "oxa", kinds[2])
            .unwrap()
            .ends_with("oxa")
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_16_3_4() {
    // Blue Book 2013 V3 PDF pages 121-122, P-16.3.4.
    assert_verified("P-16.3.4");
    let kinds = [
        MultipliedComponent::SimpleSubstituent { has_locants: true },
        MultipliedComponent::SimpleBeginningWithMultiplicativePrefix,
        MultipliedComponent::SimpleBeginningWithDec,
        MultipliedComponent::FunctionalizedParentWithLocants,
        MultipliedComponent::SimpleContainingBrackets,
    ];
    for kind in kinds {
        assert!(requires_parentheses(kind));
        let value = multiply_component(2, "propan-2-yl", kind).unwrap();
        assert_eq!(value, "di(propan-2-yl)");
        assert_eq!(
            parse_multiplied_component(&value, kind).unwrap().component,
            "propan-2-yl"
        );
    }
    assert!(parse_multiplied_component("dipropan-2-yl", kinds[0]).is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_16_3_5() {
    // Blue Book 2013 V3 PDF pages 122-123, P-16.3.5.
    assert_verified("P-16.3.5");
    let kinds = [
        MultipliedComponent::CompoundOrComplexPrefix,
        MultipliedComponent::ThioicOrDithioicSuffix,
        MultipliedComponent::MultipleCumulativeSuffix,
        MultipliedComponent::SubstitutedFunctionalModifier,
        MultipliedComponent::SubstitutedParentCompound,
    ];
    for kind in kinds {
        assert_eq!(multiplicative_style(kind), MultiplicativeStyle::Complex);
        let value = multiply_component(2, "2-chloropropan-2-yl", kind).unwrap();
        assert!(value.starts_with("bis("));
        assert_eq!(parse_multiplied_component(&value, kind).unwrap().count, 2);
    }
    assert!(parse_multiplied_component("di(2-chloropropan-2-yl)", kinds[0]).is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_16_3_6() {
    // Blue Book 2013 V3 PDF pages 123-124, P-16.3.6.
    assert_verified("P-16.3.6");
    let kinds = [
        MultipliedComponent::AmbiguousMononuclearGroup,
        MultipliedComponent::RetainedDivalentGroup,
        MultipliedComponent::ReplacementNameComponent,
        MultipliedComponent::FusionNameComponent,
        MultipliedComponent::BeginsWithDi,
    ];
    for kind in kinds {
        assert_eq!(multiplicative_style(kind), MultiplicativeStyle::Complex);
        let value = multiply_component(3, "sulfanyl", kind).unwrap();
        assert_eq!(value, "tris(sulfanyl)");
        assert_eq!(parse_multiplied_component(&value, kind).unwrap().count, 3);
    }
    assert!(parse_multiplied_component("trisulfanyl", kinds[0]).is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_16_4_1() {
    // Blue Book 2013 V3 PDF page 124, P-16.4.1.
    assert_verified("P-16.4.1");
    for count in 2..=9999 {
        let term = render_ring_assembly_prefix(count).unwrap();
        assert_eq!(parse_ring_assembly_prefix(&term).unwrap(), count);
    }
    assert_eq!(render_ring_assembly_prefix(2).unwrap(), "bi");
    assert_eq!(render_ring_assembly_prefix(11).unwrap(), "undeci");
    assert!(render_ring_assembly_prefix(1).is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_16_4_2() {
    // Blue Book 2013 V3 PDF page 125, P-16.4.2.
    assert_verified("P-16.4.2");
    assert_eq!(mono_prefix(false), None);
    assert_eq!(mono_prefix(true), Some("mono"));
    parse_mono_prefix(None, false).unwrap();
    parse_mono_prefix(Some("mono"), true).unwrap();
    assert!(parse_mono_prefix(Some("mono"), false).is_err());
    assert!(validate_numerical_term("monokis", true).is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_16_4_3() {
    // Blue Book 2013 V3 PDF page 125, P-16.4.3.
    assert_verified("P-16.4.3");
    validate_numerical_term("sesqui", false).unwrap();
    assert!(validate_numerical_term("sesqui", true).is_err());
    validate_numerical_term("di", true).unwrap();
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_16_5_1() {
    // Blue Book 2013 V3 PDF pages 125-128, P-16.5.1.
    assert_verified("P-16.5.1");
    let contexts = [
        EnclosureContext::CompoundOrComplexPrefix,
        EnclosureContext::MultipliedByBisTris,
        EnclosureContext::MultipliedParentOrPrefix,
        EnclosureContext::SeparateLocantDomains,
        EnclosureContext::LaterParentHydrideSubstituent,
        EnclosureContext::UniquelySubstitutableParent,
        EnclosureContext::ParentHydrideBearingPrefix,
        EnclosureContext::MultiSubstituentAmine,
        EnclosureContext::CompoundLocant,
    ];
    for context in contexts {
        assert_eq!(enclosure_for(context), Enclosure::Round);
        let value = enclose("naphthalen-2-yl", enclosure_for(context)).unwrap();
        assert_eq!(
            parse_enclosed(&value, Enclosure::Round).unwrap(),
            "naphthalen-2-yl"
        );
    }
    assert!(parse_enclosed("[naphthalen-2-yl]", Enclosure::Round).is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_16_5_2() {
    // Blue Book 2013 V3 PDF pages 129-130, P-16.5.2, all six square-bracket domains.
    assert_verified("P-16.5.2");
    let contexts = [
        EnclosureContext::FusionBridgeSpiroOrRingAssembly,
        EnclosureContext::ComponentStructuralLocants,
        EnclosureContext::AnnuleneOrFullereneSize,
        EnclosureContext::PrefixContainingParentheses,
        EnclosureContext::IsotopeDescriptor,
        EnclosureContext::FormulaRepeatCount,
    ];
    for context in contexts {
        assert_eq!(enclosure_for(context), Enclosure::Square);
        let value = enclose("4.1.0", enclosure_for(context)).unwrap();
        assert_eq!(parse_enclosed(&value, Enclosure::Square).unwrap(), "4.1.0");
    }
    assert!(parse_enclosed("(4.1.0)", Enclosure::Square).is_err());
    assert!(enclose("", Enclosure::Square).is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_16_5_3() {
    // Blue Book 2013 V3 PDF page 130, P-16.5.3.
    assert_verified("P-16.5.3");
    let context = EnclosureContext::PrefixContainingSquareAndRound;
    assert_eq!(enclosure_for(context), Enclosure::Curly);
    let value = enclose("2-[(2-aminoethoxy)ethoxy]ethoxy", Enclosure::Curly).unwrap();
    assert_eq!(
        parse_enclosed(&value, Enclosure::Curly).unwrap(),
        "2-[(2-aminoethoxy)ethoxy]ethoxy"
    );
    assert!(parse_enclosed("[2-(aminoethoxy)]", Enclosure::Curly).is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_16_5_4() {
    // Blue Book 2013 V3 PDF pages 130-132, P-16.5.4, plus corrected Stage 1 (2025).
    assert_verified("P-16.5.4");
    for levels in 0..=9 {
        let value = nested_enclose("x", levels).unwrap();
        assert_eq!(parse_nested_enclose(&value, levels).unwrap(), "x");
    }
    let roles = [
        NestingMarkRole::AddedIndicatedHydrogen,
        NestingMarkRole::IntegralFusionSpiroAssemblyOrVonBaeyer,
        NestingMarkRole::Stereochemistry,
        NestingMarkRole::SpecificIsotope,
    ];
    let value = nested_enclose_with_roles("x", &roles).unwrap();
    assert_eq!(value, "[(x)]");
    assert_eq!(
        parse_nested_enclose_with_roles(&value, &roles).unwrap(),
        "x"
    );
    let corrected_stage_one = enclose(
        "2-{[(2S)-1-ethoxy-1-oxo-4-phenylbutan-2-yl]amino}propanoyl",
        Enclosure::Round,
    )
    .unwrap();
    validate_balanced_enclosures(&corrected_stage_one).unwrap();
    assert_eq!(
        parse_enclosed(&corrected_stage_one, Enclosure::Round).unwrap(),
        "2-{[(2S)-1-ethoxy-1-oxo-4-phenylbutan-2-yl]amino}propanoyl"
    );
    assert!(parse_nested_enclose("([x])", 2).is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_16_6_1() {
    // Blue Book 2013 V3 PDF page 132, P-16.6.1.
    assert_verified("P-16.6.1");
    for letter in ['a', 'b', 'c', 'z'] {
        let token = fusion_site_letter(letter).unwrap();
        assert_eq!(token.style, TextStyle::Italic);
        assert_eq!(parse_fusion_site_letter(&token).unwrap(), letter);
    }
    for letter in ['o', 'm', 'p'] {
        let token = benzene_relative_descriptor(letter, false).unwrap();
        assert_eq!(
            parse_benzene_relative_descriptor(&token, false).unwrap(),
            letter
        );
        assert!(benzene_relative_descriptor(letter, true).is_err());
    }
    assert!(
        parse_fusion_site_letter(&StyledToken {
            text: "b".into(),
            style: TextStyle::Roman
        })
        .is_err()
    );
    assert!(fusion_site_letter('B').is_err());
    assert_public_graph_invariants();
}
