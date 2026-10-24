use chemsema_nomenclature::english::fundamentals::{
    Element, LambdaDescriptor, Locant, assembly_numerical_term, basic_numerical_term,
    bonding_number, complex_numerical_term, parse_assembly_numerical_term,
    parse_basic_numerical_term, parse_complex_numerical_term, parse_lambda_descriptor,
    parse_locant, parse_standard_bonding_element, render_lambda_descriptor, render_locant,
    standard_bonding_number,
};
use chemsema_nomenclature::english::orthography::{
    ChalcogenLocant, DifferentiatedPrimeContext, NitrogenLocant, NitrogenLocantClass,
    NitrogenPrimeTarget,
    OtherPrimeContext, StyledText, StyledToken, TextStyle, VowelJunction,
    benzene_relative_descriptor, descriptor_style, differentiated_locant,
    element_attachment_locant, functional_replacement_junction, indicated_hydrogen,
    join_vowel_junction, mono_prefix, other_prime_context_is_normative, parse_chalcogen_locant,
    parse_differentiated_locant, parse_element_attachment_locant, parse_indicated_hydrogen,
    parse_nitrogen_locant, parse_other_prime_context, parse_primes, parse_styled_descriptor,
    polyunsaturated_junction, render_chalcogen_locant, render_nitrogen_locant,
    render_other_prime_context, render_primes, split_functional_replacement_junction,
    split_polyunsaturated_junction, split_vowel_junction, styled_descriptor,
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
fn evidence_v2_p_14_1_1() {
    // Blue Book 2013 V3 PDF page 64, P-14.1.1: bonding number is the sum of
    // skeletal bonding equivalents and attached hydrogens.
    assert_partial("P-14.1.1");
    assert_eq!(bonding_number(&[], 2).unwrap(), 2);
    assert_eq!(bonding_number(&[1, 1, 1], 2).unwrap(), 5);
    assert_eq!(bonding_number(&[2, 1], 0).unwrap(), 3);
    assert_eq!(bonding_number(&[4], 0).unwrap(), 4);
    assert_eq!(bonding_number(&[1, 2], 1), bonding_number(&[2, 1], 1));
    assert!(bonding_number(&[0], 0).is_err());
    assert!(bonding_number(&[5], 0).is_err());
}

#[test]
fn evidence_v2_p_14_1_2() {
    // Blue Book 2013 V3 PDF page 64, P-14.1.2 and Table 1.3.
    assert_partial("P-14.1.2");
    let groups = [
        (["B", "Al", "Ga", "In", "Tl"], 3),
        (["C", "Si", "Ge", "Sn", "Pb"], 4),
        (["N", "P", "As", "Sb", "Bi"], 3),
        (["O", "S", "Se", "Te", "Po"], 2),
        (["F", "Cl", "Br", "I", "At"], 1),
    ];
    for (symbols, expected) in groups {
        for symbol in symbols {
            let element = parse_standard_bonding_element(symbol).unwrap();
            assert_eq!(standard_bonding_number(element), expected);
        }
    }
    assert_eq!(standard_bonding_number(Element::At), 1);
    assert!(parse_standard_bonding_element("Fe").is_err());
    assert!(parse_standard_bonding_element("").is_err());
}

#[test]
fn evidence_v2_p_14_1_3() {
    // Blue Book 2013 V3 PDF page 65, P-14.1.3: locant + italic lambda + Roman number.
    assert_partial("P-14.1.3");
    let descriptor = LambdaDescriptor {
        locant: Some("6".into()),
        bonding_number: 6,
    };
    let styled = render_lambda_descriptor(&descriptor).unwrap();
    assert_eq!(styled.plain_text(), "6λ6");
    assert_eq!(styled.segments[0].style, TextStyle::Roman);
    assert_eq!(styled.segments[1].style, TextStyle::Italic);
    assert_eq!(styled.segments[2].style, TextStyle::Roman);
    assert_eq!(parse_lambda_descriptor("6λ6").unwrap(), descriptor);
    let unlocated = LambdaDescriptor {
        locant: None,
        bonding_number: 5,
    };
    assert_eq!(unlocated.render().unwrap(), "λ5");
    assert!(LambdaDescriptor::parse("6lambda6").is_err());
    assert!(LambdaDescriptor::parse("λ0").is_err());
}

#[test]
fn evidence_v2_p_14_2_1() {
    // Blue Book 2013 V3 PDF pages 65-66, P-14.2.1 and Table 1.4.
    assert_verified("P-14.2.1");
    for number in 1..=9999 {
        let term = basic_numerical_term(number).unwrap();
        assert_eq!(parse_basic_numerical_term(&term).unwrap(), number);
    }
    assert_eq!(basic_numerical_term(486).unwrap(), "hexaoctacontatetracta");
    assert_eq!(basic_numerical_term(1001).unwrap(), "henkilla");
    assert_eq!(mono_prefix(false), None);
    assert_eq!(mono_prefix(true), Some("mono"));
    assert!(basic_numerical_term(0).is_err());
    assert!(basic_numerical_term(10_000).is_err());
}

#[test]
fn evidence_v2_p_14_2_2() {
    // Blue Book 2013 V3 PDF page 66, P-14.2.2.
    assert_verified("P-14.2.2");
    for number in 2..=9999 {
        let term = complex_numerical_term(number).unwrap();
        assert_eq!(parse_complex_numerical_term(&term).unwrap(), number);
    }
    assert_eq!(complex_numerical_term(2).unwrap(), "bis");
    assert_eq!(complex_numerical_term(3).unwrap(), "tris");
    assert_eq!(complex_numerical_term(231).unwrap(), "hentriacontadictakis");
    assert!(complex_numerical_term(1).is_err());
    assert!(parse_complex_numerical_term("monokis").is_err());
}

#[test]
fn evidence_v2_p_14_2_3() {
    // Blue Book 2013 V3 PDF page 66, P-14.2.3.
    assert_verified("P-14.2.3");
    for number in 2..=9999 {
        let term = assembly_numerical_term(number).unwrap();
        assert_eq!(parse_assembly_numerical_term(&term).unwrap(), number);
    }
    assert_eq!(assembly_numerical_term(2).unwrap(), "bi");
    assert_eq!(assembly_numerical_term(10).unwrap(), "deci");
    assert_eq!(assembly_numerical_term(11).unwrap(), "undeci");
    assert!(assembly_numerical_term(1).is_err());
    assert!(parse_assembly_numerical_term("mono").is_err());
}

#[test]
fn evidence_v2_p_14_3_1() {
    // Blue Book 2013 V3 PDF page 66, P-14.3.1: all traditional and composite locant types.
    assert_partial("P-14.3.1");
    let locants = [
        (Locant::Arabic(3), TextStyle::Roman),
        (
            Locant::Primed {
                number: 1,
                primes: 2,
            },
            TextStyle::Roman,
        ),
        (
            Locant::Fused {
                number: 4,
                primes: 1,
                letter: 'a',
            },
            TextStyle::Roman,
        ),
        (Locant::ItalicElement("Fe".into()), TextStyle::Italic),
        (Locant::Greek('β'), TextStyle::Roman),
        (
            Locant::Compound {
                outer: 1,
                inner: 10,
            },
            TextStyle::Roman,
        ),
        (Locant::Composite("N²′".into()), TextStyle::Italic),
    ];
    for (locant, style) in locants {
        let rendered = render_locant(&locant).unwrap();
        assert_eq!(parse_locant(&rendered.plain_text(), style).unwrap(), locant);
    }
    assert!(benzene_relative_descriptor('o', true).is_err());
    assert_eq!(
        benzene_relative_descriptor('o', false).unwrap().style,
        TextStyle::Italic
    );
    assert!(Locant::parse("4a′", TextStyle::Roman).is_err());
    assert_public_graph_invariants();
}

const ALL_ELEMENT_SYMBOLS: [&str; 118] = [
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S", "Cl",
    "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As",
    "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In",
    "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb",
    "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl",
    "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk",
    "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Nh",
    "Fl", "Mc", "Lv", "Ts", "Og",
];

#[test]
fn evidence_v2_p_16_6_2() {
    // Blue Book 2013 V3 PDF page 132, P-16.6.2.
    assert_partial("P-16.6.2");
    for symbol in ALL_ELEMENT_SYMBOLS {
        let token = element_attachment_locant(symbol).unwrap();
        assert_eq!(token.style, TextStyle::Italic);
        assert_eq!(parse_element_attachment_locant(&token).unwrap(), symbol);
    }
    assert!(element_attachment_locant("Xx").is_err());
    assert!(
        parse_element_attachment_locant(&StyledToken {
            text: "N".into(),
            style: TextStyle::Roman,
        })
        .is_err()
    );
}

#[test]
fn evidence_v2_p_16_6_3() {
    // Blue Book 2013 V3 PDF page 132, P-16.6.3.
    assert_partial("P-16.6.3");
    for locant in [None, Some("1"), Some("2")] {
        let value = indicated_hydrogen(locant).unwrap();
        assert_eq!(parse_indicated_hydrogen(&value).unwrap().as_deref(), locant);
    }
    assert!(indicated_hydrogen(Some("")).is_err());
    assert!(
        parse_indicated_hydrogen(&StyledText {
            segments: vec![StyledToken {
                text: "H".into(),
                style: TextStyle::Roman,
            }],
        })
        .is_err()
    );
}

#[test]
fn evidence_v2_p_16_6_4() {
    // Blue Book 2013 V3 PDF page 132, P-16.6.4 explicit italic and Roman classifications.
    assert_partial("P-16.6.4");
    let italic = [
        "tert", "E", "Z", "cis", "trans", "r", "s", "c", "t", "R", "S", "R*", "S*", "rel", "meso",
        "ambo", "rac", "M", "P", "Ra", "Sa", "Rp", "Sp", "TPY-3", "TS-3", "SS-4", "TBPY", "SPY",
        "OC", "retro",
    ];
    let roman = [
        "iso", "abeo", "apo", "cyclo", "de", "des", "homo", "nor", "seco",
    ];
    for term in italic {
        assert_eq!(descriptor_style(term).unwrap(), TextStyle::Italic);
        let token = styled_descriptor(term).unwrap();
        assert_eq!(parse_styled_descriptor(&token).unwrap(), term);
    }
    for term in roman {
        assert_eq!(descriptor_style(term).unwrap(), TextStyle::Roman);
        let token = styled_descriptor(term).unwrap();
        assert_eq!(parse_styled_descriptor(&token).unwrap(), term);
    }
    assert!(descriptor_style("unknown").is_err());
    assert!(
        parse_styled_descriptor(&StyledToken {
            text: "retro".into(),
            style: TextStyle::Roman,
        })
        .is_err()
    );
}

#[test]
fn evidence_v2_p_16_7_1() {
    // Blue Book 2013 V3 PDF page 133, P-16.7.1.
    assert_partial("P-16.7.1");
    let cases = [
        (
            "pentane",
            "al",
            VowelJunction::ParentHydrideOrUnsaturationEnding,
            "pentanal",
        ),
        (
            "thia",
            "azole",
            VowelJunction::HantzschWidmanAPrefix,
            "thiazole",
        ),
        (
            "tetra",
            "amine",
            VowelJunction::MultiplicativePrefixBeforeAOrO,
            "tetramine",
        ),
        (
            "disila",
            "oxane",
            VowelJunction::ElementAPrefixInRepeatingUnit,
            "disiloxane",
        ),
        (
            "chlorido",
            "imidic",
            VowelJunction::FunctionalReplacementInfix,
            "chloridimidic",
        ),
        (
            "benzo",
            "oxepine",
            VowelJunction::BenzoBeforeVowelInitialHeterocycle,
            "benzoxepine",
        ),
    ];
    for (left, right, context, expected) in cases {
        assert_eq!(join_vowel_junction(left, right, context).unwrap(), expected);
        assert_eq!(
            split_vowel_junction(expected, right, context).unwrap(),
            (left.into(), right.into())
        );
    }
    assert!(
        join_vowel_junction(
            "pentane",
            "chloride",
            VowelJunction::ParentHydrideOrUnsaturationEnding
        )
        .is_err()
    );
}

#[test]
fn evidence_v2_p_16_7_2() {
    // Blue Book 2013 V3 PDF pages 133-134, P-16.7.2, all seven no-elision contexts.
    assert_partial("P-16.7.2");
    let cases = [
        ("benzene", "acetic", VowelJunction::ConjunctiveName),
        (
            "tetrasila",
            "undecane",
            VowelJunction::SkeletalReplacementPrefix,
        ),
        (
            "nona",
            "azane",
            VowelJunction::HomogeneousAcyclicHeterohydride,
        ),
        (
            "tetra",
            "acetic",
            VowelJunction::MultiplicativeParentCompound,
        ),
        (
            "tetra",
            "iodo",
            VowelJunction::MultiplicativePrefixBeforeSubstituent,
        ),
        ("chloro", "amino", VowelJunction::CompoundOrComplexPrefix),
        (
            "cyclopropa",
            "anthracene",
            VowelJunction::FusionAttachedComponent,
        ),
    ];
    for (left, right, context) in cases {
        let expected = format!("{left}{right}");
        assert_eq!(join_vowel_junction(left, right, context).unwrap(), expected);
        assert_eq!(
            split_vowel_junction(&expected, right, context).unwrap(),
            (left.into(), right.into())
        );
    }
    assert!(split_vowel_junction("benzeneacetic", "", VowelJunction::ConjunctiveName).is_err());
}

#[test]
fn evidence_v2_p_16_8_1() {
    // Blue Book 2013 V3 PDF page 134, P-16.8.1.
    assert_partial("P-16.8.1");
    for (left, right, expected) in [
        ("sulfon", "diimidic", "sulfonodiimidic"),
        ("phosphon", "nitridic", "phosphononitridic"),
    ] {
        assert_eq!(
            functional_replacement_junction(left, right).unwrap(),
            expected
        );
        assert_eq!(
            split_functional_replacement_junction(expected, right).unwrap(),
            (left.into(), right.into())
        );
    }
    assert!(functional_replacement_junction("sulfono", "imidic").is_err());
    assert!(split_functional_replacement_junction("sulfondimidic", "diimidic").is_err());
}

#[test]
fn evidence_v2_p_16_8_2() {
    // Blue Book 2013 V3 PDF page 134, P-16.8.2.
    assert_partial("P-16.8.2");
    for (root, ending, expected) in [
        ("but", "-1,3-diene", "buta-1,3-diene"),
        ("hex", "-1,3-dien-5-yne", "hexa-1,3-dien-5-yne"),
    ] {
        assert_eq!(polyunsaturated_junction(root, ending).unwrap(), expected);
        assert_eq!(
            split_polyunsaturated_junction(expected, ending).unwrap(),
            (root.into(), ending.into())
        );
    }
    assert!(polyunsaturated_junction("but", "-1-ene").is_err());
    assert!(split_polyunsaturated_junction("but-1,3-diene", "-1,3-diene").is_err());
}

#[test]
fn evidence_v2_p_16_9_1() {
    // Blue Book 2013 V3 PDF pages 134-135, P-16.9.1.
    assert_partial("P-16.9.1");
    for primes in 0..=3 {
        let locant = NitrogenLocant {
            class: NitrogenLocantClass::HydrazideImidamideOrHydrazonamide,
            parent_position: None,
            primes,
            prime_target: NitrogenPrimeTarget::NitrogenSymbol,
        };
        let rendered = render_nitrogen_locant(&locant).unwrap().plain_text();
        assert_eq!(
            parse_nitrogen_locant(
                &rendered,
                NitrogenLocantClass::HydrazideImidamideOrHydrazonamide
            )
            .unwrap(),
            locant
        );
    }
    assert!(
        NitrogenLocant {
            class: NitrogenLocantClass::HydrazideImidamideOrHydrazonamide,
            parent_position: Some(1),
            primes: 1,
            prime_target: NitrogenPrimeTarget::NitrogenSymbol,
        }
        .render()
        .is_err()
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_16_9_2() {
    // Blue Book 2013 V3 PDF pages 135-136, P-16.9.2, including chalcogen locants.
    assert_partial("P-16.9.2");
    let nitrogen = NitrogenLocant {
        class: NitrogenLocantClass::SymmetricPolyfunctional,
        parent_position: Some(4),
        primes: 0,
        prime_target: NitrogenPrimeTarget::NitrogenSymbol,
    };
    assert_eq!(
        render_nitrogen_locant(&nitrogen).unwrap().plain_text(),
        "N⁴"
    );
    assert_eq!(
        parse_nitrogen_locant("N⁴", NitrogenLocantClass::SymmetricPolyfunctional).unwrap(),
        nitrogen
    );
    for symbol in ["O", "S", "Se", "Te", "Po"] {
        let locant = ChalcogenLocant {
            symbol: symbol.into(),
            parent_position: 3,
        };
        let rendered = render_chalcogen_locant(&locant).unwrap().plain_text();
        assert_eq!(parse_chalcogen_locant(&rendered).unwrap(), locant);
    }
    assert!(NitrogenLocant::parse("N′", NitrogenLocantClass::SymmetricPolyfunctional).is_err());
    assert!(ChalcogenLocant::parse("Fe³").is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_16_9_3() {
    // Blue Book 2013 V3 PDF page 136, P-16.9.3.
    assert_partial("P-16.9.3");
    for primes in 0..=3 {
        let locant = NitrogenLocant {
            class: NitrogenLocantClass::OtherOrNonsymmetric,
            parent_position: Some(3),
            primes,
            prime_target: NitrogenPrimeTarget::NitrogenSymbol,
        };
        let rendered = render_nitrogen_locant(&locant).unwrap().plain_text();
        assert_eq!(
            parse_nitrogen_locant(&rendered, NitrogenLocantClass::OtherOrNonsymmetric).unwrap(),
            locant
        );
    }
    assert!(
        NitrogenLocant {
            class: NitrogenLocantClass::OtherOrNonsymmetric,
            parent_position: None,
            primes: 1,
            prime_target: NitrogenPrimeTarget::NitrogenSymbol,
        }
        .render()
        .is_err()
    );
    assert!(
        NitrogenLocant::parse(
            "N′³",
            NitrogenLocantClass::HydrazideImidamideOrHydrazonamide
        )
        .is_err()
    );
    assert_eq!(
        NitrogenLocant::parse("N³′", NitrogenLocantClass::OtherOrNonsymmetric)
            .unwrap()
            .prime_target,
        NitrogenPrimeTarget::ParentPosition
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_16_9_4() {
    // Blue Book 2013 V3 PDF page 137, P-16.9.4, all three named application domains.
    assert_partial("P-16.9.4");
    for context in [
        DifferentiatedPrimeContext::MultiplicativeNomenclature,
        DifferentiatedPrimeContext::SpiroFusedSystem,
        DifferentiatedPrimeContext::RingAssembly,
    ] {
        let value = differentiated_locant(context, 4, 1, Some('a')).unwrap();
        assert_eq!(value, "4′a");
        assert_eq!(
            parse_differentiated_locant(&value, context).unwrap(),
            (4, 1, Some('a'))
        );
    }
    assert!(differentiated_locant(DifferentiatedPrimeContext::RingAssembly, 0, 1, None).is_err());
    assert!(
        parse_differentiated_locant(
            "4a′",
            DifferentiatedPrimeContext::MultiplicativeNomenclature
        )
        .is_err()
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_16_9_5() {
    // Blue Book 2013 V3 PDF page 138, P-16.9.5.
    assert_partial("P-16.9.5");
    for context in [
        OtherPrimeContext::Fusion,
        OtherPrimeContext::FullereneFusion,
        OtherPrimeContext::NaturalProductFusion,
    ] {
        assert!(other_prime_context_is_normative(context));
        let rendered = render_other_prime_context(context);
        assert_eq!(parse_other_prime_context(rendered).unwrap(), context);
    }
    assert!(parse_other_prime_context("ordinary-locant").is_err());
    assert!(parse_other_prime_context("").is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_16_9_6() {
    // Blue Book 2013 V3 PDF page 138, P-16.9.6.
    assert_partial("P-16.9.6");
    for count in 1..=12 {
        let rendered = render_primes(count).unwrap();
        assert_eq!(parse_primes(&rendered).unwrap(), count);
    }
    assert_eq!(render_primes(8).unwrap(), "′′′ ′′′ ′′");
    assert!(parse_primes("′′′′ ′′′′").is_err());
    assert!(parse_primes("′′′  ′").is_err());
    assert_public_graph_invariants();
}
