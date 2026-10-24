use std::collections::BTreeMap;

use chemsema_nomenclature::english::preferred::{
    SubstituentGroupName, SubstituentPrefixOperationClass, classify_substituent_prefix_operation,
};
use chemsema_nomenclature::english::{
    P6322SubstituentChalcogen, name_p63_1_3_heterol, name_p63_1_4_hydroxy_prefix_mode,
    name_p63_1_5_chalcogenol_analogue, name_p63_2_2_chalcogen_ether_substituent_from_r_prime,
    name_p63_2_2_chalcogen_ether_substituent_group, name_p63_2_4_systematic_ether,
    name_p63_2_5_chalcogen_ether_analogue, name_p63_3_chalcogen_peroxide_analogue,
    name_p63_4_chalcogen_hydroperoxide_analogue, name_p63_5_cyclic_chalcogen,
    name_p63_6_sulfoxide_sulfone, name_p63_7_polyfunctional_chalcogenol,
    name_p63_8_2_cyclic_salt_heterocycle, name_p63_8_chalcogen_salt, p63_2_1_decision,
    parse_p63_1_3_heterol_name, parse_p63_1_4_hydroxy_prefix_mode_name,
    parse_p63_1_5_chalcogenol_analogue_name,
    parse_p63_2_2_chalcogen_ether_substituent_from_r_prime,
    parse_p63_2_2_chalcogen_ether_substituent_group, parse_p63_2_3_retained_ether_name,
    parse_p63_2_4_systematic_ether_name, parse_p63_2_5_chalcogen_ether_analogue_name,
    parse_p63_3_chalcogen_peroxide_analogue_name,
    parse_p63_4_chalcogen_hydroperoxide_analogue_name, parse_p63_5_cyclic_chalcogen_name,
    parse_p63_6_sulfoxide_sulfone_name, parse_p63_7_polyfunctional_chalcogenol_name,
    parse_p63_8_2_cyclic_salt_heterocycle_name, parse_p63_8_chalcogen_salt_name,
};
use chemsema_nomenclature::graph::ChemicalGraphV1;
use chemsema_nomenclature::rules::validate_decision_trace;
use chemsema_nomenclature::{
    NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure, structure_to_name,
};

fn options() -> NamingOptions {
    NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    }
}

#[test]
fn evidence_v2_p_63_5_cyclic_chalcogen_heterocycles_use_p63_route() {
    let section = "P-63.5";
    let parsed = parse_p63_5_cyclic_chalcogen_name("1,2-oxathiolane").unwrap();
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
    assert_eq!(
        name_p63_5_cyclic_chalcogen(&parsed.graph).unwrap().name,
        "1,2-oxathiolane"
    );
    assert_public_roundtrip_cites(section, "1,2-oxathiolane");
}

#[test]
fn evidence_v2_p_63_6_sulfoxides_and_sulfones_use_substitutive_graph_route() {
    let section = "P-63.6";
    let parsed = parse_p63_6_sulfoxide_sulfone_name("1-(ethanesulfinyl)butane").unwrap();
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
    assert_eq!(
        name_p63_6_sulfoxide_sulfone(&parsed.graph).unwrap().name,
        "1-(ethanesulfinyl)butane"
    );
    assert_public_roundtrip_cites(section, "1-(ethanesulfinyl)butane");
}

#[test]
fn evidence_v2_p_63_1_3_heterols_use_suffix_or_retained_acid_route() {
    let section = "P-63.1.3";
    for name in [
        "trimethylsilanol",
        "diethylalumanol",
        "piperidin-1-ol",
        "pyrrolidine-1,2-diol",
        "phosphorous acid",
        "arsinous acid",
    ] {
        let parsed = parse_p63_1_3_heterol_name(name).unwrap();
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == section),
            "{section} missing from P-63.1.3 parser trace for {name}: {:?}",
            parsed.decisions
        );
        assert_eq!(parsed.canonical_name, name);
        assert_eq!(name_p63_1_3_heterol(&parsed.graph).unwrap().name, name);
        let public_parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        assert_eq!(public_parsed.canonical_name, name);
        assert!(
            public_parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == section),
            "{section} missing from public parse trace for {name}: {:?}",
            public_parsed.decisions
        );
        let public_named = structure_to_name(&public_parsed.graph, &options()).unwrap();
        assert_eq!(public_named.name, name);
        assert!(
            public_named
                .decisions
                .iter()
                .any(|decision| decision.source_section == section),
            "{section} missing from public naming trace for {name}: {:?}",
            public_named.decisions
        );
        assert!(
            parsed.graph.is_isomorphic_to(&public_parsed.graph).unwrap(),
            "P-63.1.3 parser and public API produced different graphs for {name}"
        );
    }

    for name in [
        "hydroxytri(methyl)silane",
        "diethyl(hydroxy)alumane",
        "1-hydroxypiperidine",
        "N-hydroxypiperidine",
        "phosphanetriol",
        "arsanol",
    ] {
        assert!(
            parse_p63_1_3_heterol_name(name).is_err(),
            "{name} must not be accepted as a strict P-63.1.3 preferred heterol name"
        );
        assert!(
            name_to_structure(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .is_err(),
            "{name} must not be accepted by the public preferred-name parser"
        );
    }
}

#[test]
fn evidence_v2_p_63_0_introduction_routes_hydroxy_and_chalcogen_scope() {
    let section = "P-63.0";
    for (name, family) in [
        ("trimethylsilanol", "heterol"),
        ("phosphorous acid", "retained heteroacid"),
        ("6-hydroxyheptan-2-one", "hydroxy-prefix"),
        ("ethanethiol", "chalcogenol analogue"),
        ("methaneperoxol", "hydroperoxide"),
        ("methane-SO-thioperoxol", "chalcogen hydroperoxide analogue"),
    ] {
        let public_parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        assert_eq!(public_parsed.canonical_name, name);
        assert!(
            public_parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == section),
            "{section} missing from public parse trace for {family} {name}: {:?}",
            public_parsed.decisions
        );
        let public_named = structure_to_name(&public_parsed.graph, &options()).unwrap();
        assert_eq!(public_named.name, name);
        assert!(
            public_named
                .decisions
                .iter()
                .any(|decision| decision.source_section == section),
            "{section} missing from public naming trace for {family} {name}: {:?}",
            public_named.decisions
        );
    }

    assert!(
        name_p63_1_3_heterol(
            &parse_p63_1_3_heterol_name("trimethylsilanol")
                .unwrap()
                .graph
        )
        .unwrap()
        .decisions
        .iter()
        .any(|decision| decision.source_section == section)
    );
    assert!(
        name_p63_1_4_hydroxy_prefix_mode(
            &parse_p63_1_4_hydroxy_prefix_mode_name("6-hydroxyheptan-2-one")
                .unwrap()
                .graph,
        )
        .unwrap()
        .decisions
        .iter()
        .any(|decision| decision.source_section == section)
    );
    assert!(
        name_p63_1_5_chalcogenol_analogue(
            &parse_p63_1_5_chalcogenol_analogue_name("ethanethiol")
                .unwrap()
                .graph,
        )
        .unwrap()
        .decisions
        .iter()
        .any(|decision| decision.source_section == section)
    );
    assert!(
        name_p63_4_chalcogen_hydroperoxide_analogue(
            &parse_p63_4_chalcogen_hydroperoxide_analogue_name("methaneperoxol")
                .unwrap()
                .graph,
        )
        .unwrap()
        .decisions
        .iter()
        .any(|decision| decision.source_section == section)
    );

    let out_of_scope = name_to_structure(&NameInput {
        name: "ethane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(
        !out_of_scope
            .decisions
            .iter()
            .any(|decision| decision.source_section == section),
        "non-hydroxy hydrocarbon names must not activate P-63.0"
    );
}

#[test]
fn evidence_v2_p_63_1_4_hydroxy_prefix_mode_uses_original_examples() {
    let section = "P-63.1.4";
    for name in [
        "6-hydroxyheptan-2-one",
        "3-(hydroxymethyl)hexane-1,6-diol",
        "3-(1-hydroxycyclohexyl)propane-1,2-diol",
        "1-hydroxypiperidine-3-carbonitrile",
        "3-(hydroxyphosphanyl)propanoic acid",
    ] {
        let parsed = parse_p63_1_4_hydroxy_prefix_mode_name(name).unwrap();
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == section),
            "{section} missing from P-63.1.4 parser trace for {name}: {:?}",
            parsed.decisions
        );
        assert_eq!(parsed.canonical_name, name);
        assert_eq!(
            name_p63_1_4_hydroxy_prefix_mode(&parsed.graph)
                .unwrap()
                .name,
            name
        );

        let public_parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        assert_eq!(public_parsed.canonical_name, name);
        assert!(
            public_parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == section),
            "{section} missing from public parse trace for {name}: {:?}",
            public_parsed.decisions
        );
        let public_named = structure_to_name(&public_parsed.graph, &options()).unwrap();
        assert_eq!(public_named.name, name);
        assert!(
            public_named
                .decisions
                .iter()
                .any(|decision| decision.source_section == section),
            "{section} missing from public naming trace for {name}: {:?}",
            public_named.decisions
        );
    }

    for name in [
        "heptane-2-one-6-ol",
        "hexane-1,3,6-triol",
        "1-hydroxypiperidine",
        "3-phosphanylpropanoic acid",
    ] {
        assert!(
            parse_p63_1_4_hydroxy_prefix_mode_name(name).is_err(),
            "{name} must not be accepted as a strict P-63.1.4 preferred hydroxy-prefix name"
        );
    }
}

#[test]
fn evidence_v2_p_63_1_5_chalcogenol_analogues_use_suffix_route() {
    let section = "P-63.1.5";
    for name in ["ethanethiol", "propan-2-selenol", "butan-1-tellurol"] {
        let parsed = parse_p63_1_5_chalcogenol_analogue_name(name).unwrap();
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == section)
        );
        assert_eq!(
            name_p63_1_5_chalcogenol_analogue(&parsed.graph)
                .unwrap()
                .name,
            name
        );
        assert_public_roundtrip_cites(section, name);
    }
}

#[test]
fn evidence_v2_p_63_2_1_definitions_general_methodology_routes_ether_families() {
    let section = "P-63.2.1";
    assert_eq!(p63_2_1_decision("test activation").source_section, section);
    for name in ["methoxyethane", "2-methoxypropane"] {
        let parsed = parse_p63_2_4_systematic_ether_name(name).unwrap();
        assert!(
            name_p63_2_4_systematic_ether(&parsed.graph)
                .unwrap()
                .decisions
                .iter()
                .any(|decision| decision.source_section == section)
        );
        assert_public_roundtrip_cites(section, name);
    }
    for name in ["(methylsulfanyl)ethane", "(methylselanyl)propane"] {
        let parsed = parse_p63_2_5_chalcogen_ether_analogue_name(name).unwrap();
        assert!(
            name_p63_2_5_chalcogen_ether_analogue(&parsed.graph)
                .unwrap()
                .decisions
                .iter()
                .any(|decision| decision.source_section == section)
        );
        assert_public_roundtrip_cites(section, name);
    }
    assert!(
        !name_to_structure(&NameInput {
            name: "(methylperoxy)ethane".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap()
        .decisions
        .iter()
        .any(|decision| decision.source_section == section),
        "R-O-O-R peroxide chains must route to P-63.3 rather than P-63.2.1"
    );
    assert!(
        parse_p63_2_4_systematic_ether_name("ethyl methyl ether").is_err(),
        "functional-class ether synonyms do not satisfy the strict systematic-name parser"
    );
}

#[test]
fn evidence_v2_p_63_2_2_substituent_groups_have_free_valence_prefix_semantics() {
    let section = "P-63.2.2";
    let expected = [
        (
            P6322SubstituentChalcogen::Oxygen,
            ["methoxy", "ethoxy", "propoxy", "butoxy"],
        ),
        (
            P6322SubstituentChalcogen::Sulfur,
            [
                "methylsulfanyl",
                "ethylsulfanyl",
                "propylsulfanyl",
                "butylsulfanyl",
            ],
        ),
        (
            P6322SubstituentChalcogen::Selenium,
            [
                "methylselanyl",
                "ethylselanyl",
                "propylselanyl",
                "butylselanyl",
            ],
        ),
        (
            P6322SubstituentChalcogen::Tellurium,
            [
                "methyltellanyl",
                "ethyltellanyl",
                "propyltellanyl",
                "butyltellanyl",
            ],
        ),
    ];
    for (chalcogen, names) in expected {
        for (index, name) in names.into_iter().enumerate() {
            let generated =
                name_p63_2_2_chalcogen_ether_substituent_group(index + 1, chalcogen).unwrap();
            assert_eq!(generated.substituent_name, name);
            assert_eq!(
                generated.operation,
                SubstituentPrefixOperationClass::MonovalentPrefix
            );
            let carrier: &SubstituentGroupName = &generated.free_valence_group;
            assert_eq!(
                classify_substituent_prefix_operation(carrier),
                SubstituentPrefixOperationClass::MonovalentPrefix
            );
            assert_eq!(generated.free_valence_group.free_valences.len(), 1);
            assert_eq!(generated.free_valence_group.free_valences[0].locant, 1);
            assert!(
                generated
                    .decisions
                    .iter()
                    .any(|decision| decision.source_section == section),
                "{name} did not cite P-63.2.2: {:?}",
                generated.decisions
            );
            validate_decision_trace(&generated.decisions).unwrap();

            let parsed = parse_p63_2_2_chalcogen_ether_substituent_group(name).unwrap();
            assert_eq!(parsed.alkyl_len, index + 1);
            assert_eq!(parsed.chalcogen, chalcogen);
        }
    }

    for (r_prime_prefix, chalcogen, expected_name) in [
        ("phenyl", P6322SubstituentChalcogen::Oxygen, "phenoxy"),
        (
            "phenyl",
            P6322SubstituentChalcogen::Sulfur,
            "phenylsulfanyl",
        ),
        (
            "cyclohexyl",
            P6322SubstituentChalcogen::Selenium,
            "cyclohexylselanyl",
        ),
        (
            "naphthalen-1-yl",
            P6322SubstituentChalcogen::Tellurium,
            "naphthalen-1-yltellanyl",
        ),
    ] {
        let generated =
            name_p63_2_2_chalcogen_ether_substituent_from_r_prime(r_prime_prefix, chalcogen)
                .unwrap();
        assert_eq!(generated.substituent_name, expected_name);
        assert_eq!(
            generated.operation,
            SubstituentPrefixOperationClass::MonovalentPrefix
        );
        assert!(
            generated
                .decisions
                .iter()
                .any(|decision| decision.source_section == section)
        );

        let parsed = parse_p63_2_2_chalcogen_ether_substituent_from_r_prime(expected_name).unwrap();
        assert_eq!(parsed.r_prime_prefix, r_prime_prefix);
        assert_eq!(parsed.chalcogen, chalcogen);
    }

    assert_public_roundtrip_cites(section, "methoxyethane");
    let complete_ether = parse_p63_2_4_systematic_ether_name("methoxyethane").unwrap();
    assert!(
        name_p63_2_4_systematic_ether(&complete_ether.graph)
            .unwrap()
            .decisions
            .iter()
            .any(|decision| decision.source_section == section),
        "P-63.2.4 complete ether route must cite the P-63.2.2 alkoxy substituent-group rule"
    );
    assert!(
        parse_p63_2_2_chalcogen_ether_substituent_group("methylthio").is_err(),
        "legacy/comparison thio prefixes are not the preferred P-63.2.2 sulfanyl form"
    );
    assert!(
        parse_p63_2_2_chalcogen_ether_substituent_group("hydroxy").is_err(),
        "hydroxy is H-O- and belongs to alcohol prefix rules, not R′-O- ether substituent groups"
    );
    assert!(
        parse_p63_2_2_chalcogen_ether_substituent_group("methylperoxy").is_err(),
        "R-O-O- peroxide substituent groups are outside P-63.2.2 ether substituent scope"
    );
}

#[test]
fn evidence_v2_p_63_2_3_retained_ether_anisole_is_preferred_without_substitution() {
    let section = "P-63.2.3";
    let parsed = parse_p63_2_3_retained_ether_name("anisole").unwrap();
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
    assert_eq!(
        chemsema_nomenclature::english::name_p63_2_3_retained_ether(&parsed.graph)
            .unwrap()
            .name,
        "anisole"
    );
    assert_public_roundtrip_cites(section, "anisole");
    assert_public_roundtrip_cites("P-63.2.1", "anisole");
}

#[test]
fn evidence_v2_p_63_2_4_systematic_ethers_use_alkoxy_parent_route() {
    let section = "P-63.2.4";
    for name in [
        "methoxymethane",
        "methoxyethane",
        "ethoxyethane",
        "1-methoxypropane",
        "2-methoxypropane",
        "1-ethoxypropane",
        "1-propoxybutane",
    ] {
        let parsed = parse_p63_2_4_systematic_ether_name(name).unwrap();
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == section)
        );
        assert_eq!(
            name_p63_2_4_systematic_ether(&parsed.graph).unwrap().name,
            name
        );
        assert_public_roundtrip_cites(section, name);
    }
}

#[test]
fn evidence_v2_p_63_2_5_chalcogen_ether_analogues_use_substitutive_prefix_route() {
    let section = "P-63.2.5";
    for name in [
        "(methylsulfanyl)ethane",
        "(methylselanyl)propane",
        "(ethyltellanyl)propane",
    ] {
        let parsed = parse_p63_2_5_chalcogen_ether_analogue_name(name).unwrap();
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == section)
        );
        assert_eq!(
            name_p63_2_5_chalcogen_ether_analogue(&parsed.graph)
                .unwrap()
                .name,
            name
        );
        assert_public_roundtrip_cites(section, name);
    }
}

#[test]
fn evidence_v2_p_63_3_1_same_chalcogen_peroxide_analogues_use_substitutive_route() {
    let section = "P-63.3.1";
    for name in [
        "(methylperoxy)ethane",
        "(methyldisulfanyl)methane",
        "(methyldiselanyl)propane",
        "(ethylditellanyl)propane",
    ] {
        let parsed = parse_p63_3_chalcogen_peroxide_analogue_name(name).unwrap();
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == section)
        );
        assert_eq!(
            name_p63_3_chalcogen_peroxide_analogue(&parsed.graph)
                .unwrap()
                .name,
            name
        );
        assert_public_roundtrip_cites(section, name);
    }
}

#[test]
fn evidence_v2_p_63_3_2_mixed_chalcogen_peroxide_analogues_use_mixed_route() {
    let section = "P-63.3.2";
    for name in [
        "[(methylsulfanyl)oxy]ethane",
        "[(methylselanyl)sulfanyl]ethane",
        "[(ethylselanyl)tellanyl]propane",
    ] {
        let parsed = parse_p63_3_chalcogen_peroxide_analogue_name(name).unwrap();
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == section)
        );
        assert_eq!(
            name_p63_3_chalcogen_peroxide_analogue(&parsed.graph)
                .unwrap()
                .name,
            name
        );
        assert_public_roundtrip_cites(section, name);
    }
}

#[test]
fn evidence_v2_p_63_4_1_hydroperoxides_use_terminal_hydro_route() {
    let section = "P-63.4.1";
    for name in ["methaneperoxol", "ethaneperoxol", "propane-1-peroxol"] {
        let parsed = parse_p63_4_chalcogen_hydroperoxide_analogue_name(name).unwrap();
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == section)
        );
        assert_eq!(
            name_p63_4_chalcogen_hydroperoxide_analogue(&parsed.graph)
                .unwrap()
                .name,
            name
        );
        assert_public_roundtrip_cites(section, name);
    }
}

#[test]
fn evidence_v2_p_63_4_2_chalcogen_hydroperoxide_analogues_use_terminal_hydro_route() {
    let section = "P-63.4.2";
    for name in [
        "methane-SO-thioperoxol",
        "ethanedithioperoxol",
        "propane-1-SeTe-selenotelluroperoxol",
    ] {
        let parsed = parse_p63_4_chalcogen_hydroperoxide_analogue_name(name).unwrap();
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == section)
        );
        assert_eq!(
            name_p63_4_chalcogen_hydroperoxide_analogue(&parsed.graph)
                .unwrap()
                .name,
            name
        );
        assert_public_roundtrip_cites(section, name);
    }
}

#[test]
fn evidence_v2_p_63_7_polyfunctional_chalcogenols_use_neutral_suffix_route() {
    let section = "P-63.7";
    for name in [
        "butane-1,3-diol",
        "pentane-1,2,3,4,5-pentol",
        "hexane-1,2,3,4,5,6-hexol",
        "ethane-1,2-dithiol",
        "propane-1,3-diselenol",
        "butane-1,4-ditellurol",
    ] {
        let parsed = parse_p63_7_polyfunctional_chalcogenol_name(name).unwrap();
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == section)
        );
        assert_eq!(
            name_p63_7_polyfunctional_chalcogenol(&parsed.graph)
                .unwrap()
                .name,
            name
        );
        assert_public_roundtrip_cites(section, name);
    }
}

#[test]
fn evidence_v2_p_63_8_1_neutral_chalcogen_salts_use_salt_graph_route() {
    let section = "P-63.8.1";
    let parsed = parse_p63_8_chalcogen_salt_name("sodium propoxide").unwrap();
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
    assert_eq!(
        name_p63_8_chalcogen_salt(&parsed.graph).unwrap().name,
        "sodium propoxide"
    );
    assert_public_roundtrip_cites(section, "sodium propoxide");
}

#[test]
fn evidence_v2_p_63_8_2_cyclic_salts_use_heterocycle_graph_route() {
    let section = "P-63.8.2";
    let name = "2,2′-spirobi[[1,3,2]benzodioxagermole]";
    let parsed = parse_p63_8_2_cyclic_salt_heterocycle_name(name).unwrap();
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
    assert_eq!(
        name_p63_8_2_cyclic_salt_heterocycle(&parsed.graph)
            .unwrap()
            .name,
        name
    );
    assert_public_roundtrip_cites(section, name);
}

#[test]
fn evidence_v2_p_63_8_3_partial_polyol_salts_use_salt_graph_route() {
    let section = "P-63.8.3";
    let name = "sodium 3-hydroxypropan-1-olate";
    let parsed = parse_p63_8_chalcogen_salt_name(name).unwrap();
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
    assert_eq!(name_p63_8_chalcogen_salt(&parsed.graph).unwrap().name, name);
    assert_public_roundtrip_cites(section, name);
}

#[test]
fn p63_5_cyclic_chalcogen_heterocycle_route_is_public_bidirectional() {
    for name in ["oxirane", "oxolane", "1,2-oxathiolane"] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        assert_eq!(parsed.canonical_name, name);
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-63.5"),
            "P-63.5 missing from parse trace for {name}: {:?}",
            parsed.decisions
        );
        validate_decision_trace(&parsed.decisions).unwrap();

        let named = structure_to_name(&parsed.graph, &options()).unwrap();
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-63.5"),
            "P-63.5 missing from naming trace for {name}: {:?}",
            named.decisions
        );
        validate_decision_trace(&named.decisions).unwrap();

        let relabeled = relabel_and_reverse(&parsed.graph);
        assert_eq!(
            structure_to_name(&relabeled, &options()).unwrap().name,
            name
        );
    }
}

#[test]
fn p63_5_rejects_non_chalcogen_heterocycles_as_adjacent_p22_rules() {
    let error = name_to_structure(&NameInput {
        name: "azetidine".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap_err();
    assert!(
        format!("{error:?}").contains("P-63.5")
            || format!("{error:?}").contains("caller requested Preferred"),
        "{error:?}"
    );
}

#[test]
fn p63_6_sulfoxide_sulfone_substitutive_route_is_public_bidirectional() {
    for name in [
        "1-(ethanesulfinyl)butane",
        "(ethanesulfonyl)ethane",
        "1-(ethaneseleninyl)butane",
    ] {
        assert_public_roundtrip_cites("P-63.6", name);
    }
}

#[test]
fn p63_6_rejects_functional_class_name_as_preferred_substitutive_boundary() {
    assert!(
        name_to_structure(&NameInput {
            name: "butyl ethyl sulfoxide".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err()
    );
}

#[test]
fn p63_2_4_rejects_noncanonical_and_adjacent_ether_boundaries() {
    assert!(
        parse_p63_2_4_systematic_ether_name("methoxypropane").is_err(),
        "propane and longer parent ethers require an explicit parent locant in this systematic slice"
    );
    assert!(
        parse_p63_2_4_systematic_ether_name("1-methoxyethane").is_err(),
        "ethane parent locant is omitted in the canonical bounded systematic slice"
    );
    assert!(
        parse_p63_2_4_systematic_ether_name("ethyl methyl ether").is_err(),
        "functional-class ether synonyms are comparison inputs, not P-63.2.4 systematic names"
    );
    assert!(
        parse_p63_2_4_systematic_ether_name("methyl ethyl sulfide").is_err(),
        "sulfides belong to P-63.2.5, not oxygen ether systematic nomenclature"
    );
    assert!(
        parse_p63_2_4_systematic_ether_name("methyl ethyl peroxide").is_err(),
        "R-O-O-R compounds belong to P-63.3, not P-63.2.4"
    );
}

#[test]
fn p63_2_3_rejects_substituted_anisole_and_nonretained_ether_boundaries() {
    for name in [
        "methoxybenzene",
        "methyl phenyl ether",
        "4-chloroanisole",
        "2-methoxyanisole",
    ] {
        assert!(
            parse_p63_2_3_retained_ether_name(name).is_err(),
            "{name} must not be accepted as a preferred P-63.2.3 retained ether"
        );
        assert!(
            name_to_structure(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .is_err(),
            "{name} is outside the supported preferred retained anisole domain"
        );
    }
}

#[test]
fn p63_1_5_chalcogenol_analogues_are_public_bidirectional() {
    for name in ["methanethiol", "propan-2-selenol", "hexan-3-tellurol"] {
        assert_public_roundtrip_cites("P-63.1.5", name);
    }
}

#[test]
fn p63_1_5_rejects_oxygen_and_polyfunctional_boundaries() {
    assert!(
        parse_p63_1_5_chalcogenol_analogue_name("ethanol").is_err(),
        "oxygen alcohols belong to P-63.1.2, not P-63.1.5"
    );
    assert!(
        parse_p63_1_5_chalcogenol_analogue_name("ethane-1,2-dithiol").is_err(),
        "polyfunctional chalcogenols belong to P-63.7"
    );
    assert_public_roundtrip_cites("P-63.7", "ethane-1,2-dithiol");
}

#[test]
fn p63_2_5_rejects_oxygen_ether_and_double_chalcogen_boundaries() {
    assert!(
        parse_p63_2_5_chalcogen_ether_analogue_name("methyl ethyl ether").is_err(),
        "oxygen ethers belong to P-63.2.4, not P-63.2.5"
    );
    assert!(
        parse_p63_2_5_chalcogen_ether_analogue_name("methyl ethyl disulfide").is_err(),
        "R-E-E-R compounds belong to P-63.3, not P-63.2.5"
    );
    assert!(
        parse_p63_2_5_chalcogen_ether_analogue_name("methyl ethyl sulfide").is_err(),
        "functional-class sulfide names are not preferred P-63.2.5 method (1) names"
    );
    assert!(
        parse_p63_2_5_chalcogen_ether_analogue_name("(ethylsulfanyl)methane").is_err(),
        "P-63.2.5 parser rejects noncanonical parent/substituent ordering"
    );
}

#[test]
fn p63_3_and_p63_4_reject_cross_family_boundaries() {
    assert!(
        parse_p63_3_chalcogen_peroxide_analogue_name("ethane-1-peroxol").is_err(),
        "terminal hydroperoxides belong to P-63.4, not P-63.3"
    );
    assert!(
        parse_p63_4_chalcogen_hydroperoxide_analogue_name("(methyldisulfanyl)ethane").is_err(),
        "R-E-E-R compounds belong to P-63.3, not P-63.4"
    );
    assert!(
        parse_p63_3_chalcogen_peroxide_analogue_name("methyl ethyl disulfide").is_err(),
        "functional-class disulfide names are not preferred P-63.3.1 method (1) names"
    );
    assert!(
        parse_p63_3_chalcogen_peroxide_analogue_name("(ethyldisulfanyl)methane").is_err(),
        "P-63.3 parser rejects noncanonical alkyl ordering"
    );
}

#[test]
fn p63_7_polyfunctional_chalcogenols_are_public_bidirectional() {
    for name in [
        "butane-1,3-diol",
        "pentane-1,2,3,4,5-pentol",
        "hexane-1,2,3,4,5,6-hexol",
        "ethane-1,2-dithiol",
        "propane-1,3-diselenol",
        "butane-1,2,4-tritellurol",
    ] {
        assert_public_roundtrip_cites("P-63.7", name);
    }
}

#[test]
fn p63_7_rejects_single_function_and_partial_salt_boundaries() {
    assert!(
        parse_p63_7_polyfunctional_chalcogenol_name("ethanethiol").is_err(),
        "single chalcogenol belongs to P-63.1.2/P-63.1.3, not P-63.7"
    );
    assert!(
        parse_p63_7_polyfunctional_chalcogenol_name("sodium 3-hydroxypropan-1-olate").is_err(),
        "partial polyol salts belong to P-63.8.3, not P-63.7"
    );
    assert_public_roundtrip_cites("P-63.8.3", "sodium 3-hydroxypropan-1-olate");
}

#[test]
fn p63_8_1_neutral_alkoxide_salts_are_public_bidirectional() {
    for name in [
        "sodium methoxide",
        "sodium propoxide",
        "potassium propan-2-olate",
    ] {
        assert_public_roundtrip_cites("P-63.8.1", name);
    }
}

#[test]
fn p63_8_1_rejects_nonpreferred_traditional_alternative() {
    assert!(
        name_to_structure(&NameInput {
            name: "sodium methanolate".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err()
    );
}

#[test]
fn p63_8_3_partial_polyol_salt_is_public_bidirectional() {
    assert_public_roundtrip_cites("P-63.8.3", "sodium 3-hydroxypropan-1-olate");
}

#[test]
fn p63_8_2_cyclic_salt_heterocycle_fixture_is_public_bidirectional() {
    assert_public_roundtrip_cites("P-63.8.2", "2,2′-spirobi[[1,3,2]benzodioxagermole]");
}

fn assert_public_roundtrip_cites(section: &str, name: &str) {
    let parsed = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(parsed.canonical_name, name);
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| {
                decision.source_section == section
                    || decision
                        .source_section
                        .strip_prefix(section)
                        .is_some_and(|suffix| suffix.starts_with('.'))
            }),
        "{section} missing from parse trace for {name}: {:?}",
        parsed.decisions
    );
    validate_decision_trace(&parsed.decisions).unwrap();

    let named = structure_to_name(&parsed.graph, &options()).unwrap();
    assert_eq!(named.name, name);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| {
                decision.source_section == section
                    || decision
                        .source_section
                        .strip_prefix(section)
                        .is_some_and(|suffix| suffix.starts_with('.'))
            }),
        "{section} missing from naming trace for {name}: {:?}",
        named.decisions
    );
    validate_decision_trace(&named.decisions).unwrap();

    let relabeled = relabel_and_reverse(&parsed.graph);
    assert_eq!(
        structure_to_name(&relabeled, &options()).unwrap().name,
        name
    );
}

fn relabel_and_reverse(graph: &ChemicalGraphV1) -> ChemicalGraphV1 {
    let mut changed = graph.clone();
    let mapping: BTreeMap<String, String> = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| {
            (
                atom.id.clone(),
                format!("x{}", graph.atoms.len().saturating_sub(index)),
            )
        })
        .collect();
    changed.atoms.reverse();
    for atom in &mut changed.atoms {
        atom.id = mapping[&atom.id].clone();
    }
    changed.bonds.reverse();
    for (index, bond) in changed.bonds.iter_mut().enumerate() {
        bond.id = format!("y{}", index + 1);
        bond.atoms = [
            mapping[&bond.atoms[1]].clone(),
            mapping[&bond.atoms[0]].clone(),
        ];
    }
    changed.components.reverse();
    for component in &mut changed.components {
        component.atoms.reverse();
        for atom in &mut component.atoms {
            *atom = mapping[atom].clone();
        }
    }
    changed
}
