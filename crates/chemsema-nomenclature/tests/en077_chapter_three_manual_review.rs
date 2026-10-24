use std::cmp::Ordering;

use chemsema_nomenclature::english::advanced::{
    HydrogenationOperation, ModifiedSubstituentNumberingDomain,
    ModifiedSubstituentNumberingProfile, P31233_RETAINED_PARTIALLY_SATURATED_MANCUDE_NAMES,
    P31233RetainedMancudeStatus, PrimeLocant, RingAssemblyName, UnsaturatedParentHydrideClass,
    UnsaturationBondLocant, UnsaturationNumberingProfile, classify_unsaturated_parent_hydride,
    combined_hydrogenation_prefix, compare_modified_substituent_numberings,
    compare_unsaturation_numberings, hydrogenation_prefix, modify_hydrogenation_graph,
    p31_2_3_1_preferred_benzene_hydrogenation, p31_2_3_2_preferred_saturated_heteromonocycle,
    parse_combined_hydrogenation_prefix, parse_hydrogenation_prefix, unsaturation_ending,
};
use chemsema_nomenclature::english::preferred::{
    ChalcogenReplacement, CharacteristicGroup, FunctionalParentName, P35PrefixComponent,
    P35PrefixEnclosure, P35PrefixExpression, P35PrefixFormationOperation, P333_CUMULATIVE_SUFFIXES,
    P333CumulativeSuffixOperation, P341_FUNCTIONAL_PARENT_COMPOUNDS, P341FunctionalParentNameBasis,
    P342_PREFERRED_FUNCTIONAL_PARENT_SUBSTITUENT_PREFIXES, P351MultiplicitySemantics,
    P351SubstitutivePrefixClass, P3321_BASIC_FUNCTIONAL_SUFFIXES,
    P3322_DERIVED_FUNCTIONAL_SUFFIXES, P3424_PRESELECTED_SUBSTITUENT_PREFIXES,
    P3521_RETAINED_TRADITIONAL_PREFIXES, P3522_HYDRIDE_DERIVED_PREFIXES,
    P3523_FUNCTIONAL_PARENT_DERIVED_SIMPLE_PREFIXES, SubstituentGroupName, multiply_p35_prefix,
    multiply_p35_prefix_with_semantics, p33_2_2_amide_or_hydrazide_from_acid_suffix,
    p33_2_2_derived_functional_suffix, p33_2_2_preferred_hydroxy_derivative,
    p33_3_is_cumulative_ending, render_cumulative_suffix_name,
};
use chemsema_nomenclature::graph::RadicalState;
use chemsema_nomenclature::smiles::parse_smiles;
use chemsema_nomenclature::{
    NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure, structure_to_name,
};

fn locant(value: usize) -> PrimeLocant {
    PrimeLocant::new(value, 0).unwrap()
}

fn preferred_options() -> NamingOptions {
    NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    }
}

fn assert_preferred_roundtrip(name: &str) {
    let parsed = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap_or_else(|error| panic!("{name}: {error:?}"));
    let named = structure_to_name(&parsed.graph, &preferred_options())
        .unwrap_or_else(|error| panic!("{name}: {error:?}"));
    assert_eq!(named.name, name);
    parsed
        .graph
        .validate()
        .unwrap_or_else(|error| panic!("{name}: invalid public graph: {error}"));
}

#[test]
fn p31_unsaturation_spelling_and_numbering_follow_the_source_order() {
    // P-31.1.1.1/.2: a is inserted for multiplied endings, ene precedes
    // yne, and the final e of ene is elided before yne.
    assert_eq!(
        unsaturation_ending("but", &[1, 3], &[]).unwrap(),
        "buta-1,3-diene"
    );
    assert_eq!(
        unsaturation_ending("hex", &[1, 3], &[5]).unwrap(),
        "hexa-1,3-dien-5-yne"
    );
    assert_eq!(
        unsaturation_ending("pent", &[3], &[1]).unwrap(),
        "pent-3-en-1-yne"
    );

    let fewer_compound = UnsaturationNumberingProfile {
        bonds: vec![
            UnsaturationBondLocant {
                lower: 1,
                parenthesized_endpoint: Some(15),
                is_double_bond: true,
            },
            UnsaturationBondLocant {
                lower: 11,
                parenthesized_endpoint: None,
                is_double_bond: true,
            },
            UnsaturationBondLocant {
                lower: 13,
                parenthesized_endpoint: None,
                is_double_bond: true,
            },
        ],
    };
    let more_compound = UnsaturationNumberingProfile {
        bonds: vec![
            UnsaturationBondLocant {
                lower: 1,
                parenthesized_endpoint: Some(14),
                is_double_bond: true,
            },
            UnsaturationBondLocant {
                lower: 11,
                parenthesized_endpoint: Some(15),
                is_double_bond: true,
            },
            UnsaturationBondLocant {
                lower: 12,
                parenthesized_endpoint: None,
                is_double_bond: true,
            },
        ],
    };
    // P-31.1.4.2: compound-locant count is decided before numerical sets.
    assert_eq!(
        compare_unsaturation_numberings(&fewer_compound, &more_compound),
        Ordering::Less
    );

    let lower_double_before_parenthesized_endpoint = UnsaturationNumberingProfile {
        bonds: vec![
            UnsaturationBondLocant {
                lower: 2,
                parenthesized_endpoint: Some(99),
                is_double_bond: true,
            },
            UnsaturationBondLocant {
                lower: 11,
                parenthesized_endpoint: None,
                is_double_bond: false,
            },
        ],
    };
    let lower_parenthesized_endpoint = UnsaturationNumberingProfile {
        bonds: vec![
            UnsaturationBondLocant {
                lower: 2,
                parenthesized_endpoint: Some(12),
                is_double_bond: false,
            },
            UnsaturationBondLocant {
                lower: 11,
                parenthesized_endpoint: None,
                is_double_bond: true,
            },
        ],
    };
    // P-31.1.4.3: once compound-locant count and the cited multiple-bond
    // set tie, the double-bond locant decides. A smaller parenthesized
    // endpoint belongs to the all-double P-31.1.4.2 hierarchy and cannot
    // overtake this mixed-bond criterion.
    assert_eq!(
        compare_unsaturation_numberings(
            &lower_double_before_parenthesized_endpoint,
            &lower_parenthesized_endpoint,
        ),
        Ordering::Less
    );
}

#[test]
fn p311_parent_classes_do_not_confuse_von_baeyer_with_ring_assemblies() {
    // P-31.1.4 and P-31.1.7 are separate source domains. The lexical `bi`
    // at the start of a von Baeyer `bicyclo[...]` descriptor is not the P-28
    // assembly multiplier.
    assert!(RingAssemblyName::parse("bicyclo[3.2.1]octane").is_err());
    assert_eq!(
        classify_unsaturated_parent_hydride("bicyclo[3.2.1]octane"),
        UnsaturatedParentHydrideClass::Other
    );
    assert_eq!(
        classify_unsaturated_parent_hydride("1,1′-biphenyl"),
        UnsaturatedParentHydrideClass::RingAssembly
    );
    assert_eq!(
        classify_unsaturated_parent_hydride("1,4-dioxacyclododecane"),
        UnsaturatedParentHydrideClass::Other
    );
}

#[test]
fn p3111_compound_locant_heterobicycle_uses_the_public_graph_path() {
    // P-31.1.1.1 printed 4-azabicyclo[8.5.1] example. The 1-15
    // ring-closing double bond requires a compound locant.
    let graph = parse_smiles("C12CCNCCCCCC(CCCCC=1)C2").unwrap();
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    let named = structure_to_name(&graph, &options).unwrap();
    assert_eq!(named.name, "4-azabicyclo[8.5.1]hexadec-1(15)-ene");
    let parsed = name_to_structure(&NameInput {
        name: named.name.clone(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
}

#[test]
fn p3112_retained_acyclic_names_do_not_override_preferred_systematic_names() {
    // P-31.1.2.1: acetylene itself is a retained PIN. Allene and isoprene
    // remain available only in general nomenclature, so their graphs must
    // receive the printed systematic preferred names.
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    for (smiles, expected) in [
        ("C#C", "acetylene"),
        ("C=C=C", "propa-1,2-diene"),
        ("C=C(C)C=C", "2-methylbuta-1,3-diene"),
    ] {
        let graph = parse_smiles(smiles).unwrap();
        let named = structure_to_name(&graph, &options).unwrap();
        assert_eq!(named.name, expected);
        let parsed = name_to_structure(&NameInput {
            name: named.name,
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
    }
}

#[test]
fn p31_hydro_and_dehydro_handle_total_names_and_real_bond_changes() {
    // P-31.2.1 printed [12]annulene example: dehydro is cited before hydro
    // regardless of the multipliers, and both operations retain their own
    // locant sets.
    let combined = combined_hydrogenation_prefix(
        "[12]annulene",
        &[locant(1), locant(2), locant(7), locant(8)],
        &[locant(3), locant(4)],
    )
    .unwrap();
    assert_eq!(combined, "1,2,7,8-tetradehydro-3,4-dihydro[12]annulene");
    assert_eq!(
        parse_combined_hydrogenation_prefix(&combined).unwrap(),
        (
            vec![locant(1), locant(2), locant(7), locant(8)],
            vec![locant(3), locant(4)],
            "[12]annulene".into(),
        )
    );
    assert!(parse_hydrogenation_prefix("trihydronaphthalene").is_err());
    assert!(parse_hydrogenation_prefix("1,2,3-trihydronaphthalene").is_err());
    assert!(
        parse_combined_hydrogenation_prefix("3,4-dihydro-1,2,7,8-tetradehydro[12]annulene")
            .is_err()
    );

    // P-31.2.3.3.2: total hydrogenation omits individual locants.
    let total = hydrogenation_prefix(
        "naphthalene",
        HydrogenationOperation::Hydro,
        &(1..=10).map(locant).collect::<Vec<_>>(),
        true,
    )
    .unwrap();
    assert_eq!(total, "decahydronaphthalene");
    let (locants, operation, parent) = parse_hydrogenation_prefix(&total).unwrap();
    assert!(locants.is_empty());
    assert_eq!(operation, HydrogenationOperation::Hydro);
    assert_eq!(parent, "naphthalene");

    // P-31.2.2/P-31.2.4.1: a dehydro operation can raise a double
    // bond to a triple bond, not only a single bond to a double bond.
    let graph = parse_smiles("C=C").unwrap();
    let changed = modify_hydrogenation_graph(
        &graph,
        &[["a1".into(), "a2".into()]],
        HydrogenationOperation::Dehydro,
    )
    .unwrap();
    assert_eq!(
        changed.bonds[0].kind,
        chemsema_nomenclature::graph::BondKind::Triple
    );
}

#[test]
fn p31_partial_and_total_ring_hydrogenation_use_preferred_parent_names() {
    // P-31.2.3.1: benzene hydro derivatives use cyclohexene/diene PINs.
    assert_eq!(
        p31_2_3_1_preferred_benzene_hydrogenation(&[1, 4]).unwrap(),
        "cyclohexa-1,4-diene"
    );
    assert_eq!(
        p31_2_3_1_preferred_benzene_hydrogenation(&[1]).unwrap(),
        "cyclohexene"
    );

    // P-31.2.3.2: total-hydro spellings are general names; saturated
    // Hantzsch-Widman or retained names are preferred.
    let pyridine = p31_2_3_2_preferred_saturated_heteromonocycle("pyridine", 6).unwrap();
    assert_eq!(pyridine.preferred_saturated_name, "piperidine");
    assert_eq!(pyridine.hydro_name_general_only, "hexahydropyridine");
    let furan = p31_2_3_2_preferred_saturated_heteromonocycle("furan", 4).unwrap();
    assert_eq!(furan.preferred_saturated_name, "oxolane");

    // P-31.2.3.3.1 Table 3.1: all retained partially saturated names
    // share the general-only/substitutable-but-not-fusion-or-phane policy.
    assert_eq!(P31233_RETAINED_PARTIALLY_SATURATED_MANCUDE_NAMES.len(), 11);
    for entry in P31233_RETAINED_PARTIALLY_SATURATED_MANCUDE_NAMES {
        assert_eq!(entry.status, P31233RetainedMancudeStatus::GeneralOnlyNotPin);
        assert!(entry.full_substitution_allowed);
        assert!(!entry.fusion_component_allowed);
        assert!(!entry.phane_amplificant_allowed);
        assert!(!entry.preferred_pin.is_empty());
    }
}

#[test]
fn p32_modified_substituent_numbering_uses_each_domain_priority_chain() {
    let preferred = ModifiedSubstituentNumberingProfile {
        fixed_numbering_key: vec![1],
        heteroatom_locants: vec![1],
        indicated_hydrogen_locants: vec![2],
        free_valence_locants: vec![3],
        added_indicated_hydrogen_locants: vec![4],
        hydro_locants: vec![8],
    };
    let alternative = ModifiedSubstituentNumberingProfile {
        free_valence_locants: vec![4],
        added_indicated_hydrogen_locants: vec![3],
        ..preferred.clone()
    };
    // P-32.2.3: the free-valence suffix is compared before added indicated H.
    assert_eq!(
        compare_modified_substituent_numberings(
            &preferred,
            &alternative,
            ModifiedSubstituentNumberingDomain::AddedIndicatedHydrogen,
        ),
        Ordering::Less
    );
}

#[test]
fn p3211_source_acyclic_prefixes_use_the_public_graph_route() {
    // P-32.1.1, PDF p. 336: method (1) chooses the longest chain first,
    // assigns the free valence before unsaturation, and supports single,
    // repeated, and higher-order free valences. These are graph operations,
    // not a registry of the printed captions.
    for name in [
        "but-3-en-1-yl",
        "but-3-en-2-yl",
        "non-1-en-4-yl",
        "hepta-1,6-diene-3,5-diyl",
        "oct-1-en-6-yn-4-ylidene",
        "hept-1-en-6-yn-4-yl",
        "cyclopent-3-ene-1,2-diyl",
        "2,5,8,11-tetraoxatridec-12-en-13-yl",
    ] {
        let group = SubstituentGroupName::parse(name)
            .unwrap_or_else(|error| panic!("{name} AST parse: {error}"));
        let graph = group
            .graph()
            .unwrap_or_else(|error| panic!("{name} graph: {error}"));
        assert_eq!(
            SubstituentGroupName::from_graph(&graph)
                .unwrap_or_else(|error| panic!("{name} inverse: {error}"))
                .render()
                .unwrap(),
            name
        );
        assert_preferred_roundtrip(name);
    }
}

#[test]
fn p33_derived_suffixes_preserve_traditional_elision_and_hydroxy_policy() {
    // P-33.2.2(1)-(5): exact suffix spelling is selected from the
    // source-backed replacement table, not a blanket final-o rule.
    assert_eq!(
        p33_2_2_derived_functional_suffix("-(C)(=NH)-OH")
            .unwrap()
            .suffix,
        "imidic acid"
    );
    assert_eq!(
        p33_2_2_derived_functional_suffix("=Se").unwrap().suffix,
        "selone"
    );
    assert_eq!(
        p33_2_2_derived_functional_suffix("-SOH").unwrap().suffix,
        "SO-thioperoxol"
    );
    assert_eq!(
        p33_2_2_amide_or_hydrazide_from_acid_suffix("sulfonic acid", false).unwrap(),
        "sulfonamide"
    );
    assert_eq!(
        p33_2_2_amide_or_hydrazide_from_acid_suffix("hydrazonic acid", true).unwrap(),
        "hydrazonohydrazide"
    );
    assert_eq!(
        p33_2_2_preferred_hydroxy_derivative("propanamide").unwrap(),
        "N-hydroxypropanamide"
    );

    // P-33.2.2(3): the public functional-parent renderer and parser consume
    // the contracted suffix rule instead of producing `thioone`/`thiool`.
    let thione = FunctionalParentName {
        parent: "propane".into(),
        group: CharacteristicGroup::Ketone,
        locants: vec![2],
        replacements: vec![ChalcogenReplacement::Thio],
    };
    assert_eq!(thione.render().unwrap(), "propane-2-thione");
    assert_eq!(
        FunctionalParentName::parse("propane-2-thione").unwrap(),
        thione
    );
    let selenol = FunctionalParentName {
        parent: "ethane".into(),
        group: CharacteristicGroup::Alcohol,
        locants: vec![1],
        replacements: vec![ChalcogenReplacement::Seleno],
    };
    assert_eq!(selenol.render().unwrap(), "ethane-1-selenol");
    assert_eq!(
        FunctionalParentName::parse("ethane-1-selenol").unwrap(),
        selenol
    );
}

#[test]
fn p33_source_tables_are_complete_and_ordered() {
    // P-33.2.1/Table 3.3, PDF pp. 341-342: all 17 basic suffixes are
    // retained in the printed decreasing-seniority order.
    let basic = P3321_BASIC_FUNCTIONAL_SUFFIXES
        .iter()
        .map(|entry| entry.suffix)
        .collect::<Vec<_>>();
    assert_eq!(
        basic,
        [
            "carboxylic acid",
            "oic acid",
            "sulfonic acid",
            "sulfinic acid",
            "carboxamide",
            "amide",
            "carbohydrazide",
            "hydrazide",
            "carbonitrile",
            "nitrile",
            "carbaldehyde",
            "al",
            "one",
            "ol",
            "peroxol",
            "amine",
            "imine",
        ]
    );
    assert!(
        P3321_BASIC_FUNCTIONAL_SUFFIXES
            .windows(2)
            .all(|pair| pair[0].seniority_rank < pair[1].seniority_rank)
    );

    // P-33.2.1 boxed note/P-33.2.2(3), PDF pp. 341-343: the two
    // connectivities are distinct and neither may be silently omitted.
    for formula in ["-OSH", "-SOH"] {
        assert!(
            P3322_DERIVED_FUNCTIONAL_SUFFIXES
                .iter()
                .any(|entry| entry.source_formula == formula)
        );
    }

    // P-33.3/Table 3.4, PDF p. 344: every explicitly tabulated chemical
    // operation is represented once.
    assert_eq!(P333_CUMULATIVE_SUFFIXES.len(), 9);
}

#[test]
fn p33_cumulative_suffixes_attach_in_radical_anion_cation_order() {
    assert_eq!(
        render_cumulative_suffix_name(
            "methanaminium",
            &[P333CumulativeSuffixOperation::RadicalLossOfOneHydrogen],
        )
        .unwrap(),
        "methanaminiumyl"
    );
    assert!(
        render_cumulative_suffix_name(
            "parent",
            &[
                P333CumulativeSuffixOperation::CationAdditionOfHydron,
                P333CumulativeSuffixOperation::RadicalLossOfOneHydrogen,
            ],
        )
        .is_err()
    );
    assert!(
        render_cumulative_suffix_name(
            "parent",
            &[P333CumulativeSuffixOperation::AnionAdditionOfHydride],
        )
        .is_err(),
        "the source gives parent-specific ate/ite endings, never a literal ate/ite suffix"
    );
    for ending in ["ene", "yne", "ate", "ite"] {
        assert!(p33_3_is_cumulative_ending(ending));
    }
}

#[test]
fn p34_exhaustive_pin_parent_and_prefix_lists_match_the_source() {
    // P-34.1.1/.2, PDF pp. 345-347: P-34.1.1 displays 18 preferred or
    // preselected functional parents, but P-34.1.2's exhaustive retained-name
    // list has 17 entries because ethanedial is systematic (glyoxal is the
    // retained alternative).
    assert_eq!(P341_FUNCTIONAL_PARENT_COMPOUNDS.len(), 18);
    assert_eq!(
        P341_FUNCTIONAL_PARENT_COMPOUNDS
            .iter()
            .filter(|parent| {
                parent.name_basis == P341FunctionalParentNameBasis::RetainedOrPreselected
            })
            .count(),
        17
    );
    assert_eq!(
        P341_FUNCTIONAL_PARENT_COMPOUNDS
            .iter()
            .find(|parent| parent.retained_name == "ethanedial")
            .unwrap()
            .name_basis,
        P341FunctionalParentNameBasis::Systematic
    );
    for parent in P341_FUNCTIONAL_PARENT_COMPOUNDS {
        let parsed = name_to_structure(&NameInput {
            name: parent.retained_name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{}: {error:?}", parent.retained_name));
        assert_eq!(parsed.canonical_name, parent.retained_name);
        assert_eq!(
            structure_to_name(&parsed.graph, &preferred_options())
                .unwrap()
                .name,
            parent.retained_name
        );
    }

    // P-34.2.1/.2, PDF pp. 347-350: all 24 preferred prefixes are
    // independent rows. In particular, `(diaminomethylidene)amino` is not
    // merely an alternative spelling of `carbamimidoylamino`.
    assert_eq!(
        P342_PREFERRED_FUNCTIONAL_PARENT_SUBSTITUENT_PREFIXES.len(),
        24
    );
    let carbamimidoylamino = P342_PREFERRED_FUNCTIONAL_PARENT_SUBSTITUENT_PREFIXES
        .iter()
        .find(|entry| entry.preferred_prefix == "carbamimidoylamino")
        .unwrap();
    assert_eq!(carbamimidoylamino.alternative_names, ["guanidino"]);
    assert!(
        P342_PREFERRED_FUNCTIONAL_PARENT_SUBSTITUENT_PREFIXES
            .iter()
            .any(|entry| entry.preferred_prefix == "(diaminomethylidene)amino")
    );

    // P-34.2.4, PDF p. 350: the preselected list has exactly three rows.
    assert_eq!(P3424_PRESELECTED_SUBSTITUENT_PREFIXES.len(), 3);
    // Every P-34.2 row is a real free-valence graph, not merely an inventory
    // record. This also distinguishes constitutional/free-valence isomers
    // such as the eight printed formazan prefixes.
    for name in P342_PREFERRED_FUNCTIONAL_PARENT_SUBSTITUENT_PREFIXES
        .iter()
        .map(|entry| entry.preferred_prefix)
        .chain(
            P3424_PRESELECTED_SUBSTITUENT_PREFIXES
                .iter()
                .map(|entry| entry.preselected_prefix),
        )
    {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert!(
            parsed
                .graph
                .atoms
                .iter()
                .any(|atom| atom.radical != RadicalState::None),
            "{name} must preserve its free-valence site"
        );
        assert_eq!(
            structure_to_name(&parsed.graph, &preferred_options())
                .unwrap_or_else(|error| panic!("{name}: {error:?}"))
                .name,
            name
        );
    }
}

#[test]
fn p35_prefix_ast_executes_substitution_concatenation_and_mixed_construction() {
    // P-35.2.1-.3, PDF pp. 351-353: the three displayed simple-prefix
    // inventories are complete, including the same-atom azanylidyne formula.
    assert_eq!(P3521_RETAINED_TRADITIONAL_PREFIXES.len(), 25);
    assert_eq!(P3522_HYDRIDE_DERIVED_PREFIXES.len(), 17);
    assert_eq!(
        P3522_HYDRIDE_DERIVED_PREFIXES
            .iter()
            .find(|entry| entry.prefix == "azanylidyne")
            .unwrap()
            .formula,
        "≡N"
    );
    assert_eq!(P3523_FUNCTIONAL_PARENT_DERIVED_SIMPLE_PREFIXES.len(), 10);

    let compound = P35PrefixExpression {
        class: P351SubstitutivePrefixClass::Compound,
        operation: P35PrefixFormationOperation::Substitution,
        components: vec![
            P35PrefixComponent {
                text: "selanyl".into(),
                enclosure: P35PrefixEnclosure::None,
            },
            P35PrefixComponent {
                text: "sulfanyl".into(),
                enclosure: P35PrefixEnclosure::None,
            },
        ],
    };
    assert_eq!(compound.render().unwrap(), "selanylsulfanyl");

    let compound_concatenation = P35PrefixExpression {
        class: P351SubstitutivePrefixClass::Compound,
        operation: P35PrefixFormationOperation::Concatenation,
        components: vec![
            P35PrefixComponent {
                text: "pentyl".into(),
                enclosure: P35PrefixEnclosure::None,
            },
            P35PrefixComponent {
                text: "oxy".into(),
                enclosure: P35PrefixEnclosure::None,
            },
        ],
    };
    assert_eq!(compound_concatenation.render().unwrap(), "pentyloxy");

    let complex_substitution = P35PrefixExpression {
        class: P351SubstitutivePrefixClass::Complex,
        operation: P35PrefixFormationOperation::Substitution,
        components: vec![
            P35PrefixComponent {
                text: "selanylsulfanyl".into(),
                enclosure: P35PrefixEnclosure::Round,
            },
            P35PrefixComponent {
                text: "amino".into(),
                enclosure: P35PrefixEnclosure::None,
            },
        ],
    };
    assert_eq!(
        complex_substitution.render().unwrap(),
        "(selanylsulfanyl)amino"
    );

    let complex = P35PrefixExpression {
        class: P351SubstitutivePrefixClass::Complex,
        operation: P35PrefixFormationOperation::Concatenation,
        components: vec![
            P35PrefixComponent {
                text: "benzyloxy".into(),
                enclosure: P35PrefixEnclosure::Round,
            },
            P35PrefixComponent {
                text: "carbonyl".into(),
                enclosure: P35PrefixEnclosure::None,
            },
        ],
    };
    assert_eq!(complex.render().unwrap(), "(benzyloxy)carbonyl");

    let mixed = P35PrefixExpression {
        class: P351SubstitutivePrefixClass::Mixed,
        operation: P35PrefixFormationOperation::MixedSubstitutiveAndAdditive,
        components: vec![
            P35PrefixComponent {
                text: "ethoxysulfinyl".into(),
                enclosure: P35PrefixEnclosure::Round,
            },
            P35PrefixComponent {
                text: "amino".into(),
                enclosure: P35PrefixEnclosure::None,
            },
        ],
    };
    assert_eq!(mixed.render().unwrap(), "(ethoxysulfinyl)amino");

    // P-35.4.2/P-35.5.1, PDF p. 354: deeper constructions retain the
    // source's square and curly enclosure levels; these are semantic
    // boundaries, not interchangeable display decoration.
    let nested_complex = P35PrefixExpression {
        class: P351SubstitutivePrefixClass::Complex,
        operation: P35PrefixFormationOperation::Concatenation,
        components: vec![
            P35PrefixComponent {
                text: "(dimethoxyphosphoryl)oxy".into(),
                enclosure: P35PrefixEnclosure::Square,
            },
            P35PrefixComponent {
                text: "carbonothioyl".into(),
                enclosure: P35PrefixEnclosure::None,
            },
        ],
    };
    assert_eq!(
        nested_complex.render().unwrap(),
        "[(dimethoxyphosphoryl)oxy]carbonothioyl"
    );

    let nested_mixed = P35PrefixExpression {
        class: P351SubstitutivePrefixClass::Mixed,
        operation: P35PrefixFormationOperation::MixedSubstitutiveAndAdditive,
        components: vec![
            P35PrefixComponent {
                text: "[(acetyloxy)amino]sulfinyl".into(),
                enclosure: P35PrefixEnclosure::Curly,
            },
            P35PrefixComponent {
                text: "oxy".into(),
                enclosure: P35PrefixEnclosure::None,
            },
        ],
    };
    assert_eq!(
        nested_mixed.render().unwrap(),
        "{[(acetyloxy)amino]sulfinyl}oxy"
    );

    // P-35.1: the source explicitly distinguishes one connected -SSH
    // prefix (`disulfanyl`) from two separate -SH prefixes
    // (`bis(sulfanyl)`); prefix class alone cannot encode that distinction.
    assert_eq!(
        multiply_p35_prefix_with_semantics(
            "sulfanyl",
            P351SubstitutivePrefixClass::Simple,
            2,
            P351MultiplicitySemantics::ConnectedSimplePrefix,
        )
        .unwrap(),
        "disulfanyl"
    );
    assert_eq!(
        multiply_p35_prefix_with_semantics(
            "sulfanyl",
            P351SubstitutivePrefixClass::Simple,
            2,
            P351MultiplicitySemantics::RepeatedPrefixOccurrences,
        )
        .unwrap(),
        "bis(sulfanyl)"
    );
    // P-35.1 says `di`, `tri`, etc. and `bis`, `tris`, `tetrakis`, etc.;
    // it does not impose the old implementation's artificial limit of six.
    assert_eq!(
        multiply_p35_prefix("sulfanyl", P351SubstitutivePrefixClass::Simple, 7).unwrap(),
        "heptasulfanyl"
    );
    assert_eq!(
        multiply_p35_prefix("sulfanyl", P351SubstitutivePrefixClass::Complex, 7).unwrap(),
        "heptakis(sulfanyl)"
    );
}
