use std::cmp::Ordering;

use chemsema_nomenclature::english::fundamentals::Locant;
use chemsema_nomenclature::english::parse_p62_amine;
use chemsema_nomenclature::english::preferred::{
    FreeValence, FreeValenceOrder, MultiplicativeNameUse, P45_NAME_SELECTION_CRITERIA,
    P45NameSelectionCriterion, P45NameSelectionProfile, P45PrefixIsotopicUnit,
    P45PrefixSubstituent, P46Heteroatom, P46IsotopicUnit, P46NonstandardBondingAtom,
    P46PrincipalChainCriterion, P46PrincipalSubstituentChainProfile, P46SubstituentMethod,
    P451MultiplicativeCandidate, SubstituentLocant, compare_iupac_alphanumerical_names,
    compare_p45_1_multiplicative_candidates, compare_p45_name_selection_profiles,
    compare_p46_principal_chain_profiles, select_p45_1_multiplicative_candidate, select_p45_name,
    select_p46_principal_chain,
};
use chemsema_nomenclature::rules::{RuleDirection, RuleStatus, rule_record};
use chemsema_nomenclature::{
    NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure, structure_to_name,
};

fn verified(rule_id: &str, section: &str) {
    let record = rule_record(rule_id).expect("rule exists");
    assert_eq!(record.source_section, section);
    assert_eq!(record.status, RuleStatus::Verified);
    assert_eq!(record.direction, RuleDirection::Both);
}

fn extraction_artifact(rule_id: &str, section: &str) {
    let record = rule_record(rule_id).expect("rule exists");
    assert_eq!(record.source_section, section);
    assert_eq!(record.status, RuleStatus::ExtractionArtifact);
    assert_eq!(record.direction, RuleDirection::Both);
}

fn prefix(name: &str, locant: usize, citation_index: usize) -> P45PrefixSubstituent {
    P45PrefixSubstituent {
        name: name.into(),
        locant: Locant::Arabic(locant),
        citation_index,
        directly_attached_bonding_number: None,
        isotopic_units: Vec::new(),
        stereodescriptors: Vec::new(),
        hydro_or_dehydro: false,
    }
}

fn p45_name(name: &str, prefix_substituents: Vec<P45PrefixSubstituent>) -> P45NameSelectionProfile {
    P45NameSelectionProfile {
        name: name.into(),
        prefix_substituents,
    }
}

fn p46_chain(name: &str) -> P46PrincipalSubstituentChainProfile {
    P46PrincipalSubstituentChainProfile {
        name: name.into(),
        method: P46SubstituentMethod::AlkanylMethod2,
        skeletal_atoms: 5,
        heteroatoms: Vec::new(),
        multiple_bonds: 0,
        double_bonds: 0,
        multiple_bond_locants: Vec::new(),
        double_bond_locants: Vec::new(),
        free_valences: vec![FreeValence {
            locant: 2,
            order: FreeValenceOrder::Single,
        }],
        nonstandard_bonding_atoms: Vec::new(),
        substituents: Vec::new(),
        high_bonding_number_substituents: Vec::new(),
        isotopic_units: Vec::new(),
        z_double_bonds: 0,
        r_chirality_centers: 0,
    }
}

#[test]
fn evidence_v2_p_45_1_1() {
    verified("en.iupac2013.p-45.1.1", "P-45.1.1");
    let multiplicative = P451MultiplicativeCandidate {
        name: "oxybis(2-chlorobenzoic acid)".into(),
        name_use: MultiplicativeNameUse::Multiplicative,
        parent_is_alkane: false,
        identical_parent_count: 2,
        identical_linking_bonds: true,
        symmetrically_substituted_units: true,
        identical_substituent_locants: true,
        identical_configurations: true,
    };
    let substitutive = P451MultiplicativeCandidate {
        name: "carboxychlorophenoxybenzoic acid".into(),
        name_use: MultiplicativeNameUse::Substitutive,
        parent_is_alkane: false,
        identical_parent_count: 1,
        identical_linking_bonds: true,
        symmetrically_substituted_units: true,
        identical_substituent_locants: true,
        identical_configurations: true,
    };

    assert!(multiplicative.satisfies_p45_1_1());
    assert_eq!(
        compare_p45_1_multiplicative_candidates(
            &multiplicative,
            &substitutive,
            chemsema_nomenclature::english::preferred::P451Criterion::MultiplicativeOverSubstitutiveWhenAllowed,
        ),
        Ordering::Less
    );
    assert_eq!(
        select_p45_1_multiplicative_candidate(&[substitutive, multiplicative])
            .unwrap()
            .name,
        "oxybis(2-chlorobenzoic acid)"
    );
}

#[test]
fn evidence_v2_p_45_1_2() {
    verified("en.iupac2013.p-45.1.2", "P-45.1.2");
    let three = P451MultiplicativeCandidate {
        name: "triplied-parent".into(),
        name_use: MultiplicativeNameUse::Multiplicative,
        parent_is_alkane: false,
        identical_parent_count: 3,
        identical_linking_bonds: true,
        symmetrically_substituted_units: true,
        identical_substituent_locants: true,
        identical_configurations: true,
    };
    let two = P451MultiplicativeCandidate {
        name: "doubled-parent".into(),
        identical_parent_count: 2,
        ..three.clone()
    };
    assert_eq!(
        select_p45_1_multiplicative_candidate(&[two, three])
            .unwrap()
            .name,
        "triplied-parent"
    );
}

#[test]
fn p45_1_2_printed_trianiline_example_is_public_and_bidirectional() {
    let preferred = "4,4',4''-(ethene-1,1,2-triyl)trianiline";
    let parsed = name_to_structure(&NameInput {
        name: preferred.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    let named = structure_to_name(
        &parsed.graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(named.name, preferred);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-45.1.2")
    );
    let decompositions =
        chemsema_nomenclature::english::preferred::p45_1_discover_repeated_parent_decompositions(
            &parsed.graph,
        )
        .unwrap();
    assert_eq!(
        decompositions[0].occurrence_atom_ids.len(),
        3,
        "P-45.1.2 must discover the more numerous three-aniline decomposition from the graph"
    );

    assert!(
        name_to_structure(&NameInput {
            name: "4,4'-[2-(4-aminophenyl)ethene-1,1-diyl]dianiline".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err()
    );
    let rejected = parse_p62_amine("4,4'-[2-(4-aminophenyl)ethene-1,1-diyl]dianiline").unwrap_err();
    assert!(format!("{rejected:?}").contains("P-45.1.2"));
}

#[test]
fn p46_heterogeneous_principal_chain_runs_through_public_graph_naming() {
    let preferred = "2,5,8,11-tetraoxatetradecan-14-yl";
    let parsed = name_to_structure(&NameInput {
        name: preferred.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    let named = structure_to_name(
        &parsed.graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(named.name, preferred);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-46.1")
    );
}

#[test]
fn p46_multivalent_free_valences_run_through_public_graph_naming() {
    for preferred in ["propane-1,3-diyl", "ethan-1-yl-2-ylidene"] {
        let parsed = name_to_structure(&NameInput {
            name: preferred.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap();
        assert_eq!(named.name, preferred);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-46.1")
        );
    }
}

#[test]
fn p46_hydroxy_compound_prefix_is_public_and_bidirectional() {
    let preferred = "1-hydroxypentan-3-yl";
    let parsed = name_to_structure(&NameInput {
        name: preferred.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    let named = structure_to_name(
        &parsed.graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(named.name, preferred);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-46.1")
    );
}

#[test]
fn p46_printed_phosphanyl_compound_prefixes_are_public_and_bidirectional() {
    for preferred in [
        "2-(λ5-phosphanyl)-6-phosphanylheptan-4-yl",
        "5-(λ5-phosphanyl)-2,3-bis(phosphanyl)heptan-4-yl",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: preferred.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap();
        assert_eq!(named.name, preferred);
    }
}

#[test]
fn p46_printed_nested_compound_prefixes_are_public_and_bidirectional() {
    for preferred in [
        "6,7-dichloro-5-(2-chloropropyl)octan-2-yl",
        "4-hydroxy-3-(2-hydroxyethyl)pentan-2-yl",
        "1-(18O)hydroxy-3-hydroxypropan-2-yl",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: preferred.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap();
        assert_eq!(named.name, preferred);
    }
}

#[test]
fn p46_isotopically_modified_chain_is_public_and_bidirectional() {
    let preferred = "[1-14C]butan-2-yl";
    let parsed = name_to_structure(&NameInput {
        name: preferred.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    let named = structure_to_name(
        &parsed.graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(named.name, preferred);
}

#[test]
fn p46_repeated_isotope_labels_remain_one_counted_descriptor() {
    let preferred = "[1-2H2]butan-2-yl";
    let parsed = name_to_structure(&NameInput {
        name: preferred.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    let named = structure_to_name(
        &parsed.graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(named.name, preferred);
}

#[test]
fn p46_printed_embedded_chain_isotope_descriptor_is_bidirectional() {
    let preferred = "3-methyl[4-2H1]butyl";
    let parsed = name_to_structure(&NameInput {
        name: preferred.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    let direct = chemsema_nomenclature::english::name_isotopic_compound(&parsed.graph)
        .unwrap_or_else(|error| panic!("direct isotope naming failed: {error:?}"));
    assert_eq!(direct.name, preferred);
    let named = structure_to_name(
        &parsed.graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(named.name, preferred, "{:#?}", named.decisions);
}

#[test]
fn p46_printed_unsaturated_prefixes_are_public_and_bidirectional() {
    for preferred in [
        "but-1-en-2-yl",
        "hept-1-en-4-ylidene",
        "4-ethylhexa-1,4-dien-3-yl",
        "hepta-1,5-dien-4-yl",
        "5-(prop-2-en-1-yl)octa-1,6-dien-3-yl",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: preferred.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap();
        assert_eq!(named.name, preferred);
    }
}

#[test]
fn p46_0_through_p46_1_4_printed_preferred_prefixes_are_bidirectional() {
    let mut failures = Vec::new();
    for preferred in [
        "7-propyl-2,4,6,8-tetrasilanonan-1-yl",
        "pentan-2-ylidene",
        "but-1-en-2-yl",
        "4-methylhexan-2-yl",
        "1-(silylsulfanyl)disiloxanyl",
        "5-{[(ethylsilyl)methyl]silyl}-2,6-dioxa-4,9-disiladecan-1-yl",
        "hept-1-en-4-ylidene",
        "4-ethylhexa-1,4-dien-3-yl",
    ] {
        let parsed = match name_to_structure(&NameInput {
            name: preferred.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        }) {
            Ok(parsed) => parsed,
            Err(error) => {
                failures.push(format!("{preferred}: parse {error:?}"));
                continue;
            }
        };
        let named = match structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        ) {
            Ok(named) => named,
            Err(error) => {
                failures.push(format!("{preferred}: name {error:?}"));
                continue;
            }
        };
        if named.name != preferred {
            failures.push(format!(
                "{preferred}: canonicalized as {} via {:#?}",
                named.name, named.decisions
            ));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n\n"));
}

#[test]
fn p46_1_5_through_p46_1_13_all_printed_preferred_prefixes_are_bidirectional() {
    let mut failures = Vec::new();
    for preferred in [
        "5-{[(methoxymethyl)sulfanyl]methyl}-4,9-dioxa-2,7λ4-dithiadecan-1-yl",
        "5-({[(methylsulfanyl)methyl]-λ6-sulfanyl}methyl)-4-oxa-2λ4,7λ4,9λ4-trithiadecan-1-yl",
        "5-({[(methyl-λ6-sulfanyl)methyl]-λ4-sulfanyl}methyl)-4-oxa-2λ4,7λ6,9λ6-trithiadecan-1-yl",
        "10-(1,3,5,7-tetrasilanonan-1-yl)-2,5,7,9-tetrasilaundecan-11-yl",
        "2-{[({[(butylsilyl)methyl]silyl}methoxy)methyl]sulfanyl}-3-oxa-5-thia-7,9-disilatridecan-1-yl",
        "5-{[(methylsilyl)ylomethyl]silyl}-2,4,6,8,10-pentasilatetradecan-13-yl-1-ylidene",
        "5-{[(diylomethylsilyl)methyl]silyl}-2,4,6,8,10-pentasilatetradecane-1,13-diyl",
        "hepta-1,5-dien-4-yl",
        "5-(prop-2-en-1-yl)octa-1,6-dien-3-yl",
        "5-({[2-(methyl-λ6-sulfanyl)ethyl]sulfanyl}methyl)-4-oxa-2λ4,7λ4,10-trithiaundecan-1-yl",
        "5-({[(methyl-λ6-sulfanyl)methyl]-λ4-sulfanyl}methyl)-4-oxa-2λ4,7λ6,9λ4-trithiadecan-1-yl",
        "1-hydroxypropan-2-yl",
        "6,7-dichloro-5-(2-chloropropyl)octan-2-yl",
        "2-(λ5-phosphanyl)-6-phosphanylheptan-4-yl",
        "5-(λ5-phosphanyl)-2,3-bis(phosphanyl)heptan-4-yl",
        "1,4-dihydroxypentan-3-yl",
        "1-bromo-4-methylpentan-3-yl",
        "4-hydroxy-3-(2-hydroxyethyl)pentan-2-yl",
        "2,5-bis(λ5-phosphanyl)-3,6-bis(phosphanyl)heptan-4-yl",
        "2-bromo-4-chloropentan-3-yl",
        "5-ethyl-7-methylnonan-3-yl",
    ] {
        let parsed = match name_to_structure(&NameInput {
            name: preferred.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        }) {
            Ok(parsed) => parsed,
            Err(error) => {
                failures.push(format!("{preferred}: parse {error:?}"));
                continue;
            }
        };
        match structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        ) {
            Ok(named) if named.name == preferred => {}
            Ok(named) => failures.push(format!(
                "{preferred}: canonicalized as {} via {:#?}",
                named.name, named.decisions
            )),
            Err(error) => failures.push(format!("{preferred}: name {error:?}")),
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n\n"));
}

#[test]
fn p46_printed_stereogenic_prefixes_are_public_and_bidirectional() {
    for preferred in [
        "(2Z,5E)-4-methylhepta-2,5-dien-4-yl",
        "(2R,8S)-2,8-dichloro-5-methylnonan-5-yl",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: preferred.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{preferred}: {error:?}"));
        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|error| panic!("{preferred}: {error:?}"));
        assert_eq!(named.name, preferred);
    }
}

#[test]
fn p46_3_2_attachment_context_is_public_and_bidirectional() {
    let preferred = "[(2R,5s,8S)-2,8-dichloro-5-methylnonan-5-yl]trimethylsilane";
    let parsed = name_to_structure(&NameInput {
        name: preferred.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap_or_else(|error| panic!("{preferred}: {error:?}"));
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-46.3.2")
    );
    let named = structure_to_name(
        &parsed.graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap_or_else(|error| panic!("{preferred}: {error:?}"));
    assert_eq!(named.name, preferred);

    // P-46.3.2 explicitly says that C-5 has no descriptor while the
    // substituent is free because its fourth ligand is not yet known.
    assert!(
        name_to_structure(&NameInput {
            name: "(2R,5s,8S)-2,8-dichloro-5-methylnonan-5-yl".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err()
    );
}

#[test]
fn p46_3_1_attachment_context_is_public_and_bidirectional() {
    let preferred = "[(2Z,4R,5E)-4-methylhepta-2,5-dien-4-yl]siline";
    let parsed = name_to_structure(&NameInput {
        name: preferred.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap_or_else(|error| panic!("{preferred}: {error:?}"));
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-46.3.1")
    );
    let named = structure_to_name(
        &parsed.graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap_or_else(|error| panic!("{preferred}: {error:?}"));
    assert_eq!(named.name, preferred);

    assert!(
        name_to_structure(&NameInput {
            name: "(2Z,4R,5E)-4-methylhepta-2,5-dien-4-yl".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err()
    );
}

#[test]
fn evidence_v2_p_45_2_1() {
    verified("en.iupac2013.p-45.2.1", "P-45.2.1");
    let more_prefixes = p45_name(
        "more-prefix-parent",
        vec![prefix("amino", 2, 0), prefix("methyl", 4, 1)],
    );
    let fewer_prefixes = p45_name("fewer-prefix-parent", vec![prefix("methylamino", 2, 0)]);
    assert_eq!(
        compare_p45_name_selection_profiles(
            &more_prefixes,
            &fewer_prefixes,
            P45NameSelectionCriterion::MaximumPrefixSubstituents,
        ),
        Ordering::Less
    );
    assert_eq!(
        select_p45_name(
            &[fewer_prefixes, more_prefixes],
            &[P45NameSelectionCriterion::MaximumPrefixSubstituents]
        )
        .unwrap()
        .name,
        "more-prefix-parent"
    );
}

#[test]
fn evidence_v2_p_45_2_2() {
    verified("en.iupac2013.p-45.2.2", "P-45.2.2");
    let low = p45_name(
        "low-prefix-locants",
        vec![prefix("amino", 2, 0), prefix("methyl", 5, 1)],
    );
    let high = p45_name(
        "high-prefix-locants",
        vec![prefix("amino", 2, 0), prefix("methyl", 7, 1)],
    );
    assert_eq!(
        compare_p45_name_selection_profiles(
            &low,
            &high,
            P45NameSelectionCriterion::LowerPrefixSubstituentLocants,
        ),
        Ordering::Less
    );
}

#[test]
fn evidence_v2_p_45_2_3() {
    verified("en.iupac2013.p-45.2.3", "P-45.2.3");
    let citation_low = p45_name(
        "citation-low",
        vec![
            prefix("chloro", 3, 0),
            prefix("sulfanyl", 7, 1),
            prefix("nitro", 4, 2),
        ],
    );
    let citation_high = p45_name(
        "citation-high",
        vec![
            prefix("chloro", 4, 0),
            prefix("sulfanyl", 7, 1),
            prefix("nitro", 3, 2),
        ],
    );
    assert_eq!(
        compare_p45_name_selection_profiles(
            &citation_low,
            &citation_high,
            P45NameSelectionCriterion::LowerPrefixSubstituentLocantsInCitationOrder,
        ),
        Ordering::Less
    );
}

#[test]
fn evidence_v2_p_45_3_1() {
    verified("en.iupac2013.p-45.3.1", "P-45.3.1");
    let mut high_bond = prefix("lambda6-sulfanyl", 3, 0);
    high_bond.directly_attached_bonding_number = Some(6);
    let mut normal = prefix("lambda4-sulfanylmethyl", 2, 1);
    normal.directly_attached_bonding_number = Some(4);
    let preferred = p45_name("higher-bonding-prefix-on-parent", vec![high_bond, normal]);
    let mut embedded_high = prefix("lambda6-sulfanylmethyl", 2, 0);
    // The lambda-6 atom is internal to this compound prefix; its directly
    // attached atom has no nonstandard bonding number. It still remains a
    // P-45.2 prefix and must not be disguised as hydro/dehydro.
    embedded_high.directly_attached_bonding_number = None;
    let other = p45_name("higher-bonding-prefix-embedded", vec![embedded_high]);

    assert_eq!(
        compare_p45_name_selection_profiles(
            &preferred,
            &other,
            P45NameSelectionCriterion::MaximumHigherBondingNumberPrefixes,
        ),
        Ordering::Less
    );
}

#[test]
fn evidence_v2_p_45_3_2() {
    verified("en.iupac2013.p-45.3.2", "P-45.3.2");
    let mut low = prefix("lambda5-diphosphan", 1, 0);
    low.directly_attached_bonding_number = Some(5);
    let mut high = prefix("lambda5-diphosphan", 2, 0);
    high.directly_attached_bonding_number = Some(5);
    assert_eq!(
        compare_p45_name_selection_profiles(
            &p45_name("low-higher-bonding-locant", vec![low]),
            &p45_name("high-higher-bonding-locant", vec![high]),
            P45NameSelectionCriterion::LowerHigherBondingNumberPrefixLocants,
        ),
        Ordering::Less
    );
}

#[test]
fn evidence_v2_p_45_4_1() {
    verified("en.iupac2013.p-45.4.1", "P-45.4.1");
    let mut low = prefix("81Br-bromo", 2, 0);
    low.isotopic_units = vec![P45PrefixIsotopicUnit {
        atomic_number: 35,
        mass_number: 81,
    }];
    let mut high = low.clone();
    high.locant = Locant::Arabic(5);
    assert_eq!(
        compare_p45_name_selection_profiles(
            &p45_name("low-isotope-prefix-locant", vec![low]),
            &p45_name("high-isotope-prefix-locant", vec![high]),
            P45NameSelectionCriterion::LowestIsotopicallyModifiedPrefixLocants,
        ),
        Ordering::Less
    );
}

#[test]
fn evidence_v2_p_45_4_2() {
    verified("en.iupac2013.p-45.4.2", "P-45.4.2");
    let mut oxygen_low = prefix("18O-methoxy", 1, 0);
    oxygen_low.isotopic_units = vec![P45PrefixIsotopicUnit {
        atomic_number: 8,
        mass_number: 18,
    }];
    let mut carbon_low = prefix("13C-methoxy", 2, 1);
    carbon_low.isotopic_units = vec![P45PrefixIsotopicUnit {
        atomic_number: 6,
        mass_number: 13,
    }];
    let mut oxygen_high = oxygen_low.clone();
    oxygen_high.locant = Locant::Arabic(2);
    let mut carbon_high = carbon_low.clone();
    carbon_high.locant = Locant::Arabic(1);
    assert_eq!(
        compare_p45_name_selection_profiles(
            &p45_name(
                "higher-atomic-number-nuclide-low",
                vec![oxygen_low, carbon_low]
            ),
            &p45_name(
                "higher-atomic-number-nuclide-high",
                vec![oxygen_high, carbon_high]
            ),
            P45NameSelectionCriterion::LowestHigherAtomicNumberNuclidePrefixLocants,
        ),
        Ordering::Less
    );
}

#[test]
fn evidence_v2_p_45_4_3() {
    verified("en.iupac2013.p-45.4.3", "P-45.4.3");
    let mut c14_low = prefix("14C-ethyl", 2, 0);
    c14_low.isotopic_units = vec![P45PrefixIsotopicUnit {
        atomic_number: 6,
        mass_number: 14,
    }];
    let mut c13_low = prefix("13C-ethyl", 4, 1);
    c13_low.isotopic_units = vec![P45PrefixIsotopicUnit {
        atomic_number: 6,
        mass_number: 13,
    }];
    let mut c14_high = c14_low.clone();
    c14_high.locant = Locant::Arabic(4);
    let mut c13_high = c13_low.clone();
    c13_high.locant = Locant::Arabic(2);
    assert_eq!(
        compare_p45_name_selection_profiles(
            &p45_name("higher-mass-number-nuclide-low", vec![c14_low, c13_low]),
            &p45_name("higher-mass-number-nuclide-high", vec![c14_high, c13_high]),
            P45NameSelectionCriterion::LowestHigherMassNumberNuclidePrefixLocants,
        ),
        Ordering::Less
    );
}

#[test]
fn evidence_v2_p_45_5_actual_source_heading_and_comparator() {
    // PDF417 contains P-45.5, without the old extracted .1 heading.
    // The real mapped consumer remains partial outside its declared domain.
    let record=rule_record("en.iupac2013.p45.5").unwrap();
    assert_eq!(record.source_section,"P-45.5");
    assert_eq!(record.status,RuleStatus::PartiallyImplemented);
    assert_eq!(
        compare_p45_name_selection_profiles(
            &p45_name("2-bromo-4-chloro-N-(2,4-dibromophenyl)aniline", vec![]),
            &p45_name("2,4-dibromo-N-(2-bromo-4-chlorophenyl)aniline", vec![]),
            P45NameSelectionCriterion::EarlierAlphanumericalName,
        ),
        Ordering::Less
    );
}

#[test]
fn evidence_v2_p_45_extraction_artifact_sections_are_not_verified_rules() {
    extraction_artifact("en.iupac2013.p45.5.1", "P-45.5.1");
    extraction_artifact("en.iupac2013.p-45.5.1", "P-45.5.1");
    extraction_artifact("en.iupac2013.p-45.5.2", "P-45.5.2");
    extraction_artifact("en.iupac2013.p-45.6.4", "P-45.6.4");
}

#[test]
fn evidence_v2_p_45_6_1() {
    verified("en.iupac2013.p-45.6.1", "P-45.6.1");
    assert!(
        P45_NAME_SELECTION_CRITERIA
            .contains(&P45NameSelectionCriterion::AlphabeticStereochemicalDescriptorRBeforeS)
    );
}

#[test]
fn evidence_v2_p_45_6_2() {
    verified("en.iupac2013.p-45.6.2", "P-45.6.2");
    let mut r = prefix("butan-2-yl", 1, 0);
    r.stereodescriptors = vec!["R"];
    let mut s = r.clone();
    s.stereodescriptors = vec!["S"];
    assert_eq!(
        compare_p45_name_selection_profiles(
            &p45_name("R-before-S", vec![r]),
            &p45_name("S-after-R", vec![s]),
            P45NameSelectionCriterion::AlphabeticStereochemicalDescriptorRBeforeS,
        ),
        Ordering::Less
    );
}

#[test]
fn evidence_v2_p_45_6_3() {
    verified("en.iupac2013.p-45.6.3", "P-45.6.3");
    let mut r = prefix("1-bromoethyl", 1, 0);
    r.stereodescriptors = vec!["R"];
    let mut s = r.clone();
    s.stereodescriptors = vec!["S"];
    assert_eq!(
        select_p45_name(
            &[
                p45_name("1-[(1S)-1-bromoethyl]", vec![s]),
                p45_name("1-[(1R)-1-bromoethyl]", vec![r]),
            ],
            &[P45NameSelectionCriterion::AlphabeticStereochemicalDescriptorRBeforeS]
        )
        .unwrap()
        .name,
        "1-[(1R)-1-bromoethyl]"
    );

    let mut rs = prefix("dichlorobutyl", 1, 0);
    rs.stereodescriptors = vec!["R", "S"];
    let mut sr = rs.clone();
    sr.stereodescriptors = vec!["S", "R"];
    assert_eq!(
        compare_p45_name_selection_profiles(
            &p45_name("R-S sequence", vec![rs]),
            &p45_name("S-R sequence", vec![sr]),
            P45NameSelectionCriterion::AlphabeticStereochemicalDescriptorRBeforeS,
        ),
        Ordering::Less
    );
}

#[test]
fn evidence_v2_p_46_0() {
    verified("en.iupac2013.p-46.0", "P-46.0");
    let mut alkyl = p46_chain("1-methylpentan-1-yl");
    alkyl.skeletal_atoms = 5;
    let mut alkanyl = p46_chain("hexan-2-yl");
    alkanyl.skeletal_atoms = 6;
    assert_eq!(
        select_p46_principal_chain(
            &[alkyl, alkanyl],
            &[P46PrincipalChainCriterion::GreaterSkeletalAtoms]
        )
        .unwrap()
        .name,
        "hexan-2-yl"
    );
}

#[test]
fn evidence_v2_p_46_1_1() {
    verified("en.iupac2013.p-46.1.1", "P-46.1.1");
    let mut tetra = p46_chain("tetrasilanonan-1-yl");
    tetra.heteroatoms = vec![
        P46Heteroatom {
            locant: 2,
            atomic_number: 14,
        },
        P46Heteroatom {
            locant: 4,
            atomic_number: 14,
        },
        P46Heteroatom {
            locant: 6,
            atomic_number: 14,
        },
        P46Heteroatom {
            locant: 8,
            atomic_number: 14,
        },
    ];
    let mut tri = p46_chain("trisiladecan-1-yl");
    tri.heteroatoms = tetra.heteroatoms[..3].to_vec();
    assert_eq!(
        compare_p46_principal_chain_profiles(
            &tetra,
            &tri,
            P46PrincipalChainCriterion::GreaterHeteroatomsMethod2Only,
        ),
        Ordering::Less
    );
}

#[test]
fn evidence_v2_p_46_1_2() {
    verified("en.iupac2013.p-46.1.2", "P-46.1.2");
    let mut pentylidene = p46_chain("pentan-2-ylidene");
    pentylidene.skeletal_atoms = 5;
    let mut butylidene = p46_chain("1-methylbutylidene");
    butylidene.skeletal_atoms = 4;
    assert_eq!(
        select_p46_principal_chain(
            &[butylidene, pentylidene],
            &[P46PrincipalChainCriterion::GreaterSkeletalAtoms]
        )
        .unwrap()
        .name,
        "pentan-2-ylidene"
    );
}

#[test]
fn evidence_v2_p_46_1_3() {
    verified("en.iupac2013.p-46.1.3", "P-46.1.3");
    let mut oxygen = p46_chain("silylsulfanyl-disiloxanyl");
    oxygen.heteroatoms = vec![P46Heteroatom {
        locant: 1,
        atomic_number: 8,
    }];
    let mut sulfur = p46_chain("silyloxy-disilathianyl");
    sulfur.heteroatoms = vec![P46Heteroatom {
        locant: 1,
        atomic_number: 16,
    }];
    assert_eq!(
        compare_p46_principal_chain_profiles(
            &oxygen,
            &sulfur,
            P46PrincipalChainCriterion::GreaterSeniorHeteroatoms,
        ),
        Ordering::Less
    );
}

#[test]
fn evidence_v2_p_46_1_4() {
    verified("en.iupac2013.p-46.1.4", "P-46.1.4");
    let mut diene = p46_chain("4-ethylhexa-1,4-dien-3-yl");
    diene.multiple_bonds = 2;
    diene.double_bonds = 2;
    let mut ene = p46_chain("1-ethenyl-2-ethylbut-2-en-1-yl");
    ene.multiple_bonds = 1;
    ene.double_bonds = 1;
    assert_eq!(
        compare_p46_principal_chain_profiles(
            &diene,
            &ene,
            P46PrincipalChainCriterion::GreaterMultipleBondsThenDoubleBonds,
        ),
        Ordering::Less
    );
}

#[test]
fn evidence_v2_p_46_1_5() {
    verified("en.iupac2013.p-46.1.5", "P-46.1.5");
    let mut three = p46_chain("three-nonstandard");
    three.nonstandard_bonding_atoms = vec![
        P46NonstandardBondingAtom {
            locant: 2,
            bonding_number: 4,
        },
        P46NonstandardBondingAtom {
            locant: 7,
            bonding_number: 6,
        },
        P46NonstandardBondingAtom {
            locant: 9,
            bonding_number: 6,
        },
    ];
    let mut two = p46_chain("two-nonstandard");
    two.nonstandard_bonding_atoms = three.nonstandard_bonding_atoms[..2].to_vec();
    assert_eq!(
        compare_p46_principal_chain_profiles(
            &three,
            &two,
            P46PrincipalChainCriterion::GreaterNonstandardBondingAtomsThenHigherBondingNumber,
        ),
        Ordering::Less
    );
}

#[test]
fn evidence_v2_p_46_1_6() {
    verified("en.iupac2013.p-46.1.6", "P-46.1.6");
    let mut low = p46_chain("low-heteroatom-locants");
    low.heteroatoms = vec![
        P46Heteroatom {
            locant: 2,
            atomic_number: 14,
        },
        P46Heteroatom {
            locant: 5,
            atomic_number: 14,
        },
    ];
    let mut high = p46_chain("high-heteroatom-locants");
    high.heteroatoms = vec![
        P46Heteroatom {
            locant: 3,
            atomic_number: 14,
        },
        P46Heteroatom {
            locant: 5,
            atomic_number: 14,
        },
    ];
    assert_eq!(
        compare_p46_principal_chain_profiles(
            &low,
            &high,
            P46PrincipalChainCriterion::LowestHeteroatomLocantsMethod2Only,
        ),
        Ordering::Less
    );
}

#[test]
fn evidence_v2_p_46_1_7() {
    verified("en.iupac2013.p-46.1.7", "P-46.1.7");
    let mut o_low = p46_chain("3-oxa-5-thia");
    o_low.heteroatoms = vec![
        P46Heteroatom {
            locant: 3,
            atomic_number: 8,
        },
        P46Heteroatom {
            locant: 5,
            atomic_number: 16,
        },
    ];
    let mut o_high = p46_chain("5-oxa-3-thia");
    o_high.heteroatoms = vec![
        P46Heteroatom {
            locant: 5,
            atomic_number: 8,
        },
        P46Heteroatom {
            locant: 3,
            atomic_number: 16,
        },
    ];
    assert_eq!(
        compare_p46_principal_chain_profiles(
            &o_low,
            &o_high,
            P46PrincipalChainCriterion::LowestSeniorHeteroatomLocantsMethod2Only,
        ),
        Ordering::Less
    );
}

#[test]
fn evidence_v2_p_46_1_8() {
    verified("en.iupac2013.p-46.1.8", "P-46.1.8");
    let mut low_yl = p46_chain("low-yl");
    low_yl.free_valences = vec![
        chemsema_nomenclature::english::preferred::FreeValence {
            locant: 1,
            order: chemsema_nomenclature::english::preferred::FreeValenceOrder::Single,
        },
        chemsema_nomenclature::english::preferred::FreeValence {
            locant: 13,
            order: chemsema_nomenclature::english::preferred::FreeValenceOrder::Double,
        },
    ];
    let mut high_yl = p46_chain("high-yl");
    high_yl.free_valences = vec![
        chemsema_nomenclature::english::preferred::FreeValence {
            locant: 13,
            order: chemsema_nomenclature::english::preferred::FreeValenceOrder::Single,
        },
        chemsema_nomenclature::english::preferred::FreeValence {
            locant: 1,
            order: chemsema_nomenclature::english::preferred::FreeValenceOrder::Double,
        },
    ];
    assert_eq!(
        compare_p46_principal_chain_profiles(
            &low_yl,
            &high_yl,
            P46PrincipalChainCriterion::LowestFreeValenceLocantsYlYlideneYlidyne,
        ),
        Ordering::Less
    );
}

#[test]
fn evidence_v2_p_46_1_9() {
    verified("en.iupac2013.p-46.1.9", "P-46.1.9");
    let mut low = p46_chain("hepta-1,5-dien-4-yl");
    low.multiple_bond_locants = vec![1, 5];
    low.double_bond_locants = vec![1, 5];
    let mut high = p46_chain("compound-enyl");
    high.multiple_bond_locants = vec![2, 6];
    high.double_bond_locants = vec![2, 6];
    assert_eq!(
        compare_p46_principal_chain_profiles(
            &low,
            &high,
            P46PrincipalChainCriterion::LowestMultipleBondLocantsThenDoubleBondLocants,
        ),
        Ordering::Less
    );
}

#[test]
fn evidence_v2_p_46_1_10() {
    verified("en.iupac2013.p-46.1.10", "P-46.1.10");
    let mut low = p46_chain("low-nonstandard-locants");
    low.nonstandard_bonding_atoms = vec![
        P46NonstandardBondingAtom {
            locant: 2,
            bonding_number: 4,
        },
        P46NonstandardBondingAtom {
            locant: 7,
            bonding_number: 6,
        },
    ];
    let mut high = p46_chain("high-nonstandard-locants");
    high.nonstandard_bonding_atoms = vec![
        P46NonstandardBondingAtom {
            locant: 2,
            bonding_number: 4,
        },
        P46NonstandardBondingAtom {
            locant: 9,
            bonding_number: 6,
        },
    ];
    assert_eq!(
        compare_p46_principal_chain_profiles(
            &low,
            &high,
            P46PrincipalChainCriterion::LowestNonstandardBondingAtomLocantsThenHigherBondingNumber,
        ),
        Ordering::Less
    );

    let mut lambda_six = p46_chain("lambda-six");
    lambda_six.nonstandard_bonding_atoms = vec![P46NonstandardBondingAtom {
        locant: 2,
        bonding_number: 6,
    }];
    let mut lambda_four = p46_chain("lambda-four");
    lambda_four.nonstandard_bonding_atoms = vec![P46NonstandardBondingAtom {
        locant: 2,
        bonding_number: 4,
    }];
    assert_eq!(
        compare_p46_principal_chain_profiles(
            &lambda_six,
            &lambda_four,
            P46PrincipalChainCriterion::LowestNonstandardBondingAtomLocantsThenHigherBondingNumber,
        ),
        Ordering::Less
    );
}

#[test]
fn evidence_v2_p_46_1_11() {
    verified("en.iupac2013.p-46.1.11", "P-46.1.11");
    let mut more = p46_chain("1-hydroxypropan-2-yl");
    more.substituents = vec![SubstituentLocant {
        name: "hydroxy".into(),
        locant: 1,
    }];
    let fewer = p46_chain("1-(hydroxymethyl)ethyl");
    assert_eq!(
        compare_p46_principal_chain_profiles(
            &more,
            &fewer,
            P46PrincipalChainCriterion::GreatestSubstituentCount,
        ),
        Ordering::Less
    );

    let mut two_lambda_five = p46_chain("two-lambda-five");
    two_lambda_five.high_bonding_number_substituents = vec![
        P46NonstandardBondingAtom {
            locant: 2,
            bonding_number: 5,
        },
        P46NonstandardBondingAtom {
            locant: 5,
            bonding_number: 5,
        },
    ];
    let mut one_lambda_five = p46_chain("one-lambda-five");
    one_lambda_five.high_bonding_number_substituents = vec![
        P46NonstandardBondingAtom {
            locant: 1,
            bonding_number: 5,
        },
        P46NonstandardBondingAtom {
            locant: 3,
            bonding_number: 3,
        },
    ];
    assert_eq!(
        compare_p46_principal_chain_profiles(
            &two_lambda_five,
            &one_lambda_five,
            P46PrincipalChainCriterion::GreatestHighestBondingNumberSubstituentCount,
        ),
        Ordering::Less
    );
}

#[test]
fn evidence_v2_p_46_1_12() {
    verified("en.iupac2013.p-46.1.12", "P-46.1.12");
    let mut low = p46_chain("1,4-dihydroxypentan-3-yl");
    low.substituents = vec![
        SubstituentLocant {
            name: "hydroxy".into(),
            locant: 1,
        },
        SubstituentLocant {
            name: "hydroxy".into(),
            locant: 4,
        },
    ];
    let mut high = p46_chain("2,5-dihydroxypentan-3-yl");
    high.substituents = vec![
        SubstituentLocant {
            name: "hydroxy".into(),
            locant: 2,
        },
        SubstituentLocant {
            name: "hydroxy".into(),
            locant: 5,
        },
    ];
    assert_eq!(
        compare_p46_principal_chain_profiles(
            &low,
            &high,
            P46PrincipalChainCriterion::LowestSubstituentLocants,
        ),
        Ordering::Less
    );

    let mut low_high_bonding = p46_chain("low-high-bonding");
    low_high_bonding.high_bonding_number_substituents = vec![
        P46NonstandardBondingAtom {
            locant: 2,
            bonding_number: 5,
        },
        P46NonstandardBondingAtom {
            locant: 5,
            bonding_number: 5,
        },
    ];
    let mut high_high_bonding = p46_chain("high-high-bonding");
    high_high_bonding.high_bonding_number_substituents = vec![
        P46NonstandardBondingAtom {
            locant: 3,
            bonding_number: 5,
        },
        P46NonstandardBondingAtom {
            locant: 6,
            bonding_number: 5,
        },
    ];
    assert_eq!(
        compare_p46_principal_chain_profiles(
            &low_high_bonding,
            &high_high_bonding,
            P46PrincipalChainCriterion::LowestHighestBondingNumberSubstituentLocantsMethod2Only,
        ),
        Ordering::Less
    );
}

#[test]
fn evidence_v2_p_46_1_13() {
    verified("en.iupac2013.p-46.1.13", "P-46.1.13");
    let mut bromo_low = p46_chain("2-bromo-4-chloropentan-3-yl");
    bromo_low.substituents = vec![
        SubstituentLocant {
            name: "bromo".into(),
            locant: 2,
        },
        SubstituentLocant {
            name: "chloro".into(),
            locant: 4,
        },
    ];
    let mut bromo_high = p46_chain("4-bromo-2-chloropentan-3-yl");
    bromo_high.substituents = vec![
        SubstituentLocant {
            name: "bromo".into(),
            locant: 4,
        },
        SubstituentLocant {
            name: "chloro".into(),
            locant: 2,
        },
    ];
    assert_eq!(
        compare_p46_principal_chain_profiles(
            &bromo_low,
            &bromo_high,
            P46PrincipalChainCriterion::LowestLocantsForAlphabeticallyEarlierSubstituents,
        ),
        Ordering::Less
    );

    let mut lower_for_two = p46_chain("lower-for-2-methylbutyl");
    lower_for_two.substituents = vec![
        SubstituentLocant {
            name: "2-methylbutyl".into(),
            locant: 2,
        },
        SubstituentLocant {
            name: "3-methylbutyl".into(),
            locant: 4,
        },
    ];
    let mut lower_for_three = p46_chain("lower-for-3-methylbutyl");
    lower_for_three.substituents = vec![
        SubstituentLocant {
            name: "2-methylbutyl".into(),
            locant: 4,
        },
        SubstituentLocant {
            name: "3-methylbutyl".into(),
            locant: 2,
        },
    ];
    assert_eq!(
        compare_p46_principal_chain_profiles(
            &lower_for_two,
            &lower_for_three,
            P46PrincipalChainCriterion::LowestLocantsForAlphabeticallyEarlierSubstituents,
        ),
        Ordering::Less
    );
}

#[test]
fn evidence_v2_p_46_2_1() {
    verified("en.iupac2013.p-46.2.1", "P-46.2.1");
    let mut two = p46_chain("two-isotopic-atoms");
    two.isotopic_units = vec![
        P46IsotopicUnit {
            locant: 3,
            atomic_number: 1,
            mass_number: 2,
            modified_substituent_group: None,
        },
        P46IsotopicUnit {
            locant: 4,
            atomic_number: 6,
            mass_number: 14,
            modified_substituent_group: None,
        },
    ];
    let mut one = p46_chain("one-isotopic-atom");
    one.isotopic_units = two.isotopic_units[..1].to_vec();
    assert_eq!(
        compare_p46_principal_chain_profiles(
            &two,
            &one,
            P46PrincipalChainCriterion::GreaterIsotopicallyModifiedAtomCount,
        ),
        Ordering::Less
    );
}

#[test]
fn p_46_2_1_excludes_modified_groups_attached_to_the_chain() {
    let mut chain_atom = p46_chain("one-modified-chain-atom");
    chain_atom.isotopic_units = vec![P46IsotopicUnit {
        locant: 4,
        atomic_number: 6,
        mass_number: 13,
        modified_substituent_group: None,
    }];
    let mut attached_group = p46_chain("multiply-labelled-attached-group");
    attached_group.isotopic_units = vec![
        P46IsotopicUnit {
            locant: 2,
            atomic_number: 8,
            mass_number: 18,
            modified_substituent_group: Some(1),
        },
        P46IsotopicUnit {
            locant: 2,
            atomic_number: 6,
            mass_number: 14,
            modified_substituent_group: Some(1),
        },
    ];
    assert_eq!(
        compare_p46_principal_chain_profiles(
            &chain_atom,
            &attached_group,
            P46PrincipalChainCriterion::GreaterIsotopicallyModifiedAtomCount,
        ),
        Ordering::Less
    );
}

#[test]
fn evidence_v2_p_46_2_2() {
    verified("en.iupac2013.p-46.2.2", "P-46.2.2");
    let mut c14 = p46_chain("higher-mass");
    c14.isotopic_units = vec![P46IsotopicUnit {
        locant: 4,
        atomic_number: 6,
        mass_number: 14,
        modified_substituent_group: None,
    }];
    let mut d = p46_chain("lower-mass");
    d.isotopic_units = vec![P46IsotopicUnit {
        locant: 3,
        atomic_number: 1,
        mass_number: 2,
        modified_substituent_group: None,
    }];
    assert_eq!(
        compare_p46_principal_chain_profiles(
            &c14,
            &d,
            P46PrincipalChainCriterion::GreaterHigherMassNumberOrModifiedSubstituentCount,
        ),
        Ordering::Less
    );
}

#[test]
fn p_46_2_2_compares_counts_at_each_mass_number() {
    // Equal total isotope counts reach P-46.2.2.  The candidate with one
    // mass-14 nuclide outranks one containing two mass-13 nuclides, even
    // though the latter has more entries at the lower mass number.
    let mut higher_mass = p46_chain("one-c14-and-one-d");
    higher_mass.isotopic_units = vec![
        P46IsotopicUnit {
            locant: 1,
            atomic_number: 6,
            mass_number: 14,
            modified_substituent_group: None,
        },
        P46IsotopicUnit {
            locant: 2,
            atomic_number: 1,
            mass_number: 2,
            modified_substituent_group: None,
        },
    ];
    let mut more_lower_mass = p46_chain("two-c13");
    more_lower_mass.isotopic_units = vec![
        P46IsotopicUnit {
            locant: 1,
            atomic_number: 6,
            mass_number: 13,
            modified_substituent_group: None,
        },
        P46IsotopicUnit {
            locant: 2,
            atomic_number: 6,
            mass_number: 13,
            modified_substituent_group: None,
        },
    ];
    assert_eq!(
        compare_p46_principal_chain_profiles(
            &higher_mass,
            &more_lower_mass,
            P46PrincipalChainCriterion::GreaterHigherMassNumberOrModifiedSubstituentCount,
        ),
        Ordering::Less
    );

    let mut one_modified_group = p46_chain("one-modified-group");
    one_modified_group.isotopic_units = vec![
        P46IsotopicUnit {
            locant: 1,
            atomic_number: 6,
            mass_number: 13,
            modified_substituent_group: Some(1),
        },
        P46IsotopicUnit {
            locant: 2,
            atomic_number: 1,
            mass_number: 2,
            modified_substituent_group: Some(1),
        },
    ];
    let mut two_modified_groups = one_modified_group.clone();
    two_modified_groups.name = "two-modified-groups".into();
    two_modified_groups.isotopic_units[1].modified_substituent_group = Some(2);
    assert_eq!(
        compare_p46_principal_chain_profiles(
            &one_modified_group,
            &two_modified_groups,
            P46PrincipalChainCriterion::GreaterHigherMassNumberOrModifiedSubstituentCount,
        ),
        Ordering::Greater
    );
}

#[test]
fn p_45_3_compares_bonding_number_classes_on_common_coordinates() {
    let mut lambda_five = p45_name("lambda-five", vec![prefix("lambda-five", 4, 0)]);
    lambda_five.prefix_substituents[0].directly_attached_bonding_number = Some(5);
    let mut lambda_three = p45_name("lambda-three", vec![prefix("lambda-three", 1, 0)]);
    lambda_three.prefix_substituents[0].directly_attached_bonding_number = Some(3);
    assert_eq!(
        compare_p45_name_selection_profiles(
            &lambda_five,
            &lambda_three,
            P45NameSelectionCriterion::MaximumHigherBondingNumberPrefixes,
        ),
        Ordering::Less
    );
}

#[test]
fn p_45_1_rejects_ineligible_multiplicative_name_before_parent_count() {
    let invalid_multiplicative = P451MultiplicativeCandidate {
        name: "invalid-multiplicative".into(),
        name_use: MultiplicativeNameUse::Multiplicative,
        parent_is_alkane: false,
        identical_parent_count: 4,
        identical_linking_bonds: false,
        symmetrically_substituted_units: true,
        identical_substituent_locants: true,
        identical_configurations: true,
    };
    let substitutive = P451MultiplicativeCandidate {
        name: "valid-substitutive".into(),
        name_use: MultiplicativeNameUse::Substitutive,
        parent_is_alkane: false,
        identical_parent_count: 1,
        identical_linking_bonds: false,
        symmetrically_substituted_units: false,
        identical_substituent_locants: false,
        identical_configurations: true,
    };
    assert_eq!(
        select_p45_1_multiplicative_candidate(&[invalid_multiplicative, substitutive])
            .unwrap()
            .name,
        "valid-substitutive"
    );

    let mut configuration_mismatch = P451MultiplicativeCandidate {
        name: "configuration-mismatch".into(),
        name_use: MultiplicativeNameUse::Multiplicative,
        parent_is_alkane: false,
        identical_parent_count: 2,
        identical_linking_bonds: true,
        symmetrically_substituted_units: true,
        identical_substituent_locants: true,
        identical_configurations: false,
    };
    assert!(!configuration_mismatch.satisfies_p45_1_1());
    configuration_mismatch.identical_configurations = true;
    assert!(configuration_mismatch.satisfies_p45_1_1());

    configuration_mismatch.parent_is_alkane = true;
    assert!(!configuration_mismatch.satisfies_p45_1_1());

    let fewer_substitutive_parents = P451MultiplicativeCandidate {
        name: "first-substitutive".into(),
        name_use: MultiplicativeNameUse::Substitutive,
        parent_is_alkane: false,
        identical_parent_count: 1,
        identical_linking_bonds: false,
        symmetrically_substituted_units: false,
        identical_substituent_locants: false,
        identical_configurations: true,
    };
    let more_substitutive_parents = P451MultiplicativeCandidate {
        name: "second-substitutive".into(),
        identical_parent_count: 9,
        ..fewer_substitutive_parents.clone()
    };
    // P-45.1.2 does not rank ordinary substitutive constructions.  They
    // remain tied here and must continue to P-45.2.
    assert_eq!(
        compare_p45_1_multiplicative_candidates(
            &fewer_substitutive_parents,
            &more_substitutive_parents,
            chemsema_nomenclature::english::preferred::P451Criterion::GreaterNumberOfMultipliedParentStructures,
        ),
        Ordering::Equal
    );
    assert!(
        select_p45_1_multiplicative_candidate(&[
            fewer_substitutive_parents,
            more_substitutive_parents
        ])
        .is_err()
    );
}

#[test]
fn p_45_4_3_keeps_mass_comparison_within_atomic_number_order() {
    let left = p45_name(
        "left",
        vec![
            P45PrefixSubstituent {
                isotopic_units: vec![P45PrefixIsotopicUnit {
                    atomic_number: 8,
                    mass_number: 18,
                }],
                locant: Locant::Arabic(2),
                ..prefix("isotopic", 2, 0)
            },
            P45PrefixSubstituent {
                isotopic_units: vec![P45PrefixIsotopicUnit {
                    atomic_number: 6,
                    mass_number: 13,
                }],
                locant: Locant::Arabic(5),
                ..prefix("isotopic", 5, 1)
            },
        ],
    );
    let right = p45_name(
        "right",
        vec![
            P45PrefixSubstituent {
                isotopic_units: vec![P45PrefixIsotopicUnit {
                    atomic_number: 8,
                    mass_number: 18,
                }],
                locant: Locant::Arabic(3),
                ..prefix("isotopic", 3, 0)
            },
            P45PrefixSubstituent {
                isotopic_units: vec![P45PrefixIsotopicUnit {
                    atomic_number: 6,
                    mass_number: 14,
                }],
                locant: Locant::Arabic(1),
                ..prefix("isotopic", 1, 1)
            },
        ],
    );
    assert_eq!(
        compare_p45_name_selection_profiles(
            &left,
            &right,
            P45NameSelectionCriterion::LowestHigherMassNumberNuclidePrefixLocants,
        ),
        Ordering::Less
    );
}

#[test]
fn p_45_4_preserves_multiple_nuclides_inside_one_prefix() {
    let left = p45_name(
        "left",
        vec![P45PrefixSubstituent {
            isotopic_units: vec![
                P45PrefixIsotopicUnit {
                    atomic_number: 8,
                    mass_number: 18,
                },
                P45PrefixIsotopicUnit {
                    atomic_number: 6,
                    mass_number: 13,
                },
            ],
            locant: Locant::Arabic(2),
            ..prefix("multiply-isotopic", 2, 0)
        }],
    );
    let right = p45_name(
        "right",
        vec![P45PrefixSubstituent {
            isotopic_units: vec![
                P45PrefixIsotopicUnit {
                    atomic_number: 8,
                    mass_number: 18,
                },
                P45PrefixIsotopicUnit {
                    atomic_number: 6,
                    mass_number: 14,
                },
            ],
            locant: Locant::Arabic(4),
            ..prefix("multiply-isotopic", 4, 0)
        }],
    );
    assert_eq!(
        compare_p45_name_selection_profiles(
            &left,
            &right,
            P45NameSelectionCriterion::LowestHigherAtomicNumberNuclidePrefixLocants,
        ),
        Ordering::Less
    );
}

#[test]
fn p_45_2_compares_element_and_composite_locants_without_integer_coercion() {
    let mut nitrogen = prefix("methyl", 1, 0);
    nitrogen.locant = Locant::ItalicElement("N".into());
    let numeric = prefix("methyl", 2, 0);
    assert_eq!(
        compare_p45_name_selection_profiles(
            &p45_name("N-methyl", vec![nitrogen]),
            &p45_name("2-methyl", vec![numeric]),
            P45NameSelectionCriterion::LowerPrefixSubstituentLocants,
        ),
        Ordering::Less
    );

    let mut fused = prefix("bromo", 1, 0);
    fused.locant = Locant::Fused {
        number: 4,
        primes: 0,
        letter: 'a',
    };
    let plain = prefix("bromo", 5, 0);
    assert_eq!(
        compare_p45_name_selection_profiles(
            &p45_name("4a-bromo", vec![fused]),
            &p45_name("5-bromo", vec![plain]),
            P45NameSelectionCriterion::LowerPrefixSubstituentLocants,
        ),
        Ordering::Less
    );
}

#[test]
fn p_45_5_does_not_treat_nuclide_mass_as_a_numerical_locant() {
    assert_eq!(
        compare_iupac_alphanumerical_names("[14C]2-methyl", "[13C]3-methyl"),
        Ordering::Less
    );
    assert_eq!(
        compare_iupac_alphanumerical_names("[14C]2-methyl", "[13C]2-methyl"),
        Ordering::Equal
    );
    assert_eq!(
        compare_iupac_alphanumerical_names("10-methyl", "2-methyl"),
        Ordering::Greater
    );
    assert_eq!(
        compare_iupac_alphanumerical_names("[1-14C]2-methyl", "[9-13C]3-methyl"),
        Ordering::Less
    );
    assert_eq!(
        compare_iupac_alphanumerical_names("(1-2H1)2-methyl", "(9-3H1)3-methyl"),
        Ordering::Less
    );
    assert_eq!(
        compare_iupac_alphanumerical_names("(1r)2-methyl", "(9s)3-methyl"),
        Ordering::Less
    );
    assert_eq!(
        compare_iupac_alphanumerical_names("[1-14C]2-methyl", "[9-13C]2-methyl"),
        Ordering::Equal
    );
}

#[test]
fn p_45_5_does_not_treat_lambda_bonding_numbers_as_locants() {
    assert_eq!(
        compare_iupac_alphanumerical_names("1λ4-thiacyclodecane", "1λ6-thiacyclodecane"),
        Ordering::Equal,
        "P-45.3 compares λ bonding numbers before P-45.5; P-45.5 compares only the locant 1"
    );
}

#[test]
fn p_46_1_5_compares_bonding_number_classes_on_common_coordinates() {
    let mut lambda_five = p46_chain("lambda-five-chain");
    lambda_five.nonstandard_bonding_atoms = vec![P46NonstandardBondingAtom {
        locant: 4,
        bonding_number: 5,
    }];
    let mut lambda_three = p46_chain("lambda-three-chain");
    lambda_three.nonstandard_bonding_atoms = vec![P46NonstandardBondingAtom {
        locant: 1,
        bonding_number: 3,
    }];
    assert_eq!(
        compare_p46_principal_chain_profiles(
            &lambda_five,
            &lambda_three,
            P46PrincipalChainCriterion::GreaterNonstandardBondingAtomsThenHigherBondingNumber,
        ),
        Ordering::Less
    );
}

#[test]
fn p_46_1_3_senior_heteroatom_order_applies_to_method_one_too() {
    let mut oxygen = p46_chain("oxygen-chain");
    oxygen.method = P46SubstituentMethod::AlkylMethod1;
    oxygen.free_valences = vec![chemsema_nomenclature::english::preferred::FreeValence {
        locant: 1,
        order: chemsema_nomenclature::english::preferred::FreeValenceOrder::Single,
    }];
    oxygen.heteroatoms = vec![P46Heteroatom {
        locant: 2,
        atomic_number: 8,
    }];
    let mut sulfur = oxygen.clone();
    sulfur.name = "sulfur-chain".into();
    sulfur.heteroatoms[0].atomic_number = 16;
    assert_eq!(
        select_p46_principal_chain(
            &[sulfur, oxygen],
            &[P46PrincipalChainCriterion::GreaterSeniorHeteroatoms],
        )
        .unwrap()
        .name,
        "oxygen-chain"
    );
}

#[test]
fn p_46_compares_method_one_and_method_two_by_the_common_criteria() {
    let mut method_two = p46_chain("method-two");
    method_two.skeletal_atoms = 6;
    let mut method_one = p46_chain("method-one");
    method_one.method = P46SubstituentMethod::AlkylMethod1;
    method_one.free_valences[0].locant = 1;
    assert_eq!(
        select_p46_principal_chain(
            &[method_one, method_two],
            chemsema_nomenclature::english::preferred::P46_PRINCIPAL_CHAIN_CRITERIA,
        )
        .unwrap()
        .name,
        "method-two"
    );
}

#[test]
fn evidence_v2_p_46_3_1() {
    verified("en.iupac2013.p-46.3.1", "P-46.3.1");
    let mut z_two = p46_chain("(2Z,5E)-heptadienyl");
    z_two.z_double_bonds = 1;
    let z_zero = p46_chain("(1E)-substituted-butenyl");
    assert_eq!(
        compare_p46_principal_chain_profiles(
            &z_two,
            &z_zero,
            P46PrincipalChainCriterion::GreaterZDoubleBondCount,
        ),
        Ordering::Less
    );
}

#[test]
fn evidence_v2_p_46_3_2() {
    verified("en.iupac2013.p-46.3.2", "P-46.3.2");
    let mut r_two = p46_chain("(2R,8S)-nonanyl");
    r_two.r_chirality_centers = 1;
    let r_zero = p46_chain("(3S)-butyl-substituted");
    assert_eq!(
        compare_p46_principal_chain_profiles(
            &r_two,
            &r_zero,
            P46PrincipalChainCriterion::GreaterRChiralityCenterCount,
        ),
        Ordering::Less
    );
}
