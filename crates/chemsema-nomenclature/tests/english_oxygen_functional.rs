use chemsema_nomenclature::english::{
    P643PseudoketoneRoute, P644HeteroneRoute, P648AcyloinStatus, P653OxoacidRoute,
    P655AcylHalideRoute, P655HalideOrPseudohalide, P656SaltOrEsterRoute, P657AnhydrideRoute,
    P661AmideRoute, P662ImideRoute, P663HydrazideRoute, P664AmidineFamilyRoute,
    P665NitrileNameMethod, P6412CarbonylSubclass, P6421RetainedKetoneStatus,
    P6451CarbonylPrefixKind, P6461ChalcogenAnalogue, P6513FunctionalReplacementAcidKind,
    P6514PeroxyAcidKind, P6515ChalcogenAcidKind, P6515ChalcogenStructureMode,
    P6516ModifiedDicarboxylicAcidRoute, P6517AcylGroupKind, P6518FormicSubstitutionRoute,
    P6521CarbonicAcidRoute, P6522CyanicAcidRoute, P6523PolycarbonicRoute,
    P6662PolycarbonicAldehydeRoute, P6663AldehydeChalcogenRoute, P6665AcetalFamilyRoute,
    P64221AcyclicKetoneMethod, P64222CyclicKetoneMethod, P64224KeteneStatus,
    P65111RetainedAcidSubstitution, P65122CarboxyGroupExpression, P65171CarboacylDefinition,
    name_oxygen_compound, p64_1_2_carbonyl_subclass, p64_2_1_retained_ketone_name_status,
    p64_2_2_1_acyclic_ketone_name_method, p64_2_2_2_cyclic_ketone_rule,
    p64_2_2_4_ketene_name_status, p64_3_pseudoketone_rule, p64_4_heterone_rule,
    p64_5_1_carbonyl_prefix_kind, p64_6_1_chalcogen_analogue_rule, p64_8_acyloin_rule,
    p65_1_1_1_retained_pin_substitution, p65_1_2_2_carboxy_group_expression,
    p65_1_3_functional_replacement_acid_rule, p65_1_4_peroxy_acid_rule,
    p65_1_5_chalcogen_acid_rule, p65_1_5_chalcogen_structure_mode,
    p65_1_6_modified_dicarboxylic_acid_route, p65_1_7_1_carboacyl_definition,
    p65_1_7_acyl_group_rule, p65_1_8_formic_substitution_route, p65_2_1_carbonic_acid_route,
    p65_2_2_cyanic_acid_route, p65_2_3_polycarbonic_route,
    p65_3_sulfur_selenium_tellurium_oxoacid_route, p65_5_acyl_halide_route,
    p65_5_class_seniority_rank, p65_5_halide_or_pseudohalide_class, p65_6_salt_or_ester_route,
    p65_7_anhydride_route, p66_1_amide_rule, p66_2_imide_rule, p66_3_hydrazide_rule,
    p66_4_amidine_family_rule, p66_5_nitrile_name_method, p66_6_2_polycarbonic_aldehyde_route,
    p66_6_3_aldehyde_chalcogen_rule, p66_6_5_acetal_family_rule, parse_oxygen_name,
};
use chemsema_nomenclature::rules::validate_decision_trace;
use chemsema_nomenclature::smiles::parse_smiles;
use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
    SmilesNamingRequest, name_to_structure, structure_to_name,
};

#[test]
fn p45_1_1_source_oxybis_parent_is_public_bidirectional() {
    let preferred = "4,4'-oxybis(2-chlorobenzoic acid)";
    let parsed = name_to_structure(&NameInput {
        name: preferred.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    let mut graph = parsed.graph;
    graph.atoms.reverse();
    graph.bonds.reverse();
    graph.components[0].atoms.reverse();
    let named = structure_to_name(
        &graph,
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
            .any(|decision| decision.source_section == "P-45.1.1")
    );
    let center = graph
        .atoms
        .iter()
        .find(|atom| {
            atom.atomic_number == 8
                && graph
                    .bonds
                    .iter()
                    .filter(|bond| bond.atoms.contains(&atom.id))
                    .count()
                    == 2
        })
        .unwrap();
    let facts = chemsema_nomenclature::english::preferred::p45_1_single_center_eligibility(
        &graph,
        &center.id,
        &["4", "4'"],
    )
    .unwrap();
    assert!(facts.identical_linking_bonds);
    assert!(facts.symmetrically_substituted_units);
    assert!(facts.identical_substituent_locants);
    let decompositions =
        chemsema_nomenclature::english::preferred::p45_1_discover_repeated_parent_decompositions(
            &graph,
        )
        .unwrap();
    assert_eq!(decompositions[0].occurrence_atom_ids.len(), 2);
    let unequal_locants =
        chemsema_nomenclature::english::preferred::p45_1_single_center_eligibility(
            &graph,
            &center.id,
            &["4", "5'"],
        )
        .unwrap();
    assert!(!unequal_locants.identical_substituent_locants);
    let substitutive_name = "4-(4-carboxy-2-chlorophenoxy)-2-chlorobenzoic acid";
    let substitutive = name_to_structure(&NameInput {
        name: substitutive_name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(
            &substitutive.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap()
        .name,
        substitutive_name
    );
    assert!(!graph.is_isomorphic_to(&substitutive.graph).unwrap());
    let substitutive_center = substitutive
        .graph
        .atoms
        .iter()
        .find(|atom| {
            atom.atomic_number == 8
                && substitutive
                    .graph
                    .bonds
                    .iter()
                    .filter(|bond| bond.atoms.contains(&atom.id))
                    .count()
                    == 2
        })
        .unwrap();
    let substitutive_facts =
        chemsema_nomenclature::english::preferred::p45_1_single_center_eligibility(
            &substitutive.graph,
            &substitutive_center.id,
            &["4", "4'"],
        )
        .unwrap();
    assert!(!substitutive_facts.symmetrically_substituted_units);
}

#[test]
fn p45_6_2_multiplicative_eligibility_compares_actual_branch_configurations() {
    let evaluate = |smiles: &str| {
        let graph = parse_smiles(smiles).unwrap();
        let center = graph
            .atoms
            .iter()
            .find(|atom| {
                atom.atomic_number == 16
                    && graph
                        .bonds
                        .iter()
                        .filter(|bond| bond.atoms.contains(&atom.id))
                        .count()
                        == 2
            })
            .unwrap();
        chemsema_nomenclature::english::preferred::p45_1_single_center_eligibility(
            &graph,
            &center.id,
            &["1", "1'"],
        )
        .unwrap()
    };

    // P-45.6.2, PDF pp. 418-419: equal configurations on the repeated
    // units permit multiplicative nomenclature; unlike configurations
    // require a substitutive construction.
    let identical = evaluate("S(c1ccc([C@H](C)CC)cc1)c1ccc([C@H](C)CC)cc1");
    assert!(identical.identical_configurations);
    let unlike = evaluate("S(c1ccc([C@H](C)CC)cc1)c1ccc([C@@H](C)CC)cc1");
    assert!(!unlike.identical_configurations);
}

#[test]
fn p45_6_2_multiplicative_eligibility_compares_complete_mixed_configuration_sequences() {
    let evaluate = |smiles: &str| {
        let graph = parse_smiles(smiles).unwrap();
        let center = graph
            .atoms
            .iter()
            .find(|atom| {
                atom.atomic_number == 16
                    && graph
                        .bonds
                        .iter()
                        .filter(|bond| bond.atoms.contains(&atom.id))
                        .count()
                        == 2
            })
            .unwrap();
        chemsema_nomenclature::english::preferred::p45_1_single_center_eligibility(
            &graph,
            &center.id,
            &["1", "1'"],
        )
        .unwrap()
    };

    // P-45.6.2, PDF pp. 418-419: configuration equality applies to the
    // complete repeated unit.  A mixed two-centre sequence therefore must
    // be compared under the rooted branch isomorphism, not collapsed to
    // "all descriptors have the same letter".
    let identical = evaluate("S(c1ccc([C@H](C)[C@@H](F)Cl)cc1)c1ccc([C@H](C)[C@@H](F)Cl)cc1");
    assert!(identical.identical_configurations);

    let unlike = evaluate("S(c1ccc([C@H](C)[C@@H](F)Cl)cc1)c1ccc([C@@H](C)[C@@H](F)Cl)cc1");
    assert!(!unlike.identical_configurations);
}

#[test]
fn blue_book_oxygen_function_examples_are_named() {
    let examples = [
        ("CO", "methanol"),
        ("OCCC(O)C", "butane-1,3-diol"),
        ("CCC(=O)CCCC", "heptan-3-one"),
        ("O=CCCC=O", "butanedial"),
        ("CCCC(=O)O", "butanoic acid"),
        ("OC(=O)CC(=O)O", "propanedioic acid"),
    ];
    for (smiles, expected) in examples {
        let graph = parse_smiles(smiles).unwrap();
        let named = name_oxygen_compound(&graph).unwrap();
        assert_eq!(named.name, expected);
        validate_decision_trace(&named.decisions).unwrap();
    }
}

#[test]
fn retained_preferred_names_are_classified_separately() {
    let examples = [
        ("C=O", "formaldehyde"),
        ("CC=O", "acetaldehyde"),
        ("C(=O)O", "formic acid"),
        ("CC(=O)O", "acetic acid"),
        ("OC(=O)C(=O)O", "oxalic acid"),
    ];
    for (smiles, expected) in examples {
        let named = name_oxygen_compound(&parse_smiles(smiles).unwrap()).unwrap();
        assert_eq!(named.name, expected);
        assert_eq!(named.kind, NameKind::Retained);
    }
}

#[test]
fn public_engine_accepts_oxygen_smiles() {
    let result = EnglishIupac2013Engine
        .name_smiles(&SmilesNamingRequest {
            smiles: "CCC(=O)CCCC".into(),
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        })
        .unwrap();
    assert_eq!(result.name, "heptan-3-one");
}

#[test]
fn p_13_1_trace_requires_an_actual_substitutive_name_operation() {
    let ethane = structure_to_name(
        &parse_smiles("CC").unwrap(),
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(ethane.name, "ethane");
    assert!(
        !ethane
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-13.1"),
        "a parent hydride alone must not be traced as a P-13.1 substitutive operation"
    );

    let ethene = structure_to_name(
        &parse_smiles("C=C").unwrap(),
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(ethene.name, "ethene");
    assert!(
        !ethene
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-13.1"),
        "an unsaturation ending alone must not be traced as P-13.1"
    );

    let ethanol = structure_to_name(
        &parse_smiles("CCO").unwrap(),
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(ethanol.name, "ethanol");
    assert!(
        ethanol
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-13.1"),
        "a characteristic suffix that replaces parent hydrogen must be traced to P-13.1"
    );
}

#[test]
fn public_roundtrip_cites_p_64_1_1_ketone_definition() {
    let graph = parse_smiles("CC(=O)CC").unwrap();
    let named = structure_to_name(
        &graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(named.name, "butan-2-one");
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-64.1.1")
    );

    let parsed = name_to_structure(&NameInput {
        name: named.name.clone(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
}

fn assert_public_oxygen_roundtrip_cites(section: &str, smiles: &str, expected: &str) {
    assert_public_oxygen_roundtrip_cites_kind(section, smiles, expected, NameKind::Preferred);
}

fn assert_public_oxygen_roundtrip_cites_kind(
    section: &str,
    smiles: &str,
    expected: &str,
    kind: NameKind,
) {
    let graph = parse_smiles(smiles).unwrap();
    let named = structure_to_name(
        &graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind,
        },
    )
    .unwrap();
    assert_eq!(named.name, expected);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section),
        "{expected} did not cite {section}: {:?}",
        named.decisions
    );

    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(kind),
    })
    .unwrap();
    assert_eq!(parsed.canonical_name, expected);
    assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
}

#[test]
fn public_roundtrip_cites_p_63_1_2_alcohol_systematic_names() {
    assert_public_oxygen_roundtrip_cites("P-63.1.2", "CCCO", "propan-1-ol");
}

#[test]
fn evidence_v2_p_63_1_1_retained_phenol_is_preferred_hydroxy_parent() {
    let parsed = parse_oxygen_name("phenol").unwrap();
    let named = name_oxygen_compound(&parsed.graph).unwrap();
    assert_eq!(named.name, "phenol");
    assert_eq!(named.kind, NameKind::Retained);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-63.1.1")
    );
    let public_named = structure_to_name(
        &parsed.graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Retained,
        },
    )
    .unwrap();
    assert_eq!(public_named.name, "phenol");
    assert!(
        public_named
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-63.1.1")
    );
    let public_parsed = name_to_structure(&NameInput {
        name: "phenol".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Retained),
    })
    .unwrap();
    assert!(parsed.graph.is_isomorphic_to(&public_parsed.graph).unwrap());
}

#[test]
fn evidence_v2_p_63_1_2_alcohols_phenols_enols_and_ynols_are_public() {
    assert_public_oxygen_roundtrip_cites("P-63.1.2", "CCCO", "propan-1-ol");
    for name in ["phenol", "ethenol", "ethynol"] {
        let parsed = parse_oxygen_name(name).unwrap();
        let named = name_oxygen_compound(&parsed.graph).unwrap();
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == if name=="phenol" {"P-63.1.1"}else{"P-63.1.2"})
        );
        let kind = if name == "phenol" {
            NameKind::Retained
        } else {
            NameKind::Preferred
        };
        let public_named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind,
            },
        )
        .unwrap();
        assert_eq!(public_named.name, name);
        let public_parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(kind),
        })
        .unwrap();
        assert!(parsed.graph.is_isomorphic_to(&public_parsed.graph).unwrap());
    }
    // P-32.3 and P-63.1.2(2): general functional class, not PIN.
    let vinyl=NameInput{name:"vinyl alcohol".into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
    let target=parse_smiles("C=CO").unwrap();
    let source=parse_oxygen_name(&vinyl.name).unwrap();
    assert!(source.graph.is_isomorphic_to(&target).unwrap());
    let a=chemsema_nomenclature::analyze_name(&vinyl,&Default::default()).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());
    assert!(a.supplied.general_use==Some(true) && a.input_requirement.is_err());
    assert_eq!(structure_to_name(&target,&NamingOptions{language:vinyl.language,kind:NameKind::Preferred}).unwrap().name,"ethenol");
}

#[test]
fn public_roundtrip_cites_p_64_2_2_1_acyclic_ketones() {
    assert_public_oxygen_roundtrip_cites("P-64.2.2.1", "CCC(=O)CCCC", "heptan-3-one");
}

#[test]
fn p64_1_2_subclass_rules_are_explicit() {
    // P-64.1.1/P-64.1.2: a normal ketone, a pseudoketone, and a heterone enter
    // different implementation routes even though all live in the P-64 carbonyl family.
    assert_eq!(
        p64_1_2_carbonyl_subclass("butan-2-one").unwrap().subclass,
        P6412CarbonylSubclass::Ketone
    );
    assert_eq!(
        p64_1_2_carbonyl_subclass("piperidin-2-one")
            .unwrap()
            .subclass,
        P6412CarbonylSubclass::Pseudoketone
    );
    assert_eq!(
        p64_1_2_carbonyl_subclass("methylsilanone")
            .unwrap()
            .subclass,
        P6412CarbonylSubclass::Heterone
    );
}

#[test]
fn p64_2_1_retained_ketone_statuses_follow_source_boundaries() {
    // P-64.2.1.1: chalcone is the one retained ketone PIN; P-64.2.1.2 keeps only
    // a short list for general nomenclature; P-64.2.1.3 rejects obsolete trivial names.
    assert_eq!(
        p64_2_1_retained_ketone_name_status("chalcone")
            .unwrap()
            .status,
        P6421RetainedKetoneStatus::PreferredPin
    );
    assert_eq!(
        p64_2_1_retained_ketone_name_status("acetone")
            .unwrap()
            .preferred_name,
        "propan-2-one"
    );
    assert_eq!(
        p64_2_1_retained_ketone_name_status("1,2-naphthoquinone")
            .unwrap()
            .preferred_name,
        "naphthalene-1,2-dione"
    );
    assert!(p64_2_1_retained_ketone_name_status("naphthoquinone").is_err());
    assert!(p64_2_1_retained_ketone_name_status("anthraquinone").is_err());
    assert_eq!(
        p64_2_1_retained_ketone_name_status("benzil")
            .unwrap()
            .status,
        P6421RetainedKetoneStatus::ObsoleteRejected
    );
}

#[test]
fn p64_2_2_1_acyclic_ketone_method_distinguishes_pin_from_class_name() {
    // P-64.2.2.1 method (1) is substitutive and preferred; method (2) is a
    // general functional-class route whose groups must be alphanumerically ordered.
    assert_eq!(
        p64_2_2_1_acyclic_ketone_name_method("heptan-3-one")
            .unwrap()
            .method,
        P64221AcyclicKetoneMethod::PreferredSubstitutive
    );
    let general = p64_2_2_1_acyclic_ketone_name_method("butyl ethyl ketone").unwrap();
    assert_eq!(
        general.method,
        P64221AcyclicKetoneMethod::GeneralFunctionalClass
    );
    assert_eq!(general.preferred_name, "heptan-3-one");
    let repeated = p64_2_2_1_acyclic_ketone_name_method("dimethyl ketone").unwrap();
    assert_eq!(
        repeated.method,
        P64221AcyclicKetoneMethod::GeneralFunctionalClass
    );
    assert_eq!(repeated.preferred_name, "propan-2-one");
    assert!(p64_2_2_1_acyclic_ketone_name_method("ethyl butyl ketone").is_err());
}

#[test]
fn p64_2_2_2_cyclic_ketone_methods_and_quinone_boundaries_are_source_backed() {
    // P-64.2.2.2 separates direct cyclic suffix use, indicated-hydrogen routes,
    // and systematic quinone names from general-only or rejected quinone names.
    assert_eq!(
        p64_2_2_2_cyclic_ketone_rule("cyclopentanone")
            .unwrap()
            .method,
        P64222CyclicKetoneMethod::AlicyclicSuffix
    );
    assert_eq!(
        p64_2_2_2_cyclic_ketone_rule("naphthalen-1(2H)-one")
            .unwrap()
            .method,
        P64222CyclicKetoneMethod::AddedIndicatedHydrogen
    );
    let retained = p64_2_2_2_cyclic_ketone_rule("1,4-benzoquinone").unwrap();
    assert_eq!(
        retained.method,
        P64222CyclicKetoneMethod::GeneralRetainedQuinone
    );
    assert_eq!(retained.preferred_name, "cyclohexa-2,5-diene-1,4-dione");
    assert_eq!(
        p64_2_2_2_cyclic_ketone_rule("acenaphthoquinone")
            .unwrap()
            .method,
        P64222CyclicKetoneMethod::RejectedQuinone
    );
    assert_eq!(
        p64_2_2_2_cyclic_ketone_rule("1,2-anthraquinone")
            .unwrap()
            .preferred_name,
        "anthracene-1,2-dione"
    );
}

#[test]
fn p64_2_2_4_ketene_general_name_boundary_is_explicit() {
    // P-64.2.2.4 allows ketene as a general class name only in the narrow
    // unsubstituted/compulsory-prefix boundary; other derivatives use systematic ketone names.
    assert_eq!(
        p64_2_2_4_ketene_name_status("ketene").unwrap().status,
        P64224KeteneStatus::GeneralClassNameOnly
    );
    assert_eq!(
        p64_2_2_4_ketene_name_status("dibutylketene")
            .unwrap()
            .status,
        P64224KeteneStatus::RejectedClassDerivative
    );
    assert_eq!(
        p64_2_2_4_ketene_name_status("2-butylhex-1-en-1-one")
            .unwrap()
            .status,
        P64224KeteneStatus::PreferredSystematic
    );
}

#[test]
fn p64_3_pseudoketone_routes_prefer_suffix_names() {
    // P-64.3.1/P-64.3.2: cyclic and acyclic pseudoketones use suffix names as
    // PINs; traditional hidden-amide acyl names are general or rejected alternatives.
    assert_eq!(
        p64_3_pseudoketone_rule("oxolane-2,5-dione").unwrap().route,
        P643PseudoketoneRoute::CyclicPreferredSuffix
    );
    assert_eq!(
        p64_3_pseudoketone_rule("1-(piperidin-1-yl)propan-1-one")
            .unwrap()
            .route,
        P643PseudoketoneRoute::AcyclicPreferredSuffix
    );
    let general = p64_3_pseudoketone_rule("1-propanoylpiperidine").unwrap();
    assert_eq!(general.route, P643PseudoketoneRoute::GeneralAcylName);
    assert_eq!(general.preferred_name, "1-(piperidin-1-yl)propan-1-one");
    assert_eq!(
        p64_3_pseudoketone_rule("2-pyrrolidone").unwrap().route,
        P643PseudoketoneRoute::RejectedRetainedLikeName
    );
}

#[test]
fn p64_4_heterone_routes_track_oxide_alternatives() {
    // P-64.4.1/P-64.4.2: heterone suffix names are preferred; oxide class names
    // remain classified as alternatives, and ring SO/SO2 cases prefer lambda heterocycles.
    assert_eq!(
        p64_4_heterone_rule("dimethylsilanone").unwrap().route,
        P644HeteroneRoute::PreferredOneSuffix
    );
    let oxide = p64_4_heterone_rule("triphenylphosphane oxide").unwrap();
    assert_eq!(oxide.route, P644HeteroneRoute::FunctionalClassOxide);
    assert_eq!(oxide.preferred_name, "triphenyl-λ5-phosphanone");
    assert_eq!(
        p64_4_heterone_rule("triphenylphosphine oxide")
            .unwrap()
            .preferred_name,
        "triphenyl-λ5-phosphanone"
    );
    assert_eq!(
        p64_4_heterone_rule("propylidene-λ4-sulfanone")
            .unwrap()
            .route,
        P644HeteroneRoute::PreferredLambdaSulfanone
    );
    assert_eq!(
        p64_4_heterone_rule("1H-1λ4-thiophen-1-one").unwrap().route,
        P644HeteroneRoute::RingPreferredOneSuffix
    );
}

#[test]
fn p64_5_carbonyl_prefix_vocabulary_distinguishes_source_forms() {
    assert_eq!(
        p64_5_1_carbonyl_prefix_kind("oxomethylidene").unwrap(),
        P6451CarbonylPrefixKind::Oxomethylidene
    );
    assert_eq!(
        p64_5_1_carbonyl_prefix_kind("oxomethylene").unwrap(),
        P6451CarbonylPrefixKind::Oxomethylene
    );
}

#[test]
fn p64_6_1_chalcogen_analogue_suffixes_and_prefixes_are_source_backed() {
    // P-64.6.1: thione/selone/tellone suffixes pair with preferred
    // sulfanylidene/selanylidene/tellanylidene prefixes; thioxo-style prefixes are general.
    let sulfur = p64_6_1_chalcogen_analogue_rule("thioxo").unwrap();
    assert_eq!(sulfur.analogue, P6461ChalcogenAnalogue::Sulfur);
    assert_eq!(sulfur.suffix, "thione");
    assert_eq!(sulfur.preferred_prefix, "sulfanylidene");
    let selenium = p64_6_1_chalcogen_analogue_rule("=Se").unwrap();
    assert_eq!(selenium.analogue, P6461ChalcogenAnalogue::Selenium);
    assert_eq!(selenium.general_prefix, "selenoxo");
    assert!(p64_6_1_chalcogen_analogue_rule("thioacetone").is_err());
}

#[test]
fn p64_8_acyloins_are_substituted_ketone_names_not_oin_names() {
    // P-64.8: alpha-hydroxy ketones are named with ketone seniority over hydroxy;
    // names ending in `oin`, such as acetoin, are not recommended.
    assert_eq!(
        p64_8_acyloin_rule("3-hydroxybutan-2-one").unwrap().status,
        P648AcyloinStatus::PreferredSubstitutedKetone
    );
    let rejected = p64_8_acyloin_rule("acetoin").unwrap();
    assert_eq!(rejected.status, P648AcyloinStatus::RejectedOinClassName);
    assert_eq!(rejected.preferred_name, "3-hydroxybutan-2-one");
}

#[test]
fn public_roundtrip_cites_p_65_1_2_1_carboxylic_acid_groups() {
    assert_public_oxygen_roundtrip_cites("P-65.1.2.1", "CCCC(=O)O", "butanoic acid");
}

#[test]
fn public_roundtrip_cites_p_65_1_2_3_carboxylic_acid_numbering_seniority() {
    assert_public_oxygen_roundtrip_cites("P-65.1.2.3", "OC(=O)CC(=O)O", "propanedioic acid");
}

#[test]
fn public_roundtrip_cites_p_66_6_1_aldehyde_systematic_names() {
    assert_public_oxygen_roundtrip_cites("P-66.6.1.1.1", "CCCC=O", "butanal");
}

#[test]
fn public_roundtrip_cites_p_63_1_4_hydroxy_prefix_mode() {
    assert_public_oxygen_roundtrip_cites("P-63.1.4", "CC(O)C=O", "2-hydroxypropanal");
}

#[test]
fn public_roundtrip_cites_p_63_2_4_simple_systematic_ethers() {
    for (smiles, expected) in [
        ("COC", "methoxymethane"),
        ("COCC", "methoxyethane"),
        ("CCOCC", "ethoxyethane"),
    ] {
        assert_public_oxygen_roundtrip_cites("P-63.2.4", smiles, expected);
    }
}

#[test]
fn public_ether_route_executes_p_51_1_1_method_selection() {
    let graph = parse_smiles("COCC").unwrap();
    let named = name_oxygen_compound(&graph).unwrap();
    assert_eq!(named.name, "methoxyethane");
    assert!(named.decisions.iter().any(|decision| {
        decision.source_section == "P-51.1.1" && decision.summary.contains("functional-class ether")
    }));
}

#[test]
fn public_p51_5_substitutive_names_replace_conjunctive_constructions() {
    for (preferred, conjunctive) in [
        (
            "2,2'-(naphthalene-2,3-diyl)diacetic acid",
            "naphthalene-2,3-diacetic acid",
        ),
        (
            "2,2',2''-(benzene-1,3,5-triyl)triacetic acid",
            "benzene-1,3,5-triacetic acid",
        ),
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
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-51.5")
        );
        assert!(
            name_to_structure(&NameInput {
                name: conjunctive.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .is_err(),
            "P-51.5 conjunctive alternative must not enter the preferred inverse path"
        );
    }
}

#[test]
fn public_p51_3_1_multiplicative_pin_is_selected_from_the_real_graph() {
    let preferred = "2,2'-[ethane-1,2-diylbis(oxy)]diacetic acid";
    parse_oxygen_name(preferred).unwrap();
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
            .any(|decision| decision.source_section == "P-51.3.1")
    );
    assert!(
        name_to_structure(&NameInput {
            name: "[2-(carboxymethoxy)ethoxy]acetic acid".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err(),
        "the printed substitutive alternative is not the preferred inverse spelling"
    );
}

#[test]
fn public_p51_3_3_asymmetry_forces_the_substitutive_pin() {
    let preferred = "4-(4-carboxy-2-chlorophenoxy)-2-chlorobenzoic acid";
    parse_oxygen_name(preferred).unwrap();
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
            .any(|decision| decision.source_section == "P-51.3.3")
    );
}

#[test]
fn public_p51_3_2_maximizes_identical_parent_occurrences() {
    let systematic = "2,2',2'',2'''-(ethane-1,2-diyldinitrilo)tetraacetic acid";
    let parsed = name_to_structure(&NameInput {
        name: systematic.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Systematic),
    })
    .unwrap();
    let named = structure_to_name(
        &parsed.graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Systematic,
        },
    )
    .unwrap();
    let target=parse_smiles("O=C(O)CN(CCN(CC(=O)O)CC(=O)O)CC(=O)O").unwrap();
    assert!(parsed.graph.is_isomorphic_to(&target).unwrap());
    // P-16.9: keep every prime, accepting its equivalent typographical representation.
    assert_eq!(named.name.replace('‴',"′′′").replace('″',"′′").replace('′',"'"), systematic);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-51.3.2.1")
    );
    assert!(
        name_to_structure(&NameInput {
            name: "N,N'-(ethane-1,2-diyl)bis[N-(carboxymethyl)glycine]".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err(),
        "the construction multiplying only two parents must not enter the PIN inverse path"
    );
}

#[test]
fn public_p51_4_1_selects_the_skeletal_replacement_diacid() {
    let preferred = "3,6,9,12-tetraoxapentadecane-1,15-dioic acid";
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
    for section in ["P-51.4.1.1", "P-51.4.1.2", "P-51.4.1.3", "P-51.4.1.4"] {
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == section),
            "missing {section}"
        );
    }
}

#[test]
fn public_roundtrip_cites_p_63_7_polyfunctional_alcohols() {
    assert_public_oxygen_roundtrip_cites("P-63.1.2", "OCCC(O)C", "butane-1,3-diol");
    assert_public_oxygen_roundtrip_cites("P-63.7", "NCCO", "2-aminoethan-1-ol");
}

#[test]
fn public_roundtrip_cites_p_64_2_2_3_ketone_numbering_seniority() {
    assert_public_oxygen_roundtrip_cites("P-64.2.2.3", "CCC(=O)CCCC", "heptan-3-one");
}

#[test]
fn public_roundtrip_cites_p_64_5_1_ketone_prefix_mode() {
    assert_public_oxygen_roundtrip_cites("P-64.5.1", "CC(=O)CC(=O)O", "3-oxobutanoic acid");
}

#[test]
fn public_roundtrip_cites_p_64_7_1_carbonyl_seniority() {
    assert_public_oxygen_roundtrip_cites("P-64.7.1", "CC(=O)CC(=O)O", "3-oxobutanoic acid");
}

#[test]
fn public_roundtrip_names_p_64_8_alpha_hydroxy_ketone() {
    assert_public_oxygen_roundtrip_cites("P-64.8", "CC(=O)C(O)C", "3-hydroxybutan-2-one");
    assert_public_oxygen_roundtrip_cites("P-64.8", "CC(=O)C(O)CC", "3-hydroxypentan-2-one");
    let remote=name_oxygen_compound(&parse_smiles("CC(=O)CC(O)C").unwrap()).unwrap();
    assert_eq!(remote.name,"4-hydroxypentan-2-one");
    assert!(!remote.decisions.iter().any(|d|d.source_section=="P-64.8"));
}

#[test]
fn public_roundtrip_cites_p_65_1_1_retained_carboxylic_acid_names() {
    assert_public_oxygen_roundtrip_cites_kind(
        "P-65.1.1",
        "CC(=O)O",
        "acetic acid",
        NameKind::Retained,
    );
}

#[test]
fn p65_1_1_retained_pin_status_does_not_erase_substitution_boundaries() {
    assert_eq!(
        p65_1_1_1_retained_pin_substitution("acetic acid").unwrap(),
        P65111RetainedAcidSubstitution::Allowed
    );
    assert_eq!(
        p65_1_1_1_retained_pin_substitution("oxalic acid").unwrap(),
        P65111RetainedAcidSubstitution::NotAllowed
    );
    assert_eq!(
        p65_1_1_1_retained_pin_substitution("formic acid").unwrap(),
        P65111RetainedAcidSubstitution::FormicSpecialRules
    );
}

#[test]
fn p65_1_2_2_distinguishes_preferred_general_and_rejected_prefixes() {
    assert_eq!(
        p65_1_2_2_carboxy_group_expression("cyclopentanecarboxylic acid").unwrap(),
        P65122CarboxyGroupExpression::CarboxylicAcidSuffix
    );
    assert_eq!(
        p65_1_2_2_carboxy_group_expression("carboxy").unwrap(),
        P65122CarboxyGroupExpression::PreferredCarboxyPrefix
    );
    assert_eq!(
        p65_1_2_2_carboxy_group_expression("oxalo").unwrap(),
        P65122CarboxyGroupExpression::PreferredOxaloPrefix
    );
    assert_eq!(
        p65_1_2_2_carboxy_group_expression("carboxycarbonyl").unwrap(),
        P65122CarboxyGroupExpression::GeneralCarboxycarbonylPrefix
    );
    assert_eq!(
        p65_1_2_2_carboxy_group_expression("carboxyformyl").unwrap(),
        P65122CarboxyGroupExpression::RejectedCarboxyformylPrefix
    );
}

#[test]
fn p65_1_3_functional_replacement_acid_patterns_are_explicit() {
    // P-65.1.3.1-.4: the four nitrogenous carboxylic-acid replacement families
    // have distinct preferred systematic patterns and older general alternatives.
    assert_eq!(
        p65_1_3_functional_replacement_acid_rule("methanimidic acid")
            .unwrap()
            .kind,
        P6513FunctionalReplacementAcidKind::Carboximidic
    );
    assert_eq!(
        p65_1_3_functional_replacement_acid_rule("methanehydrazonic acid")
            .unwrap()
            .kind,
        P6513FunctionalReplacementAcidKind::Carbohydrazonic
    );
    assert_eq!(
        p65_1_3_functional_replacement_acid_rule("hydroximic")
            .unwrap()
            .kind,
        P6513FunctionalReplacementAcidKind::Carbohydroximic
    );
    assert_eq!(
        p65_1_3_functional_replacement_acid_rule("N-hydroxyethanamide")
            .unwrap()
            .kind,
        P6513FunctionalReplacementAcidKind::Carbohydroxamic
    );
}

#[test]
fn p65_1_4_peroxy_acids_map_retained_peracid_names_to_systematic_pins() {
    // P-65.1.4: peracid retained names are general alternatives; systematic
    // peroxoic/carboperoxoic names are preferred.
    let peracetic = p65_1_4_peroxy_acid_rule("peracetic acid").unwrap();
    assert_eq!(peracetic.kind, P6514PeroxyAcidKind::GeneralPeracid);
    assert_eq!(peracetic.preferred_name, "ethaneperoxoic acid");
    assert_eq!(
        p65_1_4_peroxy_acid_rule("methaneperoxoic acid")
            .unwrap()
            .kind,
        P6514PeroxyAcidKind::PreferredPeroxoic
    );
    assert_eq!(
        p65_1_4_peroxy_acid_rule("carbonoperoxoyl").unwrap().kind,
        P6514PeroxyAcidKind::PreferredCarbonoperoxoylPrefix
    );
    let general_prefix = p65_1_4_peroxy_acid_rule("hydroperoxycarbonyl").unwrap();
    assert_eq!(
        general_prefix.kind,
        P6514PeroxyAcidKind::GeneralHydroperoxycarbonylPrefix
    );
    assert_eq!(general_prefix.preferred_name, "carbonoperoxoyl");
    assert_eq!(
        p65_1_4_peroxy_acid_rule("6-hydroperoxy-6-oxohexanoic acid")
            .unwrap()
            .kind,
        P6514PeroxyAcidKind::PreferredTerminalHydroperoxyOxo
    );
}

#[test]
fn p65_1_5_chalcogen_acid_suffix_families_are_classified() {
    // P-65.1.5: sulfur, selenium, and tellurium replacement families are recorded
    // separately for one-oxygen and two-oxygen replacement.
    assert_eq!(
        p65_1_5_chalcogen_acid_rule("carbothioic").unwrap().kind,
        P6515ChalcogenAcidKind::Thioic
    );
    assert_eq!(
        p65_1_5_chalcogen_acid_rule("diselenoic").unwrap().kind,
        P6515ChalcogenAcidKind::Diselenoic
    );
    assert_eq!(
        p65_1_5_chalcogen_structure_mode("hexanethioic O-acid").unwrap(),
        P6515ChalcogenStructureMode::SpecifiedOAcid
    );
    assert_eq!(
        p65_1_5_chalcogen_structure_mode("ethane(thioperoxoic) OS-acid").unwrap(),
        P6515ChalcogenStructureMode::ModifiedPeroxySuffix
    );
    assert_eq!(
        p65_1_5_chalcogen_structure_mode("carbono(thioperoxo)thioyl").unwrap(),
        P6515ChalcogenStructureMode::AmbiguousFunctionalReplacementPrefixRejected
    );
}

#[test]
fn p65_1_6_keeps_general_class_endings_out_of_the_preferred_route() {
    assert_eq!(
        p65_1_6_modified_dicarboxylic_acid_route("oxamic acid").unwrap(),
        P6516ModifiedDicarboxylicAcidRoute::PreferredRetainedOxamic
    );
    assert_eq!(
        p65_1_6_modified_dicarboxylic_acid_route("4-amino-4-oxobutanoic acid").unwrap(),
        P6516ModifiedDicarboxylicAcidRoute::PreferredSystematicAmic
    );
    assert_eq!(
        p65_1_6_modified_dicarboxylic_acid_route("succinamic acid").unwrap(),
        P6516ModifiedDicarboxylicAcidRoute::GeneralAmic
    );
    assert_eq!(
        p65_1_6_modified_dicarboxylic_acid_route("glutaranilic acid").unwrap(),
        P6516ModifiedDicarboxylicAcidRoute::GeneralAnilic
    );
    assert_eq!(
        p65_1_6_modified_dicarboxylic_acid_route("4-formylbenzoic acid").unwrap(),
        P6516ModifiedDicarboxylicAcidRoute::PreferredSystematicAldehydic
    );
    assert_eq!(
        p65_1_6_modified_dicarboxylic_acid_route("glyoxylic acid").unwrap(),
        P6516ModifiedDicarboxylicAcidRoute::RejectedObsoleteGlyoxylic
    );
}

#[test]
fn p65_1_7_1_carboacyl_definition_separates_preferred_and_general_forms() {
    assert_eq!(
        p65_1_7_1_carboacyl_definition("propanoyl").unwrap(),
        P65171CarboacylDefinition::Monoacyl
    );
    assert_eq!(
        p65_1_7_1_carboacyl_definition("decanedioyl").unwrap(),
        P65171CarboacylDefinition::Diacyl
    );
    assert_eq!(
        p65_1_7_1_carboacyl_definition("1-oxopropyl").unwrap(),
        P65171CarboacylDefinition::GeneralSubstitutiveAlternative
    );
}

#[test]
fn p65_1_7_acyl_prefixes_distinguish_systematic_and_retained_routes() {
    // P-65.1.7.2 keeps the listed acyl prefixes from preferred retained acids as
    // preferred; P-65.1.7.3 general-only traditional prefixes map to systematic forms.
    assert_eq!(
        p65_1_7_acyl_group_rule("propanoyl").unwrap().kind,
        P6517AcylGroupKind::PreferredOyl
    );
    let acetyl = p65_1_7_acyl_group_rule("acetyl").unwrap();
    assert_eq!(acetyl.kind, P6517AcylGroupKind::RetainedPreferred);
    assert_eq!(acetyl.preferred_prefix, "acetyl");
    let propionyl = p65_1_7_acyl_group_rule("propionyl").unwrap();
    assert_eq!(propionyl.kind, P6517AcylGroupKind::RetainedGeneralOnly);
    assert_eq!(propionyl.preferred_prefix, "propanoyl");
    assert_eq!(
        p65_1_7_acyl_group_rule("thioacetyl")
            .unwrap()
            .preferred_prefix,
        "ethanethioyl"
    );
    assert_eq!(
        p65_1_7_acyl_group_rule("cyclohexanecarbonyl").unwrap().kind,
        P6517AcylGroupKind::PreferredCarbonyl
    );
    assert_eq!(
        p65_1_7_acyl_group_rule("1-oxo-4-sulfanylidenebutane-1,4-diyl")
            .unwrap()
            .kind,
        P6517AcylGroupKind::MixedPreferred
    );
}

#[test]
fn p65_1_8_formic_acid_substitution_boundary_is_explicit() {
    assert_eq!(
        p65_1_8_formic_substitution_route("Cl").unwrap(),
        P6518FormicSubstitutionRoute::ForbiddenUseCarbonicAcidReplacement
    );
    assert_eq!(
        p65_1_8_formic_substitution_route("nitroformic acid").unwrap(),
        P6518FormicSubstitutionRoute::PermittedFormicSubstitution
    );
    assert_eq!(
        p65_1_8_formic_substitution_route("carbonochloridoyl").unwrap(),
        P6518FormicSubstitutionRoute::PreferredSystematicAcyl
    );
}

#[test]
fn p65_2_1_carbonic_acid_routes_keep_acyl_and_ylidene_valences_separate() {
    assert_eq!(
        p65_2_1_carbonic_acid_route("carbamic acid").unwrap(),
        P6521CarbonicAcidRoute::RetainedPin
    );
    assert_eq!(
        p65_2_1_carbonic_acid_route("carbonochloridic acid").unwrap(),
        P6521CarbonicAcidRoute::FunctionalReplacementPin
    );
    assert_eq!(
        p65_2_1_carbonic_acid_route("carbonochloridoyl").unwrap(),
        P6521CarbonicAcidRoute::PreferredAcylPrefix
    );
    assert_eq!(
        p65_2_1_carbonic_acid_route("oxomethylidene").unwrap(),
        P6521CarbonicAcidRoute::PreferredNonacylYlidene
    );
}

#[test]
fn p65_2_2_cyanic_acid_keeps_traditional_pins_and_prefixes() {
    assert_eq!(
        p65_2_2_cyanic_acid_route("cyanic acid").unwrap(),
        P6522CyanicAcidRoute::RetainedPin
    );
    assert_eq!(
        p65_2_2_cyanic_acid_route("carbononitridic acid").unwrap(),
        P6522CyanicAcidRoute::GeneralCarbononitridic
    );
    assert_eq!(
        p65_2_2_cyanic_acid_route("thiocyanato").unwrap(),
        P6522CyanicAcidRoute::PreferredTraditionalPrefix
    );
}

#[test]
fn p65_2_3_polycarbonic_acids_use_prefix_replacement_and_element_locants() {
    assert_eq!(
        p65_2_3_polycarbonic_route("dicarbonic acid").unwrap(),
        P6523PolycarbonicRoute::RetainedPolyacidPin
    );
    assert_eq!(
        p65_2_3_polycarbonic_route("2-imidodicarbonic acid").unwrap(),
        P6523PolycarbonicRoute::PrefixFunctionalReplacement
    );
    assert_eq!(
        p65_2_3_polycarbonic_route("1,3-dithiodicarbonic S1,S3-acid").unwrap(),
        P6523PolycarbonicRoute::SuperscriptElementLocants
    );
    assert_eq!(
        p65_2_3_polycarbonic_route("(carboxyoxy)formyl").unwrap(),
        P6523PolycarbonicRoute::RejectedFormylSubstituent
    );
}

#[test]
fn p65_3_oxoacid_suffix_prefix_and_acyl_routes_are_distinct() {
    assert_eq!(
        p65_3_sulfur_selenium_tellurium_oxoacid_route("benzenesulfonic acid").unwrap(),
        P653OxoacidRoute::PreferredSuffix
    );
    assert_eq!(
        p65_3_sulfur_selenium_tellurium_oxoacid_route("sulfino").unwrap(),
        P653OxoacidRoute::PreferredSimplePrefix
    );
    assert_eq!(
        p65_3_sulfur_selenium_tellurium_oxoacid_route("benzenesulfonyl").unwrap(),
        P653OxoacidRoute::PreferredDirectAcylPrefix
    );
    assert_eq!(
        p65_3_sulfur_selenium_tellurium_oxoacid_route("phenylsulfonyl").unwrap(),
        P653OxoacidRoute::GeneralConcatenatedAcylPrefix
    );
}

#[test]
fn p65_5_halides_and_pseudohalides_have_source_ordered_seniority() {
    let chloride = p65_5_halide_or_pseudohalide_class("chloride").unwrap();
    let azide = p65_5_halide_or_pseudohalide_class("azide").unwrap();
    let cyanide = p65_5_halide_or_pseudohalide_class("cyanide").unwrap();
    assert_eq!(chloride, P655HalideOrPseudohalide::Chloride);
    assert!(p65_5_class_seniority_rank(chloride) < p65_5_class_seniority_rank(azide));
    assert!(p65_5_class_seniority_rank(azide) < p65_5_class_seniority_rank(cyanide));
    assert_eq!(
        p65_5_acyl_halide_route("acetyl chloride").unwrap(),
        P655AcylHalideRoute::FunctionalClass
    );
    assert_eq!(
        p65_5_acyl_halide_route("carbononitridic chloride").unwrap(),
        P655AcylHalideRoute::PreferredCarbononitridicClass
    );
}

#[test]
fn p65_6_salts_and_esters_use_distinct_functional_class_routes() {
    assert_eq!(
        p65_6_salt_or_ester_route("potassium butanoate").unwrap(),
        P656SaltOrEsterRoute::NeutralSalt
    );
    assert_eq!(
        p65_6_salt_or_ester_route("potassium 6-carboxyhexanoate").unwrap(),
        P656SaltOrEsterRoute::PreferredSubstitutiveAcidSalt
    );
    assert_eq!(
        p65_6_salt_or_ester_route("ethyl acetate").unwrap(),
        P656SaltOrEsterRoute::MonoesterFunctionalClass
    );
    assert_eq!(
        p65_6_salt_or_ester_route("ethane-1,2-diyl diacetate").unwrap(),
        P656SaltOrEsterRoute::MultiplicativeEster
    );
    assert_eq!(
        p65_6_salt_or_ester_route("3-(benzoyloxy)propanoic acid").unwrap(),
        P656SaltOrEsterRoute::EsterPrefix
    );
    assert_eq!(
        p65_6_salt_or_ester_route("trimethylsilyl acetate").unwrap(),
        P656SaltOrEsterRoute::Pseudoester
    );
}

#[test]
fn p65_6_complex_partial_cyclic_and_replacement_esters_choose_source_routes() {
    assert_eq!(
        p65_6_salt_or_ester_route("dimethyl ethane-1,2-diyl dibutanedioate").unwrap(),
        P656SaltOrEsterRoute::ComplexPolyester
    );
    assert_eq!(
        p65_6_salt_or_ester_route("sodium 4-ethoxy-4-oxobutanoate").unwrap(),
        P656SaltOrEsterRoute::PreferredSubstitutivePartialEster
    );
    assert_eq!(
        p65_6_salt_or_ester_route("sodium ethyl succinate").unwrap(),
        P656SaltOrEsterRoute::GeneralHydrogenPartialEster
    );
    assert_eq!(
        p65_6_salt_or_ester_route("S-ethyl hexanethioate").unwrap(),
        P656SaltOrEsterRoute::FunctionalReplacementEster
    );
    assert_eq!(
        p65_6_salt_or_ester_route("oxolan-2-one").unwrap(),
        P656SaltOrEsterRoute::CyclicEsterHeterocycle
    );
    assert_eq!(
        p65_6_salt_or_ester_route("ethane-1,1-diyl dibutanoate").unwrap(),
        P656SaltOrEsterRoute::AcylalEster
    );
    assert_eq!(
        p65_6_salt_or_ester_route("acetic boric trianhydride").unwrap(),
        P656SaltOrEsterRoute::PseudoesterAsAnhydride
    );
}

#[test]
fn p65_7_anhydrides_select_identity_junction_multiplicity_and_cycle_routes() {
    assert_eq!(
        p65_7_anhydride_route("acetic anhydride").unwrap(),
        P657AnhydrideRoute::SymmetricClassName
    );
    assert_eq!(
        p65_7_anhydride_route("acetic propanoic anhydride").unwrap(),
        P657AnhydrideRoute::MixedAlphabeticalClassName
    );
    assert_eq!(
        p65_7_anhydride_route("benzoic thioanhydride").unwrap(),
        P657AnhydrideRoute::ChalcogenJunctionClassName
    );
    assert_eq!(
        p65_7_anhydride_route("acetic thioperoxyanhydride").unwrap(),
        P657AnhydrideRoute::PeroxyJunctionClassName
    );
    assert_eq!(
        p65_7_anhydride_route("1,1′-trioxidanediyldi(ethan-1-one)").unwrap(),
        P657AnhydrideRoute::PseudoketoneDiacylChain
    );
    assert_eq!(
        p65_7_anhydride_route("3-oxa-6-thia-5-selena-4-telluraoctane-2,7-dione").unwrap(),
        P657AnhydrideRoute::SkeletalReplacementDiacylChain
    );
    assert_eq!(
        p65_7_anhydride_route("acetic butanedioic 4-(propanoyloxy)-4-oxobutanoic dianhydride")
            .unwrap(),
        P657AnhydrideRoute::LinearPolyacidSubstitutive
    );
    assert_eq!(
        p65_7_anhydride_route("oxolane-2,5-dione").unwrap(),
        P657AnhydrideRoute::PreferredCyclicPseudoketone
    );
    assert_eq!(
        p65_7_anhydride_route("succinic anhydride").unwrap(),
        P657AnhydrideRoute::GeneralCyclicAcidClassName
    );
}

#[test]
fn p66_1_amide_routes_cover_primary_retained_prefix_and_advanced_boundaries() {
    assert_eq!(
        p66_1_amide_rule("oxoacid amino-replacement derivative")
            .unwrap()
            .route,
        P661AmideRoute::AcidDerivativeDefinition
    );
    assert_eq!(
        p66_1_amide_rule("hexanamide").unwrap().route,
        P661AmideRoute::PrimaryCarboxamideSuffix
    );
    assert_eq!(
        p66_1_amide_rule("formamide").unwrap().route,
        P661AmideRoute::RetainedPrimaryPin
    );
    assert_eq!(
        p66_1_amide_rule("furanamide").unwrap().route,
        P661AmideRoute::RetainedGeneralOnly
    );
    assert_eq!(
        p66_1_amide_rule("carbamoyl").unwrap().route,
        P661AmideRoute::CarbamoylPrefix
    );
    assert_eq!(
        p66_1_amide_rule("sulfonamide").unwrap().route,
        P661AmideRoute::ChalcogenOxoacidAmideSuffix
    );
    assert_eq!(
        p66_1_amide_rule("N1,N2-dimethyloxamide").unwrap().route,
        P661AmideRoute::NSubstitutedPrimaryAmide
    );
    assert_eq!(
        p66_1_amide_rule("1-amino-1-oxo").unwrap().route,
        P661AmideRoute::TerminalAminoOxoPrefix
    );
    assert_eq!(
        p66_1_amide_rule("benzamido").unwrap().route,
        P661AmideRoute::AmidoPrefix
    );
    assert_eq!(
        p66_1_amide_rule("thioamide").unwrap().route,
        P661AmideRoute::ChalcogenAnalogue
    );
    assert_eq!(
        p66_1_amide_rule("lactam").unwrap().route,
        P661AmideRoute::CyclicPseudoketone
    );
    assert_eq!(
        p66_1_amide_rule("urea").unwrap().route,
        P661AmideRoute::UreaRetainedPin
    );
    assert_eq!(
        p66_1_amide_rule("cyanamide").unwrap().route,
        P661AmideRoute::CyanamideRetainedPin
    );
    assert_eq!(
        p66_1_amide_rule("biuret").unwrap().route,
        P661AmideRoute::PolycarbonicDiamide
    );
    assert_eq!(
        p66_1_amide_rule("secondary amide").unwrap().route,
        P661AmideRoute::SecondaryOrTertiaryNAcyl
    );
    assert_eq!(
        p66_1_amide_rule("hidden amide").unwrap().route,
        P661AmideRoute::HiddenAmidePseudoketone
    );
    assert_eq!(
        p66_1_amide_rule("amide seniority").unwrap().route,
        P661AmideRoute::AmideSeniority
    );
    assert!(p66_1_amide_rule("amide-like nickname").is_err());
}

#[test]
fn p66_2_imide_routes_are_explicit() {
    assert_eq!(
        p66_2_imide_rule("acyclic imide").unwrap(),
        P662ImideRoute::AcyclicNAcylAmide
    );
    assert_eq!(
        p66_2_imide_rule("succinimide").unwrap(),
        P662ImideRoute::GeneralAcidImideAlternative
    );
    assert_eq!(
        p66_2_imide_rule("imido").unwrap(),
        P662ImideRoute::GeneralImidoAlternative
    );
    assert_eq!(
        p66_2_imide_rule("pyrrolidine-2,5-dione").unwrap(),
        P662ImideRoute::CyclicPseudoketonePreferred
    );
    assert_eq!(
        p66_2_imide_rule("2,5-dioxopyrrolidin-1-yl").unwrap(),
        P662ImideRoute::SystematicNylPreferred
    );
    assert!(p66_2_imide_rule("imide salt").is_err());
}

#[test]
fn p66_3_hydrazide_routes_cover_suffix_prefix_substitution_and_special_families() {
    assert_eq!(
        p66_3_hydrazide_rule("oxoacid hydrazino-replacement derivative").unwrap(),
        P663HydrazideRoute::AcidDerivativeDefinition
    );
    assert_eq!(
        p66_3_hydrazide_rule("ethanehydrazide").unwrap(),
        P663HydrazideRoute::SystematicHydrazideSuffix
    );
    assert_eq!(
        p66_3_hydrazide_rule("acetohydrazide").unwrap(),
        P663HydrazideRoute::RetainedHydrazidePin
    );
    assert_eq!(
        p66_3_hydrazide_rule("hydrazinecarbonyl").unwrap(),
        P663HydrazideRoute::HydrazidePrefix
    );
    assert_eq!(
        p66_3_hydrazide_rule("N'-methylhydrazide").unwrap(),
        P663HydrazideRoute::SubstitutedHydrazide
    );
    assert_eq!(
        p66_3_hydrazide_rule("thiohydrazide").unwrap(),
        P663HydrazideRoute::ChalcogenAnalogue
    );
    assert_eq!(
        p66_3_hydrazide_rule("cyanohydrazide").unwrap(),
        P663HydrazideRoute::RetainedHydrazidePin
    );
    assert_eq!(
        p66_3_hydrazide_rule("furohydrazide").unwrap(),
        P663HydrazideRoute::RetainedHydrazideGeneralOnly
    );
    assert_eq!(
        p66_3_hydrazide_rule("acetylhydrazine").unwrap(),
        P663HydrazideRoute::RejectedHydrazineParentRoute
    );
    assert_eq!(
        p66_3_hydrazide_rule("semioxamazone").unwrap(),
        P663HydrazideRoute::Semioxamazone
    );
    assert_eq!(
        p66_3_hydrazide_rule("dicarbonic dihydrazide").unwrap(),
        P663HydrazideRoute::PolycarbonicHydrazide
    );
    assert_eq!(
        p66_3_hydrazide_rule("formohydrazido").unwrap(),
        P663HydrazideRoute::CarbonicHydrazidePrefix
    );
    assert!(p66_3_hydrazide_rule("hydrazide-ish").is_err());
}

#[test]
fn p66_4_amidine_family_routes_cover_amidine_amidrazone_hydrazidine_and_amidoxime() {
    assert_eq!(
        p66_4_amidine_family_rule("ethanimidamide").unwrap(),
        P664AmidineFamilyRoute::AmidineSuffix
    );
    assert_eq!(
        p66_4_amidine_family_rule("guanidine").unwrap(),
        P664AmidineFamilyRoute::GuanidineRetainedPin
    );
    assert_eq!(
        p66_4_amidine_family_rule("carbamimidoyl").unwrap(),
        P664AmidineFamilyRoute::AmidinePrefix
    );
    assert_eq!(
        p66_4_amidine_family_rule("formamidine disulfide").unwrap(),
        P664AmidineFamilyRoute::DithioperoxyanhydridePreferred
    );
    assert_eq!(
        p66_4_amidine_family_rule("amidrazone").unwrap(),
        P664AmidineFamilyRoute::AmidrazoneSuffix
    );
    assert_eq!(
        p66_4_amidine_family_rule("hydrazidine").unwrap(),
        P664AmidineFamilyRoute::HydrazidineSuffix
    );
    assert_eq!(
        p66_4_amidine_family_rule("amidoxime").unwrap(),
        P664AmidineFamilyRoute::AmidoximeNHydroxy
    );
    assert_eq!(
        p66_4_amidine_family_rule("acetimidamide").unwrap(),
        P664AmidineFamilyRoute::RetainedAmidineGeneralOnly
    );
    assert_eq!(
        p66_4_amidine_family_rule("imidodicarbonimidic diamide").unwrap(),
        P664AmidineFamilyRoute::CondensedGuanidineSystematic
    );
    assert_eq!(
        p66_4_amidine_family_rule("terminal amino-imino").unwrap(),
        P664AmidineFamilyRoute::TerminalAminoIminoPrefix
    );
    assert_eq!(
        p66_4_amidine_family_rule("ethanimidamido").unwrap(),
        P664AmidineFamilyRoute::AmidineAmidoPrefix
    );
    assert_eq!(
        p66_4_amidine_family_rule("N-ethanimidoylethanimidamide").unwrap(),
        P664AmidineFamilyRoute::DiamidideNAcyl
    );
    assert_eq!(
        p66_4_amidine_family_rule("hydrazinecarboximidohydrazide").unwrap(),
        P664AmidineFamilyRoute::AmidrazoneCarbonic
    );
    assert_eq!(
        p66_4_amidine_family_rule("carbamohydrazonoyl").unwrap(),
        P664AmidineFamilyRoute::AmidrazonePrefix
    );
    assert_eq!(
        p66_4_amidine_family_rule("benzenesulfinohydrazonohydrazide").unwrap(),
        P664AmidineFamilyRoute::HydrazidineChalcogenOxoacid
    );
    assert_eq!(
        p66_4_amidine_family_rule("hydrazinecarbohydrazonohydrazide").unwrap(),
        P664AmidineFamilyRoute::HydrazidineCarbonic
    );
    assert_eq!(
        p66_4_amidine_family_rule("hydrazinecarbohydrazonoyl").unwrap(),
        P664AmidineFamilyRoute::HydrazidinePrefix
    );
    assert!(p66_4_amidine_family_rule("guanidinium salt").is_err());
}

#[test]
fn p66_5_nitrile_methods_distinguish_suffix_prefix_retained_and_cyanide_routes() {
    assert_eq!(
        p66_5_nitrile_name_method("R-CN nitrile/cyanide").unwrap(),
        P665NitrileNameMethod::NitrileOrCyanideDefinition
    );
    assert_eq!(
        p66_5_nitrile_name_method("butanenitrile").unwrap(),
        P665NitrileNameMethod::NitrileSuffix
    );
    assert_eq!(
        p66_5_nitrile_name_method("cyclohexanecarbonitrile").unwrap(),
        P665NitrileNameMethod::CarbonitrileSuffix
    );
    assert_eq!(
        p66_5_nitrile_name_method("5-cyanofuran-2-carboxylic acid").unwrap(),
        P665NitrileNameMethod::CyanoPrefix
    );
    assert_eq!(
        p66_5_nitrile_name_method("formonitrile").unwrap(),
        P665NitrileNameMethod::RetainedPin
    );
    assert_eq!(
        p66_5_nitrile_name_method("furonitrile").unwrap(),
        P665NitrileNameMethod::RetainedGeneralSubstitutable
    );
    assert_eq!(
        p66_5_nitrile_name_method("propiononitrile").unwrap(),
        P665NitrileNameMethod::RetainedGeneralNonSubstitutable
    );
    assert_eq!(
        p66_5_nitrile_name_method("acetyl cyanide").unwrap(),
        P665NitrileNameMethod::AlphaOxoAcylCyanidePin
    );
    assert_eq!(
        p66_5_nitrile_name_method("methanesulfonyl cyanide").unwrap(),
        P665NitrileNameMethod::ChalcogenOxoacidCyanidePin
    );
    assert_eq!(
        p66_5_nitrile_name_method("5-oxohexanenitrile").unwrap(),
        P665NitrileNameMethod::SubstitutedNitrileSeniority
    );
    assert_eq!(
        p66_5_nitrile_name_method("carbonyl dicyanide").unwrap(),
        P665NitrileNameMethod::CarbonicFunctionalClassCyanidePin
    );
    assert_eq!(
        p66_5_nitrile_name_method("formonitrile oxide").unwrap(),
        P665NitrileNameMethod::NitrileOxidePreferredClassName
    );
    assert!(p66_5_nitrile_name_method("nitrilium cation").is_err());
}

#[test]
fn p66_6_3_and_p66_6_5_aldehyde_extensions_are_bounded() {
    assert_eq!(
        p66_6_2_polycarbonic_aldehyde_route("formic anhydride").unwrap(),
        P6662PolycarbonicAldehydeRoute::HigherClassAnhydride
    );
    assert_eq!(
        p66_6_2_polycarbonic_aldehyde_route("bis(oxomethyl) carbonate").unwrap(),
        P6662PolycarbonicAldehydeRoute::MultiplicativeFormaldehyde
    );
    assert_eq!(
        p66_6_3_aldehyde_chalcogen_rule("ethanethial").unwrap(),
        P6663AldehydeChalcogenRoute::Thial
    );
    assert_eq!(
        p66_6_3_aldehyde_chalcogen_rule("ethaneselenal").unwrap(),
        P6663AldehydeChalcogenRoute::Selenal
    );
    assert_eq!(
        p66_6_3_aldehyde_chalcogen_rule("ethanetellanal").unwrap(),
        P6663AldehydeChalcogenRoute::Tellanal
    );
    assert_eq!(
        p66_6_3_aldehyde_chalcogen_rule("thioxo").unwrap(),
        P6663AldehydeChalcogenRoute::GeneralReplacementPrefix
    );
    assert_eq!(
        p66_6_3_aldehyde_chalcogen_rule("benzenecarbothialdehyde").unwrap(),
        P6663AldehydeChalcogenRoute::CarbochalcogenAldehyde
    );
    assert_eq!(
        p66_6_3_aldehyde_chalcogen_rule("methanethioyl").unwrap(),
        P6663AldehydeChalcogenRoute::PreferredAcylPrefix
    );
    assert!(p66_6_3_aldehyde_chalcogen_rule("aldehyde hydrate").is_err());

    assert_eq!(
        p66_6_5_acetal_family_rule("1,1-diethoxypropane").unwrap(),
        P6665AcetalFamilyRoute::SubstitutiveAcetalOrKetal
    );
    assert_eq!(
        p66_6_5_acetal_family_rule("cyclic acetal").unwrap(),
        P6665AcetalFamilyRoute::CyclicAcetalHeterocycle
    );
    assert_eq!(
        p66_6_5_acetal_family_rule("cyclic ketal").unwrap(),
        P6665AcetalFamilyRoute::CyclicKetalSpiro
    );
    assert_eq!(
        p66_6_5_acetal_family_rule("hemiacetal").unwrap(),
        P6665AcetalFamilyRoute::SubstitutiveHemiacetalOrHemiketal
    );
    assert_eq!(
        p66_6_5_acetal_family_rule("thioacetal").unwrap(),
        P6665AcetalFamilyRoute::SubstitutiveChalcogenAcetalOrKetal
    );
    assert_eq!(
        p66_6_5_acetal_family_rule("thiohemiacetal").unwrap(),
        P6665AcetalFamilyRoute::SubstitutiveChalcogenHemiacetalOrHemiketal
    );
    assert!(p66_6_5_acetal_family_rule("aldehyde hydrate").is_err());
}

#[test]
fn public_roundtrip_cites_p_65_1_2_4_polyfunctional_carboxylic_acids() {
    assert_public_oxygen_roundtrip_cites("P-65.1.2.4", "OC(=O)CC(=O)O", "propanedioic acid");
}

#[test]
fn public_names_cite_p_65_6_3_3_1_simple_monoesters() {
    for (smiles, expected) in [
        ("COC(C)=O", "methyl acetate"),
        ("CCOC(=O)CC", "ethyl propanoate"),
        ("COC(=O)C=C", "methyl prop-2-enoate"),
        ("CCOC(=O)C(C)C", "ethyl 2-methylpropanoate"),
    ] {
        let graph = parse_smiles(smiles).unwrap();
        let named = structure_to_name(
            &graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap();
        assert_eq!(named.name, expected);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-65.6.3.3.1"),
            "{expected} did not cite P-65.6.3.3.1: {:?}",
            named.decisions
        );
        validate_decision_trace(&named.decisions).unwrap();
    }
}

#[test]
fn simple_monoester_slice_does_not_flatten_cyclic_esters() {
    let graph = parse_smiles("O=C1CCCO1").unwrap();
    // P-65.6.3.5.1: this is a lactone with an existing heterocyclic
    // PIN. The ordinary acyclic ester plan must decline it, preserving closure.
    assert!(chemsema_nomenclature::english::plan::plan_organic_graph(&graph).unwrap().is_none());
    let named = structure_to_name(
        &graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(named.name,"oxolan-2-one");
    assert!(named.decisions.iter().any(|d|d.source_section.split('/').next()==Some("P-65.6.3.5.1")));
    let parsed=name_to_structure(&NameInput {name:named.name,language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();
    assert!(parsed.graph.is_isomorphic_to(&graph).unwrap());
}

#[test]
fn public_roundtrip_cites_p_65_1_1_1_retained_free_acid_pins() {
    assert_public_oxygen_roundtrip_cites_kind(
        "P-65.1.1.1",
        "CC(=O)O",
        "acetic acid",
        NameKind::Retained,
    );
}

#[test]
fn public_roundtrip_cites_p_65_1_8_formic_acid() {
    assert_public_oxygen_roundtrip_cites_kind(
        "P-65.1.8",
        "C(=O)O",
        "formic acid",
        NameKind::Retained,
    );
}

#[test]
fn public_roundtrip_cites_p_66_6_4_polyfunctional_aldehydes() {
    assert_public_oxygen_roundtrip_cites("P-66.6.4", "O=CCCC=O", "butanedial");
}

#[test]
fn oxygen_names_roundtrip_to_isomorphic_graphs() {
    for name in [
        "methanol",
        "propan-2-ol",
        "butane-1,3-diol",
        "heptan-3-one",
        "butane-2,3-dione",
        "formaldehyde",
        "butanedial",
        "acetic acid",
        "hexanedioic acid",
        "methoxymethane",
        "methoxyethane",
        "ethoxyethane",
    ] {
        let parsed = parse_oxygen_name(name).unwrap();
        assert_eq!(parsed.canonical_name, name);
        assert_eq!(name_oxygen_compound(&parsed.graph).unwrap().name, name);
    }
}

#[test]
fn simple_ether_slice_rejects_noncanonical_or_out_of_scope_names() {
    assert!(parse_oxygen_name("ethoxymethane").is_err());
    assert!(parse_oxygen_name("dimethyl ether").is_err());
    assert!(parse_oxygen_name("diethyl ether").is_err());
    // P-63.2.2.2/P-63.2.4.1 (frozen PDF pp. 534–536): the mapped
    // alkoxy domain now includes this C3 parent. Independent atom/bond
    // identity is additionally checked in english_ether_method_selection.
    let parsed = parse_oxygen_name("1-methoxypropane").unwrap();
    assert_eq!(parsed.canonical_name, "1-methoxypropane");
    assert_eq!(
        name_oxygen_compound(&parsed.graph).unwrap().name,
        "1-methoxypropane"
    );
}

#[test]
fn mixed_characteristic_groups_follow_seniority_and_roundtrip() {
    let examples = [
        ("CC(O)C=O", "2-hydroxypropanal"),
        ("CC(=O)C(O)C", "3-hydroxybutan-2-one"),
        ("O=CCCC(=O)O", "4-oxobutanoic acid"),
    ];
    for (smiles, name) in examples {
        let graph = parse_smiles(smiles).unwrap();
        assert_eq!(name_oxygen_compound(&graph).unwrap().name, name);
        let parsed = parse_oxygen_name(name).unwrap();
        assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
        validate_decision_trace(&parsed.decisions).unwrap();
    }
}

#[test]
fn branched_and_unsaturated_blue_book_examples_are_named() {
    let examples = [
        ("CC(C)(O)C", "2-methylpropan-2-ol"),
        ("CC(=O)CCC(C)C", "5-methylhexan-2-one"),
        ("OCC=CCCO", "pent-2-ene-1,5-diol"),
        ("C=C(C)C(=O)O", "2-methylprop-2-enoic acid"),
        ("C=CC(=O)O", "prop-2-enoic acid"),
        ("CC=CC=O", "but-2-enal"),
    ];
    for (smiles, expected) in examples {
        let named = name_oxygen_compound(&parse_smiles(smiles).unwrap()).unwrap();
        assert_eq!(named.name, expected);
        validate_decision_trace(&named.decisions).unwrap();
        let parsed = parse_oxygen_name(expected).unwrap();
        assert!(
            parse_smiles(smiles)
                .unwrap()
                .is_isomorphic_to(&parsed.graph)
                .unwrap()
        );
    }
}

#[test]
fn fourth_chapter_p46_substituents_use_one_real_graph_route_on_functional_parents() {
    for (smiles, expected) in [
        ("CC(=O)CCCC(C(C)C)CCCC", "6-(propan-2-yl)decan-2-one"),
        ("CC(=O)CCCC(C=C)CCCC", "6-ethenyldecan-2-one"),
    ] {
        let graph = parse_smiles(smiles).unwrap();
        let named = name_oxygen_compound(&graph).unwrap();
        assert_eq!(named.name, expected);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-46.0"),
            "{expected} did not expose the P-46 graph construction in its decision trace"
        );
        validate_decision_trace(&named.decisions).unwrap();
    }

    for (smiles, name) in [
        ("CC(=O)CCCC(C(C)C)CCCC", "6-(propan-2-yl)decan-2-one"),
        ("CC(=O)CCCC(C=C)CCCC", "6-ethenyldecan-2-one"),
    ] {
        let graph = parse_smiles(smiles).unwrap();
        let parsed = parse_oxygen_name(name).unwrap();
        assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
        assert_eq!(parsed.canonical_name, name);
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-46.0"),
            "{name} inverse path did not preserve the P-46 decision"
        );
    }
}

#[test]
fn functional_parent_selection_ignores_graph_storage_order() {
    for smiles in ["CC(C)(O)C", "CC(=O)CCC(C)C", "C=C(C)C(=O)O"] {
        let graph = parse_smiles(smiles).unwrap();
        let expected = name_oxygen_compound(&graph).unwrap().name;
        let mut reordered = graph.clone();
        reordered.atoms.reverse();
        reordered.bonds.reverse();
        reordered.components[0].atoms.reverse();
        assert_eq!(name_oxygen_compound(&reordered).unwrap().name, expected);
    }
}

#[test]
fn fourth_chapter_real_route_keeps_halogen_below_the_alcohol_parent() {
    // P-41 Table 4.1: hydroxy compounds (class 17) select the suffix
    // parent before lambda1-halogen substituents (class 43). P-44 then
    // selects/numbers that parent and P-45 cites the chloro prefix.
    for (smiles, expected) in [
        // P-14.3.3, PDF p.67: essential prefix locants require the suffix locant.
        ("OCCCl", "2-chloroethan-1-ol"),
        ("OCC(F)F", "2,2-difluoroethan-1-ol"),
        ("OCC(Br)Cl", "2-bromo-2-chloroethan-1-ol"),
    ] {
        let graph = parse_smiles(smiles).unwrap();
        let named = structure_to_name(
            &graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap();
        assert_eq!(named.name, expected);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-14.4")
        );
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-41")
        );
        validate_decision_trace(&named.decisions).unwrap();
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
fn public_p51_4_1_conflicting_suffixes_preserve_both_structures_without_pin() {
    use chemsema_nomenclature::NamingFailure;
    let graph=parse_smiles("O=C(O)COCCOCCOCCOCC(=O)O").unwrap();
    let mut options=NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred};
    assert!(matches!(structure_to_name(&graph,&options), Err(NamingFailure::Unresolved{..})));
    options.kind=NameKind::Systematic;
    let general=structure_to_name(&graph,&options).unwrap();
    assert_eq!(general.kind,NameKind::Systematic);
    assert!(!general.warnings.is_empty());
    assert_eq!(general.name,"3,6,9,12-tetraoxatetradecane-1,14-dioic acid");
    for name in ["3,6,9,12-tetraoxatetradecane-1,14-dioic acid","3,6,9,12-tetraoxatetradecanedioic acid"] {
        let mut input=NameInput{name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)};
        let parsed=name_to_structure(&input).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&graph).unwrap());
        assert!(parse_oxygen_name(name).unwrap().graph.is_isomorphic_to(&graph).unwrap());
        input.kind=Some(NameKind::Preferred);
        assert!(matches!(name_to_structure(&input),Err(NamingFailure::Unresolved{..})));
    }
}
#[test]
fn public_p51_4_1_real_paths_number_oxa_before_suffixes() {
    for (sm,name) in [
        ("O=C(O)COCOCCOCCCOCC(=O)O","3,5,8,12-tetraoxatetradecane-1,14-dioic acid"),
        ("O=C(O)COCCOCCOCCOCCC(=O)O","3,6,9,12-tetraoxapentadecane-1,15-dioic acid"),
        ("O=C(O)COCCOCCOCCOCCOCC(=O)O","3,6,9,12,15-pentaoxaheptadecane-1,17-dioic acid"),
        ("O=C(O)COCCOCCOCCOCCCCCCCCCC(=O)O","3,6,9,12-tetraoxadocosane-1,22-dioic acid"),
    ] {
        let mut graph=parse_smiles(sm).unwrap();
        let source=NameInput{name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
        assert!(name_to_structure(&source).unwrap().graph.is_isomorphic_to(&graph).unwrap());
        for i in 1..5 {
            graph.atoms.swap(i,2*i+1);
            graph.bonds.rotate_right(i);
            let actual=structure_to_name(&graph,&NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap();
            assert_eq!(actual.name,name);
            validate_decision_trace(&actual.decisions).unwrap();
        }
    }
    for name in ["4,7,10,13-tetraoxapentadecane-1,15-dioic acid","3,6,9,12-tetraoxapentadecanedioic acid"] {
        let mut source=NameInput{name:name.into(),language:NamingLanguage::English,kind:None};
        let graph=parse_smiles("O=C(O)COCCOCCOCCOCCC(=O)O").unwrap();
        assert!(name_to_structure(&source).unwrap().graph.is_isomorphic_to(&graph).unwrap());
        source.kind=Some(NameKind::Systematic);
        assert!(name_to_structure(&source).is_err());
    }
    for name in ["3,6,9,12-tetraoxapentadecane-1,14-dioic acid","3,6,6,12-tetraoxapentadecane-1,15-dioic acid"] {
        assert!(name_to_structure(&NameInput{name:name.into(),language:NamingLanguage::English,kind:None}).is_err());
    }
}

#[test]
fn ether_diacids_use_physical_bridges_and_both_real_acid_ends() {
    let options=NamingOptions { language:NamingLanguage::English, kind:NameKind::Preferred };
    let mut issues=vec![];
    for (word,sm) in [
        ("2,2'-[methylenebis(oxy)]diacetic acid","O=C(O)COCOCC(=O)O"),
        ("2,2'-[ethane-1,2-diylbis(oxy)]diacetic acid","O=C(O)COCCOCC(=O)O"),
        ("2,2'-[propane-1,3-diylbis(oxy)]diacetic acid","O=C(O)COCCCOCC(=O)O"),
        ("2,2'-[oxybis(ethane-2,1-diyloxy)]diacetic acid","O=C(O)COCCOCCOCC(=O)O"),
        ("2,2'-[oxybis(propane-3,1-diyloxy)]diacetic acid","O=C(O)COCCCOCCCOCC(=O)O"),
    ] {
        let mut g=parse_smiles(sm).unwrap();
        for a in &mut g.atoms {a.id=format!("real-{}",a.id);}
        for b in &mut g.bonds {for id in &mut b.atoms {*id=format!("real-{id}");}}
        for c in &mut g.components {for id in &mut c.atoms {*id=format!("real-{id}");}}
        g.atoms.rotate_left(3);
        g.atoms.swap(0,4);
        g.bonds.reverse();
        g.validate().unwrap();
        for result in [name_oxygen_compound(&g),structure_to_name(&g,&options)] {
            match result {
                Ok(named) if named.name==word && named.decisions.iter().any(|d|d.source_section=="P-51.3.1")=>chemsema_nomenclature::rules::validate_decision_trace(&named.decisions).unwrap(),
                other=>issues.push(format!("{word} forward {other:?}")),
            }
        }
        let input=NameInput {name:word.into(),language:options.language,kind:Some(options.kind)};
        match name_to_structure(&input) {
            Ok(p) if p.graph.is_isomorphic_to(&g).unwrap()=>(),
            _=>issues.push(format!("{word} inverse")),
        }
        if !parse_oxygen_name(word).is_ok_and(|p|p.graph.is_isomorphic_to(&g).unwrap()) {
            issues.push(format!("{word} oxygen inverse"));
        }
    }
    assert!(issues.is_empty(),"{issues:?}");
    for name in ["2,2'-[oxybis(propane-1,3-diyloxy)]diacetic acid","2,2'-[propane-1,2-diylbis(oxy)]diacetic acid"] {
        assert!(name_to_structure(&NameInput{name:name.into(),language:options.language,kind:Some(options.kind)}).is_err());
    }
    for sm in ["O=C(O)COCCOCCCOCC(=O)O","O=C(O)COCCOCCC(=O)O","O=C(O)COC=COCC(=O)O"] {
        let g=parse_smiles(sm).unwrap();
        assert!(!structure_to_name(&g,&options).is_ok_and(|n|n.name.ends_with("diyloxy)]diacetic acid")||n.name.ends_with("diylbis(oxy)]diacetic acid")));
    }
}

#[test]
fn aryl_ether_acids_compare_physical_substitution_before_multiplication() {
    let options=NamingOptions { language:NamingLanguage::English, kind:NameKind::Preferred };
    let mut failures=Vec::new();
    for (word,sm,rule) in [
        ("4,4'-oxybis(2-chlorobenzoic acid)","O=C(O)c1c(Cl)cc(Oc2ccc(C(=O)O)c(Cl)c2)cc1","P-51.3.1"),
        ("4-(4-carboxy-2-chlorophenoxy)-2-chlorobenzoic acid","O=C(O)c1c(Cl)cc(Oc2c(Cl)cc(C(=O)O)cc2)cc1","P-51.3.3"),
        ("4,4'-oxybis(2-bromobenzoic acid)","O=C(O)c1c(Br)cc(Oc2ccc(C(=O)O)c(Br)c2)cc1","P-51.3.1"),
        ("2-bromo-4-(2-bromo-4-carboxyphenoxy)benzoic acid","O=C(O)c1c(Br)cc(Oc2c(Br)cc(C(=O)O)cc2)cc1","P-51.3.3"),
        ("2,2'-oxybis(5-fluorobenzoic acid)","O=C(O)c1cc(F)ccc1Oc1ccc(F)cc1C(=O)O","P-51.3.1"),
        ("3,3'-oxydibenzoic acid","O=C(O)c1cccc(Oc2cccc(C(=O)O)c2)c1","P-51.3.1"),
        ("3-(4-carboxyphenoxy)benzoic acid","O=C(O)c1cccc(Oc2ccc(C(=O)O)cc2)c1","P-51.3.3"),
    ] {
        let mut g=parse_smiles(sm).unwrap();
        g.atoms.rotate_left(9);g.bonds.reverse();
        let input=NameInput {name:word.into(),language:options.language,kind:Some(options.kind)};
        for n in [structure_to_name(&g,&options),name_oxygen_compound(&g)] {
            match n {
                Ok(n) if n.name==word && n.decisions.iter().any(|d|d.source_section==rule)=>if let Err(err)=chemsema_nomenclature::rules::validate_decision_trace(&n.decisions) { failures.push(err); },
                other=>failures.push(format!("{word}: {other:?}")),
            }
        }
        if !name_to_structure(&input).is_ok_and(|p|p.graph.is_isomorphic_to(&g).unwrap()) {failures.push(format!("{word}: inverse"));}
    }
    assert!(failures.is_empty(),"{failures:?}");
    let kekule=parse_smiles("O=C(O)C1=C(Cl)C=C(OC2=CC=C(C(=O)O)C(Cl)=C2)C=C1").unwrap();
    assert_eq!(structure_to_name(&kekule,&options).unwrap().name,"4,4'-oxybis(2-chlorobenzoic acid)");
    let opposite="4,4′-oxybis(6-chlorobenzoic acid)";
    let input=NameInput{name:opposite.into(),language:options.language,kind:Some(options.kind)};
    let a=chemsema_nomenclature::analyze_name(&input,&Default::default()).unwrap();
    assert!(a.input_requirement.is_err());
    assert!(a.parsed.graph.is_isomorphic_to(&parse_smiles("O=C(O)c1c(Cl)cc(Oc2ccc(C(=O)O)c(Cl)c2)cc1").unwrap()).unwrap());
}

#[test]
fn repeated_acid_ports_keep_real_sites_and_general_sources() {
    let options=NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred};
    let input=|name:&str,kind|NameInput{name:name.into(),language:options.language,kind};
    for (sm,pin,general) in [
        ("O=C(O)Cc1cc(CC(=O)O)cc(CC(=O)O)c1","2,2',2''-(benzene-1,3,5-triyl)triacetic acid","benzene-1,3,5-triacetic acid"),
        ("O=C(O)Cc1c(CC(=O)O)cc(CC(=O)O)cc1","2,2',2''-(benzene-1,2,4-triyl)triacetic acid","benzene-1,2,4-triacetic acid"),
        ("O=C(O)Cc1ccc(CC(=O)O)cc1","2,2'-(1,4-phenylene)diacetic acid","benzene-1,4-diacetic acid"),
        ("O=C(O)Cc1cc2ccccc2cc1CC(=O)O","2,2'-(naphthalene-2,3-diyl)diacetic acid","naphthalene-2,3-diacetic acid"),
        ("O=C(O)CN(CC(=O)O)CCN(CC(=O)O)CC(=O)O","2,2′,2″,2‴-(ethane-1,2-diyldinitrilo)tetraacetic acid","N,N'-(ethane-1,2-diyl)bis[N-(carboxymethyl)glycine]"),
        ("O=C(O)CN(CC(=O)O)CCCN(CC(=O)O)CC(=O)O","2,2′,2″,2‴-(propane-1,3-diyldinitrilo)tetraacetic acid","N,N′-(propane-1,3-diyl)bis[N-(carboxymethyl)glycine]"),
    ] {
        // P-100/P-103.2.3 does not promote the result of a local
        // P-45.1.2 comparison to a global PIN for glycine derivatives.
        let request=if sm.contains('N'){NameKind::Systematic}else{options.kind};
        let mut g=parse_smiles(sm).unwrap();
        let original=g.clone();
        g.atoms.sort_by_key(|a|a.id.bytes().fold(0u32,|v,b|(v*37+u32::from(b))%101));
        g.bonds.reverse();
        let named=structure_to_name(&g,&NamingOptions{language:options.language,kind:request}).unwrap_or_else(|err|panic!("{sm} {err:?}"));
        assert_eq!(named.name,pin);
        chemsema_nomenclature::rules::validate_decision_trace(&named.decisions).unwrap();
        for word in [pin,&pin.replace('\'',"′").replace('″',"′′").replace('‴',"′′′")]{
            let p=name_to_structure(&input(word,Some(request))).unwrap_or_else(|e|panic!("{word} {e:?}"));
            assert!(p.graph.is_isomorphic_to(&original).unwrap(),"{word}");
        }
        let a=chemsema_nomenclature::analyze_name(&input(general,Some(options.kind)),&Default::default()).unwrap();
        assert!(a.input_requirement.is_err(),"{general}");
        assert!(a.parsed.graph.is_isomorphic_to(&original).unwrap());
        assert!(name_to_structure(&input(general,Some(NameKind::Systematic))).is_ok(),"{general}");
    }
    let general_options=NamingOptions{language:options.language,kind:NameKind::Systematic};
    let long=format!("O=C(O)CN(CC(=O)O){}N(CC(=O)O)CC(=O)O","C".repeat(21));
    let pin="2,2′,2″,2‴-(henicosane-1,21-diyldinitrilo)tetraacetic acid";
    let target=parse_smiles(&long).unwrap();
    assert_eq!(structure_to_name(&target,&general_options).unwrap().name,pin);
    assert!(name_to_structure(&input(pin,Some(general_options.kind))).unwrap().graph.is_isomorphic_to(&target).unwrap());
    let kekule=parse_smiles("C1=C(C(=CC2=CC=CC=C12)CC(=O)O)CC(=O)O").unwrap();
    assert_eq!(structure_to_name(&kekule,&options).unwrap().name,"2,2'-(naphthalene-2,3-diyl)diacetic acid");
    for word in ["2,2'-(naphthalene-2,2-diyl)diacetic acid","2,2'-(naphthalene-0,2-diyl)diacetic acid","2,2''-(naphthalene-2,3-diyl)diacetic acid","2,2'-(2,5-phenylene)diacetic acid","2,2',2'',2'''-(propane-1,2-diyldinitrilo)tetraacetic acid"]{
        assert!(name_to_structure(&input(word,Some(options.kind))).is_err(),"{word}");
    }
    for sm in ["O=C(O)CCc1cc(CC(=O)O)cc(CC(=O)O)c1","O=C(O)CN(CC(=O)O)CCN(CC(=O)O)CCC(=O)O"]{
        assert!(!structure_to_name(&parse_smiles(sm).unwrap(),&options).is_ok_and(|n|n.name.ends_with(")triacetic acid")||n.name.ends_with(")tetraacetic acid")));
    }
}
