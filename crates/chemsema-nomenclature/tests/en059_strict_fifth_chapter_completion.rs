use chemsema_nomenclature::english::advanced::{
    FreeValence, P572CharacteristicPrefixSource, P573FunctionalParentPrefixSource,
    P574ComponentCandidate, P574ComponentSelectionRule, P5711ParentHydrideKind,
    P5711ParentHydridePrefixStyle, P5712RetainedPreferredPrefix, P5713SubstitutionAllowance,
    P5715CyclicPrefixUse, P5716ModifiedHydrogenationPrefixUse, PrimeLocant,
    RetainedSubstituentPrefixStatus, SubstituentPrefix, p57_1_1_parent_hydride_prefix_style,
    p57_1_1_preferred_prefix, p57_1_2_retained_preferred_prefix,
    p57_1_3_general_only_retained_prefix, p57_1_4_no_longer_recommended_prefix,
    p57_1_5_cyclic_prefix_use, p57_1_6_modified_hydrogenation_prefix_use,
    p57_2_characteristic_prefix_source, p57_3_functional_parent_prefix_source,
    p57_4_component_selection_rules, retained_substituent_prefix_status, select_p57_4_component,
    validate_p57_1_2_retained_preferred_prefix_use,
};
use chemsema_nomenclature::english::general::SubstitutivePrefix as GeneralSubstitutivePrefix;
use chemsema_nomenclature::english::preferred::{
    NomenclatureMethod, P51BaseNomenclature, P51NameConstructionProfile,
    P51SkeletalReplacementQualification, P53RetainedParentHydrideStatus,
    P54HydrogenationLocantPriority, P54HydrogenationMethod,
    P54MonocyclicCarbocycleUnsaturationMethod, P55RetainedFunctionalParentSubstitution,
    P56SuffixReplacementRule, P511MethodSelectionRule, P513MultiplicativeUseProfile,
    P543RingAssemblyHydrogenationDecision, P544HeterocycleHydrogenationRule,
    P564DivalentPrefixEnding, P581NameStatus, P581PreferredNameCondition, P582HydrogenNotationRule,
    P583HomogeneousHeteroacyclicDecision, P583HomogeneousHeteroacyclicRule, P591MethodologyStep,
    P591SubstitutiveNamePlan, P592LocantPriorityRule, P5132MultiplicityChoiceProfile,
    P5132MultiplicityCriterion, P5141AcyclicSkeletalReplacementProfile,
    P5142CyclicSkeletalReplacementDomain, P5142CyclicSkeletalReplacementProfile,
    P5213AlternatingHeteroParentProfile, P5215HeteromonocyclePreselection,
    P5216VonBaeyerSpiroPreselection, P5217FusedHeteropolycyclePreselection,
    P5221HydrocarbonNameUse, P5223LargeHeteromonocycleNameUse, P5225PhaneNameDecision,
    P5225PhaneProfile, P5226FullereneBase, P5227RingAssemblyDecision,
    P5821IndicatedHydrogenCandidate, P5823HydrogenAccommodationPriority, P5825HydroMethodStatus,
    P5919AlwaysPrefixFamily, P5919CharacteristicGroupCandidate, P5919CharacteristicGroupRole,
    P5919CompoundContext, P5921ParentCandidate, P5921ParentSelectionScenario,
    P52243MultiparentFusionProfile, P59110NumberingCandidate, P59110NumberingFeature,
    assign_p59_1_9_characteristic_group_roles, construct_p59_1_substitutive_name,
    p51_1_method_selection_rules, p51_2_functional_class_family,
    p51_3_1_multiplicative_criteria_met, p51_3_2_multiplicity_criteria,
    p51_3_3_requires_substitutive_name, p51_4_1_acyclic_skeletal_replacement_criteria_met,
    p51_4_1_heterounit_count_for_chain, p51_4_2_cyclic_skeletal_replacement_domains,
    p51_4_2_cyclic_skeletal_replacement_is_pin, p51_5_substitutive_method_required_for_pin,
    p52_1_3_heterogeneous_acyclic_preselection_applies, p52_1_4_nonstandard_bonding_name,
    p52_1_5_heteromonocycle_preselection, p52_1_6_von_baeyer_spiro_preselection,
    p52_1_7_fused_heteropolycycle_preselection, p52_2_1_cycloalkene_name_is_pin,
    p52_2_1_hydrocarbon_name_rule, p52_2_2_hetero_name_rules, p52_2_2_preferred_hetero_name,
    p52_2_3_large_unsaturated_heteromonocycle_use, p52_2_4_1_fusion_pin_allowed,
    p52_2_4_2_large_heteromonocycle_fusion_component_allowed,
    p52_2_4_3_treat_as_multiparent_fusion, p52_2_4_fusion_rules, p52_2_5_phane_name_decision,
    p52_2_6_modified_fullerene_name_is_pin, p52_2_7_ring_assembly_decision,
    p52_2_8_ring_selected_over_chain_as_parent_hydride, p52_preselected_parent_hydride_name,
    p53_retained_parent_hydride_status, p54_1_hydrogenation_methods,
    p54_2_monocyclic_carbocycle_unsaturation_method, p54_3_ring_assembly_hydrogenation_decision,
    p54_4_hydrogenation_rules, p54_hydro_dehydro_prefix_is_alphabetized,
    p54_hydrogenation_locant_priority, p55_retained_functional_parent_substitution,
    p56_2_chalcogen_peroxol_suffix, p56_4_divalent_prefix_ending, p56_suffix_replacement_rules,
    p58_1_name_status, p58_1_preferred_name_conditions, p58_2_2_added_indicated_hydrogen_count,
    p58_2_3_hydrogen_accommodation_plan, p58_2_3_hydrogen_accommodation_priorities,
    p58_2_5_hydro_method_status, p58_2_hydrogen_notation_rules,
    p58_3_homogeneous_heteroacyclic_decision, p58_3_homogeneous_heteroacyclic_rules,
    p59_1_9_always_prefix_group, p59_1_9_is_always_prefix, p59_1_9_parent_with_suffix,
    p59_1_10_numbering_feature_order, p59_1_general_methodology_steps,
    p59_2_1_parent_selection_scenarios, p59_2_locant_priority_rules,
    select_p51_3_2_multiplicity_choice, select_p51_preferred_construction,
    select_p58_2_1_indicated_hydrogen_candidate, select_p59_2_1_parent, select_p59_numbering,
};
use chemsema_nomenclature::graph::FreeValenceOrderV1;
use chemsema_nomenclature::{
    NameInput, NameKind, NamingFailure, NamingLanguage, NamingOptions, name_to_structure,
    structure_to_name,
};

fn prefix(parent: &str, locant: usize, free_valence: FreeValence) -> SubstituentPrefix {
    SubstituentPrefix {
        parent: parent.into(),
        free_valence_locants: vec![PrimeLocant::new(locant, 0).expect("one-based locant")],
        free_valence,
        substituents: Vec::new(),
    }
}

fn name_construction(name: &str) -> P51NameConstructionProfile {
    P51NameConstructionProfile {
        name: name.into(),
        base: P51BaseNomenclature::Substitutive,
        functional_class_family: None,
        uses_functional_class_nomenclature: false,
        multiplicative: None,
        uses_multiplicative_nomenclature: false,
        multiplicative_choice: None,
        skeletal_replacement: None,
        uses_skeletal_replacement: false,
        phane_eligible: false,
        uses_phane_nomenclature: false,
    }
}

#[test]
fn evidence_v2_p_50_p_51_1_method_selection_is_source_ordered() {
    let rules = p51_1_method_selection_rules();
    assert!(rules.contains(&P511MethodSelectionRule::SubstitutiveOverFunctionalClass));
    assert!(rules.contains(&P511MethodSelectionRule::SubstitutiveOverConjunctive));
    assert!(
        rules.contains(&P511MethodSelectionRule::SkeletalReplacementOverSubstitutiveWhenApplicable)
    );
    assert!(
        rules.contains(
            &P511MethodSelectionRule::SkeletalReplacementOverMultiplicativeWhenApplicable
        )
    );
    assert!(
        rules
            .contains(&P511MethodSelectionRule::MultiplicativeOverSimpleSubstitutiveWhenApplicable)
    );
    assert!(
        rules.contains(&P511MethodSelectionRule::FunctionalClassWhenNoSubstitutiveNameIsPrescribed)
    );
}

#[test]
fn evidence_v2_p_51_1_selects_between_nomenclature_types_only_when_criteria_apply() {
    let mut ether_functional = name_construction("ethyl methyl ether");
    ether_functional.functional_class_family = Some("ethers".into());
    ether_functional.uses_functional_class_nomenclature = true;
    let mut ether_substitutive = name_construction("methoxyethane");
    ether_substitutive.functional_class_family = Some("ethers".into());
    assert_eq!(
        select_p51_preferred_construction(&[ether_functional, ether_substitutive])
            .unwrap()
            .name,
        "methoxyethane",
        "P-51.1.1 must compare ordinary functional-class families, not only P-51.2 exceptions"
    );

    let mut functional = name_construction("acetone azine");
    functional.functional_class_family = Some("azines".into());
    functional.uses_functional_class_nomenclature = true;
    let mut substitutive = name_construction("di(propan-2-ylidene)hydrazine");
    substitutive.functional_class_family = Some("azines".into());
    assert_eq!(
        select_p51_preferred_construction(&[functional, substitutive])
            .unwrap()
            .name,
        "di(propan-2-ylidene)hydrazine"
    );

    let skeletal_facts =
        P51SkeletalReplacementQualification::Acyclic(P5141AcyclicSkeletalReplacementProfile {
            heterounits: 4,
            unbranched_chain: true,
            contains_carbon: true,
            heteroatoms_part_of_principal_group: false,
            suffix_group_count_preserved: true,
            terminal_atomic_numbers: [6, 14],
        });
    let mut skeletal = name_construction("3-phospha-2,5,7-trisilaoctane");
    skeletal.skeletal_replacement = Some(skeletal_facts);
    skeletal.uses_skeletal_replacement = true;
    let mut ordinary =
        name_construction("(methylsilyl)({[(methylsilyl)methyl]silyl}methyl)phosphane");
    ordinary.skeletal_replacement = Some(skeletal_facts);
    assert_eq!(
        select_p51_preferred_construction(&[ordinary, skeletal])
            .unwrap()
            .name,
        "3-phospha-2,5,7-trisilaoctane"
    );

    let multiplicative_facts = P513MultiplicativeUseProfile {
        identical_parent_structures: 2,
        parent_structures_are_alkanes: false,
        identical_linking_bonds: true,
        symmetrically_substituted_units: true,
        identical_substituent_locants: true,
        identical_configurations: true,
    };
    let mut multiplicative = name_construction("2,2'-[ethane-1,2-diylbis(oxy)]diacetic acid");
    multiplicative.multiplicative = Some(multiplicative_facts);
    multiplicative.uses_multiplicative_nomenclature = true;
    let mut simple = name_construction("[2-(carboxymethoxy)ethoxy]acetic acid");
    simple.multiplicative = Some(multiplicative_facts);
    assert_eq!(
        select_p51_preferred_construction(&[simple, multiplicative])
            .unwrap()
            .name,
        "2,2'-[ethane-1,2-diylbis(oxy)]diacetic acid"
    );

    let mut unmet_skeletal = name_construction("skeletal-not-applicable");
    unmet_skeletal.skeletal_replacement = Some(P51SkeletalReplacementQualification::Acyclic(
        P5141AcyclicSkeletalReplacementProfile {
            heterounits: 3,
            unbranched_chain: true,
            contains_carbon: true,
            heteroatoms_part_of_principal_group: false,
            suffix_group_count_preserved: true,
            terminal_atomic_numbers: [6, 14],
        },
    ));
    unmet_skeletal.uses_skeletal_replacement = true;
    assert!(select_p51_preferred_construction(&[unmet_skeletal]).is_err());
}

#[test]
fn public_p_51_1_executes_the_displayed_graph_choices() {
    for (name, section) in [
        ("di(propan-2-ylidene)hydrazine", "P-51.1.1"),
        ("3-phospha-2,5,7-trisilaoctane", "P-51.1.3"),
        ("8-thia-2,4,6-trisiladecane", "P-51.1.4"),
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|failure| panic!("{name} inverse route failed: {failure:?}"));
        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|failure| panic!("{name} forward route failed: {failure:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == section),
            "{name} did not execute {section}"
        );
        let dependency = if section == "P-51.1.1" {
            "P-51.2.2"
        } else {
            "P-51.4.1"
        };
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == dependency),
            "{name} did not execute the {dependency} dependency"
        );
    }
}

#[test]
fn public_p_51_2_executes_every_displayed_preferred_name() {
    for (name, section) in [
        ("N,N-dimethylmethanamine N-oxide", "P-51.2.1"),
        ("N-chloromethanimine N-oxide", "P-51.2.1"),
        ("acetyl chloride", "P-51.2.1"),
        ("butanoyl azide", "P-51.2.1"),
        ("propanoyl cyanide", "P-51.2.1"),
        ("benzoyl isocyanide", "P-51.2.1"),
        ("acetyl isocyanate", "P-51.2.1"),
        ("methyl acetate", "P-51.2.1"),
        ("acetic propanoic anhydride", "P-51.2.1"),
        ("methylazonic dichloride", "P-51.2.1"),
        ("N-methylsulfurous diamide", "P-51.2.1"),
        ("dimethylphosphinous hydrazide", "P-51.2.1"),
        ("methyl α-D-glucofuranoside", "P-51.2.1"),
        ("propanenitrile", "P-51.2.2"),
        ("isocyanobenzene", "P-51.2.2"),
        ("di(propan-2-ylidene)hydrazine", "P-51.2.2"),
        ("N-hydroxypropan-1-imine", "P-51.2.2"),
        ("2-(propan-2-ylidene)hydrazinecarboxamide", "P-51.2.2"),
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|failure| panic!("{name} inverse route failed: {failure:?}"));
        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|failure| panic!("{name} forward route failed: {failure:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == section),
            "{name} did not execute {section}"
        );
    }
}

#[test]
fn evidence_v2_p_51_2_functional_class_pin_families_are_explicit_exceptions() {
    let amine_oxide = p51_2_functional_class_family("amine oxides").unwrap();
    assert_eq!(amine_oxide.section, "P-51.2.1");
    assert!(amine_oxide.preferred_iupac_by_functional_class);

    let azine = p51_2_functional_class_family("azines").unwrap();
    assert_eq!(azine.section, "P-51.2.2");
    assert!(!azine.preferred_iupac_by_functional_class);

    let mut functional_exception = name_construction("N,N-dimethylmethanamine N-oxide");
    functional_exception.functional_class_family = Some("amine oxides".into());
    functional_exception.uses_functional_class_nomenclature = true;
    let mut rejected_substitutive = name_construction("substitutive amine oxide");
    rejected_substitutive.functional_class_family = Some("amine oxides".into());
    assert_eq!(
        select_p51_preferred_construction(&[rejected_substitutive, functional_exception])
            .unwrap()
            .name,
        "N,N-dimethylmethanamine N-oxide"
    );

    let mut general_functional = name_construction("ethyl cyanide");
    general_functional.functional_class_family = Some("alkyl cyanides".into());
    general_functional.uses_functional_class_nomenclature = true;
    let mut nitrile_pin = name_construction("propanenitrile");
    nitrile_pin.functional_class_family = Some("alkyl cyanides".into());
    assert_eq!(
        select_p51_preferred_construction(&[general_functional, nitrile_pin])
            .unwrap()
            .name,
        "propanenitrile"
    );
}

#[test]
fn public_p_51_3_executes_uncontested_displayed_preferred_names() {
    for (name, section) in [
        ("2,2'-sulfanediyldiacetic acid", "P-51.3.1"),
        ("4,4'-oxydi(cyclohexane-1-carboxylic acid)", "P-51.3.1"),
        (
            "3,3'-{oxybis[(1-chloroethane-2,1-diyl)]oxy}di(propan-1-ol)",
            "P-51.3.1",
        ),
        ("2,2',2''-phosphanetriyltriacetic acid", "P-51.3.1"),
        ("2,2'-[ethane-1,2-diylbis(oxy)]diacetic acid", "P-51.3.1"),
        ("2,2'-[oxybis(ethane-2,1-diyloxy)]diacetic acid", "P-51.3.1"),
        // Conflicting V3 pp. 431/434 pair tested in english_oxygen_functional.
        ("4,4'-[ethane-1,2-diylbis(oxy)]dibenzoic acid", "P-51.3.1"),
        (
            "4,4'-[oxybis(ethane-2,1-diyloxy)]dibenzoic acid",
            "P-51.3.1",
        ),
        (
            "2,2'-[oxybis(ethane-2,1-diyloxyethane-2,1-diyl)]dibenzoic acid",
            "P-51.3.1",
        ),
        (
            "2,2'-(3,6,9,12-tetraoxatetradecane-1,14-diyl)dibenzoic acid",
            "P-51.3.1",
        ),
        ("4,4',4''-(ethane-1,1,2-triyl)tribenzoic acid", "P-51.3.2.1"),
        ("1,1'-(2,2-dibenzylpropane-1,3-diyl)dibenzene", "P-51.3.2.1"),
        (
            "1,1',1''-({[diphenyl(triphenylmethoxy)methyl]sulfanyl}methanetriyl)tribenzene",
            "P-51.3.2.1",
        ),
        (
            "3,3'-[furan-3,4-diylbis(oxyethane-2,1-diyloxy)]difuran",
            "P-51.3.2.1",
        ),
        (
            "3,3'-{furan-3,4-diylbis[oxy(3,6,9,12-tetraoxatetradecane-14,1-diyl)oxy]}difuran",
            "P-51.3.2.1",
        ),
        (
            "2,4,6-trioxa-1,7(1),3,5(1,3)-tetrabenzenaheptaphane",
            "P-51.3.2.2",
        ),
        (
            "2,5,7,10,12,15-hexaoxa-1,16(3),6,11(3,4)-tetrafuranahexadecaphane",
            "P-51.3.2.2",
        ),
        (
            "2,5,7,10,12,15,17,20-octaoxa-1,21(3),6,11,16(3,4)-pentafuranahenicosaphane",
            "P-51.3.2.2",
        ),
        ("bis(phenyldiazenyl)methanone", "P-51.3.2.3"),
        (
            "2-[(4-carboxycyclohexyl)methyl]cyclohexane-1-carboxylic acid",
            "P-51.3.3",
        ),
        ("[(disilanylmethyl)peroxy]disilane", "P-51.3.3"),
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|failure| panic!("{name} inverse route failed: {failure:?}"));
        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|failure| panic!("{name} forward route failed: {failure:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == section),
            "{name} did not execute {section}"
        );
    }
}

#[test]
fn evidence_v2_p_51_3_multiplicative_conditions_and_fallback_are_explicit() {
    let allowed = P513MultiplicativeUseProfile {
        identical_parent_structures: 2,
        parent_structures_are_alkanes: false,
        identical_linking_bonds: true,
        symmetrically_substituted_units: true,
        identical_substituent_locants: true,
        identical_configurations: true,
    };
    assert!(p51_3_1_multiplicative_criteria_met(allowed));
    assert!(!p51_3_3_requires_substitutive_name(allowed));

    let mut bad_locants = allowed;
    bad_locants.identical_substituent_locants = false;
    assert!(!p51_3_1_multiplicative_criteria_met(bad_locants));
    assert!(p51_3_3_requires_substitutive_name(bad_locants));

    assert_eq!(
        p51_3_2_multiplicity_criteria()[0],
        P5132MultiplicityCriterion::MaximumIdenticalParentStructures
    );
    assert_eq!(
        p51_3_2_multiplicity_criteria()[2],
        P5132MultiplicityCriterion::ClassSeniorityBetweenParentAndMultiplicativeComponent
    );
    let three_parents = P5132MultiplicityChoiceProfile {
        name: "multiply-three".into(),
        total_identical_parent_occurrences: 4,
        multiplied_parent_occurrences: 3,
        distances_to_central_unit: vec![1, 1, 2],
        all_occurrences_connected_to_one_multiplicative_group: false,
        selected_parent_class_rank: 7,
        competing_component_class_rank: Some(17),
    };
    let two_parents = P5132MultiplicityChoiceProfile {
        name: "multiply-two".into(),
        total_identical_parent_occurrences: 4,
        multiplied_parent_occurrences: 2,
        distances_to_central_unit: vec![1, 1],
        all_occurrences_connected_to_one_multiplicative_group: false,
        selected_parent_class_rank: 7,
        competing_component_class_rank: Some(17),
    };
    assert_eq!(
        select_p51_3_2_multiplicity_choice(&[two_parents, three_parents])
            .unwrap()
            .name,
        "multiply-three"
    );
}

#[test]
fn public_p_51_4_executes_displayed_preferred_and_negative_boundary_names() {
    for (name, section) in [
        ("1-amino-13-oxa-3,6,9-triazahenicosan-11-ol", "P-51.4.1.2"),
        (
            "6,11-dioxa-3,14-dithia-2,4,7,10,13,15-hexaazahexadeca-7,9-dienedioyl difluoride",
            "P-51.4.1.2",
        ),
        (
            "4-ethoxy-N,N,N-trimethyl-3,5,8-trioxa-4-phosphadecan-10-aminium",
            "P-51.4.1.2",
        ),
        (
            "7-cyano-3-methyl-4-oxo-2,5-dioxa-3,6-diazaoct-6-en-8-amide",
            "P-51.4.1.2",
        ),
        (
            "1,1'-(ethane-1,2-diyl)bis(3-methyltrisulfane)",
            "P-51.4.1.1",
        ),
        ("(tert-butylperoxy)dimethylsilyl propanoate", "P-51.4.1.1"),
        ("methoxymethyl methyl phosphonate", "P-51.4.1.1"),
        (
            "dimethyl 2,4,6,8-tetrasilanonan-1-yl phosphate",
            "P-51.4.1.1",
        ),
        (
            "9-imino-2,8,10,16-tetraazaheptadecanediimidamide",
            "P-51.4.1.3",
        ),
        (
            "16-amino-N-(14-amino-3,6,9,12-tetraazatetradecan-1-yl)-2,5,8,11,14-pentaazahexadecanamide",
            "P-51.4.1.3",
        ),
        (
            "13-amino-N-(2-{[2-({2-[(2-aminoethyl)amino]ethyl}amino)ethyl]amino}ethyl)-2,5,8,11-tetraazatridecanamide",
            "P-51.4.1.3",
        ),
        (
            "methyl 7,14,21,28-tetraacetamido-2,9,16,23-tetraoxo-3,10,17,24-tetraazatriacontan-30-oate",
            "P-51.4.1.3",
        ),
        ("2-oxa-4-thia-1,5-disilapentane", "P-51.4.1.4"),
        ("1-azacyclododeca-1,3,5,7,9,11-hexaene", "P-51.4.2.1"),
        ("2,6-dioxabicyclo[3.3.2]decane", "P-51.4.2.2"),
        ("7-aza-1-thiaspiro[4.5]decane", "P-51.4.2.3"),
        ("1,3a1,4-triazaphenalene", "P-51.4.2.4"),
        ("13,23,34-trioxa-11,21:26,31-tercycloundecane", "P-51.4.2.6"),
        ("23-thia-12,22:26,32-terbicyclo[2.2.1]heptane", "P-51.4.2.6"),
        ("1-azacyclotrideca-2,4,6,8,10,12-hexaene", "P-51.4.2.7"),
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|failure| panic!("{name} inverse route failed: {failure:?}"));
        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|failure| panic!("{name} forward route failed: {failure:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == section),
            "{name} did not execute {section}"
        );
    }
}

#[test]
fn public_p_51_4_accepts_displayed_general_names_without_pin_promotion() {
    for name in [
        "1,1-dichloro-2,3,4,5-tetramethylplatinole",
        "1,1-dichloro-2,3,4,5-tetramethyl-1-platinacyclopenta-2,4-diene",
        "1-azacyclotridecine",
        "1H-1-aza[13]annulene",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        })
        .unwrap_or_else(|failure| panic!("{name} general inverse route failed: {failure:?}"));
        assert_eq!(parsed.kind, NameKind::Systematic);
        assert_eq!(parsed.canonical_name, name);
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section.starts_with("P-51.4.2"))
        );
        let rejected_as_pin = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        });
        assert!(
            rejected_as_pin.is_err(),
            "{name} was incorrectly promoted to PIN"
        );
    }
}

#[test]
fn evidence_v2_p_51_4_skeletal_replacement_conditions_are_not_automatic() {
    // P-51.4.1.1, PDF pp. 434-435: these examples distinguish named
    // heterounits from the number of atoms in the corresponding graph run.
    assert_eq!(p51_4_1_heterounit_count_for_chain(&[6, 16, 16, 6]), Some(1));
    assert_eq!(
        p51_4_1_heterounit_count_for_chain(&[6, 14, 8, 14, 6]),
        Some(1)
    );
    assert_eq!(
        p51_4_1_heterounit_count_for_chain(&[6, 16, 8, 16, 6]),
        Some(1)
    );
    assert_eq!(
        p51_4_1_heterounit_count_for_chain(&[6, 8, 14, 8, 6]),
        Some(3)
    );
    assert_eq!(
        p51_4_1_heterounit_count_for_chain(&[6, 8, 16, 8, 6]),
        Some(3)
    );
    assert_eq!(
        p51_4_1_heterounit_count_for_chain(&[6, 16, 16, 16, 6]),
        None,
        "trisulfane is a parent hydride, not an admissible heterounit"
    );
    assert_eq!(
        p51_4_1_heterounit_count_for_chain(&[6, 8, 6, 16, 6, 15, 6, 14, 6]),
        Some(4)
    );

    let allowed = P5141AcyclicSkeletalReplacementProfile {
        heterounits: 4,
        unbranched_chain: true,
        contains_carbon: true,
        heteroatoms_part_of_principal_group: false,
        suffix_group_count_preserved: true,
        terminal_atomic_numbers: [6, 14],
    };
    assert!(p51_4_1_acyclic_skeletal_replacement_criteria_met(allowed));

    let mut too_few = allowed;
    too_few.heterounits = 3;
    assert!(!p51_4_1_acyclic_skeletal_replacement_criteria_met(too_few));

    let domains = p51_4_2_cyclic_skeletal_replacement_domains();
    assert!(
        domains
            .contains(&P5142CyclicSkeletalReplacementDomain::HeteromonocycleMoreThanTenRingAtoms)
    );
    assert!(domains.contains(&P5142CyclicSkeletalReplacementDomain::HeterophaneOrHeterofullerene));
    assert!(p51_4_2_cyclic_skeletal_replacement_is_pin(
        P5142CyclicSkeletalReplacementProfile {
            domain: P5142CyclicSkeletalReplacementDomain::HeteromonocycleMoreThanTenRingAtoms,
            ring_atoms: 12,
            replacement_is_group_1_to_12_metal: false,
            saturated_monocyclic_spiro_components_only: false,
            heterocyclic_fusion_parent_available: false,
        }
    ));
    assert!(!p51_4_2_cyclic_skeletal_replacement_is_pin(
        P5142CyclicSkeletalReplacementProfile {
            domain: P5142CyclicSkeletalReplacementDomain::MetalReplacementRingBelowTenNotPin,
            ring_atoms: 5,
            replacement_is_group_1_to_12_metal: true,
            saturated_monocyclic_spiro_components_only: false,
            heterocyclic_fusion_parent_available: false,
        }
    ));
}

#[test]
fn evidence_v2_p_51_5_conjunctive_competition_uses_substitutive_pin_family() {
    assert!(p51_5_substitutive_method_required_for_pin(
        NomenclatureMethod::Substitutive
    ));
    assert!(p51_5_substitutive_method_required_for_pin(
        NomenclatureMethod::Multiplicative
    ));
    assert!(p51_5_substitutive_method_required_for_pin(
        NomenclatureMethod::SkeletalReplacement
    ));
    assert!(!p51_5_substitutive_method_required_for_pin(
        NomenclatureMethod::Conjunctive
    ));
}

#[test]
fn public_p_51_5_executes_all_displayed_substitutive_pin_choices() {
    for name in [
        "2,2'-(naphthalene-2,3-diyl)diacetic acid",
        "2,2',2''-(benzene-1,3,5-triyl)triacetic acid",
        "[2-(3-hydroxypropyl)quinolin-3-yl]acetic acid",
        "3-[2,3-bis(carboxymethyl)naphthalen-1-yl]propanoic acid",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|failure| panic!("{name} inverse route failed: {failure:?}"));
        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|failure| panic!("{name} forward route failed: {failure:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-51.5")
        );
    }
}

#[test]
fn evidence_v2_p_52_1_parent_hydride_preselection_tables_are_explicit() {
    let phosphane = p52_preselected_parent_hydride_name("phosphane").unwrap();
    assert_eq!(phosphane.section, "P-52.1.1");
    assert_eq!(phosphane.general_name, Some("phosphine"));
    let hydrazine = p52_preselected_parent_hydride_name("diazane").unwrap();
    assert_eq!(hydrazine.preselected_name, "hydrazine");

    assert!(p52_1_3_heterogeneous_acyclic_preselection_applies(
        P5213AlternatingHeteroParentProfile {
            alternating_ab: true,
            contains_carbon_as_a_or_b: false,
            contains_halogen_as_a_or_b: false,
            contains_nitrogen_as_a_or_b: false,
            amine_characteristic_group_recognized: true,
        }
    ));
    assert!(!p52_1_3_heterogeneous_acyclic_preselection_applies(
        P5213AlternatingHeteroParentProfile {
            alternating_ab: true,
            contains_carbon_as_a_or_b: true,
            contains_halogen_as_a_or_b: false,
            contains_nitrogen_as_a_or_b: true,
            amine_characteristic_group_recognized: true,
        }
    ));
    assert!(!p52_1_3_heterogeneous_acyclic_preselection_applies(
        P5213AlternatingHeteroParentProfile {
            alternating_ab: true,
            contains_carbon_as_a_or_b: false,
            contains_halogen_as_a_or_b: false,
            contains_nitrogen_as_a_or_b: true,
            amine_characteristic_group_recognized: true,
        }
    ));

    assert_eq!(
        p52_1_4_nonstandard_bonding_name("PH5")
            .unwrap()
            .preselected_name,
        "λ5-phosphane"
    );
    assert_eq!(
        p52_1_4_nonstandard_bonding_name("SH6")
            .unwrap()
            .preselected_name,
        "λ6-sulfane"
    );
    assert_eq!(
        p52_1_4_nonstandard_bonding_name("IH5")
            .unwrap()
            .preselected_name,
        "λ5-iodane"
    );
    assert_eq!(
        p52_1_4_nonstandard_bonding_name("SbH5")
            .unwrap()
            .preselected_name,
        "λ5-stibane"
    );
    assert_eq!(
        p52_1_4_nonstandard_bonding_name("H4S3")
            .unwrap()
            .preselected_name,
        "2λ4-trisulfane"
    );
}

#[test]
fn public_p_52_1_1_through_p_52_1_4_classify_real_parent_hydride_names() {
    for (name, kind, section) in [
        ("phosphane", NameKind::Systematic, "P-52.1.1"),
        ("phosphine", NameKind::Retained, "P-52.1.1"),
        ("hydrazine", NameKind::Systematic, "P-52.1.2"),
        ("tristannoxane", NameKind::Systematic, "P-52.1.3"),
        ("N-methylmethanamine", NameKind::Preferred, "P-52.1.3"),
        ("triselenathiane", NameKind::Systematic, "P-52.1.3"),
        (
            "N,N′-disilylsilanediamine",
            NameKind::Systematic,
            "P-52.1.3",
        ),
        ("λ5-phosphane", NameKind::Systematic, "P-52.1.4"),
        ("λ5-arsane", NameKind::Systematic, "P-52.1.4"),
        ("λ4-sulfane", NameKind::Systematic, "P-52.1.4"),
        ("λ6-sulfane", NameKind::Systematic, "P-52.1.4"),
        ("λ3-iodane", NameKind::Systematic, "P-52.1.4"),
        ("λ5-iodane", NameKind::Systematic, "P-52.1.4"),
        ("λ5-stibane", NameKind::Systematic, "P-52.1.4"),
        ("2λ4-trisulfane", NameKind::Systematic, "P-52.1.4"),
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(kind),
        })
        .unwrap();
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == section),
            "{name} inverse route did not execute {section}"
        );
        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind,
            },
        )
        .unwrap();
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == section),
            "{name} graph route did not execute {section}: {:#?}",
            named.decisions
        );
    }

    let hydrazine = name_to_structure(&NameInput {
        name: "hydrazine".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Systematic),
    })
    .unwrap();
    assert!(
        structure_to_name(
            &hydrazine.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Retained,
            },
        )
        .is_err(),
        "P-52.1.2 hydrazine is preselected, not a retained-name API result"
    );
}

#[test]
fn public_p_52_1_5_executes_every_displayed_monocycle_example() {
    for (name, kind, canonical) in [
        ("pentazolidine", NameKind::Preferred, "pentazolidine"),
        ("cyclopentaazane", NameKind::Systematic, "cyclopentaazane"),
        ("hexagerminane", NameKind::Preferred, "hexagerminane"),
        ("cyclohexagermane", NameKind::Systematic, "cyclohexagermane"),
        (
            "dodecasilacyclododecane",
            NameKind::Preferred,
            "dodecasilacyclododecane",
        ),
        (
            "cyclododecasilane",
            NameKind::Systematic,
            "cyclododecasilane",
        ),
        (
            "1,3,5,2,4,6-triphosphatriborinane",
            NameKind::Preferred,
            "1,3,5,2,4,6-triphosphatriborinane",
        ),
        (
            "cyclotriboraphosphane",
            NameKind::Systematic,
            "cyclotriboraphosphane",
        ),
        (
            "1,3,5,7,9,11,13-heptaoxa-2,4,6,8,10,12,14-heptasilacyclotetradecane",
            NameKind::Preferred,
            "1,3,5,7,9,11,13-heptaoxa-2,4,6,8,10,12,14-heptasilacyclotetradecane",
        ),
        (
            "cycloheptasiloxane",
            NameKind::Systematic,
            "cycloheptasiloxane",
        ),
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(kind),
        })
        .unwrap_or_else(|failure| panic!("{name} inverse route failed: {failure:?}"));
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-52.1.5"),
            "{name} inverse route did not execute P-52.1.5"
        );
        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind,
            },
        )
        .unwrap_or_else(|failure| panic!("{name} forward route failed: {failure:?}"));
        assert_eq!(named.name, canonical);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-52.1.5"),
            "{name} graph route did not execute P-52.1.5"
        );
    }
}

#[test]
fn public_p_52_1_6_executes_every_displayed_von_baeyer_and_spiro_example() {
    for (name, kind, canonical) in [
        (
            "bicyclo[4.2.1]nonasilane",
            NameKind::Preferred,
            "bicyclo[4.2.1]nonasilane",
        ),
        (
            "nonasilabicyclo[4.2.1]nonane",
            NameKind::Systematic,
            "nonasilabicyclo[4.2.1]nonane",
        ),
        (
            "tricyclo[5.3.1.1²,⁶]dodecasilane",
            NameKind::Preferred,
            "tricyclo[5.3.1.1²,⁶]dodecasilane",
        ),
        (
            "dodecasilatricyclo[5.3.1.1²,⁶]dodecane",
            NameKind::Systematic,
            "dodecasilatricyclo[5.3.1.1²,⁶]dodecane",
        ),
        (
            "spiro[5.5]pentasiloxane",
            NameKind::Preferred,
            "spiro[5.5]pentasiloxane",
        ),
        (
            "1,3,5,7,9,11-hexaoxa-2,4,6,8,10-pentasilaspiro[5.5]undecane",
            NameKind::Systematic,
            "1,3,5,7,9,11-hexaoxa-2,4,6,8,10-pentasilaspiro[5.5]undecane",
        ),
        (
            "tricyclo[3.3.1.1³,⁷]tetrasiloxane",
            NameKind::Preferred,
            "tricyclo[3.3.1.1³,⁷]tetrasiloxane",
        ),
        (
            "2,4,6,8,9,10-hexaoxa-1,3,5,7-tetrasilaadamantane",
            NameKind::Systematic,
            "2,4,6,8,9,10-hexaoxa-1,3,5,7-tetrasilatricyclo[3.3.1.1³,⁷]decane",
        ),
        (
            "2,4,6,8,9,10-hexaoxa-1,3,5,7-tetrasilatricyclo[3.3.1.1³,⁷]decane",
            NameKind::Systematic,
            "2,4,6,8,9,10-hexaoxa-1,3,5,7-tetrasilatricyclo[3.3.1.1³,⁷]decane",
        ),
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(kind),
        })
        .unwrap_or_else(|failure| panic!("{name} inverse route failed: {failure:?}"));
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-52.1.6"),
            "{name} inverse route did not execute P-52.1.6"
        );
        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind,
            },
        )
        .unwrap_or_else(|failure| panic!("{name} forward route failed: {failure:?}"));
        assert_eq!(named.name, canonical);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-52.1.6"),
            "{name} graph route did not execute P-52.1.6"
        );
    }
}

#[test]
fn public_p_52_1_7_executes_every_displayed_fused_parent_name() {
    for (name, kind) in [
        ("1H,4H-pentarsolopentarsole", NameKind::Preferred),
        ("1H,4H-octaarsapentalene", NameKind::Systematic),
        (
            "[1,3,5,2,4,6]triazatriborinino[1,2-a][1,3,5,2,4,6]triazatriborinine",
            NameKind::Preferred,
        ),
        (
            "1,3,4a,6,8-pentaaza-2,4,5,7,8a-pentaboranaphthalene",
            NameKind::Systematic,
        ),
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(kind),
        })
        .unwrap_or_else(|failure| panic!("{name} inverse route failed: {failure:?}"));
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-52.1.7"),
            "{name} inverse route did not execute P-52.1.7"
        );
        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind,
            },
        )
        .unwrap_or_else(|failure| panic!("{name} forward route failed: {failure:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-52.1.7"),
            "{name} graph route did not execute P-52.1.7"
        );
    }
}

#[test]
fn evidence_v2_p_52_1_cyclic_parent_hydride_preselection_domains_are_explicit() {
    assert_eq!(
        p52_1_5_heteromonocycle_preselection(10).unwrap(),
        P5215HeteromonocyclePreselection::HantzschWidmanTenOrFewer
    );
    assert_eq!(
        p52_1_5_heteromonocycle_preselection(12).unwrap(),
        P5215HeteromonocyclePreselection::SkeletalReplacementMoreThanTen
    );
    assert!(p52_1_5_heteromonocycle_preselection(2).is_err());

    assert_eq!(
        p52_1_6_von_baeyer_spiro_preselection(false),
        P5216VonBaeyerSpiroPreselection::HomogeneousHeteroVonBaeyerOrSpiro
    );
    assert_eq!(
        p52_1_6_von_baeyer_spiro_preselection(true),
        P5216VonBaeyerSpiroPreselection::AlternatingHeteroVonBaeyerOrSpiro
    );
    assert_eq!(
        p52_1_7_fused_heteropolycycle_preselection(true),
        P5217FusedHeteropolycyclePreselection::FusionNomenclaturePreselected
    );
    assert_eq!(
        p52_1_7_fused_heteropolycycle_preselection(false),
        P5217FusedHeteropolycyclePreselection::SkeletalReplacementHydrocarbonFusionGeneralAlternative
    );
}

#[test]
fn evidence_v2_p_52_2_hydrocarbon_and_heterocycle_parent_name_rules_are_explicit() {
    let methane = p52_2_1_hydrocarbon_name_rule("methane").expect("P-52.2.1 methane");
    assert_eq!(methane.use_class, P5221HydrocarbonNameUse::PinParentHydride);
    let acetylene = p52_2_1_hydrocarbon_name_rule("acetylene").expect("P-52.2.1 acetylene");
    assert_eq!(
        acetylene.use_class,
        P5221HydrocarbonNameUse::PinButNoSubstitution
    );
    assert!(p52_2_1_cycloalkene_name_is_pin(true));
    assert!(!p52_2_1_cycloalkene_name_is_pin(false));
    let annulene = p52_2_1_hydrocarbon_name_rule("[n]annulene").expect("P-52.2.1 annulene");
    assert_eq!(
        annulene.use_class,
        P5221HydrocarbonNameUse::FusionComponentPin
    );

    assert_eq!(p52_2_2_hetero_name_rules().len(), 5);
    assert_eq!(
        p52_2_2_preferred_hetero_name("isoxazole"),
        Some("1,2-oxazole")
    );
    assert_eq!(
        p52_2_2_preferred_hetero_name("thiazole"),
        Some("1,3-thiazole")
    );
    assert_eq!(
        p52_2_3_large_unsaturated_heteromonocycle_use(13, false, false, false).unwrap(),
        P5223LargeHeteromonocycleNameUse::SkeletalReplacementEnePin
    );
    assert_eq!(
        p52_2_3_large_unsaturated_heteromonocycle_use(13, true, true, true).unwrap(),
        P5223LargeHeteromonocycleNameUse::AnnuleneNotFusionComponent
    );
}

#[test]
fn public_p_52_2_1_executes_every_displayed_hydrocarbon_pin() {
    // P-52.2.1, PDF pp. 441-442: exercise the structures printed in the
    // section, not only the detached rule-classification helpers.
    for (name, kind) in [
        ("methane", NameKind::Preferred),
        ("ethane", NameKind::Preferred),
        ("propane", NameKind::Preferred),
        ("butane", NameKind::Preferred),
        ("acetylene", NameKind::Preferred),
        ("benzene", NameKind::Retained),
        ("cyclohepta-1,3,5-triene", NameKind::Preferred),
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(kind),
        })
        .unwrap_or_else(|failure| panic!("{name} inverse route failed: {failure:?}"));
        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind,
            },
        )
        .unwrap_or_else(|failure| panic!("{name} graph route failed: {failure:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-52.2.1"),
            "{name} did not execute P-52.2.1"
        );
    }
}

#[test]
fn public_p_52_2_2_executes_preferred_and_general_hetero_name_boundaries() {
    // P-52.2.2, PDF p. 442: retained acyclic parents and final-e,
    // locanted Hantzsch-Widman PINs are separate from the four unlocanted
    // retained general spellings.
    for (name, kind) in [
        ("formazan", NameKind::Preferred),
        ("hydrazine", NameKind::Systematic),
        ("1,2-oxazole", NameKind::Preferred),
        ("1,3-thiazole", NameKind::Preferred),
        ("isoxazole", NameKind::Retained),
        ("thiazole", NameKind::Retained),
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(kind),
        })
        .unwrap_or_else(|failure| panic!("{name} inverse route failed: {failure:?}"));
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-52.2.2"),
            "{name} inverse route did not execute P-52.2.2"
        );
        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind,
            },
        )
        .unwrap_or_else(|failure| panic!("{name} graph route failed: {failure:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-52.2.2"),
            "{name} graph route did not execute P-52.2.2"
        );
    }
}

#[test]
fn public_p_52_2_3_executes_the_three_name_types_for_the_source_graph() {
    let pin = "1-azacyclotrideca-2,4,6,8,10,12-hexaene";
    let parsed = name_to_structure(&NameInput {
        name: pin.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap()
        .name,
        pin
    );
    for general in ["1-azacyclotridecine", "1H-1-aza[13]annulene"] {
        let parsed = name_to_structure(&NameInput {
            name: general.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        })
        .unwrap_or_else(|failure| panic!("{general}: {failure:?}"));
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-52.2.3"),
            "{general} was not classified by P-52.2.3"
        );
        assert_eq!(
            structure_to_name(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap()
            .name,
            pin
        );
    }
}

#[test]
fn public_p_52_2_4_executes_source_fusion_selection_examples() {
    for (section, name) in [
        ("P-52.2.4.1", "bicyclo[4.1.0]hepta-1,3,5-triene"),
        ("P-52.2.4.1", "bicyclo[4.2.0]octa-1,3,5,7-tetraene"),
        (
            "P-52.2.4.2",
            "9H-dibenzo[g,p][1,3,6,9,12,15,18]heptaoxacycloicosine",
        ),
        (
            "P-52.2.4.2",
            "[1,4,7,10]tetraoxacyclohexadecino[13,12-b:14,15-b′]dipyridine",
        ),
        (
            "P-52.2.4.3",
            "benzo[1″,2″:3,4;4″,5″:3′,4′]dicyclobuta[1,2-b:1′,2′-c′]difuran",
        ),
        ("P-52.2.4.4", "cyclobuta[1,7]indeno[5,6-b]naphthalene"),
        ("P-52.2.4.4", "10-azacyclobuta[1,7]indeno[5,6-b]anthracene"),
        (
            "P-52.2.4.4",
            "2H-[1,3]benzodioxino[6′,5′,4′:10,5,6]anthra[2,3-b]azepine",
        ),
        ("P-52.2.4.4", "1,2,3,4,5,6-hexaazacyclopenta[cd]pentalene"),
        ("P-52.2.4.4", "1,3a1,4,9-tetraazaphenalene"),
        (
            "P-52.2.4.4",
            "5H,12H-2,3,4a,7a,9,10,11a,14a-octaazadicyclopenta[ij:i′j′]benzo[1,2-f:4,5-f′]diazulene",
        ),
        (
            "P-52.2.4.4",
            "2,3,9-trioxa-5,8-methanocyclopenta[cd]azulene",
        ),
        (
            "P-52.2.4.4",
            "1H-3,10-dioxa-2a1,5-ethanocycloocta[cd]pentalene",
        ),
        (
            "P-52.2.4.4",
            "1-oxa-5,9,2-(epiethane[1,1,2]triyl)cycloocta[cd]pentalene",
        ),
        (
            "P-52.2.4.4",
            "2H,5H-4,6,11-trioxa-1-thia-5,8b-[1,2]epicyclopentacyclopenta[cd]-s-indacene",
        ),
        (
            "P-52.2.4.4",
            "12,19:13,18-di(metheno)dinaphtho[2,3-a:2′,3′-o]pentaphene",
        ),
        (
            "P-52.2.4.4",
            "8,7-(azenoepietheno)cyclohepta[4,5]cycloocta[1,2-b]pyridine",
        ),
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|failure| panic!("{name} inverse route failed: {failure:?}"));
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == section),
            "{name} inverse route did not execute {section}"
        );
        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|failure| panic!("{name} graph route failed: {failure:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == section),
            "{name} graph route did not execute {section}: {:?}",
            named.decisions
        );
    }
}

#[test]
fn public_p_52_2_5_executes_cyclic_and_linear_phane_selection_examples() {
    // P-52.2.5.1-.3, PDF pp. 446-450: cover all three outcomes on complete
    // source structures—eligible cyclic phane, ineligible phane routed to a
    // von Baeyer PIN, and the seven-node/four-ring linear phane domain.
    for (section, name) in [
        (
            "P-52.2.5.1",
            "1(1,3)-benzena-4(1,3)-cyclohexanacyclohexaphane",
        ),
        ("P-52.2.5.2", "tricyclo[9.3.1.1⁴,⁸]hexadecane"),
        (
            "P-52.2.5.3",
            "2,4,6-trioxa-1,7(1),3,5(1,3)-tetrabenzenaheptaphane",
        ),
        (
            "P-52.2.5.3",
            "2,5,7,10,12,15-hexaoxa-1,16(3),6,11(3,4)-tetrafuranahexadecaphane",
        ),
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|failure| panic!("{name} inverse route failed: {failure:?}"));
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == section),
            "{name} inverse route did not execute {section}"
        );
        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|failure| panic!("{name} graph route failed: {failure:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == section),
            "{name} graph route did not execute {section}"
        );
    }
}

#[test]
fn public_p_52_2_6_executes_nor_seco_and_seconor_fullerene_selection() {
    // P-52.2.6.1-.4, PDF pp. 450-453.  The one-operation names exercise
    // each modifier class, while the printed nonaseco example proves that
    // the source's multi-cleavage graph follows the same preferred route.
    for name in [
        "1-nor(C60-Ih)[5,6]fullerene",
        "1,2-seco(C60-Ih)[5,6]fullerene",
        "1,2-seco-10-nor(C60-Ih)[5,6]fullerene",
        "1,9:2,12:7,8:13,14:22,23:32,33:41,42:50,51:55,56-nonaseco(C60-Ih)[5,6]fullerene",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|failure| panic!("{name} inverse route failed: {failure:?}"));
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-52.2.6"),
            "{name} inverse route did not execute P-52.2.6"
        );
        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|failure| panic!("{name} graph route failed: {failure:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-52.2.6"),
            "{name} graph route did not execute P-52.2.6"
        );
    }
}

#[test]
fn public_p_52_2_7_executes_ring_assembly_and_seven_ring_phane_boundaries() {
    // P-52.2.7.1-.3, PDF pp. 453-454: two-system assemblies retain both
    // attachment locants, three-to-six systems use composite locants, and
    // seven systems use a phane PIN.
    for (section, name) in [
        ("P-52.2.7.1", "1,1′-bi(cyclopropane)"),
        ("P-52.2.7.1", "2,2′-bipyridine"),
        ("P-52.2.7.1", "1,1′-biphenyl"),
        ("P-52.2.7.2", "1¹,2¹:2²,3¹-tercyclopropane"),
        ("P-52.2.7.2", "1¹,2¹:2⁴,3¹-terphenyl"),
        ("P-52.2.7.3", "1,7(1),2,3,4,5,6(1,4)-heptabenzenaheptaphane"),
        (
            "P-52.2.7.3",
            "1,8(2),2,3,4,5,6,7(2,5)-octathiophenaoctaphane",
        ),
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|failure| panic!("{name} inverse route failed: {failure:?}"));
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == section),
            "{name} inverse route did not execute {section}"
        );
        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|failure| panic!("{name} graph route failed: {failure:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == section),
            "{name} graph route did not execute {section}"
        );
    }
}

#[test]
fn public_p_52_2_8_selects_the_ring_parent_on_source_structures() {
    // P-52.2.8, PDF p. 455: the ring is the PIN parent even when the
    // alternative chain contains more skeletal atoms or emphasizes a
    // multiple bond.
    for name in [
        "heptylbenzene",
        "ethenylcyclohexane",
        "1,2-di(tridecyl)benzene",
    ] {
        chemsema_nomenclature::english::parse_hydrocarbon_name(name)
            .unwrap_or_else(|failure| panic!("{name} hydrocarbon grammar failed: {failure:?}"));
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|failure| panic!("{name} inverse route failed: {failure:?}"));
        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|failure| panic!("{name} graph route failed: {failure:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-52.2.8"),
            "{name} graph route did not execute P-52.2.8"
        );
    }
}

#[test]
fn evidence_v2_p_52_2_fusion_phane_fullerene_and_ring_assembly_selection_rules_are_explicit() {
    assert!(p52_2_4_1_fusion_pin_allowed(&[5, 6]));
    assert!(!p52_2_4_1_fusion_pin_allowed(&[3, 6]));
    assert!(p52_2_4_2_large_heteromonocycle_fusion_component_allowed(
        13, true, true, false
    ));
    assert!(!p52_2_4_2_large_heteromonocycle_fusion_component_allowed(
        13, true, true, true
    ));
    assert_eq!(p52_2_4_fusion_rules().len(), 8);
    assert!(p52_2_4_3_treat_as_multiparent_fusion(
        P52243MultiparentFusionProfile {
            possible_parent_components: 2,
            interparent_components: 3,
            interparent_order_symmetric: true,
        }
    ));
    assert!(!p52_2_4_3_treat_as_multiparent_fusion(
        P52243MultiparentFusionProfile {
            possible_parent_components: 2,
            interparent_components: 1,
            interparent_order_symmetric: true,
        }
    ));

    assert_eq!(
        p52_2_5_phane_name_decision(P5225PhaneProfile {
            cyclic: true,
            nodes: 6,
            rings_or_ring_systems: 2,
            terminal_rings_or_ring_systems: 0,
            mancude_ring_or_system_present: true,
            rings_not_ortho_or_peri_fused_to_phane_ring: 2,
        }),
        P5225PhaneNameDecision::CyclicPhanePin
    );
    assert_eq!(
        p52_2_5_phane_name_decision(P5225PhaneProfile {
            cyclic: true,
            nodes: 6,
            rings_or_ring_systems: 2,
            terminal_rings_or_ring_systems: 0,
            mancude_ring_or_system_present: false,
            rings_not_ortho_or_peri_fused_to_phane_ring: 2,
        }),
        P5225PhaneNameDecision::FusedOrBridgedOrVonBaeyerPin
    );

    assert!(p52_2_6_modified_fullerene_name_is_pin(
        P5226FullereneBase::C60Ih56,
        31,
        11
    ));
    assert!(!p52_2_6_modified_fullerene_name_is_pin(
        P5226FullereneBase::C70D5h6_56,
        40,
        8
    ));
    assert_eq!(
        p52_2_7_ring_assembly_decision(true, 7, true).unwrap(),
        P5227RingAssemblyDecision::PhanePreferredForSevenOrMoreRings
    );
    assert_eq!(
        p52_2_7_ring_assembly_decision(true, 3, false).unwrap(),
        P5227RingAssemblyDecision::CompositeLocantsForThreeOrMoreComponents
    );
    assert!(p52_2_8_ring_selected_over_chain_as_parent_hydride(
        true, true
    ));
    assert!(!p52_2_8_ring_selected_over_chain_as_parent_hydride(
        true, false
    ));
}

#[test]
fn evidence_v2_p_53_retained_parent_hydrides_record_substitutability_status() {
    assert_eq!(
        p53_retained_parent_hydride_status("methane"),
        Some(P53RetainedParentHydrideStatus::FullySubstitutablePreferredParent)
    );
    assert_eq!(
        p53_retained_parent_hydride_status("toluene"),
        Some(P53RetainedParentHydrideStatus::LimitedSubstitutionPreferredParent)
    );
    assert_eq!(
        p53_retained_parent_hydride_status("1,3-xylene"),
        Some(P53RetainedParentHydrideStatus::LimitedSubstitutionPreferredParent)
    );
    assert_eq!(
        p53_retained_parent_hydride_status("mesitylene"),
        Some(P53RetainedParentHydrideStatus::LimitedSubstitutionGeneralOnlyParent)
    );
    assert_eq!(
        p53_retained_parent_hydride_status("cumene"),
        Some(P53RetainedParentHydrideStatus::NoLongerRecommendedRetainedParent)
    );
    assert_eq!(
        p53_retained_parent_hydride_status("naphthalene"),
        Some(P53RetainedParentHydrideStatus::FusionComponentRetainedPreferred)
    );
}

#[test]
fn public_p_53_routes_apply_retained_parent_status_to_real_graphs() {
    for (name, kind) in [
        ("methane", NameKind::Preferred),
        ("butane", NameKind::Preferred),
        ("benzene", NameKind::Retained),
        ("toluene", NameKind::Preferred),
        ("1,3-xylene", NameKind::Preferred),
        ("mesitylene", NameKind::Retained),
        ("naphthalene", NameKind::Preferred),
        ("anthracene", NameKind::Preferred),
        ("1H-indene", NameKind::Preferred),
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(kind),
        })
        .unwrap_or_else(|error| panic!("P-53 inverse route failed for {name}: {error:?}"));
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-53"),
            "{name} inverse route did not execute P-53"
        );

        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind,
            },
        )
        .unwrap_or_else(|error| panic!("P-53 graph route failed for {name}: {error:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-53"),
            "{name} graph route did not execute P-53"
        );
    }

    for obsolete in ["cumene", "cymene"] {
        assert!(
            name_to_structure(&NameInput {
                name: obsolete.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Retained),
            })
            .is_err(),
            "P-53 says {obsolete} is no longer a recommended retained parent name"
        );
    }

    // P-53 refers expressly to P-25.1.  Exercise the complete retained
    // hydrocarbon catalogue in Table 2.7, not a hand-picked short subset.
    for name in [
        "ovalene",
        "pyranthrene",
        "coronene",
        "rubicene",
        "perylene",
        "picene",
        "pleiadene",
        "chrysene",
        "pyrene",
        "fluoranthene",
        "anthracene",
        "phenanthrene",
        "9H-fluorene",
        "s-indacene",
        "as-indacene",
        "azulene",
        "1H-indene",
        "naphthalene",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("P-53 Table 2.7 inverse failed for {name}: {error:?}"));
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-53"),
            "{name} inverse route omitted P-53"
        );
        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|error| panic!("P-53 Table 2.7 graph route failed for {name}: {error:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-53")
        );
    }
}

#[test]
fn evidence_v2_p_54_hydrogenation_methods_and_prefix_priorities_are_explicit() {
    assert_eq!(
        p54_1_hydrogenation_methods(),
        &[
            P54HydrogenationMethod::ChangeAneToEneYne,
            P54HydrogenationMethod::HydroPrefixForMancudeSaturation,
            P54HydrogenationMethod::DehydroPrefixForMancudeDehydrogenation,
        ]
    );
    assert_eq!(
        p54_hydrogenation_locant_priority(),
        &[
            P54HydrogenationLocantPriority::IndicatedHydrogen,
            P54HydrogenationLocantPriority::AddedIndicatedHydrogen,
            P54HydrogenationLocantPriority::Suffix,
            P54HydrogenationLocantPriority::HydroOrDehydroPrefix,
        ]
    );
    assert_eq!(
        p54_2_monocyclic_carbocycle_unsaturation_method(false),
        P54MonocyclicCarbocycleUnsaturationMethod::EneYnePin
    );
    assert_eq!(
        p54_2_monocyclic_carbocycle_unsaturation_method(true),
        P54MonocyclicCarbocycleUnsaturationMethod::AnnuleneGeneralOnly
    );
    assert_eq!(
        p54_3_ring_assembly_hydrogenation_decision(false, false),
        P543RingAssemblyHydrogenationDecision::HydroPrefixPin
    );
    assert_eq!(
        p54_3_ring_assembly_hydrogenation_decision(true, false),
        P543RingAssemblyHydrogenationDecision::BenzeneCyclohexaneTwoRingException
    );
    assert_eq!(
        p54_3_ring_assembly_hydrogenation_decision(false, true),
        P543RingAssemblyHydrogenationDecision::PhanePinWhenP5225Met
    );
    assert!(
        p54_4_hydrogenation_rules()
            .contains(&P544HeterocycleHydrogenationRule::HydroPrefixDetachableButNotAlphabetized)
    );
    assert!(
        p54_4_hydrogenation_rules()
            .contains(&P544HeterocycleHydrogenationRule::DehydroDetachableButNotAlphabetized)
    );
    assert_eq!(p54_hydro_dehydro_prefix_is_alphabetized("hydro"), Ok(false));
    assert_eq!(p54_hydro_dehydro_prefix_is_alphabetized("methyl"), Ok(true));
}

#[test]
fn public_p_54_methods_execute_on_real_parent_hydride_graphs() {
    for (name, section) in [
        ("ethene", "P-54.1"),
        ("cycloocta-1,3,5,7-tetraene", "P-54.2"),
        (
            "(1Z,3E,5Z,7E,9Z)-cyclododeca-1,3,5,7,9-pentaen-11-yne",
            "P-54.2",
        ),
        ("cyclohexylbenzene", "P-54.3"),
        ("1,2,3,4,5,6-hexahydro-2,2′-bipyridine", "P-54.3"),
        (
            "1(1),4(1,4)-dibenzena-2,3,5,6(1,4),7(1)-pentacyclohexanaheptaphane",
            "P-54.3",
        ),
        ("1H-phosphole", "P-54.4.1"),
        ("2,3-dihydro-1H-phosphole", "P-54.4.1"),
        ("phospholane", "P-54.4.2"),
        ("silinane", "P-54.4.2"),
        ("oxolane", "P-54.4.2"),
        ("piperidine", "P-54.4.2"),
        ("1,4-thiazepane", "P-54.4.2"),
        ("pentazolidine", "P-54.4.2"),
        ("1,2-dihydronaphthalene", "P-54.4.3"),
        ("decahydronaphthalene", "P-54.4.3"),
        ("2H-[1,4]dithiiepino[2,3-c]furan", "P-54.4.3"),
        ("3,4-dihydro-2H-[1,4]dithiiepino[2,3-c]furan", "P-54.4.3"),
        ("hexahydro-2H-[1,4]dithiiepino[2,3-c]furan", "P-54.4.3"),
        ("1,2-dihydro-2,2′-binaphthalene", "P-54.4.3"),
        ("2,3-dihydro-1H-indene", "P-54.4.3"),
        ("3,4-dihydro-1H-2-benzothiopyran", "P-54.4.3"),
        ("1,2-didehydrobenzene", "P-54.4.4"),
        ("2,3,4,5-tetrahydropyridine", "P-54.4.4"),
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{section} inverse route failed for {name}: {error:?}"));
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == section),
            "{name} inverse route did not execute {section}"
        );

        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|error| panic!("{section} graph route failed for {name}: {error:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == section),
            "{name} graph route did not execute {section}: {:#?}",
            named.decisions
        );
    }
    assert!(
        name_to_structure(&NameInput {
            name: "1,2,3,4,5,6-hexahydro-1,1′-biphenyl".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err(),
        "P-54.3 prints the hexahydrobiphenyl spelling only as the nonpreferred alternative"
    );
}

#[test]
fn evidence_v2_p_55_retained_functional_parent_substitution_limits_are_explicit() {
    assert_eq!(
        p55_retained_functional_parent_substitution("anisole"),
        Some(P55RetainedFunctionalParentSubstitution::PreferredSubstitutionProhibited)
    );
    assert_eq!(
        p55_retained_functional_parent_substitution("tert-butoxy"),
        Some(P55RetainedFunctionalParentSubstitution::PreferredSubstitutionProhibited)
    );
    assert_eq!(
        p55_retained_functional_parent_substitution("formic acid"),
        Some(P55RetainedFunctionalParentSubstitution::PreferredSubstitutionLimited)
    );
    assert_eq!(
        p55_retained_functional_parent_substitution("acetic acid"),
        Some(P55RetainedFunctionalParentSubstitution::PreferredSubstitutionAllowed)
    );
    assert_eq!(
        p55_retained_functional_parent_substitution("ethanedial"),
        None,
        "P-34.1.1 classifies ethanedial as a systematic PIN, not a P-55 retained name"
    );
}

#[test]
fn public_p_55_selects_real_retained_functional_parent_graphs() {
    for name in [
        "acetic acid",
        "aniline",
        "anisole",
        "benzoic acid",
        "carbamic acid",
        "carbamimidic acid",
        "carbonic acid",
        "cyanic acid",
        "formazan",
        "formic acid",
        "guanidine",
        "hydroxylamine",
        "oxalic acid",
        "oxamide",
        "oxamic acid",
        "phenol",
        "urea",
        "tert-butoxy",
        "formyl",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("P-55 inverse route failed for {name}: {error:?}"));
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-55"),
            "{name} inverse route did not execute P-55"
        );
        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|error| panic!("P-55 graph route failed for {name}: {error:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-55"),
            "{name} graph route did not execute P-55"
        );
    }
}

#[test]
fn evidence_v2_p_56_suffix_replacements_and_divalent_endings_are_explicit() {
    assert!(
        p56_suffix_replacement_rules()
            .contains(&P56SuffixReplacementRule::PeroxolPreferredOverHydroperoxideFunctionalClass)
    );
    assert!(
        p56_suffix_replacement_rules()
            .contains(&P56SuffixReplacementRule::ImidamideReplacesAmidine)
    );
    assert_eq!(
        p56_2_chalcogen_peroxol_suffix("SO-thioperoxol")
            .unwrap()
            .example_pin,
        "methane-SO-thioperoxol"
    );
    assert_eq!(
        p56_2_chalcogen_peroxol_suffix("diselenoperoxol")
            .unwrap()
            .example_pin,
        "benzenediselenoperoxol"
    );
    assert_eq!(
        p56_4_divalent_prefix_ending("methylene"),
        Some(P564DivalentPrefixEnding::RetainedMethyleneForCh2Diyl)
    );
    assert_eq!(
        p56_4_divalent_prefix_ending("ethylene"),
        Some(P564DivalentPrefixEnding::RetainedEthyleneGeneralOnly)
    );
    assert_eq!(
        p56_4_divalent_prefix_ending("phenylene"),
        Some(P564DivalentPrefixEnding::RetainedPhenylenePreferred)
    );
    assert_eq!(
        p56_4_divalent_prefix_ending("ethane-1,2-diyl"),
        Some(P564DivalentPrefixEnding::DiylForSeparatedFreeValences)
    );
    assert_eq!(
        p56_4_divalent_prefix_ending("ethylidene"),
        Some(P564DivalentPrefixEnding::YlideneForDoubleBondFreeValences)
    );
}

#[test]
fn public_p_56_suffix_and_divalent_prefix_choices_execute_on_graphs() {
    for (name, section) in [
        ("ethaneperoxol", "P-56.1"),
        ("methane-SO-thioperoxol", "P-56.2"),
        ("ethanimidamide", "P-56.3"),
        ("cyclohexanecarboximidamide", "P-56.3"),
        ("methylene", "P-56.4"),
        ("methylidene", "P-56.4"),
        ("ethylidene", "P-56.4"),
        ("silanediyl", "P-56.4"),
        ("germylidene", "P-56.4"),
        ("boranediyl", "P-56.4"),
        ("boranylidene", "P-56.4"),
        ("stibanediyl", "P-56.4"),
        ("stibanylidene", "P-56.4"),
        ("ethane-1,2-diyl", "P-56.4"),
        ("carbonylbis(azanediyl)", "P-56.4"),
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{section} inverse route failed for {name}: {error:?}"));
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == section),
            "{name} inverse route did not execute {section}"
        );
        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|error| panic!("{section} graph route failed for {name}: {error:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == section),
            "{name} graph route did not execute {section}"
        );
    }
}

#[test]
fn evidence_v2_p_57_1_1_selects_alkyl_alkanyl_and_methylene_prefix_styles() {
    let section = "P-57.1.1";
    let p57_locant: PrimeLocant = PrimeLocant::new(1, 0).expect(section);
    assert_eq!(p57_locant.number, 1);
    let methanyl: SubstituentPrefix = prefix("methan", 1, FreeValence::Yl);
    let phosphanyl: SubstituentPrefix = prefix("phosphan", 1, FreeValence::Yl);
    let propan_2_yl: SubstituentPrefix = prefix("propan-2-", 2, FreeValence::Yl);
    let methanylidene: SubstituentPrefix = prefix("methan", 1, FreeValence::Ylidene);
    let mut methanediyl: SubstituentPrefix = prefix("methan", 1, FreeValence::Yl);
    methanediyl
        .free_valence_locants
        .push(PrimeLocant::new(1, 0).expect("second single free valence on the same carbon"));

    assert_eq!(
        p57_1_1_parent_hydride_prefix_style(
            P5711ParentHydrideKind::Carbon,
            &methanyl.free_valence_locants,
            methanyl.free_valence,
            true,
            false,
        ),
        Ok(P5711ParentHydridePrefixStyle::AlkylType),
        "{section}: carbon position-1 prefixes use alkyl type"
    );
    assert_eq!(
        p57_1_1_preferred_prefix(&methanyl, P5711ParentHydrideKind::Carbon, true, false),
        Ok("methyl".into())
    );
    assert_eq!(
        p57_1_1_preferred_prefix(
            &phosphanyl,
            P5711ParentHydrideKind::OtherMononuclear,
            true,
            false,
        ),
        Ok("phosphanyl".into()),
        "{section}: other mononuclear hydrides keep alkanyl type"
    );
    assert_eq!(
        p57_1_1_parent_hydride_prefix_style(
            P5711ParentHydrideKind::AcyclicHydrocarbon,
            &propan_2_yl.free_valence_locants,
            propan_2_yl.free_valence,
            true,
            false,
        ),
        Ok(P5711ParentHydridePrefixStyle::AlkanylType)
    );
    assert_eq!(
        p57_1_1_preferred_prefix(&methanediyl, P5711ParentHydrideKind::Carbon, true, false,),
        Ok("methylene".into()),
        "{section}: methylene is retained unless it would create a carbon chain"
    );
    assert_eq!(
        p57_1_1_preferred_prefix(&methanediyl, P5711ParentHydrideKind::Carbon, true, true,),
        Ok("methane-1,1-diyl".into())
    );
    assert_eq!(
        p57_1_1_preferred_prefix(&methanylidene, P5711ParentHydrideKind::Carbon, true, false,),
        Ok("methylidene".into())
    );
    assert!(
        p57_1_1_parent_hydride_prefix_style(
            P5711ParentHydrideKind::Carbon,
            &[],
            FreeValence::Yl,
            true,
            false,
        )
        .is_err()
    );
}

#[test]
fn evidence_v2_p_57_1_2_registers_retained_preferred_prefixes_without_substitution() {
    let section = "P-57.1.2";
    let benzyl: P5712RetainedPreferredPrefix =
        p57_1_2_retained_preferred_prefix("benzyl").expect(section);
    assert_eq!(benzyl.name(), "benzyl");
    assert_eq!(benzyl.systematic_alternative(), "phenylmethyl");
    assert_eq!(
        p57_1_2_retained_preferred_prefix("tert-butyl"),
        Ok(P5712RetainedPreferredPrefix::TertButyl)
    );
    assert_eq!(
        p57_1_2_retained_preferred_prefix("benzylidene"),
        Ok(P5712RetainedPreferredPrefix::Benzylidene)
    );
    assert_eq!(
        p57_1_2_retained_preferred_prefix("benzylidyne"),
        Ok(P5712RetainedPreferredPrefix::Benzylidyne)
    );
    assert_eq!(
        validate_p57_1_2_retained_preferred_prefix_use("benzyl", false),
        Ok(P5712RetainedPreferredPrefix::Benzyl)
    );
    assert!(
        validate_p57_1_2_retained_preferred_prefix_use("benzyl", true).is_err(),
        "{section}: substituted retained benzyl names are not recommended as preferred prefixes"
    );
    assert_eq!(
        retained_substituent_prefix_status("benzylidyne"),
        Ok(RetainedSubstituentPrefixStatus::Preferred)
    );
    assert!(p57_1_2_retained_preferred_prefix("isopropyl").is_err());
}

#[test]
fn evidence_v2_p_57_1_3_through_p_57_4_prefix_decisions_are_source_backed() {
    let (_, allowance) =
        p57_1_3_general_only_retained_prefix("ethylene").expect("P-57.1.3 ethylene");
    assert_eq!(allowance, P5713SubstitutionAllowance::UnlimitedGeneralOnly);
    let (_, allowance) = p57_1_3_general_only_retained_prefix("trityl").expect("P-57.1.3 trityl");
    assert_eq!(
        allowance,
        P5713SubstitutionAllowance::NoSubstitutionGeneralOnly
    );

    let sec = p57_1_4_no_longer_recommended_prefix("sec-butyl").expect("P-57.1.4");
    assert_eq!(sec.preferred_prefix, "butan-2-yl");
    assert!(p57_1_4_no_longer_recommended_prefix("tert-butyl").is_none());

    assert_eq!(
        p57_1_5_cyclic_prefix_use("cyclohexyl", true),
        P5715CyclicPrefixUse::CycloalkylTypePreferred
    );
    assert_eq!(
        p57_1_5_cyclic_prefix_use("phenyl", false),
        P5715CyclicPrefixUse::RetainedPreferredUnlimited
    );
    assert_eq!(
        p57_1_5_cyclic_prefix_use("o-tolyl", false),
        P5715CyclicPrefixUse::RetainedGeneralOnlyNoSubstitution
    );
    assert_eq!(
        p57_1_5_cyclic_prefix_use("furfuryl", false),
        P5715CyclicPrefixUse::NoLongerRecommended
    );

    assert_eq!(
        p57_1_6_modified_hydrogenation_prefix_use("vinyl", false, false),
        P5716ModifiedHydrogenationPrefixUse::RetainedGeneralOnlyLimitedSubstitution
    );
    assert_eq!(
        p57_1_6_modified_hydrogenation_prefix_use(
            "2,5,8,11-tetraoxatridec-12-en-13-yl",
            true,
            true
        ),
        P5716ModifiedHydrogenationPrefixUse::SkeletalReplacementFixedNumbering
    );
    assert_eq!(
        p57_2_characteristic_prefix_source(false, true),
        P572CharacteristicPrefixSource::Group17Group16OrAzaneRoute
    );
    assert_eq!(
        p57_3_functional_parent_prefix_source(true, false),
        P573FunctionalParentPrefixSource::RetainedPreferredFromP342
    );
    assert!(
        p57_4_component_selection_rules().contains(
            &P574ComponentSelectionRule::ChooseLargestNomenclaturallySignificantComponent
        )
    );
    let benzyl = P574ComponentCandidate {
        name: "benzyl".into(),
        expanded_skeletal_atoms: 7,
        retained_preferred: true,
        retained_component_substitutable: false,
        retained_component_is_substituted: false,
    };
    let methyl = P574ComponentCandidate {
        name: "methyl".into(),
        expanded_skeletal_atoms: 1,
        retained_preferred: true,
        retained_component_substitutable: true,
        retained_component_is_substituted: false,
    };
    assert_eq!(
        select_p57_4_component(&[benzyl.clone(), methyl.clone()])
            .unwrap()
            .name,
        "benzyl"
    );
    let substituted_benzyl = P574ComponentCandidate {
        retained_component_is_substituted: true,
        ..benzyl
    };
    assert_eq!(
        select_p57_4_component(&[substituted_benzyl, methyl])
            .unwrap()
            .name,
        "methyl"
    );
}

#[test]
fn public_p_57_prefix_selection_sections_execute_on_fragment_graphs() {
    for (name, section) in [
        ("spiro[4.5]deca-1,9-dien-6-ylidene", "P-57.1.6"),
        ("but-3-en-1-yl", "P-57.1.6"),
        ("methyl", "P-57.1.1"),
        ("phosphanyl", "P-57.1.1"),
        ("silyl", "P-57.1.1"),
        ("propylidene", "P-57.1.1"),
        ("propan-2-yl", "P-57.1.1"),
        ("trisilan-1-yl", "P-57.1.1"),
        ("methylene", "P-57.1.1"),
        ("tert-butyl", "P-57.1.2"),
        ("benzyl", "P-57.1.2"),
        ("benzylidene", "P-57.1.2"),
        ("benzylidyne", "P-57.1.2"),
        ("cyclopropyl", "P-57.1.5"),
        ("cyclohexyl", "P-57.1.5"),
        ("silin-4-yl", "P-57.1.5"),
        ("bicyclo[2.2.2]octan-2-yl", "P-57.1.5"),
        ("phenyl", "P-57.1.5"),
        ("1,4-phenylene", "P-57.1.5"),
        ("prop-2-en-1-yl", "P-57.1.6"),
        ("but-3-en-2-yl", "P-57.1.6"),
        ("bicyclo[2.2.2]oct-5-en-2-yl", "P-57.1.6"),
        ("naphthalen-2-yl", "P-57.1.5"),
        ("3,4-dihydronaphthalen-1-yl", "P-57.1.6"),
        ("1,2-dihydroisoquinolin-3-yl", "P-57.1.6"),
        ("hept-2-en-4-yl", "P-57.1.6"),
        ("2,5,8,11-tetraoxatridec-12-en-13-yl", "P-57.1.6"),
        ("3-hydroxybutan-2-one", "P-57.2"),
        ("anilino", "P-57.3"),
        ("phenoxy", "P-57.3"),
        ("4-aminophenyl", "P-57.3"),
        ("4-methoxyphenyl", "P-57.3"),
        ("formyl", "P-57.3"),
        ("acetyl", "P-57.3"),
        ("benzyloxy", "P-57.4"),
        ("(4-chlorophenyl)methoxy", "P-57.4"),
        ("[4-(benzyloxy)phenyl]methoxy", "P-57.4"),
        ("2-anilino-2-oxoethyl", "P-57.4"),
        ("([1,1′-biphenyl]-4-yl)oxy", "P-57.4"),
        ("(dimethylcarbamoyl)hydrazinylidene", "P-57.4"),
        ("(cyclohexanecarbonyl)sulfanyl", "P-57.4"),
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{section} inverse route failed for {name}: {error:?}"));
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == section),
            "{name} inverse route did not execute {section}"
        );
        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|error| panic!("{section} graph route failed for {name}: {error:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == section),
            "{name} graph route did not execute {section}: {:#?}",
            named.decisions
        );
    }
    assert!(
        name_to_structure(&NameInput {
            name: "1-propylbut-2-en-1-yl".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err(),
        "P-57.1.6.2 requires the longest-chain preferred prefix hept-2-en-4-yl, not the older alkanyl-type alternative"
    );
}

#[test]
fn public_p_58_hydrogen_and_homogeneous_chain_rules_execute_on_graphs() {
    let pyrrole = name_to_structure(&NameInput {
        name: "1H-pyrrole".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Retained),
    })
    .expect("P-58.2.1 indicated-H parent should parse");
    assert!(
        pyrrole
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-58.2.1")
    );
    let pyrrole_name = structure_to_name(
        &pyrrole.graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Retained,
        },
    )
    .expect("P-58.2.1 indicated-H parent graph should name");
    assert_eq!(pyrrole_name.name, "1H-pyrrole");
    assert!(
        pyrrole_name
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-58.2.1")
    );

    for name in [
        "2H-1-benzopyran",
        "2H,5H-pyrano[2,3-b]pyran",
        "1H,3H-3a,7a-methano-2-benzofuran",
        "1′H,2H-1,2′-spirobi[azulene]",
        "1H,1′H-1,1′-biindene",
        "2,3-dihydro-1H-indene",
        "3,4-dihydro-2H-1-benzopyran",
        "hexahydro-2H,5H-pyrano[2,3-b]pyran",
        "3a,5-dihydro-4H-indene",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("P-58.2.1 inverse route failed for {name}: {error:?}"));
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-58.2.1"),
            "{name} inverse route did not execute P-58.2.1"
        );
        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|error| panic!("P-58.2.1 graph route failed for {name}: {error:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-58.2.1"),
            "{name} graph route did not execute P-58.2.1"
        );
    }

    let added_h = name_to_structure(&NameInput {
        name: "pyridin-1(2H)-yl".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .expect("P-58.2.2 added-indicated-H prefix should parse");
    for section in ["P-58.1", "P-58.2.1", "P-58.2.2", "P-58.2.3", "P-58.2.5"] {
        assert!(
            added_h
                .decisions
                .iter()
                .any(|decision| decision.source_section == section),
            "pyridin-1(2H)-yl inverse route did not execute {section}"
        );
    }
    let added_h_name = structure_to_name(
        &added_h.graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .expect("P-58.2.2 added-indicated-H prefix graph should name");
    assert_eq!(added_h_name.name, "pyridin-1(2H)-yl");
    for section in ["P-58.1", "P-58.2.1", "P-58.2.2", "P-58.2.3", "P-58.2.5"] {
        assert!(
            added_h_name
                .decisions
                .iter()
                .any(|decision| decision.source_section == section),
            "pyridin-1(2H)-yl graph route did not execute {section}"
        );
    }

    let heterochain = name_to_structure(&NameInput {
        name: "nonaazane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Systematic),
    })
    .expect("P-58.3.1 homogeneous nitrogen chain should parse");
    assert!(
        heterochain
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-58.3.1")
    );
    let heterochain_name = structure_to_name(
        &heterochain.graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Systematic,
        },
    )
    .expect("P-58.3.1 homogeneous nitrogen chain graph should name");
    assert_eq!(heterochain_name.name, "nonaazane");
    assert!(
        heterochain_name
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-58.3.1")
    );

    for (name, section) in [
        ("naphthalen-1(2H)-one", "P-58.2.2"),
        ("naphthalen-4a(8aH)-ylium", "P-58.2.2"),
        ("quinoline-1(2H)-carboxylic acid", "P-58.2.2"),
        ("pyrimidine-4,6(1H,5H)-dione", "P-58.2.2"),
        ("pyrazine-2,3-dione", "P-58.2.2"),
        ("anthracene-9,10-dione", "P-58.2.2"),
        ("naphthalene-4a,8a-diol", "P-58.2.2"),
        (
            "1,3,4,5-tetrahydronaphthalene-4a(2H)-carboxylic acid",
            "P-58.2.2",
        ),
        ("1H-cyclopenta[b]naphthalene-1,5,8-trione", "P-58.2.2"),
        ("anthracene-1,9,10(2H)-trione", "P-58.2.2"),
        ("naphthalene-4a,8a-diyl", "P-58.2.2"),
        ("pyrazine-1,4-diyl", "P-58.2.2"),
        ("anthracen-9(10H)-yl-10-ylidene", "P-58.2.2"),
        ("3,4-dihydroquinolin-2(1H)-ylidene", "P-58.2.2"),
        ("5,6,7,8-tetrahydronaphthalen-2(4aH)-ylidene", "P-58.2.2"),
        ("5,6,7,8-tetrahydronaphthalen-2(4aH)-one", "P-58.2.2"),
        (
            "3a,9b-dihydro-1H-cyclopenta[a]naphthalene-3,5(2H,4H)-dione",
            "P-58.2.2",
        ),
        ("1,3-dioxo-1,3-dihydro-2H-isoindol-2-yl", "P-58.2.2"),
        ("4-iminonaphthalen-1(4H)-one", "P-58.2.4"),
        ("1,3-dioxo-1,3-dihydro-2H-isoindole-2,5-diyl", "P-58.2.4"),
        ("oxan-4-one", "P-58.2.3"),
        ("7H-1-benzopyran-7-one", "P-58.2.3"),
        ("1,4-dihydro-3aH-indene-3a-carboxylic acid", "P-58.2.3"),
        ("2H,7H-pyrano[2,3-b]pyran-2,7-dione", "P-58.2.3"),
        ("1H-cyclopenta[a]naphthalene-1,2(3H)-dione", "P-58.2.3"),
        ("1H,5H-pyrido[3,2,1-ij]quinoline-6,8-dione", "P-58.2.3"),
        (
            "2-(1,3,4,5-tetrahydro-2H-2-benzazepin-2-yl)ethan-1-ol",
            "P-58.2.3",
        ),
        (
            "1,2,3,4,4a,5,7,11b-octahydro-6H-dibenzo[a,c][7]annulene-6,6-dicarboxylic acid",
            "P-58.2.3",
        ),
        (
            "2,3,7,8-tetrahydro-4H,6H-benzo[1,2-b:5,4-b′]dipyran-4,6-dione",
            "P-58.2.3",
        ),
        (
            "1,3b,4,5,6,6a,7,7a-octahydro-3aH-cyclopenta[a]pentalene-3a,4-diol",
            "P-58.2.3",
        ),
        (
            "1,2,3,7,8,8a-hexahydro-4H-3a,7-methanoazulene-4,9-dione",
            "P-58.2.3",
        ),
        (
            "5,6-dihydro-1H,3H,4H-3a,6a-methanocyclopenta[c]furan-1,3-dione",
            "P-58.2.3",
        ),
        (
            "7,8-dihydro-2H,6H-benzo[1,2-b:5,4-b′]dipyran-6-one",
            "P-58.2.3",
        ),
        (
            "9,10-dihydro-2H,4H-benzo[1,2-b:4,3-c′]dipyran-2,6(8H)-dione",
            "P-58.2.3",
        ),
        (
            "4,4a-dihydro-2H,5H-benzo[1,2-b:4,3-c′]dipyran-5,6(6aH)-dione",
            "P-58.2.3",
        ),
        (
            "9,10,12,13,14,21,22,23,24,25,26,27,32,33,34,34a-hexadecahydro-3H-23,27-epoxypyrido[2,1-c][1,4]oxaazacyclohentriacontine-1,5,11,28,29(4H,6H,31H)-pentone",
            "P-58.2.3",
        ),
        ("3,3a-dihydro-1H-indene-1,4(2H)-dione", "P-58.2.3"),
        ("naphthalen-1(4H)-one", "P-58.2.5"),
        ("2,3-dihydronaphthalene-1,4-dione", "P-58.2.5"),
        (
            "5,8-dioxo-5,6,7,8-tetrahydronaphthalene-2-carboxylic acid",
            "P-58.2.5",
        ),
        ("naphthalene-1,4-diylidene", "P-58.2.5"),
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{section} inverse route failed for {name}: {error:?}"));
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == section)
        );
        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|error| panic!("{section} graph route failed for {name}: {error:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == section)
        );
    }

    for (name, kind) in [
        ("N-(triazan-1-yl)benzamide", NameKind::Preferred),
        ("tetraazane-1-carboxylic acid", NameKind::Preferred),
        (
            "1,3-dimethyltriazane-2-carboxylic acid",
            NameKind::Preferred,
        ),
        (
            "bis(dimethylphosphanyl)phosphinous acid",
            NameKind::Preferred,
        ),
        ("nitrous amide", NameKind::Preferred),
        ("1-isocyanatotriazane", NameKind::Preferred),
        ("N,N′-(hydrazine-1,2-diyl)dibenzamide", NameKind::Preferred),
        ("trisulfanedisulfonothioic S-acid", NameKind::Preferred),
        ("phenyl(tetrasulfanyl)methanone", NameKind::Preferred),
        ("isocyanatonitramide", NameKind::Preferred),
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(kind),
        })
        .unwrap_or_else(|error| panic!("P-58.3.2 inverse route failed for {name}: {error:?}"));
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-58.3.2")
        );
        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind,
            },
        )
        .unwrap_or_else(|error| panic!("P-58.3.2 graph route failed for {name}: {error:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-58.3.2")
        );
    }
}

#[test]
fn public_p_59_parent_and_locant_examples_execute_on_complete_graphs() {
    for (name, section) in [
        ("3-chloro-6-hydroxy-5-methylhex-3-en-2-one", "P-59.2.1"),
        (
            "3-chloro-5-cyclohexyl-6-hydroxy-5-methylhex-3-enoic acid",
            "P-59.2.1",
        ),
        ("1-[4-(3-hydroxypropyl)phenyl]ethane-1,2-diol", "P-59.2.1"),
        ("3-[4-(2-hydroxyethyl)phenyl]propan-1-ol", "P-59.2.1"),
        ("3,3′-(1,4-phenylene)di(propan-1-ol)", "P-59.2.1"),
        ("2-ethylcyclohexan-1-ol", "P-59.2.1"),
        (
            "6-(4-carboxyphenyl)-9H-fluorene-2-carboxylic acid",
            "P-59.2.1",
        ),
        ("1-(4-hydroxycyclohexyl)hexane-1,6-diol", "P-59.2.1"),
        ("4-(2-oxobutyl)cyclopentane-1,2-dione", "P-59.2.1"),
        ("3-(7-oxoheptyl)cyclohexane-1-carbaldehyde", "P-59.2.1"),
        (
            "4,5-dichloro-2-[4-chloro-2-(hydroxymethyl)-5-oxohexyl]cyclohexane-1-carboxylic acid",
            "P-59.2.1",
        ),
        ("3,6,9,12-tetraoxapentadecan-15-oic acid", "P-59.2.2"),
        ("quinoline-6-carboxylic acid", "P-59.2.2"),
        ("quinolin-6(2H)-one", "P-59.2.2"),
        ("1,3a1,4,9-tetraazaphenalene-3-carboxylic acid", "P-59.2.2"),
        ("7,7,7-trifluorohept-1-en-4-one", "P-59.2.3"),
        ("7-bromo-5,6-dihydroazulene-2-carboxylic acid", "P-59.2.3"),
        ("5,6,7,8-tetrahydronaphthalen-2(4aH)-one", "P-59.2.3"),
        ("3,4-dihydroquinolin-2(1H)-ylidene", "P-59.2.3"),
        ("3,3a-dihydro-1H-indene-1,4(2H)-dione", "P-59.2.3"),
        (
            "3a,9b-dihydro-1H-cyclopenta[a]naphthalene-3,5(2H,4H)-dione",
            "P-59.2.3",
        ),
        ("1,3-dioxo-1,3-dihydro-2H-isoindol-2-yl", "P-59.2.3"),
        ("1,3,3-trimethylcyclohex-1-ene", "P-59.2.4"),
        ("1,1,3-trimethylcyclohexane", "P-59.2.4"),
        (
            "5,6,7,8-tetrachloro-1,2,3,4-tetrahydronaphthalene",
            "P-59.2.4",
        ),
        ("1,2,3,4-tetrachloronaphthalene", "P-59.2.4"),
        ("1,1,2,5-tetramethylcyclopentane", "P-59.2.5"),
        ("1-bromo-3-chloroazulen-6-ol", "P-59.2.5"),
        (
            "(2R)-2-bromo-1-chloro-1,1-difluoro-2-iodoethane",
            "P-59.2.5",
        ),
        (
            "(2S)-1-bromo-2-chloro-1,1,2-trifluoro-2-iodoethane",
            "P-59.2.5",
        ),
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{section} inverse route failed for {name}: {error:?}"));
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == section),
            "{name} inverse route omitted {section}"
        );
        for methodology in [
            "P-59.0",
            "P-59.1.1",
            "P-59.1.2",
            "P-59.1.3",
            "P-59.1.4",
            "P-59.1.5",
            "P-59.1.7",
            "P-59.1.10",
        ] {
            assert!(
                parsed
                    .decisions
                    .iter()
                    .any(|decision| decision.source_section == methodology),
                "{name} inverse route did not execute {methodology}"
            );
        }
        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|error| panic!("{section} graph route failed for {name}: {error:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == section)
        );
    }
}

#[test]
fn evidence_v2_p_58_indicated_hydrogen_and_heteroacyclic_rules_are_explicit() {
    assert!(
        p58_1_preferred_name_conditions()
            .contains(&P581PreferredNameCondition::ParentAndComponentsAllPreferred)
    );
    assert!(p58_2_hydrogen_notation_rules().contains(
        &P582HydrogenNotationRule::AddedIndicatedHydrogenPreferredOverNondetachableHydro
    ));
    assert!(p58_2_hydrogen_notation_rules().contains(
        &P582HydrogenNotationRule::OmitAddedIndicatedHydrogenWhenPairSimplyRemovesDoubleBond
    ));
    assert!(
        p58_2_3_hydrogen_accommodation_priorities().contains(
            &P5823HydrogenAccommodationPriority::IndicatedHydrogenOutranksAddedIndicatedHydrogenForLowLocants
        )
    );
    assert_eq!(
        p58_2_5_hydro_method_status(true),
        P5825HydroMethodStatus::AddedIndicatedHydrogenPreferredForPin
    );
    assert!(
        p58_3_homogeneous_heteroacyclic_rules().contains(
            &P583HomogeneousHeteroacyclicRule::BreakChainForPrincipalCharacteristicGroupOrCompulsoryPrefix
        )
    );
    assert_eq!(
        p58_1_name_status(true, &[true, true]),
        P581NameStatus::PreferredIupacName
    );
    assert_eq!(
        p58_1_name_status(true, &[true, false]),
        P581NameStatus::GeneralNomenclatureOnly
    );
    let indicated_hydrogen_candidates = [
        P5821IndicatedHydrogenCandidate {
            locants: vec![3],
            all_nonfusion_peripheral: true,
            noncumulative_double_bonds: 2,
            structurally_permissible: true,
        },
        P5821IndicatedHydrogenCandidate {
            locants: vec![1],
            all_nonfusion_peripheral: true,
            noncumulative_double_bonds: 2,
            structurally_permissible: true,
        },
    ];
    let selected =
        select_p58_2_1_indicated_hydrogen_candidate(&indicated_hydrogen_candidates).unwrap();
    assert_eq!(selected.locants, vec![1]);
    assert_eq!(p58_2_2_added_indicated_hydrogen_count(5, 1, 2).unwrap(), 2);
    let plan = p58_2_3_hydrogen_accommodation_plan(1, 5, 2).unwrap();
    assert_eq!(plan.indicated_hydrogens_used_for_features, 1);
    assert_eq!(plan.added_indicated_hydrogens, 2);
    assert_eq!(
        p58_3_homogeneous_heteroacyclic_decision("nitrogen", true),
        P583HomogeneousHeteroacyclicDecision::BreakChainForSeniorFunction
    );
    assert_eq!(
        p58_3_homogeneous_heteroacyclic_decision("sulfur", false),
        P583HomogeneousHeteroacyclicDecision::RouteChalcogenChainToP684
    );
}

#[test]
fn public_p_59_1_9_trace_requires_a_real_characteristic_group() {
    for name in ["1,3-dichloropropane", "nitrosobenzene", "ethanol"] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("P-59.1.9 inverse route failed for {name}: {error:?}"));
        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|error| panic!("P-59.1.9 graph route failed for {name}: {error:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-59.1.9"),
            "{name} contains a represented P-59.1.9 characteristic group"
        );
    }

    let butane = name_to_structure(&NameInput {
        name: "butane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .expect("public butane inverse route");
    let named = structure_to_name(
        &butane.graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .expect("public butane graph route");
    assert!(
        named
            .decisions
            .iter()
            .all(|decision| !matches!(decision.source_section.as_str(), "P-59.1.9" | "P-59.2.1")),
        "a hydrocarbon without a characteristic group must not claim P-59.1.9 or P-59.2.1"
    );
}

#[test]
fn public_p_56_4_graph_distinguishes_diyl_from_ylidene() {
    let diyl = name_to_structure(&NameInput {
        name: "ethane-1,1-diyl".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .expect("P-56.4 diyl inverse route");
    let ylidene = name_to_structure(&NameInput {
        name: "ethylidene".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .expect("P-56.4 ylidene inverse route");

    assert_eq!(
        diyl.graph
            .free_valence_topology()
            .expect("diyl topology")
            .sites
            .iter()
            .map(|site| site.order)
            .collect::<Vec<_>>(),
        vec![FreeValenceOrderV1::Single, FreeValenceOrderV1::Single]
    );
    assert_eq!(
        ylidene
            .graph
            .free_valence_topology()
            .expect("ylidene topology")
            .sites
            .iter()
            .map(|site| site.order)
            .collect::<Vec<_>>(),
        vec![FreeValenceOrderV1::Double]
    );
    assert!(
        !diyl
            .graph
            .is_isomorphic_to(&ylidene.graph)
            .expect("P-56.4 topology-aware isomorphism")
    );
    let serialized = serde_json::to_string(&diyl.graph).expect("serialize GraphV1 free valences");
    let restored: chemsema_nomenclature::graph::ChemicalGraphV1 =
        serde_json::from_str(&serialized).expect("deserialize GraphV1 free valences");
    assert_eq!(
        restored
            .free_valence_topology()
            .expect("restored diyl topology"),
        diyl.graph
            .free_valence_topology()
            .expect("original diyl topology")
    );
    let mut lossy_legacy_graph = ylidene.graph.clone();
    lossy_legacy_graph
        .assumptions
        .retain(|entry| entry.code != chemsema_nomenclature::graph::FREE_VALENCE_TOPOLOGY_V1_CODE);
    let lossy_result = structure_to_name(
        &lossy_legacy_graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    );
    assert!(
        matches!(lossy_result, Err(NamingFailure::Ambiguous { .. })),
        "lossy legacy multivalence must be explicit: {lossy_result:?}"
    );

    for (parsed, expected) in [(diyl, "ethane-1,1-diyl"), (ylidene, "ethylidene")] {
        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|error| panic!("P-56.4 graph route failed for {expected}: {error:?}"));
        assert_eq!(named.name, expected);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-56.4")
        );
    }
}

#[test]
fn evidence_v2_p_59_methodology_and_locant_priority_are_explicit() {
    assert_eq!(
        p59_1_general_methodology_steps()[0],
        P591MethodologyStep::DetermineNomenclatureTypeAndOperations
    );
    assert!(
        p59_1_9_always_prefix_group("nitro")
            .expect("P-59.1.9 nitro")
            .group_family
            .contains("nitrogen")
    );
    assert_eq!(
        p59_1_10_numbering_feature_order(),
        &[
            P59110NumberingFeature::FixedNumbering,
            P59110NumberingFeature::Heteroatoms,
            P59110NumberingFeature::IndicatedHydrogen,
            P59110NumberingFeature::PrincipalGroupSuffix,
            P59110NumberingFeature::AddedIndicatedHydrogen,
            P59110NumberingFeature::SaturationOrUnsaturation,
            P59110NumberingFeature::PrefixSubstituents,
        ]
    );
    assert!(
        p59_2_1_parent_selection_scenarios().contains(
            &P5921ParentSelectionScenario::SubstitutedSubstituentUsesParentSubstituentWithAttachmentLowestLocant
        )
    );
    assert!(
        p59_2_locant_priority_rules()
            .contains(&P592LocantPriorityRule::HydroDehydroAfterSuffixAndAddedHydrogenForNumbering)
    );
    assert!(
        p59_2_locant_priority_rules()
            .contains(&P592LocantPriorityRule::DetachablePrefixesTogetherThenAlphanumerical)
    );
    assert!(p59_1_9_is_always_prefix(
        "nitro",
        P5919AlwaysPrefixFamily::FixedTableEntry
    ));
    assert!(p59_1_9_is_always_prefix(
        "methoxy",
        P5919AlwaysPrefixFamily::OrganicOxy
    ));
    assert!(!p59_1_9_is_always_prefix(
        "hydroxy",
        P5919AlwaysPrefixFamily::OrganicOxy
    ));
    assert_eq!(
        p59_1_9_parent_with_suffix("ethane", "ol").unwrap(),
        "ethanol"
    );
    assert_eq!(
        p59_1_9_parent_with_suffix("ethane", "-1,2-diol").unwrap(),
        "ethane-1,2-diol"
    );
    let characteristic_groups = [
        P5919CharacteristicGroupCandidate {
            group_kind: "carboxy".into(),
            prefix: "carboxy".into(),
            complete_suffix: Some("carboxylic acid".into()),
            seniority_rank: 1,
            always_prefix: false,
        },
        P5919CharacteristicGroupCandidate {
            group_kind: "hydroxy".into(),
            prefix: "hydroxy".into(),
            complete_suffix: Some("ol".into()),
            seniority_rank: 2,
            always_prefix: false,
        },
        P5919CharacteristicGroupCandidate {
            group_kind: "nitro".into(),
            prefix: "nitro".into(),
            complete_suffix: None,
            seniority_rank: usize::MAX,
            always_prefix: true,
        },
    ];
    let roles = assign_p59_1_9_characteristic_group_roles(
        &characteristic_groups,
        P5919CompoundContext::NeutralCompound,
    )
    .unwrap();
    assert_eq!(roles[0].role, P5919CharacteristicGroupRole::PrincipalSuffix);
    assert_eq!(
        roles[1].role,
        P5919CharacteristicGroupRole::NonprincipalPrefix
    );
    assert_eq!(roles[2].role, P5919CharacteristicGroupRole::AlwaysPrefix);
    assert!(
        assign_p59_1_9_characteristic_group_roles(
            &characteristic_groups,
            P5919CompoundContext::CompoundSubstituent,
        )
        .unwrap()
        .iter()
        .all(|assignment| assignment.role != P5919CharacteristicGroupRole::PrincipalSuffix)
    );
    let assembled = construct_p59_1_substitutive_name(&P591SubstitutiveNamePlan {
        parent_hydride: "propane".into(),
        complete_suffix: Some("-2-ol".into()),
        prefixes: vec![GeneralSubstitutivePrefix {
            locants: vec!["1".into()],
            citation_locants: vec![],
            prefix: "chloro".into(),
        }],
        stereochemical_descriptors: vec![],
    })
    .unwrap();
    assert_eq!(assembled, "1-chloropropan-2-ol");

    let parent_candidates = [
        P5921ParentCandidate {
            name: "hexane".into(),
            cyclic: false,
            principal_group_count: 2,
            parent_seniority_rank: 0,
            attachment_locant: None,
        },
        P5921ParentCandidate {
            name: "cyclohexane".into(),
            cyclic: true,
            principal_group_count: 2,
            parent_seniority_rank: 4,
            attachment_locant: None,
        },
    ];
    assert_eq!(
        select_p59_2_1_parent(&parent_candidates, true, false)
            .unwrap()
            .name,
        "cyclohexane"
    );

    let numbering_candidates = [
        P59110NumberingCandidate {
            name: "suffix-first".into(),
            violates_fixed_parent_numbering: false,
            heteroatom_locants: vec![],
            indicated_hydrogen_locants: vec![],
            principal_suffix_locants: vec![2],
            added_indicated_hydrogen_locants: vec![],
            saturation_or_unsaturation_locants: vec![5],
            detachable_prefix_locants: vec![7],
            first_cited_prefix_locants: vec![7],
        },
        P59110NumberingCandidate {
            name: "unsaturation-first".into(),
            violates_fixed_parent_numbering: false,
            heteroatom_locants: vec![],
            indicated_hydrogen_locants: vec![],
            principal_suffix_locants: vec![4],
            added_indicated_hydrogen_locants: vec![],
            saturation_or_unsaturation_locants: vec![1],
            detachable_prefix_locants: vec![3],
            first_cited_prefix_locants: vec![3],
        },
    ];
    assert_eq!(
        select_p59_numbering(&numbering_candidates).unwrap().name,
        "suffix-first"
    );
}

#[test]
fn numbered_ring_controls_are_independent_of_source_examples(){
    let language=NamingLanguage::English;
    for (name,sm,section) in [
        ("1,3,3-trimethylcyclohex-1-ene","CC1=CC(C)(C)CCC1","P-59.2.4"),
        ("1,1,3-trimethylcyclohexane","C1(C)(C)CC(C)CCC1","P-59.2.4"),
        ("1,1,2,5-tetramethylcyclopentane","C1(C)(C)C(C)CCC1C","P-59.2.5"),
    ]{
        let mut graph=chemsema_nomenclature::smiles::parse_smiles(sm).unwrap();
        graph.atoms.sort_by_key(|a|a.id.clone());
        graph.atoms.swap(0,4);
        graph.bonds.reverse();
        let output=structure_to_name(&graph,&NamingOptions{language,kind:NameKind::Preferred}).unwrap_or_else(|e|panic!("{name} {e:?}"));
        assert_eq!(output.name,name);
        assert!(output.decisions.iter().any(|d|d.source_section==section),"{name} forward");
        let parsed=name_to_structure(&NameInput{name:name.into(),language,kind:Some(NameKind::Preferred)}).unwrap_or_else(|e|panic!("{name} {e:?}"));
        assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
        assert!(parsed.decisions.iter().any(|d|d.source_section==section),"{name} inverse");
    }
}

#[test]
fn common_chain_and_ring_choices_use_the_mapped_parent(){
 let language=NamingLanguage::English;
 for (sm,name) in [
    ("CC(=O)C(Cl)=CC(C)CO","3-chloro-6-hydroxy-5-methylhex-3-en-2-one"),
    ("O=C(O)CC(Cl)=CC(C)(C1CCCCC1)CO","3-chloro-5-cyclohexyl-6-hydroxy-5-methylhex-3-enoic acid"),
    ("CCC1C(O)CCCC1","2-ethylcyclohexan-1-ol"),
    ("OCCCCCC(O)C1CCC(O)CC1","1-(4-hydroxycyclohexyl)hexane-1,6-diol"),
    ("O=C1C(=O)CC(CC(=O)CC)C1","4-(2-oxobutyl)cyclopentane-1,2-dione"),
    ("O=CC1CC(CCCCCCC=O)CCC1","3-(7-oxoheptyl)cyclohexane-1-carbaldehyde"),
    ("O=C(O)C1C(CC(CO)CC(Cl)C(=O)C)CC(Cl)C(Cl)C1","4,5-dichloro-2-[4-chloro-2-(hydroxymethyl)-5-oxohexyl]cyclohexane-1-carboxylic acid"),

 ]{
 let graph=chemsema_nomenclature::smiles::parse_smiles(sm).unwrap();
 let plan=chemsema_nomenclature::english::plan::plan_organic_graph(&graph).unwrap().expect(name);
 assert_eq!(plan.structure.unwrap().render().unwrap().name,name);
 let parsed=chemsema_nomenclature::english::organic_parser::parse_organic_name(name).unwrap().expect(name);
 assert!(graph.is_isomorphic_to(&parsed.graph).unwrap(),"{name}");
 let result=name_to_structure(&NameInput{name:name.into(),language,kind:Some(NameKind::Preferred)}).unwrap_or_else(|e|panic!("{name}: {e:?}"));
 assert!(graph.is_isomorphic_to(&result.graph).unwrap(),"{name}");
 assert_eq!(structure_to_name(&graph,&NamingOptions{language,kind:NameKind::Preferred}).unwrap().name,name);
 }
}
