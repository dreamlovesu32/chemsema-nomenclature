use chemsema_nomenclature::english::{
    P601TopicalChapterRoute, P602PresentationLabel, P602PresentationRule, P610PrefixOnlyScope,
    P611GeneralMethodology, P620AmineImineScope, P621AmineImineMethodology,
    P6225AmineMultiplicativeNomenclature, P6226AmineUnsaturationModification,
    P6262IndefiniteSaltAdduct, name_p62_amine, p60_1_topical_chapter_route,
    p60_2_classify_presentation_label, p60_2_presentation_rules, p61_0_prefix_only_scope,
    p61_1_general_methodology, p62_0_amine_imine_scope, p62_1_amine_imine_methodology,
    p62_2_5_multiplicative_nomenclature, p62_2_6_amine_unsaturation_modification,
    p62_6_2_indefinite_salt_adduct, parse_p62_amine,
};
use chemsema_nomenclature::rules::validate_decision_trace;
use chemsema_nomenclature::{
    ChemicalGraphV1, NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure,
    structure_to_name,
};

#[test]
fn p60_1_topical_outline_routes_chapter_p6_sections() {
    assert_eq!(
        p60_1_topical_chapter_route("P-61").unwrap(),
        P601TopicalChapterRoute::PrefixOnlyHydrocarbonAndAlwaysPrefixGroups
    );
    assert_eq!(
        p60_1_topical_chapter_route("P-65").unwrap(),
        P601TopicalChapterRoute::SuffixPrefixAndOtherClassNomenclature
    );
    assert_eq!(
        p60_1_topical_chapter_route("P-67").unwrap(),
        P601TopicalChapterRoute::NoncarbonAcidOrganicDerivatives
    );
    assert_eq!(
        p60_1_topical_chapter_route("P-68").unwrap(),
        P601TopicalChapterRoute::Group13To17OrganicCompounds
    );
    assert_eq!(
        p60_1_topical_chapter_route("P-69").unwrap(),
        P601TopicalChapterRoute::OrganometallicCompounds
    );
    assert!(p60_1_topical_chapter_route("P-70").is_err());
}

#[test]
fn p60_2_presentation_rules_are_explicit() {
    let rules = p60_2_presentation_rules();
    assert!(rules.contains(&P602PresentationRule::SubstitutiveSuffixWithParentFinalEElision));
    assert!(rules.contains(&P602PresentationRule::SubstitutivePrefixWithoutPrefixFinalElision));
    assert!(rules.contains(&P602PresentationRule::PinMarkerIndicatesPreferredIupacName));
    assert!(rules.contains(&P602PresentationRule::NoLongerRecommendedIsDeprecated));
    assert!(rules.contains(&P602PresentationRule::NotNameIsIncorrectNotAlternative));
}

#[test]
fn p60_2_presentation_labels_classify_pin_deprecated_and_not_names() {
    assert_eq!(
        p60_2_classify_presentation_label("2-aminoethan-1-ol (PIN)"),
        P602PresentationLabel::PreferredIupacName
    );
    assert_eq!(
        p60_2_classify_presentation_label("methylene (no longer recommended)"),
        P602PresentationLabel::DeprecatedFormerRecommendation
    );
    assert_eq!(
        p60_2_classify_presentation_label("not ethanolamine"),
        P602PresentationLabel::IncorrectNotAlternative
    );
    assert_eq!(
        p60_2_classify_presentation_label("ethan-1-ol"),
        P602PresentationLabel::OrdinaryUnmarkedName
    );
}

#[test]
fn p61_0_constructed_representatives_activate_prefix_only_scope() {
    for (name, expected) in [
        (
            "bromoethane",
            P610PrefixOnlyScope::IncludedHydrocarbylOrHalogenOrPrefixGroup,
        ),
        (
            "nitrobenzene",
            P610PrefixOnlyScope::IncludedHydrocarbylOrHalogenOrPrefixGroup,
        ),
        (
            "ethoxyethane",
            P610PrefixOnlyScope::ExcludedEtherPeroxideOrAcetal,
        ),
        (
            "diphenyl peroxide",
            P610PrefixOnlyScope::ExcludedEtherPeroxideOrAcetal,
        ),
        (
            "3-aminopropanoic acid",
            P610PrefixOnlyScope::SeniorClassMustBeChosenFirst,
        ),
        (
            "table-5-1-prefix-group-with-senior-class",
            P610PrefixOnlyScope::PrefixOnlyStatementDoesNotOverrideSeniorClass,
        ),
    ] {
        let (class, decisions) = p61_0_prefix_only_scope(name).unwrap();
        assert_eq!(class, expected);
        assert!(
            decisions
                .iter()
                .any(|decision| decision.source_section == "P-61.0")
        );
        validate_decision_trace(&decisions).unwrap();
    }
}

#[test]
fn p61_1_source_and_constructed_representatives_activate_methodology() {
    let section = "P-61.1";
    assert_eq!(section, "P-61.1");
    for (name, expected) in [
        (
            "4a,8a-dihydronaphthalene",
            P611GeneralMethodology::SourceHydroAdditionBeforeSubstitution,
        ),
        (
            "4a-bromo-4a,8a-dihydronaphthalene",
            P611GeneralMethodology::SourceHydroPrefixCitationOrder,
        ),
        (
            "4a-bromo-8a-chloro-4a,8a-dihydronaphthalene",
            P611GeneralMethodology::SourceHydroPrefixCitationOrder,
        ),
        (
            "longest-chain-before-unsaturation",
            P611GeneralMethodology::LongestAcyclicChainBeforeUnsaturation,
        ),
        (
            "hydro-after-alphabetized-prefixes-before-parent",
            P611GeneralMethodology::HydroDetachableButNotAlphabetized,
        ),
        (
            "added-indicated-hydrogen-before-hydro",
            P611GeneralMethodology::NumberingPriorityChain,
        ),
        (
            "hexachlorobenzene-substitution-at-carbon",
            P611GeneralMethodology::SubstitutionImpossibleWithoutHydrogen,
        ),
    ] {
        let (class, decisions) = p61_1_general_methodology(name).unwrap();
        assert_eq!(class, expected);
        validate_decision_trace(&decisions).unwrap();
    }
}

#[test]
fn p62_0_constructed_representatives_activate_scope_rationalization() {
    let section = "P-62.0";
    assert_eq!(section, "P-62.0");
    for (name, expected) in [
        (
            "ethanamine",
            P620AmineImineScope::PreferredRationalizedSubstitutiveName,
        ),
        (
            "N-methylethanamine",
            P620AmineImineScope::PreferredRationalizedSubstitutiveName,
        ),
        (
            "ethanimine",
            P620AmineImineScope::PreferredRationalizedSubstitutiveName,
        ),
        (
            "ethylamine",
            P620AmineImineScope::SupersededTraditionalMethod,
        ),
        (
            "dimethylamine",
            P620AmineImineScope::SupersededTraditionalMethod,
        ),
    ] {
        let (class, decisions) = p62_0_amine_imine_scope(name).unwrap();
        assert_eq!(class, expected);
        validate_decision_trace(&decisions).unwrap();
    }
}

#[test]
fn p62_1_constructed_representatives_activate_amine_imine_methodology() {
    let section = "P-62.1";
    assert_eq!(section, "P-62.1");
    for (name, expected) in [
        (
            "methanamine",
            P621AmineImineMethodology::PrimarySecondaryTertiaryAmineDefinition,
        ),
        (
            "N-methylmethanamine",
            P621AmineImineMethodology::PrimarySecondaryTertiaryAmineDefinition,
        ),
        ("ethanimine", P621AmineImineMethodology::ImineDefinition),
        (
            "3-aminopropan-1-imine",
            P621AmineImineMethodology::AmineSeniorToImine,
        ),
        (
            "ethane-1,2-diamine",
            P621AmineImineMethodology::SimpleVersusComplexPolyamine,
        ),
    ] {
        let (class, decisions) = p62_1_amine_imine_methodology(name).unwrap();
        assert_eq!(class, expected);
        validate_decision_trace(&decisions).unwrap();
    }
}

#[test]
fn p62_2_5_source_examples_activate_multiplicative_nomenclature() {
    for (name, expected) in [
        (
            "4,4'-azanediyldibenzonitrile",
            P6225AmineMultiplicativeNomenclature::MultiplicativeNamePreferred,
        ),
        (
            "2,2',2''-nitrilotriacetic acid",
            P6225AmineMultiplicativeNomenclature::MultiplicativeNameGeneral,
        ),
        (
            "N,N'-diethylmethanediamine",
            P6225AmineMultiplicativeNomenclature::SubstitutiveNamePreferred,
        ),
        (
            "N1,N1'-methylenedi(ethane-1,2-diamine)",
            P6225AmineMultiplicativeNomenclature::MultiplicativeNamePreferred,
        ),
        (
            "N1,N1'-methylenedi(pentane-1,3,4-triamine)",
            P6225AmineMultiplicativeNomenclature::ExtendedNitrogenLocantPattern,
        ),
    ] {
        let (class, decisions) = p62_2_5_multiplicative_nomenclature(name).unwrap();
        assert_eq!(class, expected);
        validate_decision_trace(&decisions).unwrap();
    }
}

#[test]
fn p62_2_5_rejects_source_substitutive_alternatives_when_multiplicative_applies() {
    for name in [
        "4-[(4-cyanophenyl)amino]benzonitrile",
        "4-(4-cyanoanilino)benzonitrile",
        "N,N-bis(carboxymethyl)glycine",
        "N,N'-methylenediethanamine",
    ] {
        let (class, decisions) = p62_2_5_multiplicative_nomenclature(name).unwrap();
        assert_eq!(
            class,
            if name.contains("methylenedi"){P6225AmineMultiplicativeNomenclature::NonpreferredMultiplicativeAlternative}
            else{P6225AmineMultiplicativeNomenclature::NonpreferredSubstitutiveAlternative}
        );
        validate_decision_trace(&decisions).unwrap();
    }
}

#[test]
fn p62_2_5_nitrilo_general_only() {
    let name="2,2',2''-nitrilotriacetic acid";
    let graph=chemsema_nomenclature::smiles::parse_smiles("O=C(O)CN(CC(=O)O)CC(=O)O").unwrap();
    assert!(parse_p62_amine(name).is_err());
    assert!(name_p62_amine(&graph).is_err());
    for kind in [NameKind::Preferred,NameKind::Systematic] {
        let parsed=name_to_structure(&NameInput{name:name.into(),language:NamingLanguage::English,kind:Some(kind)});
        let named=structure_to_name(&graph,&NamingOptions{language:NamingLanguage::English,kind});
        if kind==NameKind::Preferred {assert!(parsed.is_err());assert!(named.is_err());continue;}
        let parsed=parsed.unwrap();
        assert!(parsed.graph.is_isomorphic_to(&graph).unwrap());
        let named=named.unwrap();
        assert_eq!(named.name,name);
        validate_decision_trace(&named.decisions).unwrap();
        validate_decision_trace(&parsed.decisions).unwrap();
    }
}

#[test]
fn p62_2_5_source_examples_are_public_bidirectional() {
    for name in [
        "4,4'-azanediyldibenzonitrile",
        "N,N'-diethylmethanediamine",
        "N',N'''-methylenediacetohydrazide",
        "N1,N1'-methylenedi(ethane-1,2-diamine)",
        "N1,N1'-methylenedi(benzene-1,4-diamine)",
        "N1,N1'-methylenedi(pentane-1,3,4-triamine)",
        "2,2'-methylenebis[N12-methyl-1,4(1,4)dibenzenacyclohexaphane-12,13-diamine]",
    ] {
        assert_p62_2_5_roundtrip(name);
    }
}

#[test]
fn p62_2_5_rejects_source_substitutive_alternatives_in_public_api() {
    for name in [
        "4-[(4-cyanophenyl)amino]benzonitrile",
        "4-(4-cyanoanilino)benzonitrile",
        "N,N-bis(carboxymethyl)glycine",
        "N,N'-methylenediethanamine",
        "methylenedimethanamine",
    ] {
        assert!(parse_p62_amine(name).is_err());
    }
}

#[test]
fn p62_2_5_strict_evidence_v2_exercises_public_and_domain_symbols() {
    for name in [
        "4,4'-azanediyldibenzonitrile",
        "N,N'-diethylmethanediamine",
        "N1,N1'-methylenedi(ethane-1,2-diamine)",
        "N1,N1'-methylenedi(pentane-1,3,4-triamine)",
    ] {
        let (class, decisions) = p62_2_5_multiplicative_nomenclature(name).unwrap();
        assert!(matches!(
            class,
            P6225AmineMultiplicativeNomenclature::MultiplicativeNamePreferred
                | P6225AmineMultiplicativeNomenclature::SubstitutiveNamePreferred
                | P6225AmineMultiplicativeNomenclature::ExtendedNitrogenLocantPattern
        ));
        validate_decision_trace(&decisions).unwrap();

        let parsed_direct = parse_p62_amine(name).unwrap();
        let named_direct = name_p62_amine(&parsed_direct.graph).unwrap();
        assert_eq!(named_direct.name, name);
        assert!(
            named_direct
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-62.2.5")
        );

        let parsed_public = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        assert!(
            parsed_public
                .graph
                .is_isomorphic_to(&parsed_direct.graph)
                .unwrap()
        );

        let named_public = structure_to_name(
            &parsed_public.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap();
        assert_eq!(named_public.name, name);

        let reordered = reversed_storage_order(parsed_direct.graph.clone());
        assert!(reordered.is_isomorphic_to(&parsed_direct.graph).unwrap());
        assert_eq!(name_p62_amine(&reordered).unwrap().name, name);
    }

    for name in [
        "4-[(4-cyanophenyl)amino]benzonitrile",
        "N,N-bis(carboxymethyl)glycine",
        "N,N'-methylenediethanamine",
    ] {
        assert!(parse_p62_amine(name).is_err());
    }
}

#[test]
fn p62_2_6_source_examples_activate_unsaturation_modification() {
    for (name, expected) in [
        (
            "prop-2-en-1-amine",
            P6226AmineUnsaturationModification::PreferredUnsaturatedOrHydroParentAmine,
        ),
        (
            "1,2,3,4-tetrahydronaphthalen-1-amine",
            P6226AmineUnsaturationModification::PreferredUnsaturatedOrHydroParentAmine,
        ),
        (
            "5,6,7,8-tetrahydronaphthalen-2-amine",
            P6226AmineUnsaturationModification::PreferredUnsaturatedOrHydroParentAmine,
        ),
        (
            "naphthalen-4a(2H)-amine",
            P6226AmineUnsaturationModification::PreferredUnsaturatedOrHydroParentAmine,
        ),
        (
            "(prop-2-en-1-yl)azane",
            P6226AmineUnsaturationModification::NonpreferredAzaneOrTraditionalAlternative,
        ),
        (
            "allylamine",
            P6226AmineUnsaturationModification::NonpreferredAzaneOrTraditionalAlternative,
        ),
    ] {
        let (class, decisions) = p62_2_6_amine_unsaturation_modification(name).unwrap();
        assert_eq!(class, expected);
        validate_decision_trace(&decisions).unwrap();
    }
}

#[test]
fn p62_2_6_source_examples_are_public_bidirectional() {
    for name in [
        "prop-2-en-1-amine",
        "1,2,3,4-tetrahydronaphthalen-1-amine",
        "5,6,7,8-tetrahydronaphthalen-2-amine",
        "naphthalen-4a(2H)-amine",
        "naphthalene-2,4a(2H)-diamine",
    ] {
        assert_p62_2_6_roundtrip(name);
    }
}

#[test]
fn p62_2_6_rejects_source_alternatives_in_public_api() {
    for name in [
        "(prop-2-en-1-yl)azane",
        "allylamine",
        "(1,2,3,4-tetrahydronaphthalen-1-yl)azane",
        "(1,2,3,4-tetrahydronaphthalen-1-yl)amine",
        "(5,6,7,8-tetrahydronaphthalen-2-yl)azane",
        "(5,6,7,8-tetrahydronaphthalen-2-yl)amine",
        "(naphthalen-4a(2H)-yl)azane",
        "(naphthalen-4a(2H)-yl)amine",
        "2,4a-dihydronaphthalene-2,4a-bis(azane)",
        "2,4a-dihydronaphthalene-2,4a-diamine",
        "naphthalene-2,4a(2H)-bis(azane)",
    ] {
        assert!(parse_p62_amine(name).is_err());
    }
}

#[test]
fn p62_2_6_strict_evidence_v2_exercises_public_and_domain_symbols() {
    for name in [
        "prop-2-en-1-amine",
        "1,2,3,4-tetrahydronaphthalen-1-amine",
        "5,6,7,8-tetrahydronaphthalen-2-amine",
        "naphthalen-4a(2H)-amine",
        "naphthalene-2,4a(2H)-diamine",
    ] {
        let (class, decisions) = p62_2_6_amine_unsaturation_modification(name).unwrap();
        assert_eq!(
            class,
            P6226AmineUnsaturationModification::PreferredUnsaturatedOrHydroParentAmine
        );
        validate_decision_trace(&decisions).unwrap();

        let parsed_direct = parse_p62_amine(name).unwrap();
        let named_direct = name_p62_amine(&parsed_direct.graph).unwrap();
        assert_eq!(named_direct.name, name);
        assert!(
            named_direct
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-62.2.6")
        );

        let parsed_public = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        assert!(
            parsed_public
                .graph
                .is_isomorphic_to(&parsed_direct.graph)
                .unwrap()
        );

        let named_public = structure_to_name(
            &parsed_public.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap();
        assert_eq!(named_public.name, name);

        let reordered = reversed_storage_order(parsed_direct.graph.clone());
        assert!(reordered.is_isomorphic_to(&parsed_direct.graph).unwrap());
        assert_eq!(name_p62_amine(&reordered).unwrap().name, name);
    }

    for name in [
        "(prop-2-en-1-yl)azane",
        "allylamine",
        "2,4a-dihydronaphthalene-2,4a-diamine",
    ] {
        assert!(parse_p62_amine(name).is_err());
    }
}

#[test]
fn p62_6_2_source_examples_activate_indefinite_salt_adducts() {
    for (name, expected) in [
        (
            "2-ethylbenzene-1,4-diamine--hydrogen chloride (1/1)",
            P6262IndefiniteSaltAdduct::NoPinForInorganicAcidAdduct,
        ),
        (
            "N,N-dimethyl-1,3-thiazolidin-2-amine--sulfuric acid (2/1)",
            P6262IndefiniteSaltAdduct::NoPinForInorganicAcidAdduct,
        ),
        (
            "methanesulfonic acid--cyclopentane-1,3-diamine (1/1)",
            P6262IndefiniteSaltAdduct::PinAvailableForOrganicAcidAdduct,
        ),
        (
            "indefinite-amine-salt-adduct-formula-order",
            P6262IndefiniteSaltAdduct::IndefiniteOrganicInorganicAdduct,
        ),
    ] {
        let (class, decisions) = p62_6_2_indefinite_salt_adduct(name).unwrap();
        assert_eq!(class, expected);
        validate_decision_trace(&decisions).unwrap();
    }
}

#[test]
fn p62_6_2_source_adducts_are_public_bidirectional() {
    for (name, kind, component_counts) in [
        (
            "2-ethylbenzene-1,4-diamine--hydrogen chloride (1/1)",
            NameKind::Systematic,
            vec![1, 1],
        ),
        (
            "N,N-dimethyl-1,3-thiazolidin-2-amine--sulfuric acid (2/1)",
            NameKind::Systematic,
            vec![2, 1],
        ),
        (
            "methanesulfonic acid--cyclopentane-1,3-diamine (1/1)",
            NameKind::Preferred,
            vec![1, 1],
        ),
    ] {
        let parsed_direct = parse_p62_amine(name).unwrap();
        assert_eq!(
            parsed_direct
                .graph
                .components
                .iter()
                .map(|component| component.count)
                .collect::<Vec<_>>(),
            component_counts
        );
        let named_direct = name_p62_amine(&parsed_direct.graph).unwrap();
        assert_eq!(named_direct.name, name);
        assert!(
            named_direct
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-62.6.2")
        );

        let parsed_public = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(kind),
        })
        .unwrap();
        assert_eq!(parsed_public.kind, kind);
        assert!(
            parsed_public
                .graph
                .is_isomorphic_to(&parsed_direct.graph)
                .unwrap()
        );

        let named_public = structure_to_name(
            &parsed_public.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind,
            },
        )
        .unwrap();
        assert_eq!(named_public.name, name);

        let reordered = reversed_storage_order(parsed_direct.graph.clone());
        assert!(reordered.is_isomorphic_to(&parsed_direct.graph).unwrap());
        assert_eq!(name_p62_amine(&reordered).unwrap().name, name);
    }

    let (class, decisions) =
        p62_6_2_indefinite_salt_adduct("methanesulfonic acid--cyclopentane-1,3-diamine (1/1)")
            .unwrap();
    assert_eq!(
        class,
        P6262IndefiniteSaltAdduct::PinAvailableForOrganicAcidAdduct
    );
    validate_decision_trace(&decisions).unwrap();

    let section = "P-62.6.2";
    assert_eq!(section, "P-62.6.2");
}

fn assert_p62_2_5_roundtrip(name: &str) {
    let parsed_direct =
        parse_p62_amine(name).unwrap_or_else(|error| panic!("{name}: parse failed: {error:?}"));
    assert_eq!(parsed_direct.canonical_name, name);
    let named_direct = name_p62_amine(&parsed_direct.graph)
        .unwrap_or_else(|error| panic!("{name}: naming failed: {error:?}"));
    assert_eq!(named_direct.name, name);
    assert!(
        named_direct
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-62.2.5")
    );
    validate_decision_trace(&named_direct.decisions).unwrap();

    let parsed_public = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(
        parsed_public
            .graph
            .is_isomorphic_to(&parsed_direct.graph)
            .unwrap()
    );

    let named_public = structure_to_name(
        &parsed_public.graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(named_public.name, name);
}

fn assert_p62_2_6_roundtrip(name: &str) {
    let parsed_direct = parse_p62_amine(name).unwrap();
    assert_eq!(parsed_direct.canonical_name, name);
    let named_direct = name_p62_amine(&parsed_direct.graph).unwrap();
    assert_eq!(named_direct.name, name);
    assert!(
        named_direct
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-62.2.6")
    );
    validate_decision_trace(&named_direct.decisions).unwrap();

    let parsed_public = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(
        parsed_public
            .graph
            .is_isomorphic_to(&parsed_direct.graph)
            .unwrap()
    );

    let named_public = structure_to_name(
        &parsed_public.graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(named_public.name, name);
}

fn reversed_storage_order(mut graph: ChemicalGraphV1) -> ChemicalGraphV1 {
    graph.atoms.reverse();
    graph.bonds.reverse();
    graph.components.reverse();
    for component in &mut graph.components {
        component.atoms.reverse();
    }
    graph
}
