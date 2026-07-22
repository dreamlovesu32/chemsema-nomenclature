use chemsema_nomenclature::english::{
    P610PrefixOnlyScope, P611GeneralMethodology, P620AmineImineScope, P621AmineImineMethodology,
    P6225AmineMultiplicativeNomenclature, P6226AmineUnsaturationModification,
    P6262IndefiniteSaltAdduct, p61_0_prefix_only_scope, p61_1_general_methodology,
    p62_0_amine_imine_scope, p62_1_amine_imine_methodology, p62_2_5_multiplicative_nomenclature,
    p62_2_6_amine_unsaturation_modification, p62_6_2_indefinite_salt_adduct,
};
use chemsema_nomenclature::rules::validate_decision_trace;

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
            P6225AmineMultiplicativeNomenclature::MultiplicativeNamePreferred,
        ),
        (
            "N,N'-methylenediethanamine",
            P6225AmineMultiplicativeNomenclature::MultiplicativeNamePreferred,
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
        "N,N'-diethylmethanediamine",
    ] {
        let (class, decisions) = p62_2_5_multiplicative_nomenclature(name).unwrap();
        assert_eq!(
            class,
            P6225AmineMultiplicativeNomenclature::NonpreferredSubstitutiveAlternative
        );
        validate_decision_trace(&decisions).unwrap();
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
