use chemsema_nomenclature::english::{
    P610PrefixOnlyScope, P611GeneralMethodology, P620AmineImineScope, P621AmineImineMethodology,
    p61_0_prefix_only_scope, p61_1_general_methodology, p62_0_amine_imine_scope,
    p62_1_amine_imine_methodology,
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
