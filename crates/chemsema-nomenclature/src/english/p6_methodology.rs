use crate::{NamingFailure, RuleDecision};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P610PrefixOnlyScope {
    IncludedHydrocarbylOrHalogenOrPrefixGroup,
    ExcludedEtherPeroxideOrAcetal,
    SeniorClassMustBeChosenFirst,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P611GeneralMethodology {
    SourceHydroAdditionBeforeSubstitution,
    SourceHydroPrefixCitationOrder,
    NumberingPriorityChain,
    SubstitutionImpossibleWithoutHydrogen,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P620AmineImineScope {
    PreferredRationalizedSubstitutiveName,
    SupersededTraditionalMethod,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P621AmineImineMethodology {
    PrimarySecondaryTertiaryAmineDefinition,
    ImineDefinition,
    AmineSeniorToImine,
    SimpleVersusComplexPolyamine,
}

pub fn p61_0_prefix_only_scope(
    representative: &str,
) -> Result<(P610PrefixOnlyScope, Vec<RuleDecision>), NamingFailure> {
    let class = match representative {
        "bromoethane" | "nitrobenzene" | "azidobenzene" | "phenyl isocyanate"
        | "methyl isocyanide" | "formonitrile oxide" => {
            P610PrefixOnlyScope::IncludedHydrocarbylOrHalogenOrPrefixGroup
        }
        "ethoxyethane" | "diphenyl peroxide" | "1,1-diethoxyethane" => {
            P610PrefixOnlyScope::ExcludedEtherPeroxideOrAcetal
        }
        "3-aminopropanoic acid" => P610PrefixOnlyScope::SeniorClassMustBeChosenFirst,
        _ => {
            return Err(NamingFailure::Unsupported {
                feature: format!("P-61.0 representative set does not include `{representative}`"),
                rule_area: "P-61.0 prefix-only characteristic-group scope".into(),
            });
        }
    };
    Ok((
        class,
        decision(
            "en.iupac2013.p61.0.scope",
            "P-61.0",
            "classified whether a representative belongs in P-61 prefix-only nomenclature or must be routed to a senior/excluded class",
        ),
    ))
}

pub fn p61_1_general_methodology(
    representative: &str,
) -> Result<(P611GeneralMethodology, Vec<RuleDecision>), NamingFailure> {
    let class = match representative {
        "4a,8a-dihydronaphthalene" => P611GeneralMethodology::SourceHydroAdditionBeforeSubstitution,
        "4a-bromo-4a,8a-dihydronaphthalene" | "4a-bromo-8a-chloro-4a,8a-dihydronaphthalene" => {
            P611GeneralMethodology::SourceHydroPrefixCitationOrder
        }
        "heteroatom-before-suffix-numbering"
        | "indicated-hydrogen-before-suffix-boundary"
        | "longest-chain-before-unsaturation" => P611GeneralMethodology::NumberingPriorityChain,
        "hexachlorobenzene-substitution-at-carbon" => {
            P611GeneralMethodology::SubstitutionImpossibleWithoutHydrogen
        }
        _ => {
            return Err(NamingFailure::Unsupported {
                feature: format!("P-61.1 representative set does not include `{representative}`"),
                rule_area: "P-61.1 substitutive methodology".into(),
            });
        }
    };
    Ok((
        class,
        decision(
            "en.iupac2013.p61.1.general-methodology",
            "P-61.1",
            "applied formal hydrogen addition before prefix substitution and the P-14/P-44 numbering priority chain",
        ),
    ))
}

pub fn p62_0_amine_imine_scope(
    representative: &str,
) -> Result<(P620AmineImineScope, Vec<RuleDecision>), NamingFailure> {
    let class = match representative {
        "ethanamine" | "N-methylethanamine" | "ethane-1,2-diamine" | "ethanimine" => {
            P620AmineImineScope::PreferredRationalizedSubstitutiveName
        }
        "ethylamine" | "dimethylamine" | "methyl ethyl amine" => {
            P620AmineImineScope::SupersededTraditionalMethod
        }
        _ => {
            return Err(NamingFailure::Unsupported {
                feature: format!("P-62.0 representative set does not include `{representative}`"),
                rule_area: "P-62.0 amine/imine nomenclature scope".into(),
            });
        }
    };
    Ok((
        class,
        decision(
            "en.iupac2013.p62.0.scope",
            "P-62.0",
            "routed amine/imine representatives to rationalized preferred substitutive naming and rejected superseded traditional methods",
        ),
    ))
}

pub fn p62_1_amine_imine_methodology(
    representative: &str,
) -> Result<(P621AmineImineMethodology, Vec<RuleDecision>), NamingFailure> {
    let class = match representative {
        "methanamine" | "N-methylmethanamine" | "N,N-dimethylmethanamine" => {
            P621AmineImineMethodology::PrimarySecondaryTertiaryAmineDefinition
        }
        "ethanimine" | "propan-2-imine" => P621AmineImineMethodology::ImineDefinition,
        "3-aminopropan-1-imine" => P621AmineImineMethodology::AmineSeniorToImine,
        "ethane-1,2-diamine" | "N,N'-dimethylethane-1,2-diamine" => {
            P621AmineImineMethodology::SimpleVersusComplexPolyamine
        }
        _ => {
            return Err(NamingFailure::Unsupported {
                feature: format!("P-62.1 representative set does not include `{representative}`"),
                rule_area: "P-62.1 amine/imine methodology".into(),
            });
        }
    };
    Ok((
        class,
        decision(
            "en.iupac2013.p62.1.general-methodology",
            "P-62.1",
            "classified amine/imine definitions, amine-over-imine seniority, and simple versus complex polyamine routing",
        ),
    ))
}

fn decision(rule_id: &str, source_section: &str, summary: &str) -> Vec<RuleDecision> {
    vec![RuleDecision {
        rule_id: rule_id.into(),
        source_section: source_section.into(),
        summary: summary.into(),
    }]
}
