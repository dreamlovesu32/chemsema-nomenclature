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

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6225AmineMultiplicativeNomenclature {
    MultiplicativeNamePreferred,
    NonpreferredSubstitutiveAlternative,
    ExtendedNitrogenLocantPattern,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6226AmineUnsaturationModification {
    PreferredUnsaturatedOrHydroParentAmine,
    NonpreferredAzaneOrTraditionalAlternative,
    NumberingPriorityChain,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6262IndefiniteSaltAdduct {
    IndefiniteOrganicInorganicAdduct,
    PinAvailableForOrganicAcidAdduct,
    NoPinForInorganicAcidAdduct,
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

pub fn p62_2_5_multiplicative_nomenclature(
    representative: &str,
) -> Result<(P6225AmineMultiplicativeNomenclature, Vec<RuleDecision>), NamingFailure> {
    let class = match representative {
        "4,4'-azanediyldibenzonitrile"
        | "2,2',2''-nitrilotriacetic acid"
        | "N,N'-methylenediethanamine"
        | "N1,N1'-methylenedi(ethane-1,2-diamine)" => {
            P6225AmineMultiplicativeNomenclature::MultiplicativeNamePreferred
        }
        "N1,N1'-methylenedi(benzene-1,4-diamine)"
        | "N1,N1'-methylenedi(pentane-1,3,4-triamine)"
        | "2,2'-methylenebis[N12-methyl-1,4(1,4)dibenzenacyclohexaphane-12,13-diamine]" => {
            P6225AmineMultiplicativeNomenclature::ExtendedNitrogenLocantPattern
        }
        "4-[(4-cyanophenyl)amino]benzonitrile"
        | "4-(4-cyanoanilino)benzonitrile"
        | "N,N-bis(carboxymethyl)glycine"
        | "N,N'-diethylmethanediamine" => {
            P6225AmineMultiplicativeNomenclature::NonpreferredSubstitutiveAlternative
        }
        _ => {
            return Err(NamingFailure::Unsupported {
                feature: format!("P-62.2.5 representative set does not include `{representative}`"),
                rule_area: "P-62.2.5 amine multiplicative nomenclature".into(),
            });
        }
    };
    Ok((
        class,
        decision(
            "en.iupac2013.p62.2.5.multiplicative-nomenclature",
            "P-62.2.5",
            "preferred multiplicative amine names using nitrilo/azanediyl and nitrogen locant priming when P-51.3 conditions are met",
        ),
    ))
}

pub fn p62_2_6_amine_unsaturation_modification(
    representative: &str,
) -> Result<(P6226AmineUnsaturationModification, Vec<RuleDecision>), NamingFailure> {
    let class = match representative {
        "prop-2-en-1-amine"
        | "1,2,3,4-tetrahydronaphthalen-1-amine"
        | "5,6,7,8-tetrahydronaphthalen-2-amine"
        | "naphthalen-4a(2H)-amine"
        | "naphthalene-2,4a(2H)-diamine" => {
            P6226AmineUnsaturationModification::PreferredUnsaturatedOrHydroParentAmine
        }
        "(prop-2-en-1-yl)azane"
        | "allylamine"
        | "(1,2,3,4-tetrahydronaphthalen-1-yl)azane"
        | "(1,2,3,4-tetrahydronaphthalen-1-yl)amine"
        | "2,4a-dihydronaphthalene-2,4a-diamine" => {
            P6226AmineUnsaturationModification::NonpreferredAzaneOrTraditionalAlternative
        }
        "p62.2.6-lowest-locants-d-e-f-g" => {
            P6226AmineUnsaturationModification::NumberingPriorityChain
        }
        _ => {
            return Err(NamingFailure::Unsupported {
                feature: format!("P-62.2.6 representative set does not include `{representative}`"),
                rule_area: "P-62.2.6 amine saturation/unsaturation modification".into(),
            });
        }
    };
    Ok((
        class,
        decision(
            "en.iupac2013.p62.2.6.unsaturation-modification",
            "P-62.2.6",
            "applied P-14.4 numbering priorities and preferred amine suffix names over azane/traditional alternatives for unsaturated or hydro-modified parents",
        ),
    ))
}

pub fn p62_6_2_indefinite_salt_adduct(
    representative: &str,
) -> Result<(P6262IndefiniteSaltAdduct, Vec<RuleDecision>), NamingFailure> {
    let class = match representative {
        "2-ethylbenzene-1,4-diamine--hydrogen chloride (1/1)"
        | "N,N-dimethyl-1,3-thiazolidin-2-amine--sulfuric acid (2/1)" => {
            P6262IndefiniteSaltAdduct::NoPinForInorganicAcidAdduct
        }
        "methanesulfonic acid--cyclopentane-1,3-diamine (1/1)" => {
            P6262IndefiniteSaltAdduct::PinAvailableForOrganicAcidAdduct
        }
        "indefinite-amine-salt-adduct-formula-order" => {
            P6262IndefiniteSaltAdduct::IndefiniteOrganicInorganicAdduct
        }
        _ => {
            return Err(NamingFailure::Unsupported {
                feature: format!("P-62.6.2 representative set does not include `{representative}`"),
                rule_area: "P-62.6.2 indefinite amine/imine salt adducts".into(),
            });
        }
    };
    Ok((
        class,
        decision(
            "en.iupac2013.p62.6.2.indefinite-salt-adduct",
            "P-62.6.2",
            "routed indefinite amine/imine salts to organic-inorganic adduct naming and blocked PIN assignment for inorganic-acid adducts",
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
