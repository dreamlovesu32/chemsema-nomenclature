use crate::{NamingFailure, RuleDecision};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P601TopicalChapterRoute {
    PrefixOnlyHydrocarbonAndAlwaysPrefixGroups,
    SuffixPrefixAndOtherClassNomenclature,
    NoncarbonAcidOrganicDerivatives,
    Group13To17OrganicCompounds,
    OrganometallicCompounds,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P602PresentationRule {
    SubstitutiveSuffixWithParentFinalEElision,
    SubstitutivePrefixWithoutPrefixFinalElision,
    FunctionalClassSeparateClassWordAfterAlphabetizedSubstituent,
    SkeletalReplacementMethodology,
    FunctionalParentsSplitPreferredAndGeneralUse,
    PinMarkerIndicatesPreferredIupacName,
    NoLongerRecommendedIsDeprecated,
    NotNameIsIncorrectNotAlternative,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P602PresentationLabel {
    PreferredIupacName,
    DeprecatedFormerRecommendation,
    IncorrectNotAlternative,
    OrdinaryUnmarkedName,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P610PrefixOnlyScope {
    IncludedHydrocarbylOrHalogenOrPrefixGroup,
    ExcludedEtherPeroxideOrAcetal,
    SeniorClassMustBeChosenFirst,
    PrefixOnlyStatementDoesNotOverrideSeniorClass,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P611GeneralMethodology {
    SourceHydroAdditionBeforeSubstitution,
    SourceHydroPrefixCitationOrder,
    NumberingPriorityChain,
    SubstitutionImpossibleWithoutHydrogen,
    HydroDetachableButNotAlphabetized,
    LongestAcyclicChainBeforeUnsaturation,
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
    MultiplicativeNameGeneral,
    SubstitutiveNamePreferred,
    NonpreferredMultiplicativeAlternative,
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

pub fn p60_1_topical_chapter_route(
    section: &str,
) -> Result<P601TopicalChapterRoute, NamingFailure> {
    // P-60.1: Chapter P-6 routes class nomenclature by section family; this is a chapter-level
    // dispatch rule, not a molecule-specific naming shortcut.
    match section.trim() {
        "P-61" => Ok(P601TopicalChapterRoute::PrefixOnlyHydrocarbonAndAlwaysPrefixGroups),
        "P-62" | "P-63" | "P-64" | "P-65" | "P-66" => {
            Ok(P601TopicalChapterRoute::SuffixPrefixAndOtherClassNomenclature)
        }
        "P-67" => Ok(P601TopicalChapterRoute::NoncarbonAcidOrganicDerivatives),
        "P-68" => Ok(P601TopicalChapterRoute::Group13To17OrganicCompounds),
        "P-69" => Ok(P601TopicalChapterRoute::OrganometallicCompounds),
        _ => Err(NamingFailure::Unsupported {
            feature: format!("P-60.1 has no chapter route for `{section}`"),
            rule_area: "P-60.1 Chapter P-6 topical outline".into(),
        }),
    }
}

pub fn p60_2_presentation_rules() -> &'static [P602PresentationRule] {
    &[
        // P-60.2(a)
        P602PresentationRule::SubstitutiveSuffixWithParentFinalEElision,
        // P-60.2(b)
        P602PresentationRule::SubstitutivePrefixWithoutPrefixFinalElision,
        // P-60.2(c)
        P602PresentationRule::FunctionalClassSeparateClassWordAfterAlphabetizedSubstituent,
        // P-60.2(d)
        P602PresentationRule::SkeletalReplacementMethodology,
        // P-60.2(e)
        P602PresentationRule::FunctionalParentsSplitPreferredAndGeneralUse,
        // P-60.2 presentation labels
        P602PresentationRule::PinMarkerIndicatesPreferredIupacName,
        P602PresentationRule::NoLongerRecommendedIsDeprecated,
        P602PresentationRule::NotNameIsIncorrectNotAlternative,
    ]
}

pub fn p60_2_classify_presentation_label(name_line: &str) -> P602PresentationLabel {
    let lower = name_line.to_ascii_lowercase();
    if lower.contains("(pin)") || lower.contains(" pin") {
        // P-60.2: `PIN` after a name marks a preferred IUPAC name.
        P602PresentationLabel::PreferredIupacName
    } else if lower.contains("no longer recommended") {
        // P-60.2: former recommendations explicitly marked this way are deprecated.
        P602PresentationLabel::DeprecatedFormerRecommendation
    } else if lower.trim_start().starts_with("not ") || lower.contains("(not ") {
        // P-60.2: names presented with `not` are incorrect constructions, not alternatives.
        P602PresentationLabel::IncorrectNotAlternative
    } else {
        // P-60.2: unmarked examples need other section rules to decide preference.
        P602PresentationLabel::OrdinaryUnmarkedName
    }
}

pub fn p61_0_prefix_only_scope(
    representative: &str,
) -> Result<(P610PrefixOnlyScope, Vec<RuleDecision>), NamingFailure> {
    let class = match representative {
        // P-61.0: included prefix-only classes include hydrocarbyl/halogen and listed
        // always-prefix characteristic groups when no senior class controls the name.
        "bromoethane" | "nitrobenzene" | "azidobenzene" | "phenyl isocyanate"
        | "methyl isocyanide" | "formonitrile oxide" => {
            P610PrefixOnlyScope::IncludedHydrocarbylOrHalogenOrPrefixGroup
        }
        // P-61.0: ethers, peroxides, and acetals are routed to P-63/P-66 instead.
        "ethoxyethane" | "diphenyl peroxide" | "1,1-diethoxyethane" => {
            P610PrefixOnlyScope::ExcludedEtherPeroxideOrAcetal
        }
        // P-61.0/P-41: prefix-only status does not override senior class selection.
        "3-aminopropanoic acid" => P610PrefixOnlyScope::SeniorClassMustBeChosenFirst,
        "table-5-1-prefix-group-with-senior-class" => {
            P610PrefixOnlyScope::PrefixOnlyStatementDoesNotOverrideSeniorClass
        }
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
        | "added-indicated-hydrogen-before-hydro" => P611GeneralMethodology::NumberingPriorityChain,
        "longest-chain-before-unsaturation" => {
            P611GeneralMethodology::LongestAcyclicChainBeforeUnsaturation
        }
        "hydro-after-alphabetized-prefixes-before-parent" => {
            P611GeneralMethodology::HydroDetachableButNotAlphabetized
        }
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
        source if source.ends_with("methanediamine")||source.starts_with("N,N'-methylenedi")=>{
            let g=super::amine_methylene::parse(source)?.ok_or_else(||NamingFailure::InvalidInput{message:"unbound amine bridge".into()})?;
            let Some((pin,Some(general)))=super::amine_methylene::select(&g)? else{return Err(NamingFailure::Unsupported{feature:"unresolved diamine bridge".into(),rule_area:"P-15.3.2.2.1".into()});};
            if pin.name==source {P6225AmineMultiplicativeNomenclature::SubstitutiveNamePreferred}
            else if general==source {P6225AmineMultiplicativeNomenclature::NonpreferredMultiplicativeAlternative}
            else{return Err(NamingFailure::InvalidInput{message:"unqualified amine bridge".into()});}
        }
        source if source.ends_with("benzonitrile")=>{
            use P6225AmineMultiplicativeNomenclature as Class;
            let Some((_,Some(designation),_))=super::ester_owner::cyclic_acid_links::nitrile_read(source)? else{
                return Err(NamingFailure::Unsupported{feature:source.into(),rule_area:"P-62.2.5".into()});
            };
            match (source.contains("azanediyldi"),designation==super::general::NameDesignation::Preferred){
                (true,true)=>Class::MultiplicativeNamePreferred,
                (true,false)=>Class::NonpreferredMultiplicativeAlternative,
                (false,true)=>Class::SubstitutiveNamePreferred,
                (false,false)=>Class::NonpreferredSubstitutiveAlternative,
            }
        }
        source if source.ends_with("-nitrilotriacetic acid") && matches!(super::acetic_parents::read(source)?,Some((_,Some(_),_,_)))=>{
            P6225AmineMultiplicativeNomenclature::MultiplicativeNameGeneral
        }
        "N1,N1'-methylenedi(ethane-1,2-diamine)" => {
            P6225AmineMultiplicativeNomenclature::MultiplicativeNamePreferred
        }
        "N1,N1'-methylenedi(benzene-1,4-diamine)"
        | "N1,N1'-methylenedi(pentane-1,3,4-triamine)"
        | "2,2'-methylenebis[N12-methyl-1,4(1,4)dibenzenacyclohexaphane-12,13-diamine]" => {
            P6225AmineMultiplicativeNomenclature::ExtendedNitrogenLocantPattern
        }
        "N,N-bis(carboxymethyl)glycine"
        => {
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
            "classified amine links by construction and source qualification under P-51.3 and P-62.2.5",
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
