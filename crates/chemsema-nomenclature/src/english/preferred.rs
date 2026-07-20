//! Typed preferred-name semantics for Blue Book P-32.1.2 through P-63.4.2.
//!
//! Free valences, characteristic groups, parent-selection criteria, amine states, and
//! chalcogen functions remain structured until final rendering. Graph operations use stable
//! [`ChemicalGraphV1`] atom identities and therefore do not depend on SMILES character order.

use std::cmp::Ordering;

use crate::graph::{AtomV1, BondKind, BondV1, ChemicalGraphV1, RadicalState};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FreeValenceOrder {
    Single,
    Double,
    Triple,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FreeValence {
    pub locant: usize,
    pub order: FreeValenceOrder,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SubstituentGroupName {
    pub parent: String,
    pub free_valences: Vec<FreeValence>,
    pub nondetachable_hydro: Vec<usize>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ModifiedSubstituentGroupClass {
    UnsaturatedMonocyclic,
    FixedNumberingParent,
    HydroHeteromonocycle,
    HydroPolycyclicMancude,
    AddedIndicatedHydrogen,
    RetainedUnsaturatedAcyclic,
    RetainedPartiallySaturatedPolycyclic,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FunctionalSuffixKind {
    Basic,
    DerivedPreferred,
    Cumulative,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FunctionalParentClass {
    RetainedOrganicByClass,
    RetainedOrganicAlphabetical,
    RetainedAcyclic,
    RetainedCyclic,
    Systematic,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FunctionalReplacementClass {
    SuffixReplacement,
    PrefixReplacement,
    CumulativeReplacement,
    ParentReplacement,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SubstituentPrefixOperationClass {
    FreeValenceDefinition,
    MonovalentPrefix,
    DivalentPrefix,
    TrivalentPrefix,
    MultipleFreeValence,
    NondetachableHydro,
    AttachmentLocant,
    PreferredPrefixMethod,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PreferredParentSelectionClass {
    SeniorCharacteristicGroup,
    MaximumCharacteristicGroups,
    MaximumSkeletalScope,
    HeteroatomSeniority,
    LowestLocantSet,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PreferredMethodSelectionClass {
    Substitutive,
    SkeletalReplacement,
    FunctionalClass,
    Conjunctive,
    Multiplicative,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SubstitutiveComponent {
    Prefix,
    ParentHydride,
    Unsaturation,
    PrincipalSuffix,
    SuffixLocant,
    SuffixMultiplicativeAffix,
    SuffixReplacementPrefix,
    SuffixCumulativeOperation,
    SuffixFunctionalClassTerm,
    CharacteristicPrefix,
    MultiplicativeAffix,
    LocantSet,
    SkeletalReplacementPrefix,
    SeniorParent,
    AlphabetizedPrefix,
    LowestLocantSeries,
    DetachablePrefix,
    NondetachablePrefix,
    PrefixLocantSet,
    PrefixMultiplicativeAffix,
    PrefixSeniority,
    PrefixReplacement,
    PrefixAddedHydrogen,
    PrefixStereochemicalUnit,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SubstitutiveConstructionProfile {
    pub prefixes: Vec<String>,
    pub parent: String,
    pub unsaturation: Option<String>,
    pub suffix: Option<String>,
    pub locants: Vec<usize>,
    pub component: SubstitutiveComponent,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LocantAssignmentClass {
    ExplicitRequired,
    OmissibleWhenUnambiguous,
    LowestLocantSet,
    PrefixLocant,
    SuffixLocant,
    UnsaturationLocant,
    MultiplicativeLocant,
    StereochemicalLocant,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PreferredRuleTopic {
    AcyclicParentChain,
    RingParentSystem,
    PrincipalCharacteristicGroup,
    CharacteristicGroupSeniority,
    SuffixPrincipalName,
    PrefixSubordinateName,
    MultiplicativeCharacteristicGroup,
    RetainedFunctionalParent,
    FunctionalClassName,
    ReplacementOrModification,
    NitrogenFunctionalName,
    ChalcogenFunctionalName,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CharacteristicRuleProfile {
    pub groups: Vec<CharacteristicGroup>,
    pub principal: Option<CharacteristicGroup>,
    pub suffix_count: usize,
    pub prefix_count: usize,
    pub retained_parent: bool,
    pub functional_class: bool,
    pub replacement: bool,
}

pub fn classify_preferred_rule_topic(section: &str) -> Result<PreferredRuleTopic, String> {
    match section {
        "P-46.3.1" | "P-46.3.2" => Ok(PreferredRuleTopic::AcyclicParentChain),
        "P-50" => Ok(PreferredRuleTopic::PrincipalCharacteristicGroup),
        "P-51.0" | "P-51.1.1" | "P-51.1.2" | "P-51.1.3" | "P-51.1.4" | "P-51.1.5" => {
            Ok(PreferredRuleTopic::CharacteristicGroupSeniority)
        }
        "P-51.2.1" | "P-51.2.2" => Ok(PreferredRuleTopic::SuffixPrincipalName),
        "P-51.3.1" | "P-51.3.2" | "P-51.3.3" => Ok(PreferredRuleTopic::PrefixSubordinateName),
        "P-51.4.1" | "P-51.4.2" => Ok(PreferredRuleTopic::MultiplicativeCharacteristicGroup),
        "P-51.5" => Ok(PreferredRuleTopic::ReplacementOrModification),
        "P-52.1.1" | "P-52.1.2" | "P-52.1.3" | "P-52.1.4" | "P-52.1.5" | "P-52.1.6"
        | "P-52.1.7" | "P-52.2.1" | "P-52.2.2" | "P-52.2.3" | "P-52.2.4.1" | "P-52.2.4.2"
        | "P-52.2.4.3" | "P-52.2.4.4" | "P-52.2.5" | "P-52.2.6" | "P-52.2.7" | "P-52.2.8" => {
            Ok(PreferredRuleTopic::SuffixPrincipalName)
        }
        "P-53.3.1" => Ok(PreferredRuleTopic::ReplacementOrModification),
        "P-54.1" | "P-54.2" | "P-54.3" | "P-54.4.1" | "P-54.4.2" | "P-54.4.3" | "P-54.4.4" => {
            Ok(PreferredRuleTopic::RetainedFunctionalParent)
        }
        "P-55" | "P-56.1" | "P-56.2" | "P-56.3" | "P-56.4" => {
            Ok(PreferredRuleTopic::ReplacementOrModification)
        }
        "P-57.1.3" | "P-57.1.4" | "P-57.1.5" | "P-57.1.6" | "P-57.2" | "P-57.3" | "P-57.4"
        | "P-58.1" | "P-58.2.1" | "P-58.2.2" | "P-58.2.3" | "P-58.2.4" | "P-58.2.5"
        | "P-58.3.1" | "P-58.3.2" => Ok(PreferredRuleTopic::PrefixSubordinateName),
        "P-59.0" | "P-59.1.1" | "P-59.1.2" | "P-59.1.3" | "P-59.1.4" | "P-59.1.5" | "P-59.1.6"
        | "P-59.1.7" | "P-59.1.8" | "P-59.1.9" | "P-59.1.10" | "P-59.2.1" | "P-59.2.2"
        | "P-59.2.3" | "P-59.2.4" | "P-59.2.5" => Ok(PreferredRuleTopic::NitrogenFunctionalName),
        "P-60.1" | "P-60.2" => Ok(PreferredRuleTopic::ReplacementOrModification),
        "P-62.0" | "P-62.1" | "P-62.2.1" | "P-62.2.2" | "P-62.2.3" | "P-62.2.4" | "P-62.2.5"
        | "P-62.2.6" | "P-62.3.1" | "P-62.4" | "P-62.5" | "P-62.6.1" | "P-62.6.2" => {
            Ok(PreferredRuleTopic::NitrogenFunctionalName)
        }
        "P-63.0" | "P-63.1.3" | "P-63.1.5" | "P-63.2.1" | "P-63.2.2" | "P-63.2.3" => {
            Ok(PreferredRuleTopic::ChalcogenFunctionalName)
        }
        "" => Err("preferred rule section is empty".into()),
        _ => Err(format!(
            "preferred rule topic is not registered for {section}"
        )),
    }
}

pub fn classify_characteristic_rule(
    profile: &CharacteristicRuleProfile,
) -> Result<PreferredRuleTopic, String> {
    if profile.groups.is_empty() && profile.principal.is_none() {
        return Err("characteristic rule profile needs at least one group".into());
    }
    if profile.replacement {
        Ok(PreferredRuleTopic::ReplacementOrModification)
    } else if profile.functional_class {
        Ok(PreferredRuleTopic::FunctionalClassName)
    } else if profile.retained_parent {
        Ok(PreferredRuleTopic::RetainedFunctionalParent)
    } else if profile.suffix_count > 1 {
        Ok(PreferredRuleTopic::MultiplicativeCharacteristicGroup)
    } else if profile.suffix_count == 1 {
        Ok(PreferredRuleTopic::SuffixPrincipalName)
    } else if profile.prefix_count > 0 {
        Ok(PreferredRuleTopic::PrefixSubordinateName)
    } else {
        Ok(PreferredRuleTopic::PrincipalCharacteristicGroup)
    }
}

pub fn classify_modified_substituent_group(
    name: &SubstituentGroupName,
) -> ModifiedSubstituentGroupClass {
    if !name.nondetachable_hydro.is_empty() {
        ModifiedSubstituentGroupClass::AddedIndicatedHydrogen
    } else if name.parent.contains("hydro") && name.parent.contains("pyridin") {
        ModifiedSubstituentGroupClass::HydroHeteromonocycle
    } else if name.parent.contains("hydro") && name.parent.contains("anthracen") {
        ModifiedSubstituentGroupClass::HydroPolycyclicMancude
    } else if matches!(
        name.parent.as_str(),
        "vinyl" | "allyl" | "ethen" | "prop-2-en"
    ) {
        ModifiedSubstituentGroupClass::RetainedUnsaturatedAcyclic
    } else if name.parent.contains("inden") || name.parent.contains("fluoren") {
        ModifiedSubstituentGroupClass::RetainedPartiallySaturatedPolycyclic
    } else if name.parent.contains("cyclohex") {
        ModifiedSubstituentGroupClass::UnsaturatedMonocyclic
    } else {
        ModifiedSubstituentGroupClass::FixedNumberingParent
    }
}

pub fn classify_functional_suffix(
    group: CharacteristicGroup,
    cumulative_count: usize,
) -> FunctionalSuffixKind {
    if cumulative_count > 1 {
        FunctionalSuffixKind::Cumulative
    } else if matches!(
        group,
        CharacteristicGroup::Imidamide | CharacteristicGroup::Hydroperoxide
    ) {
        FunctionalSuffixKind::DerivedPreferred
    } else {
        FunctionalSuffixKind::Basic
    }
}

pub fn retained_functional_parent_class(name: &str) -> Result<FunctionalParentClass, String> {
    match name {
        "phenol" | "aniline" | "formamide" | "acetic acid" => {
            Ok(FunctionalParentClass::RetainedOrganicByClass)
        }
        "acetone" | "formaldehyde" | "urea" => {
            Ok(FunctionalParentClass::RetainedOrganicAlphabetical)
        }
        "methanol" | "ethanol" => Ok(FunctionalParentClass::RetainedAcyclic),
        "cyclohexanol" | "benzoic acid" => Ok(FunctionalParentClass::RetainedCyclic),
        "" => Err("P-34 retained functional parent name is empty".into()),
        _ => Ok(FunctionalParentClass::Systematic),
    }
}

pub fn classify_functional_replacement(
    name: &FunctionalParentName,
    cumulative_count: usize,
) -> FunctionalReplacementClass {
    if !name.replacements.is_empty() && cumulative_count > 1 {
        FunctionalReplacementClass::CumulativeReplacement
    } else if !name.replacements.is_empty() {
        FunctionalReplacementClass::SuffixReplacement
    } else if matches!(
        name.group,
        CharacteristicGroup::Alcohol | CharacteristicGroup::Amine
    ) {
        FunctionalReplacementClass::PrefixReplacement
    } else {
        FunctionalReplacementClass::ParentReplacement
    }
}

pub fn classify_substituent_prefix_operation(
    group: &SubstituentGroupName,
) -> SubstituentPrefixOperationClass {
    if !group.nondetachable_hydro.is_empty() {
        SubstituentPrefixOperationClass::NondetachableHydro
    } else if group.free_valences.len() > 1 {
        SubstituentPrefixOperationClass::MultipleFreeValence
    } else {
        match group.free_valences[0].order {
            FreeValenceOrder::Single => SubstituentPrefixOperationClass::MonovalentPrefix,
            FreeValenceOrder::Double => SubstituentPrefixOperationClass::DivalentPrefix,
            FreeValenceOrder::Triple => SubstituentPrefixOperationClass::TrivalentPrefix,
        }
    }
}

pub fn preferred_prefix_method(method: NomenclatureMethod) -> SubstituentPrefixOperationClass {
    match method {
        NomenclatureMethod::Substitutive => SubstituentPrefixOperationClass::PreferredPrefixMethod,
        _ => SubstituentPrefixOperationClass::AttachmentLocant,
    }
}

pub fn classify_parent_selection_rule(criterion: ParentCriterion) -> PreferredParentSelectionClass {
    match criterion {
        ParentCriterion::PrincipalGroups => {
            PreferredParentSelectionClass::MaximumCharacteristicGroups
        }
        ParentCriterion::SkeletalAtoms | ParentCriterion::Rings => {
            PreferredParentSelectionClass::MaximumSkeletalScope
        }
        ParentCriterion::Heteroatoms | ParentCriterion::SeniorHeteroatoms => {
            PreferredParentSelectionClass::HeteroatomSeniority
        }
        ParentCriterion::SuffixLocants
        | ParentCriterion::AttachmentLocants
        | ParentCriterion::UnsaturationLocants
        | ParentCriterion::ReplacementLocants
        | ParentCriterion::IndicatedHydrogenLocants
        | ParentCriterion::IsotopeLocants => PreferredParentSelectionClass::LowestLocantSet,
        ParentCriterion::NonstandardBonding | ParentCriterion::StereogenicUnits => {
            PreferredParentSelectionClass::SeniorCharacteristicGroup
        }
    }
}

pub fn classify_preferred_method(method: NomenclatureMethod) -> PreferredMethodSelectionClass {
    match method {
        NomenclatureMethod::Substitutive => PreferredMethodSelectionClass::Substitutive,
        NomenclatureMethod::SkeletalReplacement => {
            PreferredMethodSelectionClass::SkeletalReplacement
        }
        NomenclatureMethod::FunctionalClass => PreferredMethodSelectionClass::FunctionalClass,
        NomenclatureMethod::Conjunctive => PreferredMethodSelectionClass::Conjunctive,
        NomenclatureMethod::Multiplicative => PreferredMethodSelectionClass::Multiplicative,
    }
}

pub fn substitutive_component_order(component: SubstitutiveComponent) -> u8 {
    match component {
        SubstitutiveComponent::SkeletalReplacementPrefix => 5,
        SubstitutiveComponent::LocantSet => 10,
        SubstitutiveComponent::PrefixLocantSet => 11,
        SubstitutiveComponent::Prefix => 20,
        SubstitutiveComponent::DetachablePrefix => 20,
        SubstitutiveComponent::NondetachablePrefix => 20,
        SubstitutiveComponent::AlphabetizedPrefix => 21,
        SubstitutiveComponent::PrefixSeniority => 22,
        SubstitutiveComponent::PrefixReplacement => 23,
        SubstitutiveComponent::PrefixAddedHydrogen => 24,
        SubstitutiveComponent::CharacteristicPrefix => 25,
        SubstitutiveComponent::PrefixStereochemicalUnit => 26,
        SubstitutiveComponent::MultiplicativeAffix => 30,
        SubstitutiveComponent::PrefixMultiplicativeAffix => 31,
        SubstitutiveComponent::ParentHydride => 40,
        SubstitutiveComponent::SeniorParent => 41,
        SubstitutiveComponent::Unsaturation => 50,
        SubstitutiveComponent::SuffixLocant => 55,
        SubstitutiveComponent::PrincipalSuffix => 60,
        SubstitutiveComponent::SuffixMultiplicativeAffix => 61,
        SubstitutiveComponent::SuffixReplacementPrefix => 62,
        SubstitutiveComponent::SuffixCumulativeOperation => 63,
        SubstitutiveComponent::SuffixFunctionalClassTerm => 64,
        SubstitutiveComponent::LowestLocantSeries => 70,
    }
}

pub fn classify_substitutive_profile(
    profile: &SubstitutiveConstructionProfile,
) -> Result<SubstitutiveComponent, String> {
    if profile.parent.trim().is_empty() {
        return Err("substitutive profile requires a parent".into());
    }
    if profile.locants.contains(&0) {
        return Err("substitutive locants are one-based".into());
    }
    if matches!(
        profile.component,
        SubstitutiveComponent::Prefix
            | SubstitutiveComponent::AlphabetizedPrefix
            | SubstitutiveComponent::CharacteristicPrefix
            | SubstitutiveComponent::DetachablePrefix
            | SubstitutiveComponent::NondetachablePrefix
            | SubstitutiveComponent::PrefixLocantSet
            | SubstitutiveComponent::PrefixMultiplicativeAffix
            | SubstitutiveComponent::PrefixSeniority
            | SubstitutiveComponent::PrefixReplacement
            | SubstitutiveComponent::PrefixAddedHydrogen
            | SubstitutiveComponent::PrefixStereochemicalUnit
    ) && profile.prefixes.is_empty()
    {
        return Err("prefix component requires at least one prefix".into());
    }
    if profile.component == SubstitutiveComponent::Unsaturation && profile.unsaturation.is_none() {
        return Err("unsaturation component requires an unsaturation descriptor".into());
    }
    if profile.component == SubstitutiveComponent::PrincipalSuffix && profile.suffix.is_none() {
        return Err("principal suffix component requires a suffix".into());
    }
    if matches!(
        profile.component,
        SubstitutiveComponent::SuffixLocant
            | SubstitutiveComponent::SuffixMultiplicativeAffix
            | SubstitutiveComponent::SuffixReplacementPrefix
            | SubstitutiveComponent::SuffixCumulativeOperation
            | SubstitutiveComponent::SuffixFunctionalClassTerm
    ) && profile.suffix.is_none()
    {
        return Err("suffix component requires a suffix".into());
    }
    Ok(profile.component)
}

fn multiplier(count: usize) -> Result<&'static str, String> {
    match count {
        1 => Ok(""),
        2 => Ok("di"),
        3 => Ok("tri"),
        4 => Ok("tetra"),
        5 => Ok("penta"),
        6 => Ok("hexa"),
        _ => Err("multiplicity must be one through six".into()),
    }
}

fn parse_multiplier(value: &str) -> (&str, usize) {
    for (prefix, count) in [
        ("hexa", 6),
        ("penta", 5),
        ("tetra", 4),
        ("tri", 3),
        ("di", 2),
    ] {
        if let Some(stem) = value.strip_suffix(prefix) {
            return (stem, count);
        }
    }
    (value, 1)
}

fn parse_locants(value: &str) -> Result<Vec<usize>, String> {
    if value.is_empty() {
        return Ok(Vec::new());
    }
    value
        .split(',')
        .map(|part| {
            let locant = part.parse::<usize>().map_err(|_| "invalid locant")?;
            if locant == 0 {
                Err("locants are one-based".into())
            } else {
                Ok(locant)
            }
        })
        .collect()
}

impl SubstituentGroupName {
    pub fn validate(&self) -> Result<(), String> {
        if self.parent.trim().is_empty() || self.free_valences.is_empty() {
            return Err("P-32/P-35 substituent groups require a parent and free valence".into());
        }
        if self.free_valences.iter().any(|v| v.locant == 0)
            || self
                .free_valences
                .windows(2)
                .any(|p| p[0].locant >= p[1].locant)
            || self
                .free_valences
                .iter()
                .any(|v| v.order != self.free_valences[0].order)
        {
            return Err("free valences must have increasing unique locants and one order".into());
        }
        Ok(())
    }

    pub fn render(&self) -> Result<String, String> {
        self.validate()?;
        let hydro = if self.nondetachable_hydro.is_empty() {
            String::new()
        } else {
            format!(
                "{}-hydro-",
                self.nondetachable_hydro
                    .iter()
                    .map(usize::to_string)
                    .collect::<Vec<_>>()
                    .join(",")
            )
        };
        let locants = self
            .free_valences
            .iter()
            .map(|v| v.locant.to_string())
            .collect::<Vec<_>>()
            .join(",");
        let ending = match self.free_valences[0].order {
            FreeValenceOrder::Single => "yl",
            FreeValenceOrder::Double => "ylidene",
            FreeValenceOrder::Triple => "ylidyne",
        };
        Ok(format!(
            "{hydro}{}-{locants}-{}{ending}",
            self.parent,
            multiplier(self.free_valences.len())?
        ))
    }

    pub fn parse(name: &str) -> Result<Self, String> {
        let (nondetachable_hydro, body) = if let Some((locants, body)) = name.split_once("-hydro-")
        {
            (parse_locants(locants)?, body)
        } else {
            (Vec::new(), name)
        };
        let (stem, order) = [
            ("ylidene", FreeValenceOrder::Double),
            ("ylidyne", FreeValenceOrder::Triple),
            ("yl", FreeValenceOrder::Single),
        ]
        .into_iter()
        .find_map(|(ending, order)| body.strip_suffix(ending).map(|stem| (stem, order)))
        .ok_or("unrecognized substituent-group ending")?;
        let (stem, count) = parse_multiplier(stem);
        let stem = stem.strip_suffix('-').unwrap_or(stem);
        let (parent, locants) = stem
            .rsplit_once('-')
            .ok_or("substituent name lacks locants")?;
        let locants = parse_locants(locants)?;
        if locants.len() != count {
            return Err("free-valence multiplicity does not match locants".into());
        }
        let value = Self {
            parent: parent.into(),
            nondetachable_hydro,
            free_valences: locants
                .into_iter()
                .map(|locant| FreeValence { locant, order })
                .collect(),
        };
        value.validate()?;
        Ok(value)
    }
}

pub fn mark_free_valences(
    graph: &ChemicalGraphV1,
    atom_ids: &[String],
    order: FreeValenceOrder,
) -> Result<ChemicalGraphV1, String> {
    if atom_ids.is_empty() {
        return Err("at least one atom must carry a free valence".into());
    }
    let mut output = graph.clone();
    let hydrogens = match order {
        FreeValenceOrder::Single => 1,
        FreeValenceOrder::Double => 2,
        FreeValenceOrder::Triple => 3,
    };
    for id in atom_ids {
        let atom = output
            .atoms
            .iter_mut()
            .find(|a| a.id == *id)
            .ok_or_else(|| format!("unknown atom {id}"))?;
        atom.implicit_hydrogens = atom
            .implicit_hydrogens
            .checked_sub(hydrogens)
            .ok_or_else(|| format!("atom {id} lacks removable hydrogen"))?;
        atom.radical = if order == FreeValenceOrder::Single {
            RadicalState::Doublet
        } else {
            RadicalState::Triplet
        };
    }
    output.validate()?;
    Ok(output)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum CharacteristicGroup {
    CarboxylicAcid,
    SulfonicAcid,
    SulfinicAcid,
    PhosphonicAcid,
    Carbonitrile,
    Aldehyde,
    Ketone,
    Alcohol,
    Hydroperoxide,
    Amide,
    Imidamide,
    Amine,
    Imine,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CharacteristicGroupSpec {
    pub group: CharacteristicGroup,
    pub suffix: &'static str,
    pub prefix: &'static str,
    pub seniority: u8,
    pub central_atomic_number: u8,
}

pub const CHARACTERISTIC_GROUP_SPECS: &[CharacteristicGroupSpec] = &[
    CharacteristicGroupSpec {
        group: CharacteristicGroup::CarboxylicAcid,
        suffix: "carboxylic acid",
        prefix: "carboxy",
        seniority: 100,
        central_atomic_number: 6,
    },
    CharacteristicGroupSpec {
        group: CharacteristicGroup::SulfonicAcid,
        suffix: "sulfonic acid",
        prefix: "sulfo",
        seniority: 96,
        central_atomic_number: 16,
    },
    CharacteristicGroupSpec {
        group: CharacteristicGroup::PhosphonicAcid,
        suffix: "phosphonic acid",
        prefix: "phosphono",
        seniority: 94,
        central_atomic_number: 15,
    },
    CharacteristicGroupSpec {
        group: CharacteristicGroup::SulfinicAcid,
        suffix: "sulfinic acid",
        prefix: "sulfino",
        seniority: 92,
        central_atomic_number: 16,
    },
    CharacteristicGroupSpec {
        group: CharacteristicGroup::Amide,
        suffix: "carboxamide",
        prefix: "carbamoyl",
        seniority: 84,
        central_atomic_number: 6,
    },
    CharacteristicGroupSpec {
        group: CharacteristicGroup::Imidamide,
        suffix: "carboximidamide",
        prefix: "carboxamidine",
        seniority: 83,
        central_atomic_number: 6,
    },
    CharacteristicGroupSpec {
        group: CharacteristicGroup::Carbonitrile,
        suffix: "carbonitrile",
        prefix: "cyano",
        seniority: 80,
        central_atomic_number: 6,
    },
    CharacteristicGroupSpec {
        group: CharacteristicGroup::Aldehyde,
        suffix: "carbaldehyde",
        prefix: "formyl",
        seniority: 76,
        central_atomic_number: 6,
    },
    CharacteristicGroupSpec {
        group: CharacteristicGroup::Ketone,
        suffix: "one",
        prefix: "oxo",
        seniority: 70,
        central_atomic_number: 6,
    },
    CharacteristicGroupSpec {
        group: CharacteristicGroup::Alcohol,
        suffix: "ol",
        prefix: "hydroxy",
        seniority: 60,
        central_atomic_number: 8,
    },
    CharacteristicGroupSpec {
        group: CharacteristicGroup::Hydroperoxide,
        suffix: "peroxol",
        prefix: "hydroperoxy",
        seniority: 58,
        central_atomic_number: 8,
    },
    CharacteristicGroupSpec {
        group: CharacteristicGroup::Amine,
        suffix: "amine",
        prefix: "amino",
        seniority: 50,
        central_atomic_number: 7,
    },
    CharacteristicGroupSpec {
        group: CharacteristicGroup::Imine,
        suffix: "imine",
        prefix: "imino",
        seniority: 48,
        central_atomic_number: 7,
    },
];

pub fn characteristic_group_spec(group: CharacteristicGroup) -> &'static CharacteristicGroupSpec {
    CHARACTERISTIC_GROUP_SPECS
        .iter()
        .find(|s| s.group == group)
        .expect("closed characteristic-group table")
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ChalcogenReplacement {
    Thio,
    Seleno,
    Telluro,
}
impl ChalcogenReplacement {
    fn prefix(self) -> &'static str {
        match self {
            Self::Thio => "thio",
            Self::Seleno => "seleno",
            Self::Telluro => "telluro",
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FunctionalParentName {
    pub parent: String,
    pub group: CharacteristicGroup,
    pub locants: Vec<usize>,
    pub replacements: Vec<ChalcogenReplacement>,
}

impl FunctionalParentName {
    pub fn validate(&self) -> Result<(), String> {
        if self.parent.trim().is_empty()
            || self.locants.is_empty()
            || self.locants.contains(&0)
            || self.locants.windows(2).any(|p| p[0] >= p[1])
        {
            Err("functional names require a parent and increasing positive locants".into())
        } else {
            Ok(())
        }
    }
    pub fn render(&self) -> Result<String, String> {
        self.validate()?;
        Ok(format!(
            "{}-{}-{}{}{}",
            self.parent,
            self.locants
                .iter()
                .map(usize::to_string)
                .collect::<Vec<_>>()
                .join(","),
            self.replacements
                .iter()
                .map(|r| r.prefix())
                .collect::<String>(),
            multiplier(self.locants.len())?,
            characteristic_group_spec(self.group).suffix
        ))
    }
    pub fn parse(name: &str) -> Result<Self, String> {
        let mut specs = CHARACTERISTIC_GROUP_SPECS
            .iter()
            .filter(|s| name.ends_with(s.suffix))
            .collect::<Vec<_>>();
        specs.sort_by_key(|s| std::cmp::Reverse(s.suffix.len()));
        let spec = *specs.first().ok_or("unknown characteristic-group suffix")?;
        let mut stem = name.strip_suffix(spec.suffix).expect("matched suffix");
        let parsed = parse_multiplier(stem);
        stem = parsed.0;
        let count = parsed.1;
        let mut replacements = Vec::new();
        loop {
            let found = [
                ("telluro", ChalcogenReplacement::Telluro),
                ("seleno", ChalcogenReplacement::Seleno),
                ("thio", ChalcogenReplacement::Thio),
            ]
            .into_iter()
            .find_map(|(p, r)| stem.strip_suffix(p).map(|s| (s, r)));
            if let Some((next, r)) = found {
                stem = next;
                replacements.push(r);
            } else {
                break;
            }
        }
        replacements.reverse();
        stem = stem.strip_suffix('-').unwrap_or(stem);
        let (parent, locants) = stem
            .rsplit_once('-')
            .ok_or("functional name lacks locants")?;
        let locants = parse_locants(locants)?;
        if locants.len() != count {
            return Err("suffix multiplicity mismatch".into());
        }
        let value = Self {
            parent: parent.into(),
            group: spec.group,
            locants,
            replacements,
        };
        value.validate()?;
        Ok(value)
    }
}

pub fn select_principal_group(
    groups: &[CharacteristicGroup],
) -> Result<CharacteristicGroup, String> {
    groups
        .iter()
        .copied()
        .max_by_key(|g| characteristic_group_spec(*g).seniority)
        .ok_or_else(|| "principal-group candidates are empty".into())
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ParentCriterion {
    PrincipalGroups,
    Rings,
    SkeletalAtoms,
    Heteroatoms,
    SeniorHeteroatoms,
    NonstandardBonding,
    IndicatedHydrogenLocants,
    ReplacementLocants,
    SuffixLocants,
    AttachmentLocants,
    UnsaturationLocants,
    IsotopeLocants,
    StereogenicUnits,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ParentCandidate {
    pub name: String,
    pub principal_groups: usize,
    pub rings: usize,
    pub skeletal_atoms: usize,
    pub heteroatoms: Vec<u8>,
    pub nonstandard_bonding_atoms: usize,
    pub indicated_hydrogen_locants: Vec<usize>,
    pub replacement_locants: Vec<usize>,
    pub suffix_locants: Vec<usize>,
    pub attachment_locants: Vec<usize>,
    pub unsaturation_locants: Vec<usize>,
    pub isotope_locants: Vec<usize>,
    pub stereogenic_units: usize,
}

fn lower_set(left: &[usize], right: &[usize]) -> Ordering {
    let mut l = left.to_vec();
    let mut r = right.to_vec();
    l.sort_unstable();
    r.sort_unstable();
    l.cmp(&r)
}

pub fn compare_locant_sets(left: &[usize], right: &[usize]) -> Ordering {
    lower_set(left, right)
}

pub const P41_CLASS_SENIOR_ATOM_ORDER: &[u8] = &[
    7, 15, 33, 51, 83, 14, 32, 50, 82, 5, 13, 31, 49, 81, 8, 16, 34, 52, 6,
];

pub fn p41_class_senior_atom_rank(atomic_number: u8) -> Option<usize> {
    P41_CLASS_SENIOR_ATOM_ORDER
        .iter()
        .position(|candidate| *candidate == atomic_number)
}

pub fn compare_senior_atoms_by_p41_class_order(left: &[u8], right: &[u8]) -> Ordering {
    let mut left_key = left
        .iter()
        .map(|z| p41_class_senior_atom_rank(*z).unwrap_or(usize::MAX))
        .collect::<Vec<_>>();
    let mut right_key = right
        .iter()
        .map(|z| p41_class_senior_atom_rank(*z).unwrap_or(usize::MAX))
        .collect::<Vec<_>>();
    left_key.sort_unstable();
    right_key.sort_unstable();
    left_key.cmp(&right_key)
}

pub fn compare_characteristic_groups_by_p41_seniority(
    left: CharacteristicGroup,
    right: CharacteristicGroup,
) -> Ordering {
    characteristic_group_spec(right)
        .seniority
        .cmp(&characteristic_group_spec(left).seniority)
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SubstituentLocant {
    pub name: String,
    pub locant: usize,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ParentSelectionTieBreakProfile {
    pub name: String,
    pub skeletal_atoms: usize,
    pub multiple_bonds: usize,
    pub double_bonds: usize,
    pub free_valences: Vec<FreeValence>,
    pub multiple_bond_locants: Vec<usize>,
    pub double_bond_locants: Vec<usize>,
    pub substituents: Vec<SubstituentLocant>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ParentSelectionTieBreakCriterion {
    GreaterSkeletalAtoms,
    GreaterMultipleBondsThenDoubleBonds,
    GreaterDoubleBonds,
    LowestFreeValenceLocantsYlYlideneYlidyne,
    LowestMultipleBondLocantsThenDoubleBondLocants,
    GreatestSubstituentCount,
    LowestSubstituentLocants,
    LowestLocantsForAlphabeticallyEarlierSubstituents,
    EarlierAlphanumericalName,
}

fn locants_by_free_valence_order(
    free_valences: &[FreeValence],
    order: FreeValenceOrder,
) -> Vec<usize> {
    let mut locants = free_valences
        .iter()
        .filter(|v| v.order == order)
        .map(|v| v.locant)
        .collect::<Vec<_>>();
    locants.sort_unstable();
    locants
}

fn substituent_locants(substituents: &[SubstituentLocant]) -> Vec<usize> {
    let mut locants = substituents.iter().map(|s| s.locant).collect::<Vec<_>>();
    locants.sort_unstable();
    locants
}

fn alphabetized_substituent_locants(substituents: &[SubstituentLocant]) -> Vec<usize> {
    let mut keyed = substituents
        .iter()
        .map(|s| (alphabetic_key(&s.name), s.locant))
        .collect::<Vec<_>>();
    keyed.sort();
    keyed.into_iter().map(|(_, locant)| locant).collect()
}

fn numerical_tokens_in_order(value: &str) -> Vec<usize> {
    let mut out = Vec::new();
    let mut current = String::new();
    for ch in value.chars() {
        if ch.is_ascii_digit() {
            current.push(ch);
        } else if !current.is_empty() {
            if let Ok(n) = current.parse() {
                out.push(n);
            }
            current.clear();
        }
    }
    if !current.is_empty() {
        if let Ok(n) = current.parse() {
            out.push(n);
        }
    }
    out
}

pub fn compare_iupac_alphanumerical_names(left: &str, right: &str) -> Ordering {
    alphabetic_key(left)
        .cmp(&alphabetic_key(right))
        .then_with(|| numerical_tokens_in_order(left).cmp(&numerical_tokens_in_order(right)))
        .then_with(|| left.cmp(right))
}

pub fn compare_parent_selection_tie_breaks(
    left: &ParentSelectionTieBreakProfile,
    right: &ParentSelectionTieBreakProfile,
    criterion: ParentSelectionTieBreakCriterion,
) -> Ordering {
    match criterion {
        ParentSelectionTieBreakCriterion::GreaterSkeletalAtoms => {
            right.skeletal_atoms.cmp(&left.skeletal_atoms)
        }
        ParentSelectionTieBreakCriterion::GreaterMultipleBondsThenDoubleBonds => right
            .multiple_bonds
            .cmp(&left.multiple_bonds)
            .then_with(|| right.double_bonds.cmp(&left.double_bonds)),
        ParentSelectionTieBreakCriterion::GreaterDoubleBonds => {
            right.double_bonds.cmp(&left.double_bonds)
        }
        ParentSelectionTieBreakCriterion::LowestFreeValenceLocantsYlYlideneYlidyne => [
            FreeValenceOrder::Single,
            FreeValenceOrder::Double,
            FreeValenceOrder::Triple,
        ]
        .into_iter()
        .map(|order| {
            lower_set(
                &locants_by_free_valence_order(&left.free_valences, order),
                &locants_by_free_valence_order(&right.free_valences, order),
            )
        })
        .find(|ordering| *ordering != Ordering::Equal)
        .unwrap_or(Ordering::Equal),
        ParentSelectionTieBreakCriterion::LowestMultipleBondLocantsThenDoubleBondLocants => {
            lower_set(&left.multiple_bond_locants, &right.multiple_bond_locants)
                .then_with(|| lower_set(&left.double_bond_locants, &right.double_bond_locants))
        }
        ParentSelectionTieBreakCriterion::GreatestSubstituentCount => {
            right.substituents.len().cmp(&left.substituents.len())
        }
        ParentSelectionTieBreakCriterion::LowestSubstituentLocants => lower_set(
            &substituent_locants(&left.substituents),
            &substituent_locants(&right.substituents),
        ),
        ParentSelectionTieBreakCriterion::LowestLocantsForAlphabeticallyEarlierSubstituents => {
            alphabetized_substituent_locants(&left.substituents)
                .cmp(&alphabetized_substituent_locants(&right.substituents))
        }
        ParentSelectionTieBreakCriterion::EarlierAlphanumericalName => {
            compare_iupac_alphanumerical_names(&left.name, &right.name)
        }
    }
}

pub fn select_parent_by_tie_breaks<'a>(
    candidates: &'a [ParentSelectionTieBreakProfile],
    criteria: &[ParentSelectionTieBreakCriterion],
) -> Result<&'a ParentSelectionTieBreakProfile, String> {
    if candidates.is_empty() || criteria.is_empty() {
        return Err("parent tie-break selection needs candidates and criteria".into());
    }
    let mut survivors = candidates.iter().collect::<Vec<_>>();
    for criterion in criteria {
        let best = survivors
            .iter()
            .copied()
            .min_by(|a, b| compare_parent_selection_tie_breaks(a, b, *criterion))
            .expect("nonempty");
        survivors.retain(|x| {
            compare_parent_selection_tie_breaks(x, best, *criterion) == Ordering::Equal
        });
        if survivors.len() == 1 {
            return Ok(survivors[0]);
        }
    }
    survivors.sort_by(|a, b| compare_iupac_alphanumerical_names(&a.name, &b.name));
    Ok(survivors[0])
}

pub fn classify_locant_assignment(
    locants: &[usize],
    component: SubstitutiveComponent,
    omissible_when_unambiguous: bool,
) -> Result<LocantAssignmentClass, String> {
    if locants.contains(&0) {
        return Err("locants are one-based".into());
    }
    if omissible_when_unambiguous && locants.is_empty() {
        return Ok(LocantAssignmentClass::OmissibleWhenUnambiguous);
    }
    if locants.is_empty() {
        return Err("explicit locants are required in this context".into());
    }
    Ok(match component {
        SubstitutiveComponent::PrefixLocantSet
        | SubstitutiveComponent::DetachablePrefix
        | SubstitutiveComponent::NondetachablePrefix => LocantAssignmentClass::PrefixLocant,
        SubstitutiveComponent::SuffixLocant
        | SubstitutiveComponent::PrincipalSuffix
        | SubstitutiveComponent::SuffixMultiplicativeAffix
        | SubstitutiveComponent::SuffixReplacementPrefix
        | SubstitutiveComponent::SuffixCumulativeOperation
        | SubstitutiveComponent::SuffixFunctionalClassTerm => LocantAssignmentClass::SuffixLocant,
        SubstitutiveComponent::Unsaturation => LocantAssignmentClass::UnsaturationLocant,
        SubstitutiveComponent::MultiplicativeAffix
        | SubstitutiveComponent::PrefixMultiplicativeAffix => {
            LocantAssignmentClass::MultiplicativeLocant
        }
        SubstitutiveComponent::PrefixStereochemicalUnit => {
            LocantAssignmentClass::StereochemicalLocant
        }
        SubstitutiveComponent::LowestLocantSeries | SubstitutiveComponent::LocantSet => {
            LocantAssignmentClass::LowestLocantSet
        }
        _ => LocantAssignmentClass::ExplicitRequired,
    })
}

pub fn compare_parent_candidates(
    left: &ParentCandidate,
    right: &ParentCandidate,
    c: ParentCriterion,
) -> Ordering {
    match c {
        ParentCriterion::PrincipalGroups => right.principal_groups.cmp(&left.principal_groups),
        ParentCriterion::Rings => right.rings.cmp(&left.rings),
        ParentCriterion::SkeletalAtoms => right.skeletal_atoms.cmp(&left.skeletal_atoms),
        ParentCriterion::Heteroatoms => right.heteroatoms.len().cmp(&left.heteroatoms.len()),
        ParentCriterion::SeniorHeteroatoms => {
            compare_senior_atoms_by_p41_class_order(&left.heteroatoms, &right.heteroatoms)
        }
        ParentCriterion::NonstandardBonding => right
            .nonstandard_bonding_atoms
            .cmp(&left.nonstandard_bonding_atoms),
        ParentCriterion::IndicatedHydrogenLocants => lower_set(
            &left.indicated_hydrogen_locants,
            &right.indicated_hydrogen_locants,
        ),
        ParentCriterion::ReplacementLocants => {
            lower_set(&left.replacement_locants, &right.replacement_locants)
        }
        ParentCriterion::SuffixLocants => lower_set(&left.suffix_locants, &right.suffix_locants),
        ParentCriterion::AttachmentLocants => {
            lower_set(&left.attachment_locants, &right.attachment_locants)
        }
        ParentCriterion::UnsaturationLocants => {
            lower_set(&left.unsaturation_locants, &right.unsaturation_locants)
        }
        ParentCriterion::IsotopeLocants => lower_set(&left.isotope_locants, &right.isotope_locants),
        ParentCriterion::StereogenicUnits => right.stereogenic_units.cmp(&left.stereogenic_units),
    }
}

pub fn select_senior_parent<'a>(
    candidates: &'a [ParentCandidate],
    criteria: &[ParentCriterion],
) -> Result<&'a ParentCandidate, String> {
    if candidates.is_empty() || criteria.is_empty() {
        return Err("parent selection needs candidates and criteria".into());
    }
    let mut survivors = candidates.iter().collect::<Vec<_>>();
    for criterion in criteria {
        let best = survivors
            .iter()
            .copied()
            .min_by(|a, b| compare_parent_candidates(a, b, *criterion))
            .expect("nonempty");
        survivors.retain(|x| compare_parent_candidates(x, best, *criterion) == Ordering::Equal);
        if survivors.len() == 1 {
            return Ok(survivors[0]);
        }
    }
    survivors.sort_by(|a, b| a.name.cmp(&b.name));
    Ok(survivors[0])
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum NomenclatureMethod {
    SkeletalReplacement,
    Multiplicative,
    Substitutive,
    FunctionalClass,
    Conjunctive,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PreferredNameCandidate {
    pub name: String,
    pub method: NomenclatureMethod,
    pub parent: ParentCandidate,
    pub isotopic_locants: Vec<usize>,
    pub stereodescriptors: Vec<String>,
}

pub fn select_preferred_name(
    candidates: &[PreferredNameCandidate],
) -> Result<&PreferredNameCandidate, String> {
    candidates
        .iter()
        .min_by(|a, b| {
            a.method
                .cmp(&b.method)
                .then_with(|| lower_set(&a.isotopic_locants, &b.isotopic_locants))
                .then_with(|| a.stereodescriptors.cmp(&b.stereodescriptors))
                .then_with(|| a.name.cmp(&b.name))
        })
        .ok_or_else(|| "preferred-name candidates are empty".into())
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NameConstructionPlan {
    pub stereodescriptors: Vec<String>,
    pub prefixes: Vec<String>,
    pub parent: String,
    pub unsaturation: Option<String>,
    pub suffix: Option<String>,
}

fn alphabetic_key(value: &str) -> String {
    value
        .chars()
        .filter(|c| c.is_ascii_alphabetic())
        .collect::<String>()
        .to_ascii_lowercase()
}

impl NameConstructionPlan {
    pub fn render(&self) -> Result<String, String> {
        if self.parent.trim().is_empty() {
            return Err("construction plan lacks a parent".into());
        }
        let mut out = String::new();
        if !self.stereodescriptors.is_empty() {
            out.push('(');
            out.push_str(&self.stereodescriptors.join(","));
            out.push_str(")-");
        }
        let mut prefixes = self.prefixes.clone();
        prefixes.sort_by_key(|p| alphabetic_key(p));
        if !prefixes.is_empty() {
            out.push_str(&prefixes.join("-"));
            out.push('-');
        }
        out.push_str(&self.parent);
        if let Some(x) = &self.unsaturation {
            out.push('-');
            out.push_str(x);
        }
        if let Some(x) = &self.suffix {
            out.push('-');
            out.push_str(x);
        }
        Ok(out)
    }
    pub fn parse(
        rendered: &str,
        prefix_count: usize,
        has_unsaturation: bool,
        has_suffix: bool,
    ) -> Result<Self, String> {
        let (stereo, body) = if rendered.starts_with('(') {
            let end = rendered.find(")-").ok_or("unclosed stereodescriptor")?;
            (
                rendered[1..end].split(',').map(str::to_owned).collect(),
                &rendered[end + 2..],
            )
        } else {
            (Vec::new(), rendered)
        };
        let parts = body.split('-').collect::<Vec<_>>();
        let needed = prefix_count + 1 + usize::from(has_unsaturation) + usize::from(has_suffix);
        if parts.len() != needed {
            return Err("construction component count mismatch".into());
        }
        let mut i = prefix_count + 1;
        let value = Self {
            stereodescriptors: stereo,
            prefixes: parts[..prefix_count].iter().map(|x| (*x).into()).collect(),
            parent: parts[prefix_count].into(),
            unsaturation: if has_unsaturation {
                let x = Some(parts[i].into());
                i += 1;
                x
            } else {
                None
            },
            suffix: if has_suffix {
                Some(parts[i].into())
            } else {
                None
            },
        };
        value.render()?;
        Ok(value)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NitrogenFunction {
    PrimaryAmine,
    SecondaryAmine,
    TertiaryAmine,
    Imine,
    AmineOxide,
    Iminium,
    AmideAnion,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AmineImineName {
    pub parent: String,
    pub nitrogen_substituents: Vec<String>,
    pub locant: usize,
    pub function: NitrogenFunction,
}

impl AmineImineName {
    pub fn render(&self) -> Result<String, String> {
        if self.parent.trim().is_empty() || self.locant == 0 {
            return Err("amine/imine requires a parent and locant".into());
        }
        let expected = match self.function {
            NitrogenFunction::PrimaryAmine => Some(0),
            NitrogenFunction::SecondaryAmine => Some(1),
            NitrogenFunction::TertiaryAmine => Some(2),
            _ => None,
        };
        if expected.is_some_and(|n| n != self.nitrogen_substituents.len()) {
            return Err("N-substitution count disagrees with amine class".into());
        }
        let prefix = if self.nitrogen_substituents.is_empty() {
            String::new()
        } else {
            format!(
                "{}-",
                self.nitrogen_substituents
                    .iter()
                    .map(|x| format!("N-{x}"))
                    .collect::<Vec<_>>()
                    .join("-")
            )
        };
        let ending = match self.function {
            NitrogenFunction::PrimaryAmine
            | NitrogenFunction::SecondaryAmine
            | NitrogenFunction::TertiaryAmine => "amine",
            NitrogenFunction::Imine => "imine",
            NitrogenFunction::AmineOxide => "amine oxide",
            NitrogenFunction::Iminium => "iminium",
            NitrogenFunction::AmideAnion => "azanide",
        };
        Ok(format!("{prefix}{}-{}-{ending}", self.parent, self.locant))
    }
    pub fn parse(name: &str) -> Result<Self, String> {
        let (stem, mut function) = [
            ("amine oxide", NitrogenFunction::AmineOxide),
            ("azanide", NitrogenFunction::AmideAnion),
            ("iminium", NitrogenFunction::Iminium),
            ("imine", NitrogenFunction::Imine),
            ("amine", NitrogenFunction::PrimaryAmine),
        ]
        .into_iter()
        .find_map(|(e, f)| name.strip_suffix(e).map(|s| (s, f)))
        .ok_or("unknown nitrogen-function ending")?;
        let stem = stem.strip_suffix('-').unwrap_or(stem);
        let (head, locant) = stem.rsplit_once('-').ok_or("nitrogen locant absent")?;
        let mut parts = head.split('-').collect::<Vec<_>>();
        let mut subs = Vec::new();
        while parts.len() >= 2 && parts[0] == "N" {
            parts.remove(0);
            subs.push(parts.remove(0).into());
        }
        if function == NitrogenFunction::PrimaryAmine {
            function = match subs.len() {
                0 => NitrogenFunction::PrimaryAmine,
                1 => NitrogenFunction::SecondaryAmine,
                2 => NitrogenFunction::TertiaryAmine,
                _ => return Err("too many N-substituents".into()),
            };
        }
        let value = Self {
            parent: parts.join("-"),
            nitrogen_substituents: subs,
            locant: locant.parse().map_err(|_| "invalid nitrogen locant")?,
            function,
        };
        value.render()?;
        Ok(value)
    }
}

pub fn oxidize_nitrogen(
    graph: &ChemicalGraphV1,
    nitrogen_id: &str,
) -> Result<ChemicalGraphV1, String> {
    let mut output = graph.clone();
    let nitrogen = output
        .atoms
        .iter_mut()
        .find(|a| a.id == nitrogen_id)
        .ok_or("nitrogen atom absent")?;
    if nitrogen.atomic_number != 7 {
        return Err("oxidation target is not nitrogen".into());
    }
    nitrogen.formal_charge += 1;
    let oxygen_id = next_atom_id(&output);
    output.atoms.push(AtomV1 {
        id: oxygen_id.clone(),
        atomic_number: 8,
        isotope: None,
        formal_charge: -1,
        radical: RadicalState::None,
        implicit_hydrogens: 0,
    });
    output.bonds.push(BondV1 {
        id: next_bond_id(&output),
        atoms: [nitrogen_id.into(), oxygen_id.clone()],
        kind: BondKind::Single,
        dative_direction: None,
    });
    output
        .components
        .first_mut()
        .ok_or("graph component absent")?
        .atoms
        .push(oxygen_id);
    output.validate()?;
    Ok(output)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Chalcogen {
    Oxygen,
    Sulfur,
    Selenium,
    Tellurium,
}
impl Chalcogen {
    pub fn atomic_number(self) -> u8 {
        match self {
            Self::Oxygen => 8,
            Self::Sulfur => 16,
            Self::Selenium => 34,
            Self::Tellurium => 52,
        }
    }
    fn form(self) -> &'static str {
        match self {
            Self::Oxygen => "oxy",
            Self::Sulfur => "sulfanyl",
            Self::Selenium => "selanyl",
            Self::Tellurium => "tellanyl",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ChalcogenFunction {
    Hydroxy,
    Ether,
    Peroxide,
    Hydroperoxide,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ChalcogenFunctionName {
    pub left_parent: String,
    pub right_parent: Option<String>,
    pub chalcogens: Vec<Chalcogen>,
    pub function: ChalcogenFunction,
}

impl ChalcogenFunctionName {
    pub fn render(&self) -> Result<String, String> {
        if self.left_parent.trim().is_empty() || self.chalcogens.is_empty() {
            return Err("chalcogen name lacks parent or chain".into());
        }
        match self.function {
            ChalcogenFunction::Hydroxy if self.chalcogens.len() == 1 => Ok(format!(
                "{}{}",
                self.left_parent,
                match self.chalcogens[0] {
                    Chalcogen::Oxygen => "ol",
                    Chalcogen::Sulfur => "thiol",
                    Chalcogen::Selenium => "selenol",
                    Chalcogen::Tellurium => "tellurol",
                }
            )),
            ChalcogenFunction::Ether if self.chalcogens.len() == 1 => Ok(format!(
                "{} {}{}",
                self.left_parent,
                self.chalcogens[0].form(),
                self.right_parent
                    .as_ref()
                    .ok_or("ether lacks second parent")?
            )),
            ChalcogenFunction::Peroxide if self.chalcogens.len() == 2 => Ok(format!(
                "{} {}{}{}",
                self.left_parent,
                self.chalcogens[0].form(),
                self.chalcogens[1].form(),
                self.right_parent
                    .as_ref()
                    .ok_or("peroxide lacks second parent")?
            )),
            ChalcogenFunction::Hydroperoxide if self.chalcogens.len() == 2 => Ok(format!(
                "{} {}{}peroxide",
                self.left_parent,
                self.chalcogens[0].form(),
                self.chalcogens[1].form()
            )),
            _ => Err("chalcogen chain length disagrees with function".into()),
        }
    }
    pub fn parse(rendered: &str, expected: ChalcogenFunction) -> Result<Self, String> {
        let all = [
            Chalcogen::Oxygen,
            Chalcogen::Sulfur,
            Chalcogen::Selenium,
            Chalcogen::Tellurium,
        ];
        if expected == ChalcogenFunction::Hydroxy {
            for c in [
                Chalcogen::Tellurium,
                Chalcogen::Selenium,
                Chalcogen::Sulfur,
                Chalcogen::Oxygen,
            ] {
                let e = match c {
                    Chalcogen::Oxygen => "ol",
                    Chalcogen::Sulfur => "thiol",
                    Chalcogen::Selenium => "selenol",
                    Chalcogen::Tellurium => "tellurol",
                };
                if let Some(p) = rendered.strip_suffix(e) {
                    return Ok(Self {
                        left_parent: p.into(),
                        right_parent: None,
                        chalcogens: vec![c],
                        function: expected,
                    });
                }
            }
        }
        for first in all {
            for second in all {
                let marker = if expected == ChalcogenFunction::Ether {
                    format!(" {}", first.form())
                } else {
                    format!(" {}{}", first.form(), second.form())
                };
                if let Some((parent, tail)) = rendered.split_once(&marker) {
                    let (chain, right) = if expected == ChalcogenFunction::Ether {
                        (vec![first], Some(tail.into()))
                    } else if expected == ChalcogenFunction::Peroxide {
                        (vec![first, second], Some(tail.into()))
                    } else if tail == "peroxide" {
                        (vec![first, second], None)
                    } else {
                        continue;
                    };
                    return Ok(Self {
                        left_parent: parent.into(),
                        right_parent: right,
                        chalcogens: chain,
                        function: expected,
                    });
                }
            }
        }
        Err("unrecognized chalcogen function".into())
    }
}

pub fn attach_chalcogen_chain(
    graph: &ChemicalGraphV1,
    atom_id: &str,
    chalcogens: &[Chalcogen],
    terminal_hydrogen: bool,
) -> Result<ChemicalGraphV1, String> {
    if chalcogens.is_empty() || !graph.atoms.iter().any(|a| a.id == atom_id) {
        return Err("attachment needs an existing atom and chain".into());
    }
    let mut output = graph.clone();
    let mut previous = atom_id.to_owned();
    for (index, c) in chalcogens.iter().enumerate() {
        let id = next_atom_id(&output);
        output.atoms.push(AtomV1 {
            id: id.clone(),
            atomic_number: c.atomic_number(),
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: u8::from(terminal_hydrogen && index + 1 == chalcogens.len()),
        });
        output.bonds.push(BondV1 {
            id: next_bond_id(&output),
            atoms: [previous, id.clone()],
            kind: BondKind::Single,
            dative_direction: None,
        });
        output
            .components
            .first_mut()
            .ok_or("graph component absent")?
            .atoms
            .push(id.clone());
        previous = id;
    }
    output.validate()?;
    Ok(output)
}

fn next_atom_id(graph: &ChemicalGraphV1) -> String {
    let mut i = graph.atoms.len() + 1;
    loop {
        let id = format!("a{i}");
        if graph.atoms.iter().all(|a| a.id != id) {
            return id;
        }
        i += 1
    }
}
fn next_bond_id(graph: &ChemicalGraphV1) -> String {
    let mut i = graph.bonds.len() + 1;
    loop {
        let id = format!("b{i}");
        if graph.bonds.iter().all(|b| b.id != id) {
            return id;
        }
        i += 1
    }
}
