//! Typed preferred-name semantics for Blue Book P-32.1.2 through P-63.4.2.
//!
//! Free valences, characteristic groups, parent-selection criteria, amine states, and
//! chalcogen functions remain structured until final rendering. Graph operations use stable
//! [`ChemicalGraphV1`] atom identities and therefore do not depend on SMILES character order.

use std::cmp::Ordering;
use std::collections::{HashMap, HashSet, VecDeque};

use crate::english::fundamentals::{Locant, basic_numerical_term, complex_numerical_term};
use crate::english::general::{
    SubstitutivePrefix, compare_typed_locant_sets, construct_substitutive_name,
};
use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1, RadicalState,
    StereoElementV1, StereoReferenceV1,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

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
pub enum P330SuffixScope {
    CharacteristicGroup,
    RadicalOrIonNotCharacteristicGroup,
}

pub fn p33_0_suffix_scope(kind: &str) -> Result<P330SuffixScope, String> {
    // P-33.0: the section primarily covers characteristic groups expressed as suffixes, but also
    // includes radical and ionic suffixes even though radicals and ions are not characteristic
    // groups.
    match kind {
        "characteristic-group" => Ok(P330SuffixScope::CharacteristicGroup),
        "radical-or-ion" => Ok(P330SuffixScope::RadicalOrIonNotCharacteristicGroup),
        _ => Err("P-33.0 suffix scope is not registered".into()),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P331SuffixClass {
    Functional,
    Cumulative,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P331CumulativeAttachmentSite {
    ParentHydride,
    FunctionalSuffixWhenPresent,
    RadicalOrIonSuffix,
}

pub fn p33_1_suffix_class(name: &str) -> Result<P331SuffixClass, String> {
    // P-33.1: functional suffixes express characteristic groups and are exclusive as the final
    // principal-group suffix; cumulative suffixes denote radical/ion centers and may combine.
    match name {
        "functional" => Ok(P331SuffixClass::Functional),
        "cumulative" => Ok(P331SuffixClass::Cumulative),
        _ => Err("P-33.1 suffix class is not registered".into()),
    }
}

pub fn p33_1_cumulative_attachment_sites() -> [P331CumulativeAttachmentSite; 3] {
    // P-33.1: cumulative suffixes attach to parent hydrides when no functional suffix is present;
    // when a functional suffix is present, cumulative suffixes attach to that suffix, and they may
    // also attach to other radical/ion suffixes.
    [
        P331CumulativeAttachmentSite::ParentHydride,
        P331CumulativeAttachmentSite::FunctionalSuffixWhenPresent,
        P331CumulativeAttachmentSite::RadicalOrIonSuffix,
    ]
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P3321BasicSuffixStatus {
    Preferred,
    Preselected,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P3321BasicFunctionalSuffix {
    pub formula: &'static str,
    pub suffix: &'static str,
    pub status: P3321BasicSuffixStatus,
    pub seniority_rank: u8,
}

pub const P3321_BASIC_FUNCTIONAL_SUFFIXES: &[P3321BasicFunctionalSuffix] = &[
    P3321BasicFunctionalSuffix {
        formula: "-CO-OH",
        suffix: "carboxylic acid",
        status: P3321BasicSuffixStatus::Preferred,
        seniority_rank: 1,
    },
    P3321BasicFunctionalSuffix {
        formula: "-(C)O-OH",
        suffix: "oic acid",
        status: P3321BasicSuffixStatus::Preferred,
        seniority_rank: 2,
    },
    P3321BasicFunctionalSuffix {
        formula: "-SO2-OH",
        suffix: "sulfonic acid",
        status: P3321BasicSuffixStatus::Preselected,
        seniority_rank: 3,
    },
    P3321BasicFunctionalSuffix {
        formula: "-SO-OH",
        suffix: "sulfinic acid",
        status: P3321BasicSuffixStatus::Preselected,
        seniority_rank: 4,
    },
    P3321BasicFunctionalSuffix {
        formula: "-CO-NH2",
        suffix: "carboxamide",
        status: P3321BasicSuffixStatus::Preferred,
        seniority_rank: 5,
    },
    P3321BasicFunctionalSuffix {
        formula: "-(C)O-NH2",
        suffix: "amide",
        status: P3321BasicSuffixStatus::Preferred,
        seniority_rank: 6,
    },
    P3321BasicFunctionalSuffix {
        formula: "-CO-NHNH2",
        suffix: "carbohydrazide",
        status: P3321BasicSuffixStatus::Preferred,
        seniority_rank: 7,
    },
    P3321BasicFunctionalSuffix {
        formula: "-(C)O-NHNH2",
        suffix: "hydrazide",
        status: P3321BasicSuffixStatus::Preferred,
        seniority_rank: 8,
    },
    P3321BasicFunctionalSuffix {
        formula: "-CN",
        suffix: "carbonitrile",
        status: P3321BasicSuffixStatus::Preferred,
        seniority_rank: 9,
    },
    P3321BasicFunctionalSuffix {
        formula: "-(C)N",
        suffix: "nitrile",
        status: P3321BasicSuffixStatus::Preferred,
        seniority_rank: 10,
    },
    P3321BasicFunctionalSuffix {
        formula: "-CHO",
        suffix: "carbaldehyde",
        status: P3321BasicSuffixStatus::Preferred,
        seniority_rank: 11,
    },
    P3321BasicFunctionalSuffix {
        formula: "-(C)HO",
        suffix: "al",
        status: P3321BasicSuffixStatus::Preferred,
        seniority_rank: 12,
    },
    P3321BasicFunctionalSuffix {
        formula: "=O",
        suffix: "one",
        status: P3321BasicSuffixStatus::Preselected,
        seniority_rank: 13,
    },
    P3321BasicFunctionalSuffix {
        formula: "-OH",
        suffix: "ol",
        status: P3321BasicSuffixStatus::Preselected,
        seniority_rank: 14,
    },
    P3321BasicFunctionalSuffix {
        formula: "-OOH",
        suffix: "peroxol",
        status: P3321BasicSuffixStatus::Preselected,
        seniority_rank: 15,
    },
    P3321BasicFunctionalSuffix {
        formula: "-NH2",
        suffix: "amine",
        status: P3321BasicSuffixStatus::Preselected,
        seniority_rank: 16,
    },
    P3321BasicFunctionalSuffix {
        formula: "=NH",
        suffix: "imine",
        status: P3321BasicSuffixStatus::Preselected,
        seniority_rank: 17,
    },
];

pub fn p33_2_1_basic_functional_suffix(
    suffix: &str,
) -> Result<&'static P3321BasicFunctionalSuffix, String> {
    // P-33.2.1/Table 3.3: basic suffix records preserve the seniority rank and whether the suffix
    // is preferred or preselected; do not infer the table from the broader characteristic enum.
    P3321_BASIC_FUNCTIONAL_SUFFIXES
        .iter()
        .find(|entry| entry.suffix == suffix)
        .ok_or_else(|| "P-33.2.1 basic functional suffix is not registered".into())
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P3322DerivedSuffixFormation {
    CarbonContainingBasicSuffixFunctionalReplacementByInfix,
    ImpliedCarbonBasicSuffixFunctionalReplacementByPrefix,
    NoncarbonBasicSuffixChalcogenReplacementByPrefix,
    SulfStemChangedToSelenOrTellur,
    SulfonicTypeFunctionalReplacementByInfix,
    AcidEndingChangedToAmideOrHydrazide,
    HydroxyDerivativePreferredAsNHydroxy,
}

pub fn p33_2_2_derived_suffix_formations() -> [P3322DerivedSuffixFormation; 7] {
    // P-33.2.2: derived preferred/preselected suffixes are not generated by one universal
    // spelling rule; the source lists seven formation patterns, including usage-specific final-o
    // elision behavior.
    [
        P3322DerivedSuffixFormation::CarbonContainingBasicSuffixFunctionalReplacementByInfix,
        P3322DerivedSuffixFormation::ImpliedCarbonBasicSuffixFunctionalReplacementByPrefix,
        P3322DerivedSuffixFormation::NoncarbonBasicSuffixChalcogenReplacementByPrefix,
        P3322DerivedSuffixFormation::SulfStemChangedToSelenOrTellur,
        P3322DerivedSuffixFormation::SulfonicTypeFunctionalReplacementByInfix,
        P3322DerivedSuffixFormation::AcidEndingChangedToAmideOrHydrazide,
        P3322DerivedSuffixFormation::HydroxyDerivativePreferredAsNHydroxy,
    ]
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P3322DerivedFunctionalSuffix {
    pub source_formula: &'static str,
    pub suffix: &'static str,
    pub status: P3321BasicSuffixStatus,
}

pub const P3322_DERIVED_FUNCTIONAL_SUFFIXES: &[P3322DerivedFunctionalSuffix] = &[
    // P-33.2.2(1): carbon-explicit basic suffixes use replacement infixes.
    P3322DerivedFunctionalSuffix {
        source_formula: "-C(O)-OOH",
        suffix: "carboperoxoic acid",
        status: P3321BasicSuffixStatus::Preferred,
    },
    P3322DerivedFunctionalSuffix {
        source_formula: "-C(O)-SH",
        suffix: "carbothioic S-acid",
        status: P3321BasicSuffixStatus::Preferred,
    },
    P3322DerivedFunctionalSuffix {
        source_formula: "-C(Se)-OH",
        suffix: "carboselenoic O-acid",
        status: P3321BasicSuffixStatus::Preferred,
    },
    P3322DerivedFunctionalSuffix {
        source_formula: "-C(=NH)-OH",
        suffix: "carboximidic acid",
        status: P3321BasicSuffixStatus::Preferred,
    },
    P3322DerivedFunctionalSuffix {
        source_formula: "-C(=NNH2)-OH",
        suffix: "carbohydrazonic acid",
        status: P3321BasicSuffixStatus::Preferred,
    },
    P3322DerivedFunctionalSuffix {
        source_formula: "-C(=NH)-SH",
        suffix: "carboximidothioic acid",
        status: P3321BasicSuffixStatus::Preferred,
    },
    P3322DerivedFunctionalSuffix {
        source_formula: "-C(Te)-NH2",
        suffix: "carbotelluroamide",
        status: P3321BasicSuffixStatus::Preferred,
    },
    P3322DerivedFunctionalSuffix {
        source_formula: "-C(S)-NHNH2",
        suffix: "carbothiohydrazide",
        status: P3321BasicSuffixStatus::Preferred,
    },
    P3322DerivedFunctionalSuffix {
        source_formula: "-CHS",
        suffix: "carbothialdehyde",
        status: P3321BasicSuffixStatus::Preferred,
    },
    // P-33.2.2(2): implied-carbon suffixes use replacement prefixes.
    P3322DerivedFunctionalSuffix {
        source_formula: "-(C)O-OOH",
        suffix: "peroxoic acid",
        status: P3321BasicSuffixStatus::Preferred,
    },
    P3322DerivedFunctionalSuffix {
        source_formula: "-(C)O-SH",
        suffix: "thioic S-acid",
        status: P3321BasicSuffixStatus::Preferred,
    },
    P3322DerivedFunctionalSuffix {
        source_formula: "-(C)Te-OH",
        suffix: "telluroic O-acid",
        status: P3321BasicSuffixStatus::Preferred,
    },
    P3322DerivedFunctionalSuffix {
        source_formula: "-(C)(=NH)-OH",
        suffix: "imidic acid",
        status: P3321BasicSuffixStatus::Preferred,
    },
    P3322DerivedFunctionalSuffix {
        source_formula: "-(C)(=NNH2)-OH",
        suffix: "hydrazonic acid",
        status: P3321BasicSuffixStatus::Preferred,
    },
    P3322DerivedFunctionalSuffix {
        source_formula: "-(C)(=NH)-SeH",
        suffix: "imidoselenoic acid",
        status: P3321BasicSuffixStatus::Preferred,
    },
    P3322DerivedFunctionalSuffix {
        source_formula: "-(C)S-NH2",
        suffix: "thioamide",
        status: P3321BasicSuffixStatus::Preferred,
    },
    P3322DerivedFunctionalSuffix {
        source_formula: "-(C)S-NHNH2",
        suffix: "thiohydrazide",
        status: P3321BasicSuffixStatus::Preferred,
    },
    P3322DerivedFunctionalSuffix {
        source_formula: "-(C)HSe",
        suffix: "selenal",
        status: P3321BasicSuffixStatus::Preferred,
    },
    // P-33.2.2(3)-(5): noncarbon and chalcogen-oxoacid suffixes.
    P3322DerivedFunctionalSuffix {
        source_formula: "=S",
        suffix: "thione",
        status: P3321BasicSuffixStatus::Preselected,
    },
    P3322DerivedFunctionalSuffix {
        source_formula: "=Se",
        suffix: "selone",
        status: P3321BasicSuffixStatus::Preselected,
    },
    P3322DerivedFunctionalSuffix {
        source_formula: "=Te",
        suffix: "tellone",
        status: P3321BasicSuffixStatus::Preselected,
    },
    P3322DerivedFunctionalSuffix {
        source_formula: "-SH",
        suffix: "thiol",
        status: P3321BasicSuffixStatus::Preselected,
    },
    P3322DerivedFunctionalSuffix {
        source_formula: "-OSH",
        suffix: "OS-thioperoxol",
        status: P3321BasicSuffixStatus::Preselected,
    },
    P3322DerivedFunctionalSuffix {
        // P-33.2.1 boxed note/P-33.2.2(3): functional replacement of
        // peroxol also gives the distinct `-SOH` isomer `SO-thioperoxol`.
        source_formula: "-SOH",
        suffix: "SO-thioperoxol",
        status: P3321BasicSuffixStatus::Preselected,
    },
    P3322DerivedFunctionalSuffix {
        source_formula: "-SeO2-OH",
        suffix: "selenonic acid",
        status: P3321BasicSuffixStatus::Preselected,
    },
    P3322DerivedFunctionalSuffix {
        source_formula: "-TeO-OH",
        suffix: "tellurinic acid",
        status: P3321BasicSuffixStatus::Preselected,
    },
    P3322DerivedFunctionalSuffix {
        source_formula: "-SO2-OOH",
        suffix: "sulfonoperoxoic acid",
        status: P3321BasicSuffixStatus::Preselected,
    },
    P3322DerivedFunctionalSuffix {
        source_formula: "-S(=NNH)2-OH",
        suffix: "sulfonodihydrazonic acid",
        status: P3321BasicSuffixStatus::Preselected,
    },
    P3322DerivedFunctionalSuffix {
        source_formula: "-SeO-SH",
        suffix: "seleninothioic S-acid",
        status: P3321BasicSuffixStatus::Preselected,
    },
    P3322DerivedFunctionalSuffix {
        source_formula: "-Te(O)(=NH)-OH",
        suffix: "telluronimidic acid",
        status: P3321BasicSuffixStatus::Preselected,
    },
    P3322DerivedFunctionalSuffix {
        source_formula: "-S(=NNH2)-OH",
        suffix: "sulfinohydrazonic acid",
        status: P3321BasicSuffixStatus::Preselected,
    },
];

pub fn p33_2_2_derived_functional_suffix(
    source_formula: &str,
) -> Result<&'static P3322DerivedFunctionalSuffix, String> {
    // P-33.2.2(1)-(5): exact traditional elision and replacement spelling
    // is data-driven; there is deliberately no universal "drop final o" rule.
    P3322_DERIVED_FUNCTIONAL_SUFFIXES
        .iter()
        .find(|entry| entry.source_formula == source_formula)
        .ok_or_else(|| "P-33.2.2 derived functional suffix is not registered".into())
}

pub fn p33_2_2_amide_or_hydrazide_from_acid_suffix(
    acid_suffix: &str,
    hydrazide: bool,
) -> Result<String, String> {
    // P-33.2.2(6): replace `ic acid` with amide/hydrazide and insert
    // the traditional euphonic `o` where the registered stem requires it.
    let stem = acid_suffix
        .strip_suffix("ic acid")
        .ok_or("P-33.2.2 amide conversion requires an `ic acid` suffix")?;
    let euphonic_o = hydrazide && matches!(stem, "hydrazon" | "selenin" | "tellurin");
    Ok(format!(
        "{stem}{}{}",
        if euphonic_o { "o" } else { "" },
        if hydrazide { "hydrazide" } else { "amide" }
    ))
}

pub fn p33_2_2_preferred_hydroxy_derivative(parent_suffix_name: &str) -> Result<String, String> {
    // P-33.2.2(7): preferred names use N-hydroxy derivatives of amides
    // or imidic acids, not hydroxamic/hydroximic acid class names.
    if parent_suffix_name.ends_with("amide") || parent_suffix_name.ends_with("imidic acid") {
        Ok(format!("N-hydroxy{parent_suffix_name}"))
    } else {
        Err("P-33.2.2 N-hydroxy derivation requires an amide or imidic-acid name".into())
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P333CumulativeSuffixOperation {
    RadicalLossOfOneHydrogen,
    RadicalLossOfTwoHydrogensOneAtom,
    RadicalLossOfTwoHydrogensDifferentAtoms,
    RadicalLossOfThreeHydrogensOneAtom,
    RadicalLossOfThreeHydrogensDifferentAtoms,
    AnionLossOfHydron,
    AnionAdditionOfHydride,
    CationLossOfHydride,
    CationAdditionOfHydron,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P333CumulativeSuffix {
    pub operation: P333CumulativeSuffixOperation,
    pub suffix: &'static str,
    pub ending: &'static str,
}

pub const P333_CUMULATIVE_SUFFIXES: &[P333CumulativeSuffix] = &[
    P333CumulativeSuffix {
        operation: P333CumulativeSuffixOperation::RadicalLossOfOneHydrogen,
        suffix: "yl",
        ending: "",
    },
    P333CumulativeSuffix {
        operation: P333CumulativeSuffixOperation::RadicalLossOfTwoHydrogensOneAtom,
        suffix: "ylidene",
        ending: "",
    },
    P333CumulativeSuffix {
        operation: P333CumulativeSuffixOperation::RadicalLossOfTwoHydrogensDifferentAtoms,
        suffix: "diyl",
        ending: "",
    },
    P333CumulativeSuffix {
        operation: P333CumulativeSuffixOperation::RadicalLossOfThreeHydrogensOneAtom,
        suffix: "ylidyne",
        ending: "",
    },
    P333CumulativeSuffix {
        operation: P333CumulativeSuffixOperation::RadicalLossOfThreeHydrogensDifferentAtoms,
        suffix: "triyl",
        ending: "",
    },
    P333CumulativeSuffix {
        operation: P333CumulativeSuffixOperation::AnionLossOfHydron,
        suffix: "uide",
        ending: "",
    },
    P333CumulativeSuffix {
        operation: P333CumulativeSuffixOperation::AnionAdditionOfHydride,
        suffix: "",
        ending: "ate/ite",
    },
    P333CumulativeSuffix {
        operation: P333CumulativeSuffixOperation::CationLossOfHydride,
        suffix: "ylium",
        ending: "",
    },
    P333CumulativeSuffix {
        operation: P333CumulativeSuffixOperation::CationAdditionOfHydron,
        suffix: "ium",
        ending: "",
    },
];

pub fn p33_3_cumulative_suffix(
    operation: P333CumulativeSuffixOperation,
) -> &'static P333CumulativeSuffix {
    // P-33.3/Table 3.4: radical and ionic cumulative suffixes are looked up by operation; single
    // atom divalent/trivalent radicals use ylidene/ylidyne, while different-atom radicals use
    // diyl/triyl.
    P333_CUMULATIVE_SUFFIXES
        .iter()
        .find(|entry| entry.operation == operation)
        .expect("closed P-33.3 cumulative suffix table")
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P333CumulativeCenterClass {
    Radical,
    Anion,
    Cation,
}

pub fn p33_3_cumulative_center_seniority_order() -> [P333CumulativeCenterClass; 3] {
    // P-33.3: cumulative suffix seniority decreases in the order radicals, anions, cations.
    [
        P333CumulativeCenterClass::Radical,
        P333CumulativeCenterClass::Anion,
        P333CumulativeCenterClass::Cation,
    ]
}

fn cumulative_operation_class(
    operation: P333CumulativeSuffixOperation,
) -> P333CumulativeCenterClass {
    match operation {
        P333CumulativeSuffixOperation::RadicalLossOfOneHydrogen
        | P333CumulativeSuffixOperation::RadicalLossOfTwoHydrogensOneAtom
        | P333CumulativeSuffixOperation::RadicalLossOfTwoHydrogensDifferentAtoms
        | P333CumulativeSuffixOperation::RadicalLossOfThreeHydrogensOneAtom
        | P333CumulativeSuffixOperation::RadicalLossOfThreeHydrogensDifferentAtoms => {
            P333CumulativeCenterClass::Radical
        }
        P333CumulativeSuffixOperation::AnionLossOfHydron
        | P333CumulativeSuffixOperation::AnionAdditionOfHydride => P333CumulativeCenterClass::Anion,
        P333CumulativeSuffixOperation::CationLossOfHydride
        | P333CumulativeSuffixOperation::CationAdditionOfHydron => {
            P333CumulativeCenterClass::Cation
        }
    }
}

pub fn render_cumulative_suffix_name(
    parent_or_functional_name: &str,
    operations: &[P333CumulativeSuffixOperation],
) -> Result<String, String> {
    if parent_or_functional_name.trim().is_empty() || operations.is_empty() {
        return Err("P-33.1/P-33.3 cumulative naming requires a base name and operations".into());
    }
    // P-33.3: radical centers are senior to anions, which are senior to
    // cations. Reject an out-of-order request rather than silently changing
    // the chemical operation sequence supplied by the caller.
    let classes = operations
        .iter()
        .copied()
        .map(cumulative_operation_class)
        .collect::<Vec<_>>();
    if classes.windows(2).any(|pair| {
        let rank = |class| match class {
            P333CumulativeCenterClass::Radical => 0,
            P333CumulativeCenterClass::Anion => 1,
            P333CumulativeCenterClass::Cation => 2,
        };
        rank(pair[0]) > rank(pair[1])
    }) {
        return Err("P-33.3 cumulative suffixes are not in radical-anion-cation order".into());
    }

    // P-33.1/P-33.3: cumulative suffixes attach to the functional suffix
    // when present and may then accumulate with other radical/ion suffixes.
    let mut rendered = parent_or_functional_name.to_owned();
    for operation in operations {
        let affix = p33_3_cumulative_suffix(*operation);
        // P-33.3/Table 3.4: hydride addition is expressed by the contextual
        // endings `-ate` or `-ite`, not by a literal suffix `ate/ite`.
        // The caller must select that ending from the applicable parent class.
        if affix.suffix.is_empty() {
            return Err(
                "P-33.3 hydride addition requires selection of the parent-specific `ate` or `ite` ending"
                    .into(),
            );
        }
        rendered.push_str(affix.suffix);
    }
    Ok(rendered)
}

pub fn p33_3_is_cumulative_ending(value: &str) -> bool {
    // P-33.3 note and Table 3.4: `ene` and `yne` are cumulative endings,
    // not suffixes; hydride addition likewise uses the endings `ate`/`ite`.
    matches!(value, "ene" | "yne" | "ate" | "ite")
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
pub enum P34RetainedNameStatus {
    PreferredPin,
    Preselected,
    GeneralOrSpecializedOnly,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P34SubstitutionPolicy {
    FullSubstitution,
    SubstitutionAllowed,
    LimitedSubstitution,
    SpecialSubstitution,
    NoSubstitutionForPins,
    RoutedToClassChapters,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P341FunctionalParentNameBasis {
    /// A retained or preselected name listed in P-34.1.2.
    RetainedOrPreselected,
    /// A systematic PIN displayed in P-34.1.1 but absent from P-34.1.2.
    Systematic,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P341FunctionalParentCompound {
    pub retained_name: &'static str,
    pub alternative_names: &'static [&'static str],
    pub status: P34RetainedNameStatus,
    pub substitution_policy: P34SubstitutionPolicy,
    pub name_basis: P341FunctionalParentNameBasis,
    pub source_section: &'static str,
}

/// Compatibility name retained for callers written before the P-34.1.1
/// systematic/retained distinction was modeled explicitly.
pub type P341RetainedFunctionalParent = P341FunctionalParentCompound;

pub const P341_FUNCTIONAL_PARENT_COMPOUNDS: &[P341FunctionalParentCompound] = &[
    P341RetainedFunctionalParent {
        retained_name: "acetic acid",
        alternative_names: &["ethanoic acid"],
        status: P34RetainedNameStatus::PreferredPin,
        substitution_policy: P34SubstitutionPolicy::SubstitutionAllowed,
        name_basis: P341FunctionalParentNameBasis::RetainedOrPreselected,
        source_section: "P-34.1.1/P-34.1.2",
    },
    P341RetainedFunctionalParent {
        retained_name: "aniline",
        alternative_names: &["benzenamine"],
        status: P34RetainedNameStatus::PreferredPin,
        substitution_policy: P34SubstitutionPolicy::FullSubstitution,
        name_basis: P341FunctionalParentNameBasis::RetainedOrPreselected,
        source_section: "P-34.1.1/P-34.1.2",
    },
    P341RetainedFunctionalParent {
        retained_name: "anisole",
        alternative_names: &["methoxybenzene"],
        status: P34RetainedNameStatus::PreferredPin,
        substitution_policy: P34SubstitutionPolicy::NoSubstitutionForPins,
        name_basis: P341FunctionalParentNameBasis::RetainedOrPreselected,
        source_section: "P-34.1.1/P-34.1.2",
    },
    P341RetainedFunctionalParent {
        retained_name: "benzoic acid",
        alternative_names: &["benzenecarboxylic acid"],
        status: P34RetainedNameStatus::PreferredPin,
        substitution_policy: P34SubstitutionPolicy::SubstitutionAllowed,
        name_basis: P341FunctionalParentNameBasis::RetainedOrPreselected,
        source_section: "P-34.1.1/P-34.1.2",
    },
    P341RetainedFunctionalParent {
        retained_name: "carbamic acid",
        alternative_names: &["carbonamidic acid"],
        status: P34RetainedNameStatus::PreferredPin,
        substitution_policy: P34SubstitutionPolicy::SubstitutionAllowed,
        name_basis: P341FunctionalParentNameBasis::RetainedOrPreselected,
        source_section: "P-34.1.1/P-34.1.2",
    },
    P341RetainedFunctionalParent {
        retained_name: "carbamimidic acid",
        alternative_names: &["carbonamidimidic acid"],
        status: P34RetainedNameStatus::PreferredPin,
        substitution_policy: P34SubstitutionPolicy::SubstitutionAllowed,
        name_basis: P341FunctionalParentNameBasis::RetainedOrPreselected,
        source_section: "P-34.1.1/P-34.1.2",
    },
    P341RetainedFunctionalParent {
        retained_name: "carbonic acid",
        alternative_names: &[],
        status: P34RetainedNameStatus::PreferredPin,
        substitution_policy: P34SubstitutionPolicy::RoutedToClassChapters,
        name_basis: P341FunctionalParentNameBasis::RetainedOrPreselected,
        source_section: "P-34.1.1/P-34.1.2",
    },
    P341RetainedFunctionalParent {
        retained_name: "cyanic acid",
        alternative_names: &["carbononitridic acid"],
        status: P34RetainedNameStatus::PreferredPin,
        substitution_policy: P34SubstitutionPolicy::RoutedToClassChapters,
        name_basis: P341FunctionalParentNameBasis::RetainedOrPreselected,
        source_section: "P-34.1.1/P-34.1.2",
    },
    P341RetainedFunctionalParent {
        retained_name: "ethanedial",
        alternative_names: &["glyoxal"],
        status: P34RetainedNameStatus::PreferredPin,
        substitution_policy: P34SubstitutionPolicy::RoutedToClassChapters,
        // P-34.1.1.2, PDF p. 346: `ethanedial` is the systematic PIN
        // and `glyoxal` is its retained alternative.  It is intentionally
        // absent from the exhaustive retained-name list in P-34.1.2.
        name_basis: P341FunctionalParentNameBasis::Systematic,
        source_section: "P-34.1.1",
    },
    P341RetainedFunctionalParent {
        retained_name: "formazan",
        alternative_names: &[
            "(hydrazinylidenemethyl)diazene",
            "(diazenylmethylidene)hydrazine",
        ],
        status: P34RetainedNameStatus::PreferredPin,
        substitution_policy: P34SubstitutionPolicy::SubstitutionAllowed,
        name_basis: P341FunctionalParentNameBasis::RetainedOrPreselected,
        source_section: "P-34.1.1/P-34.1.2",
    },
    P341RetainedFunctionalParent {
        retained_name: "formic acid",
        alternative_names: &["methanoic acid"],
        status: P34RetainedNameStatus::PreferredPin,
        substitution_policy: P34SubstitutionPolicy::LimitedSubstitution,
        name_basis: P341FunctionalParentNameBasis::RetainedOrPreselected,
        source_section: "P-34.1.1/P-34.1.2",
    },
    P341RetainedFunctionalParent {
        retained_name: "guanidine",
        alternative_names: &["carbonimidic diamide"],
        status: P34RetainedNameStatus::PreferredPin,
        substitution_policy: P34SubstitutionPolicy::SubstitutionAllowed,
        name_basis: P341FunctionalParentNameBasis::RetainedOrPreselected,
        source_section: "P-34.1.1/P-34.1.2",
    },
    P341RetainedFunctionalParent {
        retained_name: "hydroxylamine",
        alternative_names: &[],
        status: P34RetainedNameStatus::Preselected,
        substitution_policy: P34SubstitutionPolicy::SpecialSubstitution,
        name_basis: P341FunctionalParentNameBasis::RetainedOrPreselected,
        source_section: "P-34.1.1/P-34.1.2",
    },
    P341RetainedFunctionalParent {
        retained_name: "oxalic acid",
        alternative_names: &["ethanedioic acid"],
        status: P34RetainedNameStatus::PreferredPin,
        substitution_policy: P34SubstitutionPolicy::RoutedToClassChapters,
        name_basis: P341FunctionalParentNameBasis::RetainedOrPreselected,
        source_section: "P-34.1.1/P-34.1.2",
    },
    P341RetainedFunctionalParent {
        retained_name: "oxamide",
        alternative_names: &["oxalic diamide"],
        status: P34RetainedNameStatus::PreferredPin,
        substitution_policy: P34SubstitutionPolicy::SubstitutionAllowed,
        name_basis: P341FunctionalParentNameBasis::RetainedOrPreselected,
        source_section: "P-34.1.1/P-34.1.2",
    },
    P341RetainedFunctionalParent {
        retained_name: "oxamic acid",
        alternative_names: &["amino(oxo)acetic acid"],
        status: P34RetainedNameStatus::PreferredPin,
        substitution_policy: P34SubstitutionPolicy::SubstitutionAllowed,
        name_basis: P341FunctionalParentNameBasis::RetainedOrPreselected,
        source_section: "P-34.1.1/P-34.1.2",
    },
    P341RetainedFunctionalParent {
        retained_name: "phenol",
        alternative_names: &["benzenol"],
        status: P34RetainedNameStatus::PreferredPin,
        substitution_policy: P34SubstitutionPolicy::SubstitutionAllowed,
        name_basis: P341FunctionalParentNameBasis::RetainedOrPreselected,
        source_section: "P-34.1.1/P-34.1.2",
    },
    P341RetainedFunctionalParent {
        retained_name: "urea",
        alternative_names: &["carbonic diamide"],
        status: P34RetainedNameStatus::PreferredPin,
        substitution_policy: P34SubstitutionPolicy::SubstitutionAllowed,
        name_basis: P341FunctionalParentNameBasis::RetainedOrPreselected,
        source_section: "P-34.1.1/P-34.1.2",
    },
];

pub const P341_RETAINED_FUNCTIONAL_PARENTS: &[P341FunctionalParentCompound] =
    P341_FUNCTIONAL_PARENT_COMPOUNDS;

pub fn p34_1_retained_functional_parent(
    name: &str,
) -> Result<&'static P341FunctionalParentCompound, String> {
    // P-34.1.1/P-34.1.2: this inventory contains every preferred or
    // preselected functional-parent compound displayed in P-34.1.1.  The
    // `name_basis` field preserves the important exception that ethanedial
    // is systematic rather than one of the retained names in P-34.1.2.
    P341_FUNCTIONAL_PARENT_COMPOUNDS
        .iter()
        .find(|entry| entry.retained_name == name)
        .ok_or_else(|| "P-34.1 retained functional parent is not registered".into())
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P3413GeneralFunctionalParentClass {
    HydroxyCompoundsAndEthers,
    CarbonylCompounds,
    CarboxylicAcids,
    Amines,
    SulfurCompoundsAndSulfamicAcid,
    AcyclicPolynitrogenCompounds,
    HalogenCompounds,
    NaturalProductAppendixStructures,
}

pub fn p34_1_3_general_functional_parent_classes() -> [P3413GeneralFunctionalParentClass; 8] {
    // P-34.1.3 routes older retained general/specialized names by class to P-6/P-10 and the
    // cited class chapters; these are not promoted to PINs by recognition alone.
    [
        P3413GeneralFunctionalParentClass::HydroxyCompoundsAndEthers,
        P3413GeneralFunctionalParentClass::CarbonylCompounds,
        P3413GeneralFunctionalParentClass::CarboxylicAcids,
        P3413GeneralFunctionalParentClass::Amines,
        P3413GeneralFunctionalParentClass::SulfurCompoundsAndSulfamicAcid,
        P3413GeneralFunctionalParentClass::AcyclicPolynitrogenCompounds,
        P3413GeneralFunctionalParentClass::HalogenCompounds,
        P3413GeneralFunctionalParentClass::NaturalProductAppendixStructures,
    ]
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P342PreferredFunctionalParentSubstituentPrefix {
    pub preferred_prefix: &'static str,
    pub alternative_names: &'static [&'static str],
    pub substitution_policy: P34SubstitutionPolicy,
    pub source_section: &'static str,
}

pub const P342_PREFERRED_FUNCTIONAL_PARENT_SUBSTITUENT_PREFIXES:
    &[P342PreferredFunctionalParentSubstituentPrefix] = &[
    P342PreferredFunctionalParentSubstituentPrefix {
        preferred_prefix: "acetyl",
        alternative_names: &["ethanoyl", "1-oxoethyl"],
        substitution_policy: P34SubstitutionPolicy::LimitedSubstitution,
        source_section: "P-34.2.1/P-34.2.2",
    },
    P342PreferredFunctionalParentSubstituentPrefix {
        preferred_prefix: "anilino",
        alternative_names: &["phenylamino"],
        substitution_policy: P34SubstitutionPolicy::FullSubstitution,
        source_section: "P-34.2.1/P-34.2.2",
    },
    P342PreferredFunctionalParentSubstituentPrefix {
        preferred_prefix: "benzoyl",
        alternative_names: &["benzenecarbonyl", "phenylcarbonyl"],
        substitution_policy: P34SubstitutionPolicy::FullSubstitution,
        source_section: "P-34.2.1/P-34.2.2",
    },
    P342PreferredFunctionalParentSubstituentPrefix {
        preferred_prefix: "carbamimidoyl",
        alternative_names: &["C-aminocarbonimidoyl"],
        substitution_policy: P34SubstitutionPolicy::FullSubstitution,
        source_section: "P-34.2.1/P-34.2.2",
    },
    P342PreferredFunctionalParentSubstituentPrefix {
        preferred_prefix: "carbamoyl",
        alternative_names: &["aminocarbonyl"],
        substitution_policy: P34SubstitutionPolicy::FullSubstitution,
        source_section: "P-34.2.1/P-34.2.2",
    },
    P342PreferredFunctionalParentSubstituentPrefix {
        preferred_prefix: "carbonyl",
        alternative_names: &[],
        substitution_policy: P34SubstitutionPolicy::RoutedToClassChapters,
        source_section: "P-34.2.1/P-34.2.2",
    },
    P342PreferredFunctionalParentSubstituentPrefix {
        preferred_prefix: "formyl",
        alternative_names: &["methanoyl", "oxomethyl"],
        substitution_policy: P34SubstitutionPolicy::LimitedSubstitution,
        source_section: "P-34.2.1/P-34.2.2",
    },
    P342PreferredFunctionalParentSubstituentPrefix {
        preferred_prefix: "oxalyl",
        alternative_names: &["ethanedioyl", "dioxoethanediyl"],
        substitution_policy: P34SubstitutionPolicy::RoutedToClassChapters,
        source_section: "P-34.2.1/P-34.2.2",
    },
    P342PreferredFunctionalParentSubstituentPrefix {
        preferred_prefix: "oxamoyl",
        alternative_names: &[],
        substitution_policy: P34SubstitutionPolicy::FullSubstitution,
        source_section: "P-34.2.1/P-34.2.2",
    },
    P342PreferredFunctionalParentSubstituentPrefix {
        preferred_prefix: "phenoxy",
        alternative_names: &["phenyloxy"],
        substitution_policy: P34SubstitutionPolicy::FullSubstitution,
        source_section: "P-34.2.1/P-34.2.2",
    },
    P342PreferredFunctionalParentSubstituentPrefix {
        preferred_prefix: "formazan-1-yl",
        alternative_names: &["(hydrazinylidenemethyl)diazenyl"],
        substitution_policy: P34SubstitutionPolicy::FullSubstitution,
        source_section: "P-34.2.1/P-34.2.2",
    },
    P342PreferredFunctionalParentSubstituentPrefix {
        preferred_prefix: "formazan-3-yl",
        alternative_names: &["diazenyl(hydrazinylidene)methyl"],
        substitution_policy: P34SubstitutionPolicy::FullSubstitution,
        source_section: "P-34.2.1/P-34.2.2",
    },
    P342PreferredFunctionalParentSubstituentPrefix {
        preferred_prefix: "formazan-5-yl",
        alternative_names: &["(diazenylmethylidene)hydrazinyl"],
        substitution_policy: P34SubstitutionPolicy::FullSubstitution,
        source_section: "P-34.2.1/P-34.2.2",
    },
    P342PreferredFunctionalParentSubstituentPrefix {
        preferred_prefix: "formazan-1,5-diyl",
        alternative_names: &[],
        substitution_policy: P34SubstitutionPolicy::FullSubstitution,
        source_section: "P-34.2.1/P-34.2.2",
    },
    P342PreferredFunctionalParentSubstituentPrefix {
        preferred_prefix: "formazan-3,5-diyl",
        alternative_names: &[],
        substitution_policy: P34SubstitutionPolicy::FullSubstitution,
        source_section: "P-34.2.1/P-34.2.2",
    },
    P342PreferredFunctionalParentSubstituentPrefix {
        preferred_prefix: "formazan-1-yl-5-ylidene",
        alternative_names: &[],
        substitution_policy: P34SubstitutionPolicy::FullSubstitution,
        source_section: "P-34.2.1/P-34.2.2",
    },
    P342PreferredFunctionalParentSubstituentPrefix {
        preferred_prefix: "formazan-3-yl-5-ylidene",
        alternative_names: &[],
        substitution_policy: P34SubstitutionPolicy::FullSubstitution,
        source_section: "P-34.2.1/P-34.2.2",
    },
    P342PreferredFunctionalParentSubstituentPrefix {
        preferred_prefix: "formazan-1,3,5-triyl",
        alternative_names: &[],
        substitution_policy: P34SubstitutionPolicy::FullSubstitution,
        source_section: "P-34.2.1/P-34.2.2",
    },
    P342PreferredFunctionalParentSubstituentPrefix {
        preferred_prefix: "carbamimidoylamino",
        alternative_names: &["guanidino"],
        substitution_policy: P34SubstitutionPolicy::RoutedToClassChapters,
        source_section: "P-34.2.1/P-34.2.2",
    },
    P342PreferredFunctionalParentSubstituentPrefix {
        // P-34.2.1.3/P-34.2.2: this is printed as a separate preferred
        // prefix, not as an alternative spelling of `carbamimidoylamino`.
        preferred_prefix: "(diaminomethylidene)amino",
        alternative_names: &[],
        substitution_policy: P34SubstitutionPolicy::RoutedToClassChapters,
        source_section: "P-34.2.1/P-34.2.2",
    },
    P342PreferredFunctionalParentSubstituentPrefix {
        preferred_prefix: "oxamoylamino",
        alternative_names: &[],
        substitution_policy: P34SubstitutionPolicy::RoutedToClassChapters,
        source_section: "P-34.2.1/P-34.2.2",
    },
    P342PreferredFunctionalParentSubstituentPrefix {
        preferred_prefix: "oxalylbis(azanediyl)",
        alternative_names: &[],
        substitution_policy: P34SubstitutionPolicy::RoutedToClassChapters,
        source_section: "P-34.2.1/P-34.2.2",
    },
    P342PreferredFunctionalParentSubstituentPrefix {
        preferred_prefix: "carbamoylamino",
        alternative_names: &[],
        substitution_policy: P34SubstitutionPolicy::RoutedToClassChapters,
        source_section: "P-34.2.1/P-34.2.2",
    },
    P342PreferredFunctionalParentSubstituentPrefix {
        preferred_prefix: "carbonylbis(azanediyl)",
        alternative_names: &[],
        substitution_policy: P34SubstitutionPolicy::RoutedToClassChapters,
        source_section: "P-34.2.1/P-34.2.2",
    },
];

pub fn p34_2_preferred_functional_parent_substituent_prefix(
    prefix: &str,
) -> Result<&'static P342PreferredFunctionalParentSubstituentPrefix, String> {
    // P-34.2.1/P-34.2.2: preferred substituent prefixes related to functional parent compounds
    // are row-specific records with alternatives and substitution limits.
    P342_PREFERRED_FUNCTIONAL_PARENT_SUBSTITUENT_PREFIXES
        .iter()
        .find(|entry| entry.preferred_prefix == prefix)
        .ok_or_else(|| {
            "P-34.2 preferred functional-parent substituent prefix is not registered".into()
        })
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P3424PreselectedSubstituentPrefix {
    pub formula: &'static str,
    pub preselected_prefix: &'static str,
}

pub const P3424_PRESELECTED_SUBSTITUENT_PREFIXES: &[P3424PreselectedSubstituentPrefix] = &[
    P3424PreselectedSubstituentPrefix {
        formula: "-NH-OH",
        preselected_prefix: "hydroxyamino",
    },
    P3424PreselectedSubstituentPrefix {
        formula: ">N-OH",
        preselected_prefix: "hydroxyazanediyl",
    },
    P3424PreselectedSubstituentPrefix {
        formula: "-O-NH2",
        preselected_prefix: "aminooxy",
    },
];

pub fn p34_2_4_preselected_substituent_prefix(
    prefix: &str,
) -> Result<&'static P3424PreselectedSubstituentPrefix, String> {
    // P-34.2.4: hydroxyamino, hydroxyazanediyl, and aminooxy are preselected substituent prefixes
    // routed to P-68 azane derivative rules.
    P3424_PRESELECTED_SUBSTITUENT_PREFIXES
        .iter()
        .find(|entry| entry.preselected_prefix == prefix)
        .ok_or_else(|| "P-34.2.4 preselected substituent prefix is not registered".into())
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
pub enum P350CharacteristicPrefixAttachmentAtomClass {
    Group17Halogen,
    Group16Chalcogen,
    Nitrogen,
    CarbonLinkedCharacteristicGroup,
    ChalcogenLinkedCharacteristicGroup,
    FunctionalParentDerived,
}

pub fn p35_0_characteristic_prefix_attachment_classes()
-> [P350CharacteristicPrefixAttachmentAtomClass; 6] {
    // P-35.0: characteristic-group prefixes may be attached through halogens, chalcogens,
    // nitrogen, carbon-linked characteristic groups, chalcogen-linked characteristic groups, or
    // functional-parent-derived groups such as acyl/phosphoryl.
    [
        P350CharacteristicPrefixAttachmentAtomClass::Group17Halogen,
        P350CharacteristicPrefixAttachmentAtomClass::Group16Chalcogen,
        P350CharacteristicPrefixAttachmentAtomClass::Nitrogen,
        P350CharacteristicPrefixAttachmentAtomClass::CarbonLinkedCharacteristicGroup,
        P350CharacteristicPrefixAttachmentAtomClass::ChalcogenLinkedCharacteristicGroup,
        P350CharacteristicPrefixAttachmentAtomClass::FunctionalParentDerived,
    ]
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P351SubstitutivePrefixClass {
    Simple,
    Compound,
    Complex,
    Mixed,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P351MultiplierKind {
    BasicNumericalTerm,
    DerivedMultiplyingTerm,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P351MultiplicitySemantics {
    /// The numerical term is part of one connected simple prefix, such as
    /// `disulfanyl` for `-SSH`.
    ConnectedSimplePrefix,
    /// Separate occurrences of the same prefix are being cited.
    RepeatedPrefixOccurrences,
}

pub fn p35_1_multiplier_kind(prefix_class: P351SubstitutivePrefixClass) -> P351MultiplierKind {
    // P-35.1: this reports the ordinary grammatical series for a prefix
    // class. It does not by itself resolve the source's `disulfanyl` versus
    // `bis(sulfanyl)` semantic ambiguity; use
    // `p35_1_multiplier_kind_for_semantics` when chemical meaning is known.
    match prefix_class {
        P351SubstitutivePrefixClass::Simple => P351MultiplierKind::BasicNumericalTerm,
        P351SubstitutivePrefixClass::Compound
        | P351SubstitutivePrefixClass::Complex
        | P351SubstitutivePrefixClass::Mixed => P351MultiplierKind::DerivedMultiplyingTerm,
    }
}

pub fn p35_1_multiplier_kind_for_semantics(
    prefix_class: P351SubstitutivePrefixClass,
    semantics: P351MultiplicitySemantics,
) -> Result<P351MultiplierKind, String> {
    // P-35.1, PDF p. 351: `disulfanyl` is one -SSH prefix, whereas
    // `bis(sulfanyl)` denotes two separate -SH prefixes. Compound, complex,
    // and mixed prefixes likewise require the derived series for repetition.
    match (prefix_class, semantics) {
        (P351SubstitutivePrefixClass::Simple, P351MultiplicitySemantics::ConnectedSimplePrefix) => {
            Ok(P351MultiplierKind::BasicNumericalTerm)
        }
        (
            P351SubstitutivePrefixClass::Simple
            | P351SubstitutivePrefixClass::Compound
            | P351SubstitutivePrefixClass::Complex
            | P351SubstitutivePrefixClass::Mixed,
            P351MultiplicitySemantics::RepeatedPrefixOccurrences,
        ) => Ok(P351MultiplierKind::DerivedMultiplyingTerm),
        (_, P351MultiplicitySemantics::ConnectedSimplePrefix) => {
            Err("P-35.1 a connected basic numerical term constructs only a simple prefix".into())
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P35PrefixStatus {
    Preferred,
    Preselected,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P35AttachmentMode {
    SameAtom,
    DifferentAtoms,
    NotSpecified,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P3521RetainedTraditionalPrefix {
    pub formula: &'static str,
    pub prefix: &'static str,
    pub status: P35PrefixStatus,
    pub attachment_mode: P35AttachmentMode,
}

pub const P3521_RETAINED_TRADITIONAL_PREFIXES: &[P3521RetainedTraditionalPrefix] = &[
    P3521RetainedTraditionalPrefix {
        formula: "-F",
        prefix: "fluoro",
        status: P35PrefixStatus::Preselected,
        attachment_mode: P35AttachmentMode::NotSpecified,
    },
    P3521RetainedTraditionalPrefix {
        formula: "-Cl",
        prefix: "chloro",
        status: P35PrefixStatus::Preselected,
        attachment_mode: P35AttachmentMode::NotSpecified,
    },
    P3521RetainedTraditionalPrefix {
        formula: "-Br",
        prefix: "bromo",
        status: P35PrefixStatus::Preselected,
        attachment_mode: P35AttachmentMode::NotSpecified,
    },
    P3521RetainedTraditionalPrefix {
        formula: "-I",
        prefix: "iodo",
        status: P35PrefixStatus::Preselected,
        attachment_mode: P35AttachmentMode::NotSpecified,
    },
    P3521RetainedTraditionalPrefix {
        formula: "-OH",
        prefix: "hydroxy",
        status: P35PrefixStatus::Preselected,
        attachment_mode: P35AttachmentMode::NotSpecified,
    },
    P3521RetainedTraditionalPrefix {
        formula: "=O",
        prefix: "oxo",
        status: P35PrefixStatus::Preselected,
        attachment_mode: P35AttachmentMode::SameAtom,
    },
    P3521RetainedTraditionalPrefix {
        formula: "-O-",
        prefix: "oxy",
        status: P35PrefixStatus::Preselected,
        attachment_mode: P35AttachmentMode::DifferentAtoms,
    },
    P3521RetainedTraditionalPrefix {
        formula: "-COOH",
        prefix: "carboxy",
        status: P35PrefixStatus::Preferred,
        attachment_mode: P35AttachmentMode::NotSpecified,
    },
    P3521RetainedTraditionalPrefix {
        formula: "-SO2-OH",
        prefix: "sulfo",
        status: P35PrefixStatus::Preselected,
        attachment_mode: P35AttachmentMode::NotSpecified,
    },
    P3521RetainedTraditionalPrefix {
        formula: "-SeO2-OH",
        prefix: "selenono",
        status: P35PrefixStatus::Preselected,
        attachment_mode: P35AttachmentMode::NotSpecified,
    },
    P3521RetainedTraditionalPrefix {
        formula: "-TeO2-OH",
        prefix: "tellurono",
        status: P35PrefixStatus::Preselected,
        attachment_mode: P35AttachmentMode::NotSpecified,
    },
    P3521RetainedTraditionalPrefix {
        formula: "-SO-OH",
        prefix: "sulfino",
        status: P35PrefixStatus::Preselected,
        attachment_mode: P35AttachmentMode::NotSpecified,
    },
    P3521RetainedTraditionalPrefix {
        formula: "-SeO-OH",
        prefix: "selenino",
        status: P35PrefixStatus::Preselected,
        attachment_mode: P35AttachmentMode::NotSpecified,
    },
    P3521RetainedTraditionalPrefix {
        formula: "-TeO-OH",
        prefix: "tellurino",
        status: P35PrefixStatus::Preselected,
        attachment_mode: P35AttachmentMode::NotSpecified,
    },
    P3521RetainedTraditionalPrefix {
        formula: "-NH2",
        prefix: "amino",
        status: P35PrefixStatus::Preselected,
        attachment_mode: P35AttachmentMode::NotSpecified,
    },
    P3521RetainedTraditionalPrefix {
        formula: "-N3",
        prefix: "azido",
        status: P35PrefixStatus::Preselected,
        attachment_mode: P35AttachmentMode::NotSpecified,
    },
    P3521RetainedTraditionalPrefix {
        formula: "=NH",
        prefix: "imino",
        status: P35PrefixStatus::Preselected,
        attachment_mode: P35AttachmentMode::SameAtom,
    },
    P3521RetainedTraditionalPrefix {
        formula: "-N<",
        prefix: "nitrilo",
        status: P35PrefixStatus::Preselected,
        attachment_mode: P35AttachmentMode::DifferentAtoms,
    },
    P3521RetainedTraditionalPrefix {
        formula: "=N2",
        prefix: "diazo",
        status: P35PrefixStatus::Preselected,
        attachment_mode: P35AttachmentMode::SameAtom,
    },
    P3521RetainedTraditionalPrefix {
        formula: "-NC",
        prefix: "isocyano",
        status: P35PrefixStatus::Preferred,
        attachment_mode: P35AttachmentMode::NotSpecified,
    },
    P3521RetainedTraditionalPrefix {
        formula: "-CN",
        prefix: "cyano",
        status: P35PrefixStatus::Preferred,
        attachment_mode: P35AttachmentMode::NotSpecified,
    },
    P3521RetainedTraditionalPrefix {
        formula: "-NCO",
        prefix: "isocyanato",
        status: P35PrefixStatus::Preferred,
        attachment_mode: P35AttachmentMode::NotSpecified,
    },
    P3521RetainedTraditionalPrefix {
        formula: "-NCS",
        prefix: "isothiocyanato",
        status: P35PrefixStatus::Preferred,
        attachment_mode: P35AttachmentMode::NotSpecified,
    },
    P3521RetainedTraditionalPrefix {
        formula: "-NCSe",
        prefix: "isoselenocyanato",
        status: P35PrefixStatus::Preferred,
        attachment_mode: P35AttachmentMode::NotSpecified,
    },
    P3521RetainedTraditionalPrefix {
        formula: "-NCTe",
        prefix: "isotellurocyanato",
        status: P35PrefixStatus::Preferred,
        attachment_mode: P35AttachmentMode::NotSpecified,
    },
];

pub fn p35_2_1_retained_traditional_prefix(
    prefix: &str,
) -> Result<&'static P3521RetainedTraditionalPrefix, String> {
    // P-35.2.1: retained traditional prefixes carry preferred/preselected status and, for imino
    // and nitrilo-type nitrogen prefixes, same-atom versus different-atoms attachment.
    P3521_RETAINED_TRADITIONAL_PREFIXES
        .iter()
        .find(|entry| entry.prefix == prefix)
        .ok_or_else(|| "P-35.2.1 retained traditional prefix is not registered".into())
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P3522HydrideDerivedPrefix {
    pub formula: &'static str,
    pub prefix: &'static str,
    pub status: P35PrefixStatus,
    pub rejected_traditional_name: &'static str,
}

pub const P3522_HYDRIDE_DERIVED_PREFIXES: &[P3522HydrideDerivedPrefix] = &[
    P3522HydrideDerivedPrefix {
        formula: "-SH",
        prefix: "sulfanyl",
        status: P35PrefixStatus::Preselected,
        rejected_traditional_name: "mercapto",
    },
    P3522HydrideDerivedPrefix {
        formula: "-S-",
        prefix: "sulfanediyl",
        status: P35PrefixStatus::Preselected,
        rejected_traditional_name: "thio",
    },
    P3522HydrideDerivedPrefix {
        formula: "=S",
        prefix: "sulfanylidene",
        status: P35PrefixStatus::Preselected,
        rejected_traditional_name: "thioxo",
    },
    P3522HydrideDerivedPrefix {
        formula: "-SS-",
        prefix: "disulfanediyl",
        status: P35PrefixStatus::Preselected,
        rejected_traditional_name: "dithio",
    },
    P3522HydrideDerivedPrefix {
        formula: "-SeH",
        prefix: "selanyl",
        status: P35PrefixStatus::Preselected,
        rejected_traditional_name: "selenyl",
    },
    P3522HydrideDerivedPrefix {
        formula: "-Se-",
        prefix: "selanediyl",
        status: P35PrefixStatus::Preselected,
        rejected_traditional_name: "seleno",
    },
    P3522HydrideDerivedPrefix {
        formula: "=Se",
        prefix: "selanylidene",
        status: P35PrefixStatus::Preselected,
        rejected_traditional_name: "selenoxo",
    },
    P3522HydrideDerivedPrefix {
        formula: "-SeSe-",
        prefix: "diselanediyl",
        status: P35PrefixStatus::Preselected,
        rejected_traditional_name: "diseleno",
    },
    P3522HydrideDerivedPrefix {
        formula: "-TeH",
        prefix: "tellanyl",
        status: P35PrefixStatus::Preselected,
        rejected_traditional_name: "",
    },
    P3522HydrideDerivedPrefix {
        formula: "-Te-",
        prefix: "tellanediyl",
        status: P35PrefixStatus::Preselected,
        rejected_traditional_name: "telluro",
    },
    P3522HydrideDerivedPrefix {
        formula: "=Te",
        prefix: "tellanylidene",
        status: P35PrefixStatus::Preselected,
        rejected_traditional_name: "telluroxo",
    },
    P3522HydrideDerivedPrefix {
        formula: "-TeTe-",
        prefix: "ditellanediyl",
        status: P35PrefixStatus::Preselected,
        rejected_traditional_name: "ditelluro",
    },
    P3522HydrideDerivedPrefix {
        formula: "H2N-NH-",
        prefix: "hydrazinyl",
        status: P35PrefixStatus::Preselected,
        rejected_traditional_name: "diazanyl",
    },
    P3522HydrideDerivedPrefix {
        formula: "HN=N-",
        prefix: "diazenyl",
        status: P35PrefixStatus::Preselected,
        rejected_traditional_name: "",
    },
    P3522HydrideDerivedPrefix {
        formula: "-NH-",
        prefix: "azanediyl",
        status: P35PrefixStatus::Preselected,
        rejected_traditional_name: "imino",
    },
    P3522HydrideDerivedPrefix {
        formula: "-N=",
        prefix: "azanylylidene",
        status: P35PrefixStatus::Preselected,
        rejected_traditional_name: "nitrilo",
    },
    P3522HydrideDerivedPrefix {
        // P-35.2.2, PDF p. 353: `≡N` denotes three free valences on the
        // same nitrogen atom, in contrast to `-N=` at different atoms.
        formula: "≡N",
        prefix: "azanylidyne",
        status: P35PrefixStatus::Preselected,
        rejected_traditional_name: "",
    },
];

pub fn p35_2_2_hydride_derived_prefix(
    prefix: &str,
) -> Result<&'static P3522HydrideDerivedPrefix, String> {
    // P-35.2.2: systematic prefixes formed from mono- and dinuclear parent hydrides follow the
    // P-29.3.1 method and supersede several older traditional names.
    P3522_HYDRIDE_DERIVED_PREFIXES
        .iter()
        .find(|entry| entry.prefix == prefix)
        .ok_or_else(|| "P-35.2.2 hydride-derived prefix is not registered".into())
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P3523FunctionalParentDerivedSimplePrefix {
    pub formula: &'static str,
    pub prefix: &'static str,
    pub status: P35PrefixStatus,
    pub alternative_name: &'static str,
}

pub const P3523_FUNCTIONAL_PARENT_DERIVED_SIMPLE_PREFIXES:
    &[P3523FunctionalParentDerivedSimplePrefix] = &[
    P3523FunctionalParentDerivedSimplePrefix {
        formula: "-CO-",
        prefix: "carbonyl",
        status: P35PrefixStatus::Preferred,
        alternative_name: "",
    },
    P3523FunctionalParentDerivedSimplePrefix {
        formula: "-PO<",
        prefix: "phosphoryl",
        status: P35PrefixStatus::Preselected,
        alternative_name: "",
    },
    P3523FunctionalParentDerivedSimplePrefix {
        formula: "-SO2-",
        prefix: "sulfonyl",
        status: P35PrefixStatus::Preselected,
        alternative_name: "sulfuryl",
    },
    P3523FunctionalParentDerivedSimplePrefix {
        formula: "-SO-",
        prefix: "sulfinyl",
        status: P35PrefixStatus::Preselected,
        alternative_name: "thionyl",
    },
    P3523FunctionalParentDerivedSimplePrefix {
        formula: "-SeO2-",
        prefix: "selenonyl",
        status: P35PrefixStatus::Preselected,
        alternative_name: "",
    },
    P3523FunctionalParentDerivedSimplePrefix {
        formula: "-SeO-",
        prefix: "seleninyl",
        status: P35PrefixStatus::Preselected,
        alternative_name: "",
    },
    P3523FunctionalParentDerivedSimplePrefix {
        formula: "-TeO2-",
        prefix: "telluronyl",
        status: P35PrefixStatus::Preselected,
        alternative_name: "",
    },
    P3523FunctionalParentDerivedSimplePrefix {
        formula: "-TeO-",
        prefix: "tellurinyl",
        status: P35PrefixStatus::Preselected,
        alternative_name: "",
    },
    P3523FunctionalParentDerivedSimplePrefix {
        formula: "CH3-CO-",
        prefix: "acetyl",
        status: P35PrefixStatus::Preferred,
        alternative_name: "",
    },
    P3523FunctionalParentDerivedSimplePrefix {
        formula: "C6H5-CO-",
        prefix: "benzoyl",
        status: P35PrefixStatus::Preferred,
        alternative_name: "",
    },
];

pub fn p35_2_3_functional_parent_derived_simple_prefix(
    prefix: &str,
) -> Result<&'static P3523FunctionalParentDerivedSimplePrefix, String> {
    // P-35.2.3: a few simple prefixes derive from P-34/P-67 functional parent compounds, including
    // carbonyl, phosphoryl, chalcogen oxoacid analogues, acetyl, and benzoyl.
    P3523_FUNCTIONAL_PARENT_DERIVED_SIMPLE_PREFIXES
        .iter()
        .find(|entry| entry.prefix == prefix)
        .ok_or_else(|| "P-35.2.3 functional-parent-derived simple prefix is not registered".into())
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P35PrefixFormationOperation {
    Substitution,
    Concatenation,
    MixedSubstitutiveAndAdditive,
}

pub fn p35_prefix_formation_operation(
    section: &str,
) -> Result<P35PrefixFormationOperation, String> {
    // P-35.3/P-35.4/P-35.5 distinguish substitution, concatenation, and mixed operation paths for
    // compound/complex/mixed substituent prefixes.
    match section {
        "P-35.3.1" | "P-35.4.1" => Ok(P35PrefixFormationOperation::Substitution),
        "P-35.3.2" | "P-35.4.2" => Ok(P35PrefixFormationOperation::Concatenation),
        "P-35.5.1" => Ok(P35PrefixFormationOperation::MixedSubstitutiveAndAdditive),
        _ => Err("P-35 prefix formation operation section is not registered".into()),
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P35PrefixComponent {
    pub text: String,
    pub enclosure: P35PrefixEnclosure,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P35PrefixEnclosure {
    None,
    Round,
    Square,
    Curly,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P35PrefixExpression {
    pub class: P351SubstitutivePrefixClass,
    pub operation: P35PrefixFormationOperation,
    /// Components are stored from the remote end toward the free-valence
    /// end, which is also their citation order in the rendered prefix.
    pub components: Vec<P35PrefixComponent>,
}

impl P35PrefixExpression {
    pub fn render(&self) -> Result<String, String> {
        if self.components.is_empty()
            || self
                .components
                .iter()
                .any(|component| component.text.trim().is_empty())
        {
            return Err("P-35 prefix construction requires nonempty components".into());
        }
        match (self.class, self.operation) {
            // P-35.3.1/.2: a compound prefix uses substitution or
            // concatenation of simple prefix components.
            (
                P351SubstitutivePrefixClass::Compound,
                P35PrefixFormationOperation::Substitution
                | P35PrefixFormationOperation::Concatenation,
            )
            // P-35.4.1/.2: a complex prefix applies the same operations
            // with a compound component, preserved by explicit brackets.
            | (
                P351SubstitutivePrefixClass::Complex,
                P35PrefixFormationOperation::Substitution
                | P35PrefixFormationOperation::Concatenation,
            )
            // P-35.5.1: mixed prefixes explicitly record the combined
            // substitutive/additive construction rather than masquerading as
            // a plain compound prefix.
            | (
                P351SubstitutivePrefixClass::Mixed,
                P35PrefixFormationOperation::MixedSubstitutiveAndAdditive,
            ) => {}
            _ => {
                return Err(
                    "P-35 prefix class is incompatible with the requested formation operation"
                        .into(),
                );
            }
        }

        Ok(self
            .components
            .iter()
            .map(|component| {
                // P-35.4.1-.2/P-35.5.1 together with P-16.5, PDF p. 354:
                // complex and mixed prefixes use successively nested round,
                // square, and curly enclosures. A boolean "bracketed" flag
                // cannot represent the printed nested constructions.
                match component.enclosure {
                    P35PrefixEnclosure::None => component.text.clone(),
                    P35PrefixEnclosure::Round => format!("({})", component.text),
                    P35PrefixEnclosure::Square => format!("[{}]", component.text),
                    P35PrefixEnclosure::Curly => format!("{{{}}}", component.text),
                }
            })
            .collect::<Vec<_>>()
            .join(""))
    }
}

pub fn multiply_p35_prefix(
    prefix: &str,
    class: P351SubstitutivePrefixClass,
    count: usize,
) -> Result<String, String> {
    if prefix.trim().is_empty() || count < 2 {
        return Err(
            "P-35.1 repeated prefixes require a name and multiplicity of at least two".into(),
        );
    }
    match p35_1_multiplier_kind(class) {
        // P-35.1: repeated simple prefixes use the basic numerical series.
        P351MultiplierKind::BasicNumericalTerm => {
            Ok(format!("{}{prefix}", basic_numerical_term(count)?))
        }
        // P-35.1: compound, complex, and mixed prefixes use
        // bis/tris/tetrakis... and retain a bracketed prefix boundary.
        P351MultiplierKind::DerivedMultiplyingTerm => {
            Ok(format!("{}({prefix})", complex_numerical_term(count)?))
        }
    }
}

pub fn multiply_p35_prefix_with_semantics(
    prefix: &str,
    class: P351SubstitutivePrefixClass,
    count: usize,
    semantics: P351MultiplicitySemantics,
) -> Result<String, String> {
    if prefix.trim().is_empty() || count < 2 {
        return Err(
            "P-35.1 repeated prefixes require a name and multiplicity of at least two".into(),
        );
    }
    match p35_1_multiplier_kind_for_semantics(class, semantics)? {
        P351MultiplierKind::BasicNumericalTerm => {
            Ok(format!("{}{prefix}", basic_numerical_term(count)?))
        }
        P351MultiplierKind::DerivedMultiplyingTerm => {
            Ok(format!("{}({prefix})", complex_numerical_term(count)?))
        }
    }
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
pub enum P44ParentSelectionDomain {
    DifferentClasses,
    RingOrRingSystem,
    AcyclicChain,
    CommonRingChainCriteria,
}

pub fn p44_parent_selection_domain(section: &str) -> Result<P44ParentSelectionDomain, String> {
    // P-44.0/P-44.1.3/P-44.1.4/P-44.1.5 route parent-structure selection into class, ring,
    // acyclic-chain, and common criteria layers.
    match section {
        "P-44.0" | "P-44.1.1" | "P-44.1.2" => Ok(P44ParentSelectionDomain::DifferentClasses),
        "P-44.1.3" | "P-44.2" => Ok(P44ParentSelectionDomain::RingOrRingSystem),
        "P-44.1.4" | "P-44.3" => Ok(P44ParentSelectionDomain::AcyclicChain),
        "P-44.1.5" | "P-44.4" => Ok(P44ParentSelectionDomain::CommonRingChainCriteria),
        _ => Err("P-44 parent-selection domain is not registered".into()),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P4412Applicability {
    BetweenDifferentClasses,
    BetweenRingsNotByThisRule,
    PrincipalChainAfterSkeletalReplacementNotByThisRule,
    SameClassRingOverChain,
    ContextMayFavorAlternativeName,
}

pub const P44_1_1_PARENT_CRITERIA: &[ParentCriterion] = &[
    // P-44.1.1: maximize occurrences corresponding to the principal characteristic group or senior
    // parent hydride before later parent-structure criteria and locant criteria are consulted.
    ParentCriterion::PrincipalGroups,
];

pub fn p44_1_1_parent_criteria() -> &'static [ParentCriterion] {
    P44_1_1_PARENT_CRITERIA
}

pub fn p44_1_2_applicability(value: P4412Applicability) -> bool {
    // P-44.1.2: senior atom chooses between parent candidates in different classes; it explicitly
    // does not choose between rings, nor the principal chain after skeletal replacement.
    matches!(
        value,
        P4412Applicability::BetweenDifferentClasses | P4412Applicability::SameClassRingOverChain
    )
}

pub fn p44_1_2_ring_chain_criteria() -> &'static [ParentCriterion] {
    // P-44.1.2 chooses the senior atom/class first. P-44.1.2.2 gives a ring
    // priority over a chain only *within the same class* (and outside linear
    // phanes). Reversing these coordinates would make an O ring outrank an N
    // chain merely because it is cyclic.
    &[ParentCriterion::SeniorHeteroatoms, ParentCriterion::Rings]
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P4421RingCriterion {
    Heterocycle,
    NitrogenRingAtom,
    SeniorNonNitrogenHeteroatom,
    GreaterNumberOfRings,
    GreaterNumberOfSkeletalAtoms,
    GreaterNumberOfHeteroatoms,
    GreaterNumberOfSeniorHeteroatoms,
}

pub const P44_2_1_RING_CRITERIA: &[P4421RingCriterion] = &[
    // P-44.2.1.1-P-44.2.1.8: apply these general ring/ring-system criteria successively after
    // P-44.1 fails to select the parent.
    P4421RingCriterion::Heterocycle,
    P4421RingCriterion::NitrogenRingAtom,
    P4421RingCriterion::SeniorNonNitrogenHeteroatom,
    P4421RingCriterion::GreaterNumberOfRings,
    P4421RingCriterion::GreaterNumberOfSkeletalAtoms,
    P4421RingCriterion::GreaterNumberOfHeteroatoms,
    P4421RingCriterion::GreaterNumberOfSeniorHeteroatoms,
];

pub const P44_2_NON_NITROGEN_HETEROATOM_ORDER: &[u8] = &[
    9, 17, 35, 53, 8, 16, 34, 52, 15, 33, 51, 83, 14, 32, 50, 82, 5, 13, 31, 49, 81,
];
pub const P44_2_ALL_HETEROATOM_ORDER: &[u8] = &[
    9, 17, 35, 53, 8, 16, 34, 52, 7, 15, 33, 51, 83, 14, 32, 50, 82, 5, 13, 31, 49, 81,
];

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P4421RingSeniorityProfile {
    pub name: String,
    pub heteroatoms: Vec<u8>,
    pub ring_count: usize,
    pub skeletal_atoms: usize,
}

impl P4421RingSeniorityProfile {
    pub fn is_heterocycle(&self) -> bool {
        // P-44.2.1.2: a heterocycle has at least one noncarbon ring atom.
        self.heteroatoms.iter().any(|z| *z != 6)
    }

    pub fn has_nitrogen(&self) -> bool {
        // P-44.2.1.3: nitrogen-containing rings outrank non-nitrogen heterocycles at criterion b.
        self.heteroatoms.contains(&7)
    }
}

fn count_by_order(values: &[u8], order: &[u8]) -> Vec<usize> {
    order
        .iter()
        .map(|candidate| values.iter().filter(|value| *value == candidate).count())
        .collect()
}

pub fn p44_2_1_heteroatom_rank(atomic_number: u8, includes_nitrogen: bool) -> Option<usize> {
    // P-44.2.1.4 excludes nitrogen because criterion b already handled it; P-44.2.1.8 includes
    // nitrogen after Te when comparing counts of equally numerous heteroatoms.
    let order = if includes_nitrogen {
        P44_2_ALL_HETEROATOM_ORDER
    } else {
        P44_2_NON_NITROGEN_HETEROATOM_ORDER
    };
    order
        .iter()
        .position(|candidate| *candidate == atomic_number)
}

pub fn compare_p44_2_1_ring_profiles(
    left: &P4421RingSeniorityProfile,
    right: &P4421RingSeniorityProfile,
    criterion: P4421RingCriterion,
) -> Ordering {
    match criterion {
        P4421RingCriterion::Heterocycle => right.is_heterocycle().cmp(&left.is_heterocycle()),
        P4421RingCriterion::NitrogenRingAtom => right.has_nitrogen().cmp(&left.has_nitrogen()),
        P4421RingCriterion::SeniorNonNitrogenHeteroatom => {
            // P-44.2.1.4, PDF p. 373: criterion (c) applies "in the absence
            // of nitrogen" and asks which candidate contains a heteroatom
            // occurring earlier in the stated sequence.  It does not compare
            // the *number* of occurrences of that atom; those counts are
            // deferred to P-44.2.1.7-.8 after ring count, size, and total
            // heteroatom count have been considered.
            if left.has_nitrogen() || right.has_nitrogen() {
                return Ordering::Equal;
            }
            let earliest_rank = |profile: &P4421RingSeniorityProfile| {
                profile
                    .heteroatoms
                    .iter()
                    .filter_map(|atomic_number| p44_2_1_heteroatom_rank(*atomic_number, false))
                    .min()
            };
            earliest_rank(left).cmp(&earliest_rank(right))
        }
        P4421RingCriterion::GreaterNumberOfRings => right.ring_count.cmp(&left.ring_count),
        P4421RingCriterion::GreaterNumberOfSkeletalAtoms => {
            right.skeletal_atoms.cmp(&left.skeletal_atoms)
        }
        P4421RingCriterion::GreaterNumberOfHeteroatoms => {
            right.heteroatoms.len().cmp(&left.heteroatoms.len())
        }
        P4421RingCriterion::GreaterNumberOfSeniorHeteroatoms => {
            count_by_order(&right.heteroatoms, P44_2_ALL_HETEROATOM_ORDER).cmp(&count_by_order(
                &left.heteroatoms,
                P44_2_ALL_HETEROATOM_ORDER,
            ))
        }
    }
}

fn validate_p4421_profile(candidate: &P4421RingSeniorityProfile) -> Result<(), String> {
    if candidate.name.trim().is_empty()
        || candidate.ring_count == 0
        || candidate.skeletal_atoms < 3
        || candidate.heteroatoms.iter().any(|atomic_number| {
            *atomic_number == 6 || p44_2_1_heteroatom_rank(*atomic_number, true).is_none()
        })
        || candidate.heteroatoms.len() > candidate.skeletal_atoms
    {
        return Err(
            "P-44.2.1 profiles require a named ring, positive ring count, and supported noncarbon ring atoms"
                .into(),
        );
    }
    Ok(())
}

pub fn select_p44_2_1_senior_ring<'a>(
    candidates: &'a [P4421RingSeniorityProfile],
) -> Result<&'a P4421RingSeniorityProfile, String> {
    // P-44.2.1.1: apply criteria a-g successively until one ring or ring system remains.
    if candidates.is_empty() {
        return Err("P-44.2.1 ring selection needs candidates".into());
    }
    for candidate in candidates {
        validate_p4421_profile(candidate)?;
    }
    let mut survivors = candidates.iter().collect::<Vec<_>>();
    for criterion in P44_2_1_RING_CRITERIA {
        let best = survivors
            .iter()
            .copied()
            .min_by(|a, b| compare_p44_2_1_ring_profiles(a, b, *criterion))
            .expect("nonempty");
        survivors
            .retain(|candidate| compare_p44_2_1_ring_profiles(candidate, best, *criterion).is_eq());
        if survivors.len() == 1 {
            return Ok(survivors[0]);
        }
    }
    Err("P-44.2.1 criteria leave equivalent ring parents; continue with P-44.2.2/P-44.4".into())
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P4422RingSystemKind {
    Monocycle,
    Spiro,
    CyclicPhane,
    Fused,
    BridgedFused,
    BridgedNonfusedVonBaeyer,
    LinearPhane,
    RingAssembly,
}

/// P-44.2.2.2(a-g): seniority of unlike polycyclic construction types.
/// `Monocycle` is not part of that seven-member list; P-44.2.1 normally
/// separates it from a polycycle by ring count before this rank is used.
pub fn p44_2_2_ring_system_kind_rank(kind: P4422RingSystemKind) -> usize {
    match kind {
        P4422RingSystemKind::Spiro => 0,
        P4422RingSystemKind::CyclicPhane => 1,
        P4422RingSystemKind::Fused => 2,
        P4422RingSystemKind::BridgedFused => 3,
        P4422RingSystemKind::BridgedNonfusedVonBaeyer => 4,
        P4422RingSystemKind::LinearPhane => 5,
        P4422RingSystemKind::RingAssembly => 6,
        P4422RingSystemKind::Monocycle => 7,
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P4422SpecificCriterion {
    RouteToP444,
    GreaterSpiroFusions,
    SaturatedMonocyclicComponentsOnly,
    LowerSpiroAtomLocantsForSaturatedComponents,
    DiscreteComponentsOnly,
    SeniorDiscreteComponentsBySeniorityOrder,
    SeniorDiscreteComponentsByCitationOrder,
    LowerSpiroAtomLocantsInCitationOrder,
    EarlierBasicPhaneSkeleton,
    SeniorAmplificant,
    LowerSuperatomLocantsAllAmplificants,
    LowerSuperatomLocantsAllAmplificantsInCitationOrder,
    LowerLocantsForSeniorAmplificants,
    LowerAttachmentLocantsAsSet,
    LowerAttachmentLocantsInCitationOrder,
    LowerSkeletalReplacementHeteroatomLocantsAnyKind,
    LowerSkeletalReplacementHeteroatomLocantsByOrder,
    LargerIndividualRingComponent,
    GreaterHorizontalRingRow,
    LowerFusionDescriptorLetters,
    LowerFusionDescriptorNumbers,
    SeniorFusedComponent,
    GreaterRingsBeforeBridging,
    GreaterRingAtomsBeforeBridging,
    FewerHeteroatomsBeforeBridging,
    SeniorFusedSystemBeforeBridging,
    LowerBridgeAttachmentLocants,
    LowerBridgeHeteroatomLocantsAnyKind,
    LowerBridgeHeteroatomLocantsByOrder,
    FewerCompositeBridges,
    FewerDependentBridges,
    FewerAtomsInDependentBridges,
    GreaterDivalentBridges,
    LowerIndependentBridgeAttachmentLocants,
    LowerDependentBridgeAttachmentLocants,
    GreaterNoncumulativeDoubleBondsBeforeBridging,
    LowerVonBaeyerDescriptorSet,
    LowerVonBaeyerBridgeAttachmentLocantsAsSet,
    LowerVonBaeyerBridgeAttachmentLocantsInCitationOrder,
    MostAmplificantsBySeniority,
    MaximumSkeletalNodes,
    LowerSuperatomLocantsSeniorAmplificant,
    GreaterSkeletalReplacementHeteroatomsAnyKind,
    GreaterSkeletalReplacementHeteroatomsByOrder,
    RingAssemblyHeterocycle,
    RingAssemblyNitrogen,
    RingAssemblySeniorNonNitrogenHeteroatom,
    RingAssemblyGreaterRings,
    RingAssemblyGreaterAtoms,
    RingAssemblyGreaterHeteroatoms,
    RingAssemblyGreaterSeniorHeteroatoms,
}

pub fn p44_2_2_specific_criteria(kind: P4422RingSystemKind) -> &'static [P4422SpecificCriterion] {
    // P-44.2.2: criteria specific to each ring-system kind are ordered and applied successively.
    match kind {
        P4422RingSystemKind::Monocycle => &[P4422SpecificCriterion::RouteToP444],
        P4422RingSystemKind::Spiro => &[
            P4422SpecificCriterion::GreaterSpiroFusions,
            P4422SpecificCriterion::SaturatedMonocyclicComponentsOnly,
            P4422SpecificCriterion::LowerSpiroAtomLocantsForSaturatedComponents,
            P4422SpecificCriterion::DiscreteComponentsOnly,
            P4422SpecificCriterion::SeniorDiscreteComponentsBySeniorityOrder,
            P4422SpecificCriterion::SeniorDiscreteComponentsByCitationOrder,
            P4422SpecificCriterion::LowerSpiroAtomLocantsInCitationOrder,
        ],
        P4422RingSystemKind::CyclicPhane => &[
            P4422SpecificCriterion::EarlierBasicPhaneSkeleton,
            P4422SpecificCriterion::SeniorAmplificant,
            P4422SpecificCriterion::LowerSuperatomLocantsAllAmplificants,
            P4422SpecificCriterion::LowerSuperatomLocantsAllAmplificantsInCitationOrder,
            P4422SpecificCriterion::LowerLocantsForSeniorAmplificants,
            P4422SpecificCriterion::LowerAttachmentLocantsAsSet,
            P4422SpecificCriterion::LowerAttachmentLocantsInCitationOrder,
            P4422SpecificCriterion::LowerSkeletalReplacementHeteroatomLocantsAnyKind,
            P4422SpecificCriterion::LowerSkeletalReplacementHeteroatomLocantsByOrder,
        ],
        P4422RingSystemKind::Fused => &[
            P4422SpecificCriterion::LargerIndividualRingComponent,
            P4422SpecificCriterion::GreaterHorizontalRingRow,
            P4422SpecificCriterion::LowerFusionDescriptorLetters,
            P4422SpecificCriterion::LowerFusionDescriptorNumbers,
            P4422SpecificCriterion::SeniorFusedComponent,
        ],
        P4422RingSystemKind::BridgedFused => &[
            P4422SpecificCriterion::GreaterRingsBeforeBridging,
            P4422SpecificCriterion::GreaterRingAtomsBeforeBridging,
            P4422SpecificCriterion::FewerHeteroatomsBeforeBridging,
            P4422SpecificCriterion::SeniorFusedSystemBeforeBridging,
            P4422SpecificCriterion::LowerBridgeAttachmentLocants,
            P4422SpecificCriterion::LowerBridgeHeteroatomLocantsAnyKind,
            P4422SpecificCriterion::LowerBridgeHeteroatomLocantsByOrder,
            P4422SpecificCriterion::FewerCompositeBridges,
            P4422SpecificCriterion::FewerDependentBridges,
            P4422SpecificCriterion::FewerAtomsInDependentBridges,
            P4422SpecificCriterion::GreaterDivalentBridges,
            P4422SpecificCriterion::LowerIndependentBridgeAttachmentLocants,
            P4422SpecificCriterion::LowerDependentBridgeAttachmentLocants,
            P4422SpecificCriterion::GreaterNoncumulativeDoubleBondsBeforeBridging,
        ],
        P4422RingSystemKind::BridgedNonfusedVonBaeyer => &[
            P4422SpecificCriterion::LowerVonBaeyerDescriptorSet,
            P4422SpecificCriterion::LowerVonBaeyerBridgeAttachmentLocantsAsSet,
            P4422SpecificCriterion::LowerVonBaeyerBridgeAttachmentLocantsInCitationOrder,
        ],
        P4422RingSystemKind::LinearPhane => &[
            P4422SpecificCriterion::SeniorAmplificant,
            P4422SpecificCriterion::MostAmplificantsBySeniority,
            P4422SpecificCriterion::MaximumSkeletalNodes,
            P4422SpecificCriterion::LowerSuperatomLocantsSeniorAmplificant,
            P4422SpecificCriterion::LowerSuperatomLocantsAllAmplificants,
            P4422SpecificCriterion::LowerSuperatomLocantsAllAmplificantsInCitationOrder,
            P4422SpecificCriterion::LowerAttachmentLocantsAsSet,
            P4422SpecificCriterion::LowerAttachmentLocantsInCitationOrder,
            P4422SpecificCriterion::GreaterSkeletalReplacementHeteroatomsAnyKind,
            P4422SpecificCriterion::GreaterSkeletalReplacementHeteroatomsByOrder,
        ],
        P4422RingSystemKind::RingAssembly => &[
            P4422SpecificCriterion::RingAssemblyHeterocycle,
            P4422SpecificCriterion::RingAssemblyNitrogen,
            P4422SpecificCriterion::RingAssemblySeniorNonNitrogenHeteroatom,
            P4422SpecificCriterion::RingAssemblyGreaterRings,
            P4422SpecificCriterion::RingAssemblyGreaterAtoms,
            P4422SpecificCriterion::RingAssemblyGreaterHeteroatoms,
            P4422SpecificCriterion::RingAssemblyGreaterSeniorHeteroatoms,
        ],
    }
}

/// Common executable record for the ring-system-specific cascade in
/// P-44.2.2.  Fields that do not belong to `kind` remain empty/zero; typed
/// graph constructors fill the fields for their own ring-system family.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub struct P4422CompositeLocant {
    pub primary: usize,
    pub letter: Option<char>,
    pub primes: u8,
    /// Phane locants may carry a locant internal to an amplificant.
    pub secondary: Option<usize>,
}

/// P-44.2.2.2.2(a): basic cyclic-phane skeletons in decreasing seniority.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum P4422CyclicPhaneSkeletonKind {
    Spiro,
    NonfusedBridgedVonBaeyer,
    Monocyclic,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P4422SpecificProfile {
    pub name: String,
    pub kind: P4422RingSystemKind,
    pub general_ring_profile: Option<P4421RingSeniorityProfile>,
    /// P-44.4 profile used when this ring/ring-system is nested as a
    /// discrete spiro component and all earlier component criteria tie.
    pub common_parent_profile: Option<P444CommonProfile>,
    /// P-44.2.2.2.7 compares the rings or ring systems that compose an
    /// assembly, not totals collapsed across the whole assembly.
    pub ring_assembly_components: Vec<P4421RingSeniorityProfile>,
    pub spiro_fusions: usize,
    pub saturated_monocyclic_components_only: bool,
    pub spiro_atom_locants_as_set: Vec<P4422CompositeLocant>,
    pub discrete_components_only: bool,
    /// P-44.2.2.2.1.3(a-b): compare actual component rings/ring systems by
    /// the criteria appropriate to their type, first in decreasing seniority
    /// and then in the order of citation. Opaque integer ranks lose the
    /// chemical rule that made a component senior.
    pub discrete_components_by_seniority: Vec<P4422SpecificProfile>,
    pub discrete_components_in_citation_order: Vec<P4422SpecificProfile>,
    pub spiro_atom_locants_in_citation_order: Vec<P4422CompositeLocant>,
    pub cyclic_phane_skeleton: Option<P4422CyclicPhaneSkeletonKind>,
    /// P-44.2.2.2.2(b) / P-44.2.2.2.6(a-b): amplificants are compared by
    /// the actual P-44.2.1 ring cascade.  An opaque caller-provided scalar
    /// rank cannot preserve the seven ordered criteria or demonstrate which
    /// heteroatom/ring property made an amplificant senior.
    pub amplificant_profiles: Vec<P4421RingSeniorityProfile>,
    pub superatom_locants_all_amplificants: Vec<usize>,
    /// P-44.2.2.2.2(c) and P-44.2.2.2.6(f): after the sorted set ties,
    /// retain the locants in amplificant citation order.
    pub superatom_locants_all_amplificants_in_citation_order: Vec<usize>,
    pub senior_amplificant_locants: Vec<usize>,
    pub attachment_locants_as_set: Vec<P4422CompositeLocant>,
    pub attachment_locants_in_citation_order: Vec<P4422CompositeLocant>,
    pub replacement_atoms: Vec<P444ReplacementAtom>,
    pub decreasing_individual_ring_sizes: Vec<usize>,
    pub horizontal_ring_row_count: usize,
    pub fusion_descriptor_letters: Vec<char>,
    pub fusion_descriptor_numbers: Vec<P4422CompositeLocant>,
    /// P-44.2.2.2.3(e): P-25.8 component names in decreasing seniority.
    pub fused_components_by_seniority: Vec<String>,
    pub rings_before_bridging: usize,
    pub ring_atoms_before_bridging: usize,
    pub heteroatoms_before_bridging: usize,
    /// Full P-44.2.2.2.3 profile of the unbridged fused system. P-44.2.2.2.4
    /// delegates to the complete fused-system cascade, so an opaque scalar
    /// is not an acceptable substitute.
    pub fused_system_before_bridging: Option<Box<P4422SpecificProfile>>,
    pub bridge_attachment_locants: Vec<P4422CompositeLocant>,
    pub bridge_replacement_atoms: Vec<P444ReplacementAtom>,
    pub composite_bridges: usize,
    pub dependent_bridges: usize,
    pub atoms_in_dependent_bridges: usize,
    pub divalent_bridges: usize,
    pub independent_bridge_attachment_locants: Vec<P4422CompositeLocant>,
    pub dependent_bridge_attachment_locants: Vec<P4422CompositeLocant>,
    pub noncumulative_double_bonds_before_bridging: usize,
    pub von_baeyer_descriptor_set: Vec<usize>,
    pub von_baeyer_attachment_locants_as_set: Vec<usize>,
    pub von_baeyer_attachment_locants_in_citation_order: Vec<usize>,
    pub skeletal_nodes: usize,
}

impl P4422SpecificProfile {
    pub fn empty(name: impl Into<String>, kind: P4422RingSystemKind) -> Self {
        Self {
            name: name.into(),
            kind,
            general_ring_profile: None,
            common_parent_profile: None,
            ring_assembly_components: Vec::new(),
            spiro_fusions: 0,
            saturated_monocyclic_components_only: false,
            spiro_atom_locants_as_set: Vec::new(),
            discrete_components_only: false,
            discrete_components_by_seniority: Vec::new(),
            discrete_components_in_citation_order: Vec::new(),
            spiro_atom_locants_in_citation_order: Vec::new(),
            cyclic_phane_skeleton: None,
            amplificant_profiles: Vec::new(),
            superatom_locants_all_amplificants: Vec::new(),
            superatom_locants_all_amplificants_in_citation_order: Vec::new(),
            senior_amplificant_locants: Vec::new(),
            attachment_locants_as_set: Vec::new(),
            attachment_locants_in_citation_order: Vec::new(),
            replacement_atoms: Vec::new(),
            decreasing_individual_ring_sizes: Vec::new(),
            horizontal_ring_row_count: 0,
            fusion_descriptor_letters: Vec::new(),
            fusion_descriptor_numbers: Vec::new(),
            fused_components_by_seniority: Vec::new(),
            rings_before_bridging: 0,
            ring_atoms_before_bridging: 0,
            heteroatoms_before_bridging: 0,
            fused_system_before_bridging: None,
            bridge_attachment_locants: Vec::new(),
            bridge_replacement_atoms: Vec::new(),
            composite_bridges: 0,
            dependent_bridges: 0,
            atoms_in_dependent_bridges: 0,
            divalent_bridges: 0,
            independent_bridge_attachment_locants: Vec::new(),
            dependent_bridge_attachment_locants: Vec::new(),
            noncumulative_double_bonds_before_bridging: 0,
            von_baeyer_descriptor_set: Vec::new(),
            von_baeyer_attachment_locants_as_set: Vec::new(),
            von_baeyer_attachment_locants_in_citation_order: Vec::new(),
            skeletal_nodes: 0,
        }
    }
}

fn p4422_replacement_locants(profile: &[P444ReplacementAtom]) -> Vec<Locant> {
    let mut locants = profile
        .iter()
        .map(|atom| atom.locant.clone())
        .collect::<Vec<_>>();
    locants.sort_by(|left, right| {
        compare_typed_locant_sets(std::slice::from_ref(left), std::slice::from_ref(right))
            .expect("P-44.2.2 replacement atoms require valid typed locants")
    });
    locants
}

fn p4422_replacement_locants_by_order(profile: &[P444ReplacementAtom]) -> Vec<Locant> {
    let mut keyed = profile
        .iter()
        .map(|atom| {
            (
                // P-44.2.2 skeletal-replacement criteria use the full
                // F>Cl>Br>I>O>... sequence, not the shorter acyclic-chain
                // order from P-44.3.
                P44_2_ALL_HETEROATOM_ORDER
                    .iter()
                    .position(|candidate| *candidate == atom.atomic_number)
                    .unwrap_or(usize::MAX),
                atom.locant.clone(),
            )
        })
        .collect::<Vec<_>>();
    keyed.sort_by(|left, right| {
        left.0.cmp(&right.0).then_with(|| {
            compare_typed_locant_sets(
                std::slice::from_ref(&left.1),
                std::slice::from_ref(&right.1),
            )
            .expect("P-44.2.2 replacement atoms require valid typed locants")
        })
    });
    keyed.into_iter().map(|(_, locant)| locant).collect()
}

fn p4422_replacement_count_vector(profile: &[P444ReplacementAtom]) -> Vec<usize> {
    // P-44.2.2.2.6(i) uses the ring-system replacement order, including
    // F, Cl, Br, and I before O. The shorter P-44.3 acyclic-chain list is
    // not applicable to phanes.
    P44_2_ALL_HETEROATOM_ORDER
        .iter()
        .map(|atomic_number| {
            profile
                .iter()
                .filter(|atom| atom.atomic_number == *atomic_number)
                .count()
        })
        .collect()
}

fn p4422_lower_composite_set(
    left: &[P4422CompositeLocant],
    right: &[P4422CompositeLocant],
) -> Ordering {
    let mut left = left.to_vec();
    let mut right = right.to_vec();
    left.sort();
    right.sort();
    left.cmp(&right)
}

fn compare_p4421_profile_cascade(
    left: &P4421RingSeniorityProfile,
    right: &P4421RingSeniorityProfile,
) -> Ordering {
    // P-44.2.2.2.2(b) and P-44.2.2.2.6(a-b) explicitly refer back to
    // P-44.2.1.2-.8.  Do not replace that ordered chemical comparison with
    // a caller-assigned integer or the amplificant spelling.
    P44_2_1_RING_CRITERIA
        .iter()
        .find_map(|criterion| {
            let ordering = compare_p44_2_1_ring_profiles(left, right, *criterion);
            (!ordering.is_eq()).then_some(ordering)
        })
        .unwrap_or(Ordering::Equal)
}

fn p4422_senior_amplificant(profile: &P4422SpecificProfile) -> Option<&P4421RingSeniorityProfile> {
    profile
        .amplificant_profiles
        .iter()
        .min_by(|left, right| compare_p4421_profile_cascade(left, right))
}

fn compare_p44_2_2_profile_cascade(
    left: &P4422SpecificProfile,
    right: &P4422SpecificProfile,
) -> Result<Ordering, String> {
    if left.kind != right.kind {
        return Err("P-44.2.2 nested profiles must have one ring-system kind".into());
    }
    for criterion in p44_2_2_specific_criteria(left.kind) {
        let ordering = compare_p44_2_2_specific_profiles(left, right, *criterion)?;
        if !ordering.is_eq() {
            return Ok(ordering);
        }
    }
    Ok(Ordering::Equal)
}

fn compare_p4422_component_parents(
    left: &P4422SpecificProfile,
    right: &P4422SpecificProfile,
) -> Result<Ordering, String> {
    // P-44.2.2.2.1.3(a-b): "criteria above and below for the appropriate
    // type of ring or ring system" means the ordinary P-44.2.1 cascade,
    // followed by the construction-type hierarchy and then the criteria
    // internal to that type.
    let is_phane = |kind| {
        matches!(
            kind,
            P4422RingSystemKind::CyclicPhane | P4422RingSystemKind::LinearPhane
        )
    };
    if !is_phane(left.kind) && !is_phane(right.kind) {
        let left_general = left
            .general_ring_profile
            .as_ref()
            .ok_or("P-44.2.2.2.1 discrete component lacks its P-44.2.1 profile")?;
        let right_general = right
            .general_ring_profile
            .as_ref()
            .ok_or("P-44.2.2.2.1 discrete component lacks its P-44.2.1 profile")?;
        for criterion in P44_2_1_RING_CRITERIA {
            let ordering = compare_p44_2_1_ring_profiles(left_general, right_general, *criterion);
            if !ordering.is_eq() {
                return Ok(ordering);
            }
        }
    }
    let kind_order =
        p44_2_2_ring_system_kind_rank(left.kind).cmp(&p44_2_2_ring_system_kind_rank(right.kind));
    if !kind_order.is_eq() {
        return Ok(kind_order);
    }
    let specific = compare_p44_2_2_profile_cascade(left, right)?;
    if !specific.is_eq() {
        return Ok(specific);
    }
    match (&left.common_parent_profile, &right.common_parent_profile) {
        (Some(left), Some(right)) => {
            for criterion in P44_4_1_COMMON_CRITERIA {
                let ordering = compare_p44_4_common_profiles(left, right, *criterion);
                if !ordering.is_eq() {
                    return Ok(ordering);
                }
            }
            Ok(Ordering::Equal)
        }
        (None, None) => Ok(Ordering::Equal),
        _ => Err("P-44.2.2.2.1 discrete components require matching P-44.4 profiles".into()),
    }
}

fn compare_p4422_component_sequences(
    left: &[P4422SpecificProfile],
    right: &[P4422SpecificProfile],
) -> Result<Ordering, String> {
    for (left, right) in left.iter().zip(right) {
        let ordering = compare_p4422_component_parents(left, right)?;
        if !ordering.is_eq() {
            return Ok(ordering);
        }
    }
    Ok(left.len().cmp(&right.len()))
}

pub fn compare_p44_2_2_specific_profiles(
    left: &P4422SpecificProfile,
    right: &P4422SpecificProfile,
    criterion: P4422SpecificCriterion,
) -> Result<Ordering, String> {
    if left.kind != right.kind {
        return Err("P-44.2.2 compares candidates within one ring-system kind".into());
    }
    let ordering = match criterion {
        P4422SpecificCriterion::RouteToP444 => Ordering::Equal,
        P4422SpecificCriterion::GreaterSpiroFusions => right.spiro_fusions.cmp(&left.spiro_fusions),
        P4422SpecificCriterion::SaturatedMonocyclicComponentsOnly => right
            .saturated_monocyclic_components_only
            .cmp(&left.saturated_monocyclic_components_only),
        P4422SpecificCriterion::LowerSpiroAtomLocantsForSaturatedComponents => {
            if left.saturated_monocyclic_components_only
                && right.saturated_monocyclic_components_only
            {
                p4422_lower_composite_set(
                    &left.spiro_atom_locants_as_set,
                    &right.spiro_atom_locants_as_set,
                )
            } else {
                Ordering::Equal
            }
        }
        P4422SpecificCriterion::DiscreteComponentsOnly => right
            .discrete_components_only
            .cmp(&left.discrete_components_only),
        P4422SpecificCriterion::SeniorDiscreteComponentsBySeniorityOrder => {
            if left.discrete_components_only && right.discrete_components_only {
                compare_p4422_component_sequences(
                    &left.discrete_components_by_seniority,
                    &right.discrete_components_by_seniority,
                )?
            } else {
                Ordering::Equal
            }
        }
        P4422SpecificCriterion::SeniorDiscreteComponentsByCitationOrder => {
            if left.discrete_components_only && right.discrete_components_only {
                compare_p4422_component_sequences(
                    &left.discrete_components_in_citation_order,
                    &right.discrete_components_in_citation_order,
                )?
            } else {
                Ordering::Equal
            }
        }
        P4422SpecificCriterion::LowerSpiroAtomLocantsInCitationOrder => {
            if left.discrete_components_only && right.discrete_components_only {
                left.spiro_atom_locants_in_citation_order
                    .cmp(&right.spiro_atom_locants_in_citation_order)
            } else {
                Ordering::Equal
            }
        }
        P4422SpecificCriterion::EarlierBasicPhaneSkeleton => {
            match (left.cyclic_phane_skeleton, right.cyclic_phane_skeleton) {
                (Some(left), Some(right)) => left.cmp(&right),
                (Some(_), None) => Ordering::Less,
                (None, Some(_)) => Ordering::Greater,
                (None, None) => Ordering::Equal,
            }
        }
        P4422SpecificCriterion::SeniorAmplificant => {
            match (
                p4422_senior_amplificant(left),
                p4422_senior_amplificant(right),
            ) {
                (Some(left), Some(right)) => compare_p4421_profile_cascade(left, right),
                (Some(_), None) => Ordering::Less,
                (None, Some(_)) => Ordering::Greater,
                (None, None) => Ordering::Equal,
            }
        }
        P4422SpecificCriterion::MostAmplificantsBySeniority => {
            let mut representatives = left
                .amplificant_profiles
                .iter()
                .chain(&right.amplificant_profiles)
                .cloned()
                .collect::<Vec<_>>();
            representatives.sort_by(compare_p4421_profile_cascade);
            representatives
                .dedup_by(|left, right| compare_p4421_profile_cascade(left, right).is_eq());
            let count_vector = |profile: &P4422SpecificProfile| {
                representatives
                    .iter()
                    .map(|representative| {
                        profile
                            .amplificant_profiles
                            .iter()
                            .filter(|candidate| {
                                compare_p4421_profile_cascade(candidate, representative).is_eq()
                            })
                            .count()
                    })
                    .collect::<Vec<_>>()
            };
            count_vector(right).cmp(&count_vector(left))
        }
        P4422SpecificCriterion::LowerSuperatomLocantsAllAmplificants => lower_set(
            &left.superatom_locants_all_amplificants,
            &right.superatom_locants_all_amplificants,
        ),
        P4422SpecificCriterion::LowerSuperatomLocantsAllAmplificantsInCitationOrder => left
            .superatom_locants_all_amplificants_in_citation_order
            .cmp(&right.superatom_locants_all_amplificants_in_citation_order),
        P4422SpecificCriterion::LowerLocantsForSeniorAmplificants
        | P4422SpecificCriterion::LowerSuperatomLocantsSeniorAmplificant => lower_set(
            &left.senior_amplificant_locants,
            &right.senior_amplificant_locants,
        ),
        P4422SpecificCriterion::LowerAttachmentLocantsAsSet => p4422_lower_composite_set(
            &left.attachment_locants_as_set,
            &right.attachment_locants_as_set,
        ),
        P4422SpecificCriterion::LowerAttachmentLocantsInCitationOrder => left
            .attachment_locants_in_citation_order
            .cmp(&right.attachment_locants_in_citation_order),
        P4422SpecificCriterion::LowerSkeletalReplacementHeteroatomLocantsAnyKind => {
            compare_typed_locant_sets(
                &p4422_replacement_locants(&left.replacement_atoms),
                &p4422_replacement_locants(&right.replacement_atoms),
            )
            .expect("P-44.2.2 replacement atoms require valid typed locants")
        }
        P4422SpecificCriterion::LowerSkeletalReplacementHeteroatomLocantsByOrder => {
            compare_p444_locant_sequences(
                &p4422_replacement_locants_by_order(&left.replacement_atoms),
                &p4422_replacement_locants_by_order(&right.replacement_atoms),
            )
        }
        P4422SpecificCriterion::LargerIndividualRingComponent => {
            let mut left_sizes = left.decreasing_individual_ring_sizes.clone();
            let mut right_sizes = right.decreasing_individual_ring_sizes.clone();
            left_sizes.sort_unstable_by(|a, b| b.cmp(a));
            right_sizes.sort_unstable_by(|a, b| b.cmp(a));
            right_sizes.cmp(&left_sizes)
        }
        P4422SpecificCriterion::GreaterHorizontalRingRow => right
            .horizontal_ring_row_count
            .cmp(&left.horizontal_ring_row_count),
        P4422SpecificCriterion::LowerFusionDescriptorLetters => {
            let normalized = |letters: &[char]| {
                let mut letters = letters
                    .iter()
                    .map(|letter| letter.to_ascii_lowercase())
                    .collect::<Vec<_>>();
                letters.sort_unstable();
                letters
            };
            normalized(&left.fusion_descriptor_letters)
                .cmp(&normalized(&right.fusion_descriptor_letters))
        }
        P4422SpecificCriterion::LowerFusionDescriptorNumbers => left
            .fusion_descriptor_numbers
            .cmp(&right.fusion_descriptor_numbers),
        P4422SpecificCriterion::SeniorFusedComponent => left
            .fused_components_by_seniority
            .iter()
            .map(|name| {
                super::advanced::p25_fused_component_seniority_key(name)
                    .expect("validated P-25.8 fused component")
            })
            .cmp(right.fused_components_by_seniority.iter().map(|name| {
                super::advanced::p25_fused_component_seniority_key(name)
                    .expect("validated P-25.8 fused component")
            })),
        P4422SpecificCriterion::GreaterRingsBeforeBridging => {
            right.rings_before_bridging.cmp(&left.rings_before_bridging)
        }
        P4422SpecificCriterion::GreaterRingAtomsBeforeBridging => right
            .ring_atoms_before_bridging
            .cmp(&left.ring_atoms_before_bridging),
        P4422SpecificCriterion::FewerHeteroatomsBeforeBridging => left
            .heteroatoms_before_bridging
            .cmp(&right.heteroatoms_before_bridging),
        P4422SpecificCriterion::SeniorFusedSystemBeforeBridging => {
            match (
                &left.fused_system_before_bridging,
                &right.fused_system_before_bridging,
            ) {
                (Some(left), Some(right)) => compare_p44_2_2_profile_cascade(left, right)?,
                (None, None) => Ordering::Equal,
                (Some(_), None) => Ordering::Less,
                (None, Some(_)) => Ordering::Greater,
            }
        }
        P4422SpecificCriterion::LowerBridgeAttachmentLocants => p4422_lower_composite_set(
            &left.bridge_attachment_locants,
            &right.bridge_attachment_locants,
        ),
        P4422SpecificCriterion::LowerBridgeHeteroatomLocantsAnyKind => compare_typed_locant_sets(
            &p4422_replacement_locants(&left.bridge_replacement_atoms),
            &p4422_replacement_locants(&right.bridge_replacement_atoms),
        )
        .expect("P-44.2.2 bridge replacement atoms require valid typed locants"),
        P4422SpecificCriterion::LowerBridgeHeteroatomLocantsByOrder => {
            compare_p444_locant_sequences(
                &p4422_replacement_locants_by_order(&left.bridge_replacement_atoms),
                &p4422_replacement_locants_by_order(&right.bridge_replacement_atoms),
            )
        }
        P4422SpecificCriterion::FewerCompositeBridges => {
            left.composite_bridges.cmp(&right.composite_bridges)
        }
        P4422SpecificCriterion::FewerDependentBridges => {
            left.dependent_bridges.cmp(&right.dependent_bridges)
        }
        P4422SpecificCriterion::FewerAtomsInDependentBridges => left
            .atoms_in_dependent_bridges
            .cmp(&right.atoms_in_dependent_bridges),
        P4422SpecificCriterion::GreaterDivalentBridges => {
            right.divalent_bridges.cmp(&left.divalent_bridges)
        }
        P4422SpecificCriterion::LowerIndependentBridgeAttachmentLocants => {
            p4422_lower_composite_set(
                &left.independent_bridge_attachment_locants,
                &right.independent_bridge_attachment_locants,
            )
        }
        P4422SpecificCriterion::LowerDependentBridgeAttachmentLocants => p4422_lower_composite_set(
            &left.dependent_bridge_attachment_locants,
            &right.dependent_bridge_attachment_locants,
        ),
        P4422SpecificCriterion::GreaterNoncumulativeDoubleBondsBeforeBridging => right
            .noncumulative_double_bonds_before_bridging
            .cmp(&left.noncumulative_double_bonds_before_bridging),
        P4422SpecificCriterion::LowerVonBaeyerDescriptorSet => {
            // P-44.2.2.2.5 compares descriptor numbers at the first point
            // of difference in citation order. Sorting the values first
            // destroys that order and can reverse the decision.
            left.von_baeyer_descriptor_set
                .cmp(&right.von_baeyer_descriptor_set)
        }
        P4422SpecificCriterion::LowerVonBaeyerBridgeAttachmentLocantsAsSet => lower_set(
            &left.von_baeyer_attachment_locants_as_set,
            &right.von_baeyer_attachment_locants_as_set,
        ),
        P4422SpecificCriterion::LowerVonBaeyerBridgeAttachmentLocantsInCitationOrder => left
            .von_baeyer_attachment_locants_in_citation_order
            .cmp(&right.von_baeyer_attachment_locants_in_citation_order),
        P4422SpecificCriterion::MaximumSkeletalNodes => {
            right.skeletal_nodes.cmp(&left.skeletal_nodes)
        }
        P4422SpecificCriterion::GreaterSkeletalReplacementHeteroatomsAnyKind => right
            .replacement_atoms
            .len()
            .cmp(&left.replacement_atoms.len()),
        P4422SpecificCriterion::GreaterSkeletalReplacementHeteroatomsByOrder => {
            p4422_replacement_count_vector(&right.replacement_atoms)
                .cmp(&p4422_replacement_count_vector(&left.replacement_atoms))
        }
        P4422SpecificCriterion::RingAssemblyHeterocycle
        | P4422SpecificCriterion::RingAssemblyNitrogen
        | P4422SpecificCriterion::RingAssemblySeniorNonNitrogenHeteroatom
        | P4422SpecificCriterion::RingAssemblyGreaterRings
        | P4422SpecificCriterion::RingAssemblyGreaterAtoms
        | P4422SpecificCriterion::RingAssemblyGreaterHeteroatoms
        | P4422SpecificCriterion::RingAssemblyGreaterSeniorHeteroatoms => {
            let general_criterion = match criterion {
                P4422SpecificCriterion::RingAssemblyHeterocycle => P4421RingCriterion::Heterocycle,
                P4422SpecificCriterion::RingAssemblyNitrogen => {
                    P4421RingCriterion::NitrogenRingAtom
                }
                P4422SpecificCriterion::RingAssemblySeniorNonNitrogenHeteroatom => {
                    P4421RingCriterion::SeniorNonNitrogenHeteroatom
                }
                P4422SpecificCriterion::RingAssemblyGreaterRings => {
                    P4421RingCriterion::GreaterNumberOfRings
                }
                P4422SpecificCriterion::RingAssemblyGreaterAtoms => {
                    P4421RingCriterion::GreaterNumberOfSkeletalAtoms
                }
                P4422SpecificCriterion::RingAssemblyGreaterHeteroatoms => {
                    P4421RingCriterion::GreaterNumberOfHeteroatoms
                }
                P4422SpecificCriterion::RingAssemblyGreaterSeniorHeteroatoms => {
                    P4421RingCriterion::GreaterNumberOfSeniorHeteroatoms
                }
                _ => unreachable!(),
            };
            // P-44.2.2.2.7.1-.7 compares properties per component ring or
            // ring system.  Its biquinoline/terpyridine example is reversed
            // by aggregate totals, because two quinoline components each
            // contain two rings whereas each of three pyridines contains one.
            let ordered_components = |profile: &P4422SpecificProfile| {
                let mut components = profile
                    .ring_assembly_components
                    .iter()
                    .cloned()
                    .collect::<Vec<_>>();
                components.sort_by(|left, right| {
                    compare_p44_2_1_ring_profiles(left, right, general_criterion)
                });
                components
            };
            let left_components = ordered_components(left);
            let right_components = ordered_components(right);
            left_components
                .iter()
                .zip(&right_components)
                .find_map(|(left, right)| {
                    let ordering = compare_p44_2_1_ring_profiles(left, right, general_criterion);
                    (!ordering.is_eq()).then_some(ordering)
                })
                .unwrap_or(Ordering::Equal)
        }
    };
    Ok(ordering)
}

fn validate_p4422_profile(candidate: &P4422SpecificProfile) -> Result<(), String> {
    if candidate.name.trim().is_empty() {
        return Err("P-44.2.2 ring-system candidate name cannot be empty".into());
    }
    if let Some(general) = &candidate.general_ring_profile {
        validate_p4421_profile(general)?;
    }
    for amplificant in &candidate.amplificant_profiles {
        validate_p4421_profile(amplificant)?;
    }
    for component in &candidate.ring_assembly_components {
        validate_p4421_profile(component)?;
    }
    if !matches!(
        candidate.kind,
        P4422RingSystemKind::CyclicPhane | P4422RingSystemKind::LinearPhane
    ) && candidate.general_ring_profile.is_none()
    {
        return Err("P-44.2.2 ordinary ring systems require the preceding P-44.2.1 profile".into());
    }
    let valid_composite_locant = |locant: &P4422CompositeLocant| {
        locant.primary > 0
            && locant.secondary.is_none_or(|secondary| secondary > 0)
            && locant
                .letter
                .is_none_or(|letter| letter.is_ascii_alphabetic())
    };
    let composite_locants = candidate
        .spiro_atom_locants_as_set
        .iter()
        .chain(&candidate.spiro_atom_locants_in_citation_order)
        .chain(&candidate.attachment_locants_as_set)
        .chain(&candidate.attachment_locants_in_citation_order)
        .chain(&candidate.fusion_descriptor_numbers)
        .chain(&candidate.bridge_attachment_locants)
        .chain(&candidate.independent_bridge_attachment_locants)
        .chain(&candidate.dependent_bridge_attachment_locants);
    if composite_locants
        .into_iter()
        .any(|locant| !valid_composite_locant(locant))
    {
        return Err("P-44.2.2 composite locants must be positive P-14 locants".into());
    }
    for atom in candidate
        .replacement_atoms
        .iter()
        .chain(&candidate.bridge_replacement_atoms)
    {
        compare_typed_locant_sets(
            std::slice::from_ref(&atom.locant),
            std::slice::from_ref(&atom.locant),
        )?;
        if !P44_2_ALL_HETEROATOM_ORDER.contains(&atom.atomic_number) {
            return Err(
                "P-44.2.2 replacement atom is outside the printed seniority sequence".into(),
            );
        }
    }
    match candidate.kind {
        P4422RingSystemKind::Monocycle => {
            if candidate.general_ring_profile.is_none() {
                return Err("P-44.2.2.1 monocycle requires its P-44.2.1 profile".into());
            }
        }
        P4422RingSystemKind::Spiro => {
            if candidate.spiro_fusions == 0 {
                return Err("P-44.2.2.2.1 spiro system requires at least one spiro fusion".into());
            }
            if candidate.discrete_components_only {
                if candidate.discrete_components_by_seniority.len() != candidate.spiro_fusions + 1
                    || candidate.discrete_components_in_citation_order.len()
                        != candidate.discrete_components_by_seniority.len()
                {
                    return Err(
                        "P-44.2.2.2.1.3 discrete spiro systems require one more complete component than spiro fusions, in both seniority and citation order"
                            .into(),
                    );
                }
                for component in candidate
                    .discrete_components_by_seniority
                    .iter()
                    .chain(&candidate.discrete_components_in_citation_order)
                {
                    validate_p4422_profile(component)?;
                    let Some(common) = component.common_parent_profile.as_ref() else {
                        return Err(
                            "P-44.2.2.2.1.3 discrete components require their P-44.4 profiles"
                                .into(),
                        );
                    };
                    if common.name != component.name {
                        return Err(
                            "P-44.2.2.2.1.3 component and P-44.4 profile names must identify the same ring system"
                                .into(),
                        );
                    }
                    select_p44_4_common_parent(std::slice::from_ref(common))?;
                }
                let component_names = |components: &[P4422SpecificProfile]| {
                    let mut names = components
                        .iter()
                        .map(|component| component.name.clone())
                        .collect::<Vec<_>>();
                    names.sort_unstable();
                    names
                };
                if component_names(&candidate.discrete_components_by_seniority)
                    != component_names(&candidate.discrete_components_in_citation_order)
                {
                    return Err(
                        "P-44.2.2.2.1.3 seniority and citation sequences must contain the same discrete components"
                            .into(),
                    );
                }
                for pair in candidate.discrete_components_by_seniority.windows(2) {
                    if compare_p4422_component_parents(&pair[0], &pair[1])?.is_gt() {
                        return Err(
                            "P-44.2.2.2.1.3 components must be supplied in decreasing seniority"
                                .into(),
                        );
                    }
                }
            }
        }
        P4422RingSystemKind::CyclicPhane => {
            if candidate.cyclic_phane_skeleton.is_none()
                || candidate.amplificant_profiles.is_empty()
            {
                return Err(
                    "P-44.2.2.2.2 cyclic phane requires a typed basic skeleton and amplificant profile"
                        .into(),
                );
            }
        }
        P4422RingSystemKind::Fused => {
            if candidate.decreasing_individual_ring_sizes.len() < 2
                || candidate
                    .decreasing_individual_ring_sizes
                    .iter()
                    .any(|size| *size < 3)
            {
                return Err(
                    "P-44.2.2.2.3 fused system requires the complete individual-ring size list"
                        .into(),
                );
            }
            if candidate.fused_components_by_seniority.is_empty()
                || candidate
                    .fused_components_by_seniority
                    .iter()
                    .any(|name| super::advanced::p25_fused_component_seniority_key(name).is_none())
            {
                return Err(
                    "P-44.2.2.2.3 fused system requires recognized P-25.8 component names".into(),
                );
            }
            let keys = candidate
                .fused_components_by_seniority
                .iter()
                .map(|name| {
                    super::advanced::p25_fused_component_seniority_key(name).expect("checked above")
                })
                .collect::<Vec<_>>();
            if keys.windows(2).any(|pair| pair[0] > pair[1]) {
                return Err(
                    "P-44.2.2.2.3 fused components must be supplied in decreasing P-25.8 seniority"
                        .into(),
                );
            }
        }
        P4422RingSystemKind::BridgedFused => {
            let Some(unbridged) = candidate.fused_system_before_bridging.as_deref() else {
                return Err(
                    "P-44.2.2.2.4 bridged fused system requires its unbridged fused profile".into(),
                );
            };
            if unbridged.kind != P4422RingSystemKind::Fused {
                return Err("P-44.2.2.2.4 unbridged parent must be a fused-system profile".into());
            }
            validate_p4422_profile(unbridged)?;
        }
        P4422RingSystemKind::BridgedNonfusedVonBaeyer => {
            if candidate.von_baeyer_descriptor_set.is_empty() {
                return Err(
                    "P-44.2.2.2.5 nonfused bridged system requires its von Baeyer descriptor"
                        .into(),
                );
            }
        }
        P4422RingSystemKind::LinearPhane => {
            if candidate.amplificant_profiles.is_empty() || candidate.skeletal_nodes == 0 {
                return Err(
                    "P-44.2.2.2.6 linear phane requires amplificant profiles and skeletal nodes"
                        .into(),
                );
            }
        }
        P4422RingSystemKind::RingAssembly => {
            if candidate.general_ring_profile.is_none()
                || candidate.ring_assembly_components.len() < 2
            {
                return Err(
                    "P-44.2.2.2.7 ring assembly requires its aggregate profile and at least two component ring profiles"
                        .into(),
                );
            }
            let general = candidate
                .general_ring_profile
                .as_ref()
                .expect("checked above");
            let component_ring_count = candidate
                .ring_assembly_components
                .iter()
                .map(|component| component.ring_count)
                .sum::<usize>();
            let component_atom_count = candidate
                .ring_assembly_components
                .iter()
                .map(|component| component.skeletal_atoms)
                .sum::<usize>();
            let mut component_heteroatoms = candidate
                .ring_assembly_components
                .iter()
                .flat_map(|component| component.heteroatoms.iter().copied())
                .collect::<Vec<_>>();
            let mut aggregate_heteroatoms = general.heteroatoms.clone();
            component_heteroatoms.sort_unstable();
            aggregate_heteroatoms.sort_unstable();
            if general.ring_count != component_ring_count
                || general.skeletal_atoms != component_atom_count
                || aggregate_heteroatoms != component_heteroatoms
            {
                return Err(
                    "P-44.2.2.2.7 aggregate ring-assembly profile must equal the sum of its component ring profiles"
                        .into(),
                );
            }
        }
    }
    Ok(())
}

pub fn select_p44_2_2_senior_ring_system<'a>(
    candidates: &'a [P4422SpecificProfile],
) -> Result<&'a P4422SpecificProfile, String> {
    if candidates.is_empty() {
        return Err("P-44.2.2 ring-system selection needs candidates".into());
    }
    for candidate in candidates {
        validate_p4422_profile(candidate)?;
    }
    let mut survivors = candidates.iter().collect::<Vec<_>>();

    // P-44.2.1 precedes both the construction-type hierarchy and criteria
    // internal to one ordinary ring-system type. Cyclic and linear phanes
    // are explicitly excluded, so a comparison involving a phane proceeds
    // to the P-44.2.2.2 type list without fabricating a P-44.2.1 score.
    let is_phane = |kind| {
        matches!(
            kind,
            P4422RingSystemKind::CyclicPhane | P4422RingSystemKind::LinearPhane
        )
    };
    if survivors.iter().all(|candidate| !is_phane(candidate.kind)) {
        for criterion in P44_2_1_RING_CRITERIA {
            let profiles = survivors
                .iter()
                .map(|candidate| {
                    candidate
                        .general_ring_profile
                        .as_ref()
                        .ok_or("P-44.2.2 candidate lacks its preceding P-44.2.1 profile")
                })
                .collect::<Result<Vec<_>, _>>()?;
            let best_index = profiles
                .iter()
                .enumerate()
                .min_by(|(_, left), (_, right)| {
                    compare_p44_2_1_ring_profiles(left, right, *criterion)
                })
                .map(|(index, _)| index)
                .expect("nonempty");
            let best = profiles[best_index].clone();
            drop(profiles);
            survivors.retain(|candidate| {
                compare_p44_2_1_ring_profiles(
                    candidate
                        .general_ring_profile
                        .as_ref()
                        .expect("validated above"),
                    &best,
                    *criterion,
                )
                .is_eq()
            });
            if survivors.len() == 1 {
                return Ok(survivors[0]);
            }
        }
    }

    // P-44.2.2.2: unlike polycyclic types are compared before the criteria
    // internal to one type.  The old API rejected mixed candidates and thus
    // could never execute the printed spiro > cyclic phane > fused > bridged
    // fused > nonfused bridged > linear phane > ring assembly hierarchy.
    let best_kind_rank = survivors
        .iter()
        .map(|candidate| p44_2_2_ring_system_kind_rank(candidate.kind))
        .min()
        .expect("nonempty");
    survivors.retain(|candidate| p44_2_2_ring_system_kind_rank(candidate.kind) == best_kind_rank);
    if survivors.len() == 1 {
        return Ok(survivors[0]);
    }

    let kind = survivors[0].kind;
    for criterion in p44_2_2_specific_criteria(kind) {
        let mut best = survivors[0];
        for candidate in &survivors[1..] {
            if compare_p44_2_2_specific_profiles(candidate, best, *criterion)?.is_lt() {
                best = candidate;
            }
        }
        let mut retained = Vec::new();
        for candidate in survivors {
            if compare_p44_2_2_specific_profiles(candidate, best, *criterion)?.is_eq() {
                retained.push(candidate);
            }
        }
        survivors = retained;
        if survivors.len() == 1 {
            return Ok(survivors[0]);
        }
    }
    Err("P-44.2.2 criteria leave equivalent ring systems; continue with P-44.4".into())
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P443PrincipalChainCriterion {
    GreaterAcyclicHeteroatoms,
    GreaterSkeletalAtoms,
    GreaterMostSeniorAcyclicHeteroatoms,
}

pub const P44_3_CHAIN_CRITERIA: &[P443PrincipalChainCriterion] = &[
    // P-44.3.1-P-44.3.3: acyclic-chain selection maximizes heteroatoms, then chain length, then
    // the count of the most senior acyclic heteroatom.
    P443PrincipalChainCriterion::GreaterAcyclicHeteroatoms,
    P443PrincipalChainCriterion::GreaterSkeletalAtoms,
    P443PrincipalChainCriterion::GreaterMostSeniorAcyclicHeteroatoms,
];

pub const P44_3_ACYCLIC_HETEROATOM_ORDER: &[u8] = &[
    8, 16, 34, 52, 7, 15, 33, 51, 83, 14, 32, 50, 82, 5, 13, 31, 49, 81,
];

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P443PrincipalChainProfile {
    pub name: String,
    pub heteroatoms: Vec<u8>,
    pub skeletal_atoms: usize,
}

pub fn p44_3_acyclic_heteroatom_rank(atomic_number: u8) -> Option<usize> {
    // P-44.3.3: O>S>Se>Te>N>P>As>Sb>Bi>Si>Ge>Sn>Pb>B>Al>Ga>In>Tl.
    P44_3_ACYCLIC_HETEROATOM_ORDER
        .iter()
        .position(|candidate| *candidate == atomic_number)
}

pub fn compare_p44_3_principal_chain_profiles(
    left: &P443PrincipalChainProfile,
    right: &P443PrincipalChainProfile,
    criterion: P443PrincipalChainCriterion,
) -> Ordering {
    match criterion {
        P443PrincipalChainCriterion::GreaterAcyclicHeteroatoms => {
            right.heteroatoms.len().cmp(&left.heteroatoms.len())
        }
        P443PrincipalChainCriterion::GreaterSkeletalAtoms => {
            right.skeletal_atoms.cmp(&left.skeletal_atoms)
        }
        P443PrincipalChainCriterion::GreaterMostSeniorAcyclicHeteroatoms => {
            count_by_order(&right.heteroatoms, P44_3_ACYCLIC_HETEROATOM_ORDER).cmp(&count_by_order(
                &left.heteroatoms,
                P44_3_ACYCLIC_HETEROATOM_ORDER,
            ))
        }
    }
}

pub fn select_p44_3_principal_chain<'a>(
    candidates: &'a [P443PrincipalChainProfile],
) -> Result<&'a P443PrincipalChainProfile, String> {
    // P-44.3: apply principal-chain criteria successively before common P-44.4 criteria.
    if candidates.is_empty() {
        return Err("P-44.3 principal-chain selection needs candidates".into());
    }
    for candidate in candidates {
        if candidate.name.trim().is_empty()
            || candidate.skeletal_atoms == 0
            || candidate.heteroatoms.len() > candidate.skeletal_atoms
            || candidate
                .heteroatoms
                .iter()
                .any(|atomic_number| p44_3_acyclic_heteroatom_rank(*atomic_number).is_none())
        {
            return Err(
                "P-44.3 principal-chain profiles require a name, skeletal atoms, and source-listed acyclic heteroatoms"
                    .into(),
            );
        }
    }
    let mut survivors = candidates.iter().collect::<Vec<_>>();
    for criterion in P44_3_CHAIN_CRITERIA {
        let best = survivors
            .iter()
            .copied()
            .min_by(|a, b| compare_p44_3_principal_chain_profiles(a, b, *criterion))
            .expect("nonempty");
        survivors.retain(|candidate| {
            compare_p44_3_principal_chain_profiles(candidate, best, *criterion).is_eq()
        });
        if survivors.len() == 1 {
            return Ok(survivors[0]);
        }
    }
    Err("P-44.3 criteria leave equivalent principal chains; continue with P-44.4".into())
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P444CommonCriterion {
    GreaterMultipleBonds,
    GreaterDoubleBonds,
    NonstandardBondingAtoms,
    LowestIndicatedHydrogenLocants,
    LowestSkeletalReplacementHeteroatomLocantsAsSet,
    LowestSkeletalReplacementHeteroatomLocantsByOrder,
    LowestFusionCarbonLocants,
    LowestSuffixLocants,
    LowestAttachmentLocants,
    LowestHydrogenationChangeLocants,
    IsotopicModification,
    StereogenicUnits,
}

pub const P44_4_1_COMMON_CRITERIA: &[P444CommonCriterion] = &[
    // P-44.4.1.1-P-44.4.1.12: common criteria for rings, ring systems, and acyclic chains.
    P444CommonCriterion::GreaterMultipleBonds,
    P444CommonCriterion::GreaterDoubleBonds,
    P444CommonCriterion::NonstandardBondingAtoms,
    P444CommonCriterion::LowestIndicatedHydrogenLocants,
    P444CommonCriterion::LowestSkeletalReplacementHeteroatomLocantsAsSet,
    P444CommonCriterion::LowestSkeletalReplacementHeteroatomLocantsByOrder,
    P444CommonCriterion::LowestFusionCarbonLocants,
    P444CommonCriterion::LowestSuffixLocants,
    P444CommonCriterion::LowestAttachmentLocants,
    P444CommonCriterion::LowestHydrogenationChangeLocants,
    P444CommonCriterion::IsotopicModification,
    P444CommonCriterion::StereogenicUnits,
];

pub fn p44_4_1_common_criteria() -> &'static [P444CommonCriterion] {
    P44_4_1_COMMON_CRITERIA
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P444NonstandardBondingAtom {
    pub locant: Locant,
    pub bonding_number: u8,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P444ReplacementAtom {
    pub locant: Locant,
    pub atomic_number: u8,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P444IsotopicUnit {
    pub locant: Locant,
    pub atomic_number: u8,
    pub mass_number: u16,
    /// Identity of an isotopically modified group. Every nuclide belonging
    /// to the same group shares one nonzero id; `None` denotes one modified
    /// atom of the candidate parent.
    ///
    /// P-44.4.1.11.1 counts modified *atoms or groups*, whereas
    /// P-44.4.1.11.2-.3 count nuclides. A boolean loses that distinction
    /// when one modified group contains more than one nuclide.
    pub modified_group: Option<usize>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P444StereoDescriptor {
    E,
    Z,
    /// P-44.4.1.12.1 treats cis/trans descriptors by the same parent-
    /// selection rule as Z/E. `Cis` therefore belongs to the senior (Z)
    /// class, while `Trans` belongs to the E class.
    Cis,
    Trans,
    LowerR,
    LowerS,
    R,
    S,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P444StereogenicUnit {
    pub locant: Locant,
    pub descriptor: P444StereoDescriptor,
}

/// Executable data required by the complete P-44.4 common parent cascade.
///
/// This profile is intentionally independent of a particular parent grammar:
/// ring, chain, functional-parent, and substituent-parent candidate generators
/// can all derive it from the same graph and then use the same ordered rules.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P444CommonProfile {
    pub name: String,
    pub multiple_bonds: usize,
    pub double_bonds: usize,
    pub nonstandard_bonding_atoms: Vec<P444NonstandardBondingAtom>,
    pub indicated_hydrogen_locants: Vec<Locant>,
    pub replacement_atoms: Vec<P444ReplacementAtom>,
    pub fusion_carbon_locants: Vec<Locant>,
    pub suffix_locants: Vec<Locant>,
    pub attachment_locants: Vec<Locant>,
    /// Locants of all `ene`/`yne` endings considered as one set under
    /// P-44.4.1.10.1.
    pub hydrogenation_change_locants: Vec<Locant>,
    /// The second P-44.4.1.10.1 comparison considers only `ene` endings.
    pub ene_locants: Vec<Locant>,
    /// P-44.4.1.10.2 is a separate numbering comparison: these are the
    /// locants introduced by additive `hydro` and subtractive `dehydro`
    /// operations under P-31.2.  They must not be merged with ene/yne
    /// locants merely because both describe a change in hydrogenation.
    pub hydro_dehydro_locants: Vec<Locant>,
    /// P-31.2.1 cites `dehydro` before `hydro`; after the complete
    /// hydro/dehydro locant set ties, compare the dehydro locants first.
    pub dehydro_locants: Vec<Locant>,
    pub isotopic_units: Vec<P444IsotopicUnit>,
    pub stereogenic_units: Vec<P444StereogenicUnit>,
    /// P-44.4.1.12.2 / CIP sequence rules 4 and 5: ordered `like`/`unlike`
    /// relationships for the stereogenic comparisons that generated this
    /// candidate. `true` is like (`l`) and is senior to `false` (`u`).
    ///
    /// This is intentionally explicit: the complete CIP relationship cannot
    /// in general be reconstructed from a flat list of final R/S labels.
    /// Simple profiles may leave it empty, in which case adjacent R/S labels
    /// supply the relationship for the elementary examples in P-44.4.1.12.2.
    pub cip_like_sequence: Vec<bool>,
}

fn compare_p444_locant_sets(left: &[Locant], right: &[Locant]) -> Ordering {
    compare_typed_locant_sets(left, right)
        .expect("P-44.4 profiles require valid typed P-14 locants")
}

fn compare_p444_locant_sequences(left: &[Locant], right: &[Locant]) -> Ordering {
    left.iter()
        .zip(right)
        .find_map(|(left, right)| {
            let ordering =
                compare_p444_locant_sets(std::slice::from_ref(left), std::slice::from_ref(right));
            (!ordering.is_eq()).then_some(ordering)
        })
        .unwrap_or_else(|| left.len().cmp(&right.len()))
}

fn sort_p444_locants(locants: &mut [Locant]) {
    locants.sort_by(|left, right| {
        compare_p444_locant_sets(std::slice::from_ref(left), std::slice::from_ref(right))
    });
}

fn compare_p444_nonstandard_bonding_numbers(
    left: &P444CommonProfile,
    right: &P444CommonProfile,
) -> Ordering {
    // P-44.4.1.3.1 first maximizes the number of nonstandard-bonding
    // skeletal atoms.  Only after that count ties may a higher lambda value
    // decide.  Comparing lambda classes first would incorrectly make one
    // lambda-6 atom senior to two lambda-4 atoms.
    let by_atom_count = right
        .nonstandard_bonding_atoms
        .len()
        .cmp(&left.nonstandard_bonding_atoms.len());
    if !by_atom_count.is_eq() {
        return by_atom_count;
    }
    let mut bonding_numbers = left
        .nonstandard_bonding_atoms
        .iter()
        .chain(&right.nonstandard_bonding_atoms)
        .map(|atom| atom.bonding_number)
        .collect::<Vec<_>>();
    bonding_numbers.sort_unstable_by(|a, b| b.cmp(a));
    bonding_numbers.dedup();
    for bonding_number in bonding_numbers {
        let left_count = left
            .nonstandard_bonding_atoms
            .iter()
            .filter(|atom| atom.bonding_number == bonding_number)
            .count();
        let right_count = right
            .nonstandard_bonding_atoms
            .iter()
            .filter(|atom| atom.bonding_number == bonding_number)
            .count();
        let ordering = right_count.cmp(&left_count);
        if !ordering.is_eq() {
            return ordering;
        }
    }
    // P-44.4.1.3: after number and bonding-number class, compare the
    // complete locant set, then prefer the higher bonding number at the
    // first locant where the candidates differ.
    let mut left_by_locant = left
        .nonstandard_bonding_atoms
        .iter()
        .map(|atom| (atom.locant.clone(), std::cmp::Reverse(atom.bonding_number)))
        .collect::<Vec<_>>();
    let mut right_by_locant = right
        .nonstandard_bonding_atoms
        .iter()
        .map(|atom| (atom.locant.clone(), std::cmp::Reverse(atom.bonding_number)))
        .collect::<Vec<_>>();
    let compare_entry = |left: &(Locant, std::cmp::Reverse<u8>),
                         right: &(Locant, std::cmp::Reverse<u8>)| {
        compare_p444_locant_sets(
            std::slice::from_ref(&left.0),
            std::slice::from_ref(&right.0),
        )
        .then_with(|| left.1.cmp(&right.1))
    };
    left_by_locant.sort_by(compare_entry);
    right_by_locant.sort_by(compare_entry);
    left_by_locant
        .iter()
        .zip(&right_by_locant)
        .find_map(|(left, right)| {
            let ordering = compare_entry(left, right);
            (!ordering.is_eq()).then_some(ordering)
        })
        .unwrap_or_else(|| left_by_locant.len().cmp(&right_by_locant.len()))
}

fn p444_replacement_locants(profile: &P444CommonProfile) -> Vec<Locant> {
    let mut locants = profile
        .replacement_atoms
        .iter()
        .map(|atom| atom.locant.clone())
        .collect::<Vec<_>>();
    sort_p444_locants(&mut locants);
    locants
}

fn p444_replacement_locants_by_order(profile: &P444CommonProfile) -> Vec<Locant> {
    let mut keyed = profile
        .replacement_atoms
        .iter()
        .map(|atom| {
            (
                // P-44.4.1.6 explicitly begins F>Cl>Br>I before O; using
                // the P-44.3 acyclic order silently demoted every halogen.
                P44_2_ALL_HETEROATOM_ORDER
                    .iter()
                    .position(|candidate| *candidate == atom.atomic_number)
                    .unwrap_or(usize::MAX),
                atom.locant.clone(),
            )
        })
        .collect::<Vec<_>>();
    keyed.sort_by(|left, right| {
        left.0.cmp(&right.0).then_with(|| {
            compare_p444_locant_sets(
                std::slice::from_ref(&left.1),
                std::slice::from_ref(&right.1),
            )
        })
    });
    keyed.into_iter().map(|(_, locant)| locant).collect()
}

fn compare_p444_isotopic_profiles(left: &P444CommonProfile, right: &P444CommonProfile) -> Ordering {
    // P-44.4.1.11 delegates isotope seniority to the ordered P-8 cascade:
    // amount of isotopic modification, nuclides of higher atomic number,
    // nuclides of higher mass number, then the corresponding lowest locants.
    let modified_atom_or_group_count = |profile: &P444CommonProfile| {
        let modified_atoms = profile
            .isotopic_units
            .iter()
            .filter(|unit| unit.modified_group.is_none())
            .count();
        let modified_groups = profile
            .isotopic_units
            .iter()
            .filter_map(|unit| unit.modified_group)
            .collect::<std::collections::HashSet<_>>()
            .len();
        modified_atoms + modified_groups
    };
    let ordering = modified_atom_or_group_count(right).cmp(&modified_atom_or_group_count(left));
    if !ordering.is_eq() {
        return ordering;
    }

    let mut atomic_numbers = left
        .isotopic_units
        .iter()
        .chain(&right.isotopic_units)
        .map(|unit| unit.atomic_number)
        .collect::<Vec<_>>();
    atomic_numbers.sort_unstable_by(|a, b| b.cmp(a));
    atomic_numbers.dedup();
    for atomic_number in &atomic_numbers {
        let left_count = left
            .isotopic_units
            .iter()
            .filter(|unit| unit.atomic_number == *atomic_number)
            .count();
        let right_count = right
            .isotopic_units
            .iter()
            .filter(|unit| unit.atomic_number == *atomic_number)
            .count();
        let ordering = right_count.cmp(&left_count);
        if !ordering.is_eq() {
            return ordering;
        }
    }

    let mut nuclides = left
        .isotopic_units
        .iter()
        .chain(&right.isotopic_units)
        .map(|unit| (unit.atomic_number, unit.mass_number))
        .collect::<Vec<_>>();
    nuclides.sort_unstable_by(|a, b| b.cmp(a));
    nuclides.dedup();
    for nuclide in &nuclides {
        let left_count = left
            .isotopic_units
            .iter()
            .filter(|unit| (unit.atomic_number, unit.mass_number) == *nuclide)
            .count();
        let right_count = right
            .isotopic_units
            .iter()
            .filter(|unit| (unit.atomic_number, unit.mass_number) == *nuclide)
            .count();
        let ordering = right_count.cmp(&left_count);
        if !ordering.is_eq() {
            return ordering;
        }
    }

    // P-44.4.1.11.4 assigns locants to modified atoms or groups, not to
    // every nuclide inside one group. Keep each parent atom and each group
    // identity once at this stage.
    let modified_atom_or_group_locants = |profile: &P444CommonProfile| {
        let mut seen_groups = std::collections::HashSet::new();
        profile
            .isotopic_units
            .iter()
            .filter_map(|unit| match unit.modified_group {
                None => Some(unit.locant.clone()),
                Some(group) => seen_groups.insert(group).then_some(unit.locant.clone()),
            })
            .collect::<Vec<_>>()
    };
    let mut left_all = modified_atom_or_group_locants(left);
    let mut right_all = modified_atom_or_group_locants(right);
    sort_p444_locants(&mut left_all);
    sort_p444_locants(&mut right_all);
    let ordering = compare_p444_locant_sequences(&left_all, &right_all);
    if !ordering.is_eq() {
        return ordering;
    }

    for atomic_number in atomic_numbers {
        let mut left_locants = left
            .isotopic_units
            .iter()
            .filter_map(|unit| (unit.atomic_number == atomic_number).then_some(unit.locant.clone()))
            .collect::<Vec<_>>();
        let mut right_locants = right
            .isotopic_units
            .iter()
            .filter_map(|unit| (unit.atomic_number == atomic_number).then_some(unit.locant.clone()))
            .collect::<Vec<_>>();
        sort_p444_locants(&mut left_locants);
        sort_p444_locants(&mut right_locants);
        let ordering = compare_p444_locant_sequences(&left_locants, &right_locants);
        if !ordering.is_eq() {
            return ordering;
        }
    }
    for (atomic_number, mass_number) in nuclides {
        let mut left_locants = left
            .isotopic_units
            .iter()
            .filter_map(|unit| {
                (unit.atomic_number == atomic_number && unit.mass_number == mass_number)
                    .then_some(unit.locant.clone())
            })
            .collect::<Vec<_>>();
        let mut right_locants = right
            .isotopic_units
            .iter()
            .filter_map(|unit| {
                (unit.atomic_number == atomic_number && unit.mass_number == mass_number)
                    .then_some(unit.locant.clone())
            })
            .collect::<Vec<_>>();
        sort_p444_locants(&mut left_locants);
        sort_p444_locants(&mut right_locants);
        let ordering = compare_p444_locant_sequences(&left_locants, &right_locants);
        if !ordering.is_eq() {
            return ordering;
        }
    }
    Ordering::Equal
}

pub fn compare_p44_4_1_11_isotopic_units(
    left: &[P444IsotopicUnit],
    right: &[P444IsotopicUnit],
) -> Ordering {
    // P-44.4.1.11: graph-backed parent generators often need only the
    // isotope subcascade. Keep that real runtime path on the same
    // implementation used by the complete P-44.4 profile.
    let profile = |name: &str, isotopic_units: &[P444IsotopicUnit]| P444CommonProfile {
        name: name.into(),
        multiple_bonds: 0,
        double_bonds: 0,
        nonstandard_bonding_atoms: Vec::new(),
        indicated_hydrogen_locants: Vec::new(),
        replacement_atoms: Vec::new(),
        fusion_carbon_locants: Vec::new(),
        suffix_locants: Vec::new(),
        attachment_locants: Vec::new(),
        hydrogenation_change_locants: Vec::new(),
        ene_locants: Vec::new(),
        hydro_dehydro_locants: Vec::new(),
        dehydro_locants: Vec::new(),
        isotopic_units: isotopic_units.to_vec(),
        stereogenic_units: Vec::new(),
        cip_like_sequence: Vec::new(),
    };
    compare_p444_isotopic_profiles(&profile("left", left), &profile("right", right))
}

pub fn compare_p44_4_1_12_stereogenic_units(
    left: &[P444StereogenicUnit],
    right: &[P444StereogenicUnit],
) -> Ordering {
    // P-44.4.1.12: graph-backed parent generators enter the same final
    // parent-selection cascade after criteria .1-.11 have tied.
    let profile = |name: &str, stereogenic_units: &[P444StereogenicUnit]| P444CommonProfile {
        name: name.into(),
        multiple_bonds: 0,
        double_bonds: 0,
        nonstandard_bonding_atoms: Vec::new(),
        indicated_hydrogen_locants: Vec::new(),
        replacement_atoms: Vec::new(),
        fusion_carbon_locants: Vec::new(),
        suffix_locants: Vec::new(),
        attachment_locants: Vec::new(),
        hydrogenation_change_locants: Vec::new(),
        ene_locants: Vec::new(),
        hydro_dehydro_locants: Vec::new(),
        dehydro_locants: Vec::new(),
        isotopic_units: Vec::new(),
        stereogenic_units: stereogenic_units.to_vec(),
        cip_like_sequence: Vec::new(),
    };
    compare_p444_stereo_profiles(&profile("left", left), &profile("right", right))
}

fn compare_p444_stereo_profiles(left: &P444CommonProfile, right: &P444CommonProfile) -> Ordering {
    // P-44.4.1.12.1: first maximize Z/cis units and assign their lowest locants;
    // subsequent descriptor comparisons retain like descriptors before
    // unlike ones, R before S, and E/Z before R/S when both systems occur.
    let z_or_cis_locants = |profile: &P444CommonProfile| {
        let mut locants = profile
            .stereogenic_units
            .iter()
            .filter_map(|unit| {
                matches!(
                    unit.descriptor,
                    P444StereoDescriptor::Z | P444StereoDescriptor::Cis
                )
                .then_some(unit.locant.clone())
            })
            .collect::<Vec<_>>();
        sort_p444_locants(&mut locants);
        locants
    };
    let left_z = z_or_cis_locants(left);
    let right_z = z_or_cis_locants(right);
    let by_z = right_z
        .len()
        .cmp(&left_z.len())
        .then_with(|| compare_p444_locant_sequences(&left_z, &right_z));
    if !by_z.is_eq() {
        return by_z;
    }

    // P-44.4.1.12(l): a candidate having a stereogenic unit is senior to a
    // candidate having none. P-44.4.1.12.3 does not say that an E unit is
    // intrinsically senior to an R unit; it says that, when both descriptor
    // systems occur in the alternatives, the E/Z comparison above is made
    // before the R/S comparison below.
    let by_presence = left
        .stereogenic_units
        .is_empty()
        .cmp(&right.stereogenic_units.is_empty());
    if !by_presence.is_eq() {
        return by_presence;
    }

    let ordered_rs = |profile: &P444CommonProfile| {
        let mut sequence = profile
            .stereogenic_units
            .iter()
            .filter_map(|unit| match unit.descriptor {
                P444StereoDescriptor::LowerR => Some((unit.locant.clone(), 0_u8, true)),
                P444StereoDescriptor::LowerS => Some((unit.locant.clone(), 1_u8, true)),
                P444StereoDescriptor::R => Some((unit.locant.clone(), 0_u8, false)),
                P444StereoDescriptor::S => Some((unit.locant.clone(), 1_u8, false)),
                _ => None,
            })
            .collect::<Vec<_>>();
        sequence.sort_by(|left, right| {
            compare_p444_locant_sets(
                std::slice::from_ref(&left.0),
                std::slice::from_ref(&right.0),
            )
        });
        sequence
    };
    let left_rs = ordered_rs(left);
    let right_rs = ordered_rs(right);

    // P-44.4.1.12.2: CIP rule 5 first compares like (`l`) before unlike
    // (`u`). Use an explicitly graph-derived sequence when supplied.
    let like_key = |profile: &P444CommonProfile, ordered: &[(Locant, u8, bool)]| -> Vec<u8> {
        if !profile.cip_like_sequence.is_empty() {
            return profile
                .cip_like_sequence
                .iter()
                .map(|like| if *like { 0 } else { 1 })
                .collect();
        }
        ordered
            .windows(2)
            .map(|pair| if pair[0].1 == pair[1].1 { 0 } else { 1 })
            .collect()
    };
    let by_like = like_key(left, &left_rs).cmp(&like_key(right, &right_rs));
    if !by_like.is_eq() {
        return by_like;
    }

    // Only after l/u ties does the source compare lowercase r before s and
    // then uppercase R before S.
    for lowercase in [true, false] {
        let descriptor_key = |ordered: &[(Locant, u8, bool)]| {
            ordered
                .iter()
                .filter_map(|(_, descriptor, is_lowercase)| {
                    (*is_lowercase == lowercase).then_some(*descriptor)
                })
                .collect::<Vec<_>>()
        };
        let ordering = descriptor_key(&left_rs).cmp(&descriptor_key(&right_rs));
        if !ordering.is_eq() {
            return ordering;
        }
    }
    Ordering::Equal
}

pub fn compare_p44_4_common_profiles(
    left: &P444CommonProfile,
    right: &P444CommonProfile,
    criterion: P444CommonCriterion,
) -> Ordering {
    match criterion {
        P444CommonCriterion::GreaterMultipleBonds => right.multiple_bonds.cmp(&left.multiple_bonds),
        P444CommonCriterion::GreaterDoubleBonds => right.double_bonds.cmp(&left.double_bonds),
        P444CommonCriterion::NonstandardBondingAtoms => right
            .nonstandard_bonding_atoms
            .len()
            .cmp(&left.nonstandard_bonding_atoms.len())
            .then_with(|| compare_p444_nonstandard_bonding_numbers(left, right)),
        P444CommonCriterion::LowestIndicatedHydrogenLocants => compare_p444_locant_sets(
            &left.indicated_hydrogen_locants,
            &right.indicated_hydrogen_locants,
        ),
        P444CommonCriterion::LowestSkeletalReplacementHeteroatomLocantsAsSet => {
            compare_p444_locant_sets(
                &p444_replacement_locants(left),
                &p444_replacement_locants(right),
            )
        }
        P444CommonCriterion::LowestSkeletalReplacementHeteroatomLocantsByOrder => {
            compare_p444_locant_sequences(
                &p444_replacement_locants_by_order(left),
                &p444_replacement_locants_by_order(right),
            )
        }
        P444CommonCriterion::LowestFusionCarbonLocants => {
            compare_p444_locant_sets(&left.fusion_carbon_locants, &right.fusion_carbon_locants)
        }
        P444CommonCriterion::LowestSuffixLocants => {
            compare_p444_locant_sets(&left.suffix_locants, &right.suffix_locants)
        }
        P444CommonCriterion::LowestAttachmentLocants => {
            compare_p444_locant_sets(&left.attachment_locants, &right.attachment_locants)
        }
        P444CommonCriterion::LowestHydrogenationChangeLocants => compare_p444_locant_sets(
            &left.hydrogenation_change_locants,
            &right.hydrogenation_change_locants,
        )
        .then_with(|| compare_p444_locant_sets(&left.ene_locants, &right.ene_locants))
        // P-44.4.1.10.2/P-31.2: hydro/dehydro is an independent
        // additive/subtractive operation, not an ene/yne ending.
        .then_with(|| {
            compare_p444_locant_sets(&left.hydro_dehydro_locants, &right.hydro_dehydro_locants)
        })
        .then_with(|| compare_p444_locant_sets(&left.dehydro_locants, &right.dehydro_locants)),
        P444CommonCriterion::IsotopicModification => compare_p444_isotopic_profiles(left, right),
        P444CommonCriterion::StereogenicUnits => compare_p444_stereo_profiles(left, right),
    }
}

pub fn select_p44_4_common_parent<'a>(
    candidates: &'a [P444CommonProfile],
) -> Result<&'a P444CommonProfile, String> {
    if candidates.is_empty() {
        return Err("P-44.4 common parent selection needs candidates".into());
    }
    for candidate in candidates {
        if candidate.name.trim().is_empty() {
            return Err("P-44.4 candidate name cannot be empty".into());
        }
        let mut locants = Vec::new();
        locants.extend(candidate.indicated_hydrogen_locants.iter());
        locants.extend(candidate.fusion_carbon_locants.iter());
        locants.extend(candidate.suffix_locants.iter());
        locants.extend(candidate.attachment_locants.iter());
        locants.extend(candidate.hydrogenation_change_locants.iter());
        locants.extend(candidate.ene_locants.iter());
        locants.extend(candidate.hydro_dehydro_locants.iter());
        locants.extend(candidate.dehydro_locants.iter());
        locants.extend(
            candidate
                .nonstandard_bonding_atoms
                .iter()
                .map(|atom| &atom.locant),
        );
        locants.extend(candidate.replacement_atoms.iter().map(|atom| &atom.locant));
        locants.extend(candidate.isotopic_units.iter().map(|unit| &unit.locant));
        locants.extend(candidate.stereogenic_units.iter().map(|unit| &unit.locant));
        for locant in locants {
            compare_typed_locant_sets(std::slice::from_ref(locant), std::slice::from_ref(locant))?;
        }
        if candidate
            .nonstandard_bonding_atoms
            .iter()
            .any(|atom| atom.bonding_number == 0)
        {
            return Err("P-44.4 nonstandard bonding numbers must be positive".into());
        }
        if candidate
            .replacement_atoms
            .iter()
            .any(|atom| !P44_2_ALL_HETEROATOM_ORDER.contains(&atom.atomic_number))
        {
            return Err(
                "P-44.4 skeletal-replacement atom is outside the source seniority sequence".into(),
            );
        }
        if candidate.isotopic_units.iter().any(|unit| {
            unit.atomic_number == 0 || unit.mass_number == 0 || unit.modified_group == Some(0)
        }) {
            return Err("P-44.4 isotope units require complete nuclide identity".into());
        }
        if candidate.double_bonds > candidate.multiple_bonds {
            return Err("P-44.4 double-bond count cannot exceed all multiple bonds".into());
        }
        if candidate.ene_locants.len() > candidate.hydrogenation_change_locants.len()
            || candidate
                .dehydro_locants
                .iter()
                .any(|locant| !candidate.hydro_dehydro_locants.contains(locant))
        {
            return Err(
                "P-44.4 ene and dehydro locants must belong to their complete hydrogenation-change sets"
                    .into(),
            );
        }
        let rs_units = candidate
            .stereogenic_units
            .iter()
            .filter(|unit| {
                matches!(
                    unit.descriptor,
                    P444StereoDescriptor::LowerR
                        | P444StereoDescriptor::LowerS
                        | P444StereoDescriptor::R
                        | P444StereoDescriptor::S
                )
            })
            .count();
        if candidate.cip_like_sequence.len() > rs_units.saturating_sub(1) {
            return Err(
                "P-44.4 CIP like/unlike sequence exceeds the available r/s/R/S comparisons".into(),
            );
        }
    }
    let mut survivors = candidates.iter().collect::<Vec<_>>();
    for criterion in P44_4_1_COMMON_CRITERIA {
        let best = survivors
            .iter()
            .copied()
            .min_by(|a, b| compare_p44_4_common_profiles(a, b, *criterion))
            .expect("nonempty");
        survivors
            .retain(|candidate| compare_p44_4_common_profiles(candidate, best, *criterion).is_eq());
        if survivors.len() == 1 {
            return Ok(survivors[0]);
        }
    }
    Err("P-44.4 criteria leave equivalent parent structures; continue with P-45".into())
}

/// The two structural domains that P-44 joins after P-44.1 has selected the
/// senior class and the maximum number of occurrences belonging to it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum P44CompleteParentKind {
    RingOrRingSystem(P4422SpecificProfile),
    AcyclicChain(P443PrincipalChainProfile),
}

/// Source-defined within-class coordinate that must be resolved before any
/// structural criterion in P-44.
///
/// P-41 supplies only the outer class order. The cited subordinate rules
/// are part of that same class decision: acids use P-42 and modified
/// suffixes use P-43. Keeping only a numeric P-41 class rank silently skips
/// both tables.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P41CompleteAcidSeniority {
    pub acid: P42OxoAcidSeniorityProfile,
    /// Required for class 7a suffix acids; absent for 7b-7e functional
    /// parent acids.
    pub suffix: Option<P43ReplacementSeniorityProfile>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum P41WithinClassSeniority {
    /// Classes for which Table 4.1 states no additional within-class order.
    NoAdditionalOrder,
    /// P-41 class 7. Class 7a additionally requires its P-43 suffix
    /// environment; 7b-7e carry `None`.
    Acid(P41CompleteAcidSeniority),
    /// P-41 class 8: cyclic priority applies only in functional-class
    /// nomenclature, followed by the complete corresponding-acid order.
    Anhydride {
        functional_class_names: bool,
        cyclic: bool,
        corresponding_acid_has_retained_name: bool,
        corresponding_acid: P41CompleteAcidSeniority,
    },
    /// P-41 class 9. Cyclic esters/lactones are routed to heterocycle class
    /// 16 rather than admitted here.
    Ester { cyclic: bool },
    /// P-41 classes represented by the suffix-family order in P-43 Table
    /// 4.4 (classes 11, 12, and 14 through 20). `cyclic` is material for
    /// class 11, whose cyclic amides are heterocycles.
    Suffix {
        suffix: P43ReplacementSeniorityProfile,
        cyclic: bool,
    },
    /// P-41 class 10: corresponding acid first, then halide/pseudohalide.
    AcidHalideOrPseudohalide {
        corresponding_acid: P41CompleteAcidSeniority,
        group: String,
    },
    /// P-41 class 13 is restricted to cyclic imides derived from retained
    /// organic di- or polybasic acids.
    Imide {
        cyclic: bool,
        derived_from_retained_organic_di_or_polybasic_acid: bool,
    },
    /// P-41 class 41: ether, then the S/Se/Te oxidation series.
    EtherOrChalcogenAnalogue {
        atomic_number: u8,
        oxidation_level: u8,
    },
    /// P-41 class 42: counts in O > S > Se > Te order.
    PeroxideOrChalcogenAnalogue([usize; 4]),
    /// P-41 classes 39 and 43: F > Cl > Br > I.
    Halogen { atomic_number: u8 },
}

/// Complete executable input for P-41/P-44 parent-structure selection.
///
/// Earlier APIs exposed P-44.1, P-44.2/P-44.3, and P-44.4 independently.
/// That allowed a caller to apply a later criterion before a senior class or
/// to omit the common cascade altogether.  This profile keeps the source
/// layers separate while making their mandatory order executable.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P44CompleteParentProfile {
    pub name: String,
    /// P-41 Table 4.1 class number. Lower is senior.
    pub seniority_class_rank: u8,
    /// Mandatory source-defined suborder within that P-41 class.
    pub within_class: P41WithinClassSeniority,
    /// P-44.1.1 occurrences of the principal characteristic group or senior
    /// parent hydride represented by this candidate.
    pub senior_class_occurrences: usize,
    /// Skeletal atoms relevant to P-44.1.2, expressed as atomic numbers.
    pub parent_skeletal_atoms: Vec<u8>,
    pub kind: P44CompleteParentKind,
    pub common: P444CommonProfile,
}

fn validate_p44_complete_parent(profile: &P44CompleteParentProfile) -> Result<(), String> {
    if profile.name.trim().is_empty()
        || p41_seniority_class_by_rank(profile.seniority_class_rank).is_none()
        || profile.senior_class_occurrences == 0
        || profile.parent_skeletal_atoms.is_empty()
        || profile.parent_skeletal_atoms.iter().any(|atom| {
            p41_class_senior_atom_rank(*atom).is_none() && p41_lambda_halogen_rank(*atom).is_none()
        })
    {
        return Err(
            "P-41/P-44 complete parent profiles require a name, source class, represented occurrence, and source-listed skeletal atoms"
                .into(),
        );
    }
    validate_p41_within_class_seniority(profile.seniority_class_rank, &profile.within_class)?;
    if profile.common.name != profile.name {
        return Err("P-44.4 profile must identify the same complete parent candidate".into());
    }
    select_p44_4_common_parent(std::slice::from_ref(&profile.common))?;
    match &profile.kind {
        P44CompleteParentKind::RingOrRingSystem(ring) => {
            if ring.name != profile.name {
                return Err(
                    "P-44.2 profile must identify the same complete parent candidate".into(),
                );
            }
            validate_p4422_profile(ring)?;
        }
        P44CompleteParentKind::AcyclicChain(chain) => {
            if chain.name != profile.name {
                return Err(
                    "P-44.3 profile must identify the same complete parent candidate".into(),
                );
            }
            select_p44_3_principal_chain(std::slice::from_ref(chain))?;
        }
    }
    Ok(())
}

fn validate_p41_within_class_seniority(
    class_rank: u8,
    detail: &P41WithinClassSeniority,
) -> Result<(), String> {
    match (class_rank, detail) {
        (7, P41WithinClassSeniority::Acid(acid)) => validate_p41_complete_acid_seniority(acid),
        (
            8,
            P41WithinClassSeniority::Anhydride {
                cyclic,
                corresponding_acid_has_retained_name,
                corresponding_acid,
                ..
            },
        ) => {
            if *cyclic && !*corresponding_acid_has_retained_name {
                return Err(
                    "P-41 class 8 excludes cyclic anhydrides not corresponding to retained acid names; route them to heterocycle class 16"
                        .into(),
                );
            }
            validate_p41_complete_acid_seniority(corresponding_acid)
        }
        (
            10,
            P41WithinClassSeniority::AcidHalideOrPseudohalide {
                corresponding_acid,
                group,
            },
        ) => {
            validate_p41_complete_acid_seniority(corresponding_acid)?;
            p41_acid_halide_pseudohalide_rank(group)
                .ok_or("P-41 class 10 requires a source-listed halide or pseudohalide")?;
            Ok(())
        }
        (9, P41WithinClassSeniority::Ester { cyclic }) => {
            if *cyclic {
                Err("P-41 class 9 excludes lactones and other cyclic esters; route them to heterocycle class 16".into())
            } else {
                Ok(())
            }
        }
        (11 | 12 | 14..=20, P41WithinClassSeniority::Suffix { suffix, cyclic }) => {
            if class_rank == 11 && *cyclic {
                return Err(
                    "P-41 class 11 excludes cyclic amides; route them to heterocycle class 16"
                        .into(),
                );
            }
            validate_p43_replacement_profile(suffix)?;
            let family = p43_suffix_family_by_rank(
                p43_suffix_family_rank(&suffix.suffix_family)
                    .expect("validated P-43 suffix family"),
            )
            .expect("closed P-43 family table");
            if family.p41_class_rank != class_rank {
                return Err("P-43 suffix family does not belong to the declared P-41 class".into());
            }
            Ok(())
        }
        (
            13,
            P41WithinClassSeniority::Imide {
                cyclic,
                derived_from_retained_organic_di_or_polybasic_acid,
            },
        ) => {
            p41_imide_class_route(*cyclic, *derived_from_retained_organic_di_or_polybasic_acid)?;
            Ok(())
        }
        (
            41,
            P41WithinClassSeniority::EtherOrChalcogenAnalogue {
                atomic_number,
                oxidation_level,
            },
        ) => p41_class41_chalcogen_function_rank(*atomic_number, *oxidation_level)
            .map(|_| ())
            .ok_or_else(|| "P-41 class 41 requires a source-listed chalcogen function".into()),
        (42, P41WithinClassSeniority::PeroxideOrChalcogenAnalogue(counts)) => {
            if counts.iter().sum::<usize>() == 0 {
                Err("P-41 class 42 requires at least one O/S/Se/Te atom".into())
            } else {
                Ok(())
            }
        }
        (39 | 43, P41WithinClassSeniority::Halogen { atomic_number }) => {
            p41_lambda_halogen_rank(*atomic_number)
                .map(|_| ())
                .ok_or_else(|| "P-41 halogen classes require F, Cl, Br, or I".into())
        }
        (1..=6 | 21..=38 | 40, P41WithinClassSeniority::NoAdditionalOrder) => Ok(()),
        _ => Err("P-41 within-class detail does not match the declared class".into()),
    }
}

fn validate_p41_complete_acid_seniority(profile: &P41CompleteAcidSeniority) -> Result<(), String> {
    select_p42_senior_oxo_acid(std::slice::from_ref(&profile.acid))?;
    if profile.acid.class == P42AcidSeniorityClass::SuffixAcid7a {
        let suffix = profile
            .suffix
            .as_ref()
            .ok_or("P-41 class 7a requires its P-43 functional-replacement suffix environment")?;
        validate_p43_replacement_profile(suffix)?;
        let family = p43_suffix_family_by_rank(
            p43_suffix_family_rank(&suffix.suffix_family).expect("validated P-43 suffix family"),
        )
        .expect("closed P-43 family table");
        if family.p41_class_rank != 7 {
            return Err("P-41 class 7a requires a class-7 P-43 suffix family".into());
        }
        let acid_family = profile
            .acid
            .family
            .as_deref()
            .expect("validated P-42.1 family");
        let compatible = match acid_family {
            "carboxylic and oic acids" => (1..=3).contains(&family.rank),
            "sulfonic acids" => (4..=8).contains(&family.rank),
            "sulfinic acids" => (9..=11).contains(&family.rank),
            "selenonic acids" => family.rank == 12,
            "seleninic acids" => family.rank == 13,
            "telluronic acids" => family.rank == 14,
            "tellurinic acids" => family.rank == 15,
            _ => false,
        };
        if !compatible {
            return Err(
                "P-42.1 acid family and P-43 modified suffix family are inconsistent".into(),
            );
        }
    } else if profile.suffix.is_some() {
        return Err("P-41 acid subclasses 7b-7e do not use the P-43 suffix table".into());
    }
    Ok(())
}

pub fn compare_complete_p41_acid_seniority(
    left: &P41CompleteAcidSeniority,
    right: &P41CompleteAcidSeniority,
) -> Result<Ordering, String> {
    validate_p41_complete_acid_seniority(left)?;
    validate_p41_complete_acid_seniority(right)?;
    let subclass = p42_acid_class_rank(left.acid.class).cmp(&p42_acid_class_rank(right.acid.class));
    if !subclass.is_eq() {
        return Ok(subclass);
    }
    if left.acid.class == P42AcidSeniorityClass::SuffixAcid7a {
        compare_complete_p43_replacement_profiles(
            left.suffix.as_ref().expect("validated class 7a suffix"),
            right.suffix.as_ref().expect("validated class 7a suffix"),
        )
    } else {
        Ok(compare_complete_p42_oxo_acid_profiles(
            &left.acid,
            &right.acid,
        ))
    }
}

fn compare_p41_within_class_seniority(
    class_rank: u8,
    left: &P41WithinClassSeniority,
    right: &P41WithinClassSeniority,
) -> Result<Ordering, String> {
    validate_p41_within_class_seniority(class_rank, left)?;
    validate_p41_within_class_seniority(class_rank, right)?;
    Ok(match (left, right) {
        (P41WithinClassSeniority::Acid(left_acid), P41WithinClassSeniority::Acid(right_acid)) => {
            compare_complete_p41_acid_seniority(left_acid, right_acid)?
        }
        (
            P41WithinClassSeniority::Anhydride {
                functional_class_names: left_functional,
                cyclic: left_cyclic,
                corresponding_acid_has_retained_name: _,
                corresponding_acid: left_acid,
            },
            P41WithinClassSeniority::Anhydride {
                functional_class_names: right_functional,
                cyclic: right_cyclic,
                corresponding_acid_has_retained_name: _,
                corresponding_acid: right_acid,
            },
        ) => {
            if left_functional != right_functional {
                return Err("P-41 class 8 candidates require the same nomenclature mode".into());
            }
            left_functional
                .then(|| right_cyclic.cmp(left_cyclic))
                .unwrap_or(Ordering::Equal)
                .then(compare_complete_p41_acid_seniority(left_acid, right_acid)?)
        }
        (P41WithinClassSeniority::Ester { .. }, P41WithinClassSeniority::Ester { .. })
        | (P41WithinClassSeniority::Imide { .. }, P41WithinClassSeniority::Imide { .. }) => {
            Ordering::Equal
        }
        (
            P41WithinClassSeniority::Suffix { suffix: left, .. },
            P41WithinClassSeniority::Suffix { suffix: right, .. },
        ) => compare_complete_p43_replacement_profiles(left, right)?,
        (
            P41WithinClassSeniority::AcidHalideOrPseudohalide {
                corresponding_acid: left_acid,
                group: left_group,
            },
            P41WithinClassSeniority::AcidHalideOrPseudohalide {
                corresponding_acid: right_acid,
                group: right_group,
            },
        ) => compare_complete_p41_acid_seniority(left_acid, right_acid)?.then_with(|| {
            p41_acid_halide_pseudohalide_rank(left_group)
                .cmp(&p41_acid_halide_pseudohalide_rank(right_group))
        }),
        (
            P41WithinClassSeniority::EtherOrChalcogenAnalogue {
                atomic_number: left_atom,
                oxidation_level: left_level,
            },
            P41WithinClassSeniority::EtherOrChalcogenAnalogue {
                atomic_number: right_atom,
                oxidation_level: right_level,
            },
        ) => p41_class41_chalcogen_function_rank(*left_atom, *left_level).cmp(
            &p41_class41_chalcogen_function_rank(*right_atom, *right_level),
        ),
        (
            P41WithinClassSeniority::PeroxideOrChalcogenAnalogue(left),
            P41WithinClassSeniority::PeroxideOrChalcogenAnalogue(right),
        ) => compare_p41_class42_chalcogen_counts(*left, *right),
        (
            P41WithinClassSeniority::Halogen {
                atomic_number: left,
            },
            P41WithinClassSeniority::Halogen {
                atomic_number: right,
            },
        ) => p41_lambda_halogen_rank(*left).cmp(&p41_lambda_halogen_rank(*right)),
        (
            P41WithinClassSeniority::NoAdditionalOrder,
            P41WithinClassSeniority::NoAdditionalOrder,
        ) => Ordering::Equal,
        _ => unreachable!("validated details for one P-41 class have matching variants"),
    })
}

fn compare_complete_p44_ring_profiles(
    left: &P4422SpecificProfile,
    right: &P4422SpecificProfile,
) -> Result<Ordering, String> {
    let is_phane = |kind| {
        matches!(
            kind,
            P4422RingSystemKind::CyclicPhane | P4422RingSystemKind::LinearPhane
        )
    };
    // P-44.2.1 precedes the P-44.2.2 construction hierarchy for ordinary
    // rings and ring systems.  Cyclic and linear phanes are its two stated
    // exceptions.
    if !is_phane(left.kind) && !is_phane(right.kind) {
        let left_general = left
            .general_ring_profile
            .as_ref()
            .ok_or("P-44.2 ordinary ring lacks its P-44.2.1 profile")?;
        let right_general = right
            .general_ring_profile
            .as_ref()
            .ok_or("P-44.2 ordinary ring lacks its P-44.2.1 profile")?;
        for criterion in P44_2_1_RING_CRITERIA {
            let ordering = compare_p44_2_1_ring_profiles(left_general, right_general, *criterion);
            if !ordering.is_eq() {
                return Ok(ordering);
            }
        }
    }
    let kind_order =
        p44_2_2_ring_system_kind_rank(left.kind).cmp(&p44_2_2_ring_system_kind_rank(right.kind));
    if !kind_order.is_eq() {
        return Ok(kind_order);
    }
    compare_p44_2_2_profile_cascade(left, right)
}

/// Compare two complete parent candidates in the mandatory P-41/P-44 order.
pub fn compare_p44_complete_parent_profiles(
    left: &P44CompleteParentProfile,
    right: &P44CompleteParentProfile,
) -> Result<Ordering, String> {
    validate_p44_complete_parent(left)?;
    validate_p44_complete_parent(right)?;

    // P-41 and P-44.0: the senior class is selected before any structural
    // property. P-44.1.1 then maximizes occurrences belonging to that class.
    let class = left.seniority_class_rank.cmp(&right.seniority_class_rank);
    if !class.is_eq() {
        return Ok(class);
    }
    let within_class = compare_p41_within_class_seniority(
        left.seniority_class_rank,
        &left.within_class,
        &right.within_class,
    )?;
    if !within_class.is_eq() {
        return Ok(within_class);
    }
    let occurrences = right
        .senior_class_occurrences
        .cmp(&left.senior_class_occurrences);
    if !occurrences.is_eq() {
        return Ok(occurrences);
    }

    // P-44.1.2 is the atom/class decision already represented by the P-41
    // class coordinate above. The rule explicitly forbids reusing that
    // element order to choose between rings or between skeletal-replacement
    // chains. Those same-class alternatives must now enter P-44.2 or
    // P-44.3; comparing `parent_skeletal_atoms` here would let one O atom
    // defeat a chain containing several S atoms before P-44.3.1 runs.

    let structural = match (&left.kind, &right.kind) {
        (
            P44CompleteParentKind::RingOrRingSystem(left_ring),
            P44CompleteParentKind::RingOrRingSystem(right_ring),
        ) => compare_complete_p44_ring_profiles(left_ring, right_ring)?,
        (
            P44CompleteParentKind::AcyclicChain(left_chain),
            P44CompleteParentKind::AcyclicChain(right_chain),
        ) => P44_3_CHAIN_CRITERIA
            .iter()
            .find_map(|criterion| {
                let ordering =
                    compare_p44_3_principal_chain_profiles(left_chain, right_chain, *criterion);
                (!ordering.is_eq()).then_some(ordering)
            })
            .unwrap_or(Ordering::Equal),
        (P44CompleteParentKind::RingOrRingSystem(ring), P44CompleteParentKind::AcyclicChain(_)) => {
            if ring.kind == P4422RingSystemKind::LinearPhane {
                return Err(
                    "P-44.1.2.2 excludes linear phanes from ring-over-chain priority; route this comparison to the applicable phane rule"
                        .into(),
                );
            }
            Ordering::Less
        }
        (P44CompleteParentKind::AcyclicChain(_), P44CompleteParentKind::RingOrRingSystem(ring)) => {
            if ring.kind == P4422RingSystemKind::LinearPhane {
                return Err(
                    "P-44.1.2.2 excludes linear phanes from ring-over-chain priority; route this comparison to the applicable phane rule"
                        .into(),
                );
            }
            Ordering::Greater
        }
    };
    if !structural.is_eq() {
        return Ok(structural);
    }

    // P-44.4 is common to both structural domains and is always the final
    // parent-structure layer before P-45 name selection.
    for criterion in P44_4_1_COMMON_CRITERIA {
        let ordering = compare_p44_4_common_profiles(&left.common, &right.common, *criterion);
        if !ordering.is_eq() {
            return Ok(ordering);
        }
    }
    Ok(Ordering::Equal)
}

pub fn select_p44_complete_parent(
    candidates: &[P44CompleteParentProfile],
) -> Result<&P44CompleteParentProfile, String> {
    if candidates.is_empty() {
        return Err("P-44 complete parent selection needs candidates".into());
    }
    for candidate in candidates {
        validate_p44_complete_parent(candidate)?;
    }
    let mut survivors = candidates.iter().collect::<Vec<_>>();
    let mut best = survivors[0];
    for candidate in &survivors[1..] {
        if compare_p44_complete_parent_profiles(candidate, best)?.is_lt() {
            best = candidate;
        }
    }
    // Do not use `retain(...is_ok_and(...))` here: a domain error (notably a
    // P-44.1.2.2 linear-phane comparison) is not evidence that a candidate
    // lost.  Propagate it so the caller can route the comparison to the
    // applicable phane rule instead of silently discarding the candidate.
    let mut tied = Vec::with_capacity(survivors.len());
    for candidate in survivors {
        if compare_p44_complete_parent_profiles(candidate, best)?.is_eq() {
            tied.push(candidate);
        }
    }
    survivors = tied;
    if survivors.len() == 1 {
        Ok(survivors[0])
    } else {
        Err(
            "P-44 leaves equivalent parent structures; continue with P-45 without using raw spelling as a tie-break"
                .into(),
        )
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P44411IsotopeCriterion {
    GreaterModifiedAtomOrGroupCount,
    GreaterAtomicNumberNuclideCount,
    GreaterMassNumberNuclideCount,
    LowestModifiedAtomLocants,
    LowestHigherAtomicNumberNuclideLocants,
    LowestHigherMassNumberNuclideLocants,
}

pub const P44_4_1_11_ISOTOPE_CRITERIA: &[P44411IsotopeCriterion] = &[
    // P-44.4.1.11: isotope-modified parent choice follows P-8-specific seniority criteria.
    P44411IsotopeCriterion::GreaterModifiedAtomOrGroupCount,
    P44411IsotopeCriterion::GreaterAtomicNumberNuclideCount,
    P44411IsotopeCriterion::GreaterMassNumberNuclideCount,
    P44411IsotopeCriterion::LowestModifiedAtomLocants,
    P44411IsotopeCriterion::LowestHigherAtomicNumberNuclideLocants,
    P44411IsotopeCriterion::LowestHigherMassNumberNuclideLocants,
];

pub fn p44_4_1_11_isotope_criteria() -> &'static [P44411IsotopeCriterion] {
    P44_4_1_11_ISOTOPE_CRITERIA
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P44412StereoCriterion {
    GreaterZDoubleBondCount,
    LowestZDoubleBondLocants,
    LikeDescriptorsBeforeUnlike,
    RBeforeS,
    EzBeforeRsWhenBothPresent,
}

pub const P44_4_1_12_STEREO_CRITERIA: &[P44412StereoCriterion] = &[
    // P-44.4.1.12: Z/E choices precede R/S choices when both descriptor systems are present.
    P44412StereoCriterion::GreaterZDoubleBondCount,
    P44412StereoCriterion::LowestZDoubleBondLocants,
    P44412StereoCriterion::LikeDescriptorsBeforeUnlike,
    P44412StereoCriterion::RBeforeS,
    P44412StereoCriterion::EzBeforeRsWhenBothPresent,
];

pub fn p44_4_1_12_stereo_criteria() -> &'static [P44412StereoCriterion] {
    P44_4_1_12_STEREO_CRITERIA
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
pub enum P511MethodSelectionRule {
    SubstitutiveOverFunctionalClass,
    SubstitutiveOverConjunctive,
    SkeletalReplacementOverSubstitutiveWhenApplicable,
    SkeletalReplacementOverMultiplicativeWhenApplicable,
    MultiplicativeOverSimpleSubstitutiveWhenApplicable,
    FunctionalClassWhenNoSubstitutiveNameIsPrescribed,
}

pub const P51_1_METHOD_SELECTION_RULES: &[P511MethodSelectionRule] = &[
    // P-51.1.1: substitutive names are preferred over functional-class names, unless P-51.2
    // supplies a functional-class domain where no substitutive name is prescribed.
    P511MethodSelectionRule::SubstitutiveOverFunctionalClass,
    P511MethodSelectionRule::FunctionalClassWhenNoSubstitutiveNameIsPrescribed,
    // P-51.1.2: conjunctive names are general alternatives below substitutive PIN choices.
    P511MethodSelectionRule::SubstitutiveOverConjunctive,
    // P-51.1.3/P-51.1.4: skeletal replacement outranks substitutive and multiplicative names
    // only after the P-51.4 applicability criteria are satisfied.
    P511MethodSelectionRule::SkeletalReplacementOverSubstitutiveWhenApplicable,
    P511MethodSelectionRule::SkeletalReplacementOverMultiplicativeWhenApplicable,
    // P-51.1.5: multiplicative nomenclature outranks a simple substitutive expression when the
    // restrictive multiplicative criteria in P-15.3/P-51.3 are met.
    P511MethodSelectionRule::MultiplicativeOverSimpleSubstitutiveWhenApplicable,
];

pub fn p51_1_method_selection_rules() -> &'static [P511MethodSelectionRule] {
    P51_1_METHOD_SELECTION_RULES
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P51BaseNomenclature {
    Substitutive,
    Conjunctive,
}

/// One complete candidate name construction under P-51.
///
/// P-51.1.5 explicitly defines multiplicative nomenclature as a subset of
/// substitutive nomenclature. P-51.3.1 also permits a skeletal-replacement
/// name to be used as the multiplying group. These mechanisms therefore
/// cannot be represented by one mutually-exclusive `NomenclatureMethod`
/// enum or collapsed to one caller-provided rank.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P51NameConstructionProfile {
    pub name: String,
    pub base: P51BaseNomenclature,
    /// Compound family when functional-class nomenclature is relevant.
    /// P-51.2-listed families carry an exceptional PIN/general status;
    /// ordinary unlisted families still participate in the P-51.1.1
    /// substitutive-over-functional-class comparison.
    pub functional_class_family: Option<String>,
    pub uses_functional_class_nomenclature: bool,
    /// P-51.3.1 structural eligibility facts. Both the multiplicative and
    /// simple substitutive candidates carry these same facts.
    pub multiplicative: Option<P513MultiplicativeUseProfile>,
    pub uses_multiplicative_nomenclature: bool,
    /// P-51.3.2 facts that differ between two eligible multiplicative
    /// constructions.
    pub multiplicative_choice: Option<P5132MultiplicityChoiceProfile>,
    /// P-51.4 applicability facts shared by competing constructions.
    pub skeletal_replacement: Option<P51SkeletalReplacementQualification>,
    pub uses_skeletal_replacement: bool,
    /// P-51.3.2/P-52.2.5 phane applicability is independent of the other
    /// substitutive mechanisms.
    pub phane_eligible: bool,
    pub uses_phane_nomenclature: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P51SkeletalReplacementQualification {
    Acyclic(P5141AcyclicSkeletalReplacementProfile),
    Cyclic(P5142CyclicSkeletalReplacementProfile),
}

fn p51_skeletal_replacement_is_required(
    qualification: P51SkeletalReplacementQualification,
) -> bool {
    match qualification {
        P51SkeletalReplacementQualification::Acyclic(profile) => {
            p51_4_1_acyclic_skeletal_replacement_criteria_met(profile)
        }
        P51SkeletalReplacementQualification::Cyclic(profile) => {
            p51_4_2_cyclic_skeletal_replacement_is_pin(profile)
        }
    }
}

fn validate_p51_name_construction(profile: &P51NameConstructionProfile) -> Result<(), String> {
    if profile.name.trim().is_empty() {
        return Err("P-51 name-construction candidates require a name".into());
    }
    if profile.base == P51BaseNomenclature::Conjunctive
        && (profile.uses_multiplicative_nomenclature
            || profile.uses_skeletal_replacement
            || profile.uses_phane_nomenclature)
    {
        return Err(
            "P-51.5 conjunctive candidates cannot claim substitutive multiplicative, skeletal-replacement, or phane construction"
                .into(),
        );
    }

    // P-51.1.1 compares ordinary functional-class names as well as the
    // exceptional P-51.2 families. An unlisted family is therefore valid
    // evidence for the ordinary substitutive-over-functional-class rule; it
    // must not be rejected merely because it is not a P-51.2 exception.
    if profile.uses_functional_class_nomenclature && profile.functional_class_family.is_none() {
        return Err("P-51.1.1 functional-class construction requires its compound family".into());
    }

    match profile.multiplicative {
        Some(facts) => {
            if profile.uses_multiplicative_nomenclature
                && !p51_3_1_multiplicative_criteria_met(facts)
            {
                return Err(
                    "P-51.3.3 forbids a multiplicative PIN when a P-51.3.1 condition fails".into(),
                );
            }
            if let Some(choice) = &profile.multiplicative_choice {
                validate_p51_3_2_multiplicity_choice(choice)?;
                if choice.multiplied_parent_occurrences > facts.identical_parent_structures {
                    return Err(
                        "P-51.3.2 cannot multiply more parent occurrences than the structure contains"
                            .into(),
                    );
                }
            }
        }
        None if profile.uses_multiplicative_nomenclature
            || profile.multiplicative_choice.is_some() =>
        {
            return Err(
                "P-51.3 multiplicative construction requires structural eligibility facts".into(),
            );
        }
        None => {}
    }

    match profile.skeletal_replacement {
        Some(qualification)
            if profile.uses_skeletal_replacement
                && !p51_skeletal_replacement_is_required(qualification) =>
        {
            return Err(
                "P-51.4 candidate uses skeletal replacement outside a preferred-name domain".into(),
            );
        }
        None if profile.uses_skeletal_replacement => {
            return Err(
                "P-51.4 skeletal-replacement construction requires applicability facts".into(),
            );
        }
        _ => {}
    }
    if profile.uses_phane_nomenclature && !profile.phane_eligible {
        return Err("P-51.3.2/P-52.2.5 candidate uses an ineligible phane construction".into());
    }
    Ok(())
}

fn validate_shared_p51_structure_facts(
    left: &P51NameConstructionProfile,
    right: &P51NameConstructionProfile,
) -> Result<(), String> {
    if left.functional_class_family != right.functional_class_family
        || left.multiplicative != right.multiplicative
        || left.skeletal_replacement != right.skeletal_replacement
        || left.phane_eligible != right.phane_eligible
    {
        return Err(
            "P-51 competing names for one structure must share functional-class, multiplicative, skeletal-replacement, and phane applicability facts"
                .into(),
        );
    }
    Ok(())
}

pub fn compare_p51_name_constructions(
    left: &P51NameConstructionProfile,
    right: &P51NameConstructionProfile,
) -> Result<Ordering, String> {
    // P-50/P-51.0, PDF pp. 427-428: choose the applicable nomenclature
    // construction before later parent, locant, or spelling comparisons.
    // Both candidates must therefore carry the same structure-derived
    // applicability facts; renderer order is not a naming criterion.
    validate_p51_name_construction(left)?;
    validate_p51_name_construction(right)?;
    validate_shared_p51_structure_facts(left, right)?;

    // P-51.1.3-.1.4/P-51.4: mandatory skeletal replacement precedes both
    // ordinary and multiplicative substitutive constructions.
    if left
        .skeletal_replacement
        .is_some_and(p51_skeletal_replacement_is_required)
    {
        let ordering = right
            .uses_skeletal_replacement
            .cmp(&left.uses_skeletal_replacement);
        if !ordering.is_eq() {
            return Ok(ordering);
        }
    }

    // P-51.3.2/P-52.2.5: when the source phane domain applies, select the
    // phane construction before an ordinary multiplicative spelling.
    if left.phane_eligible {
        let ordering = right
            .uses_phane_nomenclature
            .cmp(&left.uses_phane_nomenclature);
        if !ordering.is_eq() {
            return Ok(ordering);
        }
    }

    // P-51.1.1/P-51.2.1-.2: functional-class construction is preferred
    // only for the listed PIN families; for general-name families the
    // substitutive construction is preferred.
    if let Some(family_name) = left.functional_class_family.as_deref() {
        let preferred_by_functional_class = p51_functional_class_is_preferred(family_name);
        let ordering = if preferred_by_functional_class {
            right
                .uses_functional_class_nomenclature
                .cmp(&left.uses_functional_class_nomenclature)
        } else {
            left.uses_functional_class_nomenclature
                .cmp(&right.uses_functional_class_nomenclature)
        };
        if !ordering.is_eq() {
            return Ok(ordering);
        }
    }

    // P-51.1.2/P-51.5: substitutive nomenclature, including its
    // multiplicative and skeletal-replacement forms, outranks conjunctive.
    let base = match (left.base, right.base) {
        (P51BaseNomenclature::Substitutive, P51BaseNomenclature::Conjunctive) => Ordering::Less,
        (P51BaseNomenclature::Conjunctive, P51BaseNomenclature::Substitutive) => Ordering::Greater,
        _ => Ordering::Equal,
    };
    if !base.is_eq() {
        return Ok(base);
    }

    // P-51.1.5/P-51.3.1: eligible multiplicative nomenclature is preferred
    // to simple substitutive nomenclature.
    if left
        .multiplicative
        .is_some_and(p51_3_1_multiplicative_criteria_met)
    {
        let ordering = right
            .uses_multiplicative_nomenclature
            .cmp(&left.uses_multiplicative_nomenclature);
        if !ordering.is_eq() {
            return Ok(ordering);
        }
    }
    if left.uses_multiplicative_nomenclature && right.uses_multiplicative_nomenclature {
        return match (&left.multiplicative_choice, &right.multiplicative_choice) {
            (Some(left_choice), Some(right_choice)) => {
                compare_p51_3_2_multiplicity_choices(left_choice, right_choice)
            }
            (None, None) => Ok(Ordering::Equal),
            _ => Err(
                "P-51.3.2 competing multiplicative constructions require choice facts for both candidates"
                    .into(),
            ),
        };
    }
    Ok(Ordering::Equal)
}

pub fn select_p51_preferred_construction(
    candidates: &[P51NameConstructionProfile],
) -> Result<&P51NameConstructionProfile, String> {
    // P-50/P-51.0: one PIN is selected from all applicable complete
    // constructions. If P-51 cannot distinguish a tie, leave it for the
    // applicable P-52 through P-59 rule rather than using input order.
    if candidates.is_empty() {
        return Err("P-51 name-construction selection needs candidates".into());
    }
    for candidate in candidates {
        validate_p51_name_construction(candidate)?;
    }
    let mut best = &candidates[0];
    for candidate in &candidates[1..] {
        if compare_p51_name_constructions(candidate, best)?.is_lt() {
            best = candidate;
        }
    }
    let mut tied = Vec::new();
    for candidate in candidates {
        if compare_p51_name_constructions(candidate, best)?.is_eq() {
            tied.push(candidate);
        }
    }
    if tied.len() == 1 {
        Ok(tied[0])
    } else {
        Err(
            "P-51 criteria leave equivalent constructions; continue with the applicable P-52 through P-59 rule"
                .into(),
        )
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P512FunctionalClassFamily {
    pub section: &'static str,
    pub family: &'static str,
    pub preferred_iupac_by_functional_class: bool,
}

pub const P51_2_1_FUNCTIONAL_CLASS_PIN_FAMILIES: &[P512FunctionalClassFamily] = &[
    // P-51.2.1: these families use functional-class nomenclature for PIN construction; do not
    // demote them under the ordinary P-51.1.1 substitutive-over-functional-class preference.
    P512FunctionalClassFamily {
        section: "P-51.2.1",
        family: "amine oxides",
        preferred_iupac_by_functional_class: true,
    },
    P512FunctionalClassFamily {
        section: "P-51.2.1",
        family: "imine oxides",
        preferred_iupac_by_functional_class: true,
    },
    P512FunctionalClassFamily {
        section: "P-51.2.1",
        family: "acyl halides",
        preferred_iupac_by_functional_class: true,
    },
    P512FunctionalClassFamily {
        section: "P-51.2.1",
        family: "acyl azides",
        preferred_iupac_by_functional_class: true,
    },
    P512FunctionalClassFamily {
        section: "P-51.2.1",
        family: "acyl cyanides",
        preferred_iupac_by_functional_class: true,
    },
    P512FunctionalClassFamily {
        section: "P-51.2.1",
        family: "acyl isocyanides",
        preferred_iupac_by_functional_class: true,
    },
    P512FunctionalClassFamily {
        section: "P-51.2.1",
        family: "acyl isocyanates and chalcogen analogues",
        preferred_iupac_by_functional_class: true,
    },
    P512FunctionalClassFamily {
        section: "P-51.2.1",
        family: "esters",
        preferred_iupac_by_functional_class: true,
    },
    P512FunctionalClassFamily {
        section: "P-51.2.1",
        family: "anhydrides",
        preferred_iupac_by_functional_class: true,
    },
    P512FunctionalClassFamily {
        section: "P-51.2.1",
        family: "acid halides and pseudohalides from class 7c acids",
        preferred_iupac_by_functional_class: true,
    },
    P512FunctionalClassFamily {
        section: "P-51.2.1",
        family: "acid amides from class 7d acids",
        preferred_iupac_by_functional_class: true,
    },
    P512FunctionalClassFamily {
        section: "P-51.2.1",
        family: "acid hydrazides from class 7c acids",
        preferred_iupac_by_functional_class: true,
    },
    P512FunctionalClassFamily {
        section: "P-51.2.1",
        family: "glycosides",
        preferred_iupac_by_functional_class: true,
    },
];

pub const P51_2_2_FUNCTIONAL_CLASS_GENERAL_FAMILIES: &[P512FunctionalClassFamily] = &[
    // P-51.2.2: these functional-class forms remain general names; their PINs are substitutive.
    P512FunctionalClassFamily {
        section: "P-51.2.2",
        family: "alkyl cyanides",
        preferred_iupac_by_functional_class: false,
    },
    P512FunctionalClassFamily {
        section: "P-51.2.2",
        family: "isocyanides",
        preferred_iupac_by_functional_class: false,
    },
    P512FunctionalClassFamily {
        section: "P-51.2.2",
        family: "azines",
        preferred_iupac_by_functional_class: false,
    },
    P512FunctionalClassFamily {
        section: "P-51.2.2",
        family: "oximes",
        preferred_iupac_by_functional_class: false,
    },
    P512FunctionalClassFamily {
        section: "P-51.2.2",
        family: "semicarbazones",
        preferred_iupac_by_functional_class: false,
    },
];

// P-51.1.1/P-51.2.1-.2: only the listed exceptions prefer functional-class
// construction. Shared by candidate comparison and mapped ether construction.
pub(crate) fn p51_functional_class_is_preferred(family: &str) -> bool {
    p51_2_functional_class_family(family)
        .is_some_and(|entry| entry.preferred_iupac_by_functional_class)
}

pub fn p51_2_functional_class_family(family: &str) -> Option<&'static P512FunctionalClassFamily> {
    let needle = family.trim().to_ascii_lowercase();
    P51_2_1_FUNCTIONAL_CLASS_PIN_FAMILIES
        .iter()
        .chain(P51_2_2_FUNCTIONAL_CLASS_GENERAL_FAMILIES.iter())
        .find(|entry| entry.family == needle)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P513MultiplicativeUseProfile {
    pub identical_parent_structures: usize,
    pub parent_structures_are_alkanes: bool,
    pub identical_linking_bonds: bool,
    pub symmetrically_substituted_units: bool,
    pub identical_substituent_locants: bool,
    pub identical_configurations: bool,
}

pub fn p51_3_1_multiplicative_criteria_met(profile: P513MultiplicativeUseProfile) -> bool {
    // P-51.3.1: multiplicative PINs require multiple identical non-alkane parent structures,
    // identical links, symmetric substitution, and identical substituent/suffix locants.
    profile.identical_parent_structures >= 2
        && !profile.parent_structures_are_alkanes
        && profile.identical_linking_bonds
        && profile.symmetrically_substituted_units
        && profile.identical_substituent_locants
        // P-45.6.2 is inherited by the P-51.3 multiplicative PIN route.
        && profile.identical_configurations
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P5132MultiplicityCriterion {
    MaximumIdenticalParentStructures,
    NearestUnitsToCentralMultiplicativeGroup,
    ClassSeniorityBetweenParentAndMultiplicativeComponent,
}

pub const P51_3_2_MULTIPLICITY_CRITERIA: &[P5132MultiplicityCriterion] = &[
    // P-51.3.2.1-P-51.3.2.3: when more than two identical parent structures are present, first
    // maximize the multiplied parents, then use central proximity and P-41 seniority as needed.
    P5132MultiplicityCriterion::MaximumIdenticalParentStructures,
    P5132MultiplicityCriterion::NearestUnitsToCentralMultiplicativeGroup,
    P5132MultiplicityCriterion::ClassSeniorityBetweenParentAndMultiplicativeComponent,
];

pub fn p51_3_2_multiplicity_criteria() -> &'static [P5132MultiplicityCriterion] {
    P51_3_2_MULTIPLICITY_CRITERIA
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P5132MultiplicityChoiceProfile {
    pub name: String,
    pub total_identical_parent_occurrences: usize,
    pub multiplied_parent_occurrences: usize,
    /// P-51.3.2.2 bond distances from each multiplied parent to the central
    /// unit, used only when not every occurrence reaches one multiplicative
    /// group.
    pub distances_to_central_unit: Vec<usize>,
    pub all_occurrences_connected_to_one_multiplicative_group: bool,
    /// P-51.3.2.3 actual P-41 class rank selected as parent.
    pub selected_parent_class_rank: u8,
    pub competing_component_class_rank: Option<u8>,
}

fn validate_p51_3_2_multiplicity_choice(
    profile: &P5132MultiplicityChoiceProfile,
) -> Result<(), String> {
    if profile.name.trim().is_empty()
        || profile.total_identical_parent_occurrences < 3
        || profile.multiplied_parent_occurrences < 2
        || profile.multiplied_parent_occurrences > profile.total_identical_parent_occurrences
        || p41_seniority_class_by_rank(profile.selected_parent_class_rank).is_none()
        || profile
            .competing_component_class_rank
            .is_some_and(|rank| p41_seniority_class_by_rank(rank).is_none())
    {
        return Err(
            "P-51.3.2 choices require a name, valid parent counts, and source-listed P-41 classes"
                .into(),
        );
    }
    if profile.total_identical_parent_occurrences > 3
        && !profile.all_occurrences_connected_to_one_multiplicative_group
        && (profile.distances_to_central_unit.len() != profile.multiplied_parent_occurrences
            || profile.distances_to_central_unit.contains(&0))
    {
        return Err(
            "P-51.3.2.2 requires one positive central-unit distance for every multiplied parent"
                .into(),
        );
    }
    if let Some(component_class) = profile.competing_component_class_rank
        && profile.selected_parent_class_rank > component_class
    {
        return Err(
            "P-51.3.2.3 candidate selected a less senior P-41 class than its competing component"
                .into(),
        );
    }
    Ok(())
}

pub fn compare_p51_3_2_multiplicity_choices(
    left: &P5132MultiplicityChoiceProfile,
    right: &P5132MultiplicityChoiceProfile,
) -> Result<Ordering, String> {
    validate_p51_3_2_multiplicity_choice(left)?;
    validate_p51_3_2_multiplicity_choice(right)?;
    if left.total_identical_parent_occurrences != right.total_identical_parent_occurrences {
        return Err(
            "P-51.3.2 competing constructions must describe the same total parent occurrences"
                .into(),
        );
    }

    // P-51.3.2.1: maximize identical parent structures represented by the
    // multiplicative name.
    let multiplied = right
        .multiplied_parent_occurrences
        .cmp(&left.multiplied_parent_occurrences);
    if !multiplied.is_eq() {
        return Ok(multiplied);
    }

    // P-51.3.2.2: when one central group cannot connect all occurrences,
    // multiply the parent units nearest to the central unit.
    if !left.all_occurrences_connected_to_one_multiplicative_group {
        let ordered_distances = |profile: &P5132MultiplicityChoiceProfile| {
            let mut distances = profile.distances_to_central_unit.clone();
            distances.sort_unstable();
            distances
        };
        let distance = ordered_distances(left).cmp(&ordered_distances(right));
        if !distance.is_eq() {
            return Ok(distance);
        }
    }

    // P-51.3.2.3 delegates the parent/component choice to the P-41 class
    // order, in which a lower table rank is senior.
    Ok(left
        .selected_parent_class_rank
        .cmp(&right.selected_parent_class_rank))
}

pub fn select_p51_3_2_multiplicity_choice(
    candidates: &[P5132MultiplicityChoiceProfile],
) -> Result<&P5132MultiplicityChoiceProfile, String> {
    if candidates.is_empty() {
        return Err("P-51.3.2 multiplicative choice needs candidates".into());
    }
    for candidate in candidates {
        validate_p51_3_2_multiplicity_choice(candidate)?;
    }
    let mut best = &candidates[0];
    for candidate in &candidates[1..] {
        if compare_p51_3_2_multiplicity_choices(candidate, best)?.is_lt() {
            best = candidate;
        }
    }
    let mut ties = 0;
    for candidate in candidates {
        if compare_p51_3_2_multiplicity_choices(candidate, best)?.is_eq() {
            ties += 1;
        }
    }
    if ties == 1 {
        Ok(best)
    } else {
        Err("P-51.3.2 criteria leave equivalent multiplicative constructions".into())
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P51323ParentComponentChoice {
    pub name: String,
    /// P-41 class rank of the structure treated as the parent.
    pub selected_parent_class_rank: u8,
}

pub fn select_p51_3_2_3_parent_component_choice(
    candidates: &[P51323ParentComponentChoice],
) -> Result<&P51323ParentComponentChoice, String> {
    // P-51.3.2.3, PDF p. 433: when a possible parent structure can instead
    // be treated as a component of the multiplying group, choose the parent
    // by the P-41 class hierarchy. This comparison is independent of the
    // count/proximity comparisons in P-51.3.2.1-.2; the source example has
    // only two terminal benzene units, so it must not be forced through a
    // "three or more identical parents" validator.
    if candidates.is_empty() {
        return Err("P-51.3.2.3 parent/component choice needs candidates".into());
    }
    for candidate in candidates {
        if candidate.name.trim().is_empty()
            || p41_seniority_class_by_rank(candidate.selected_parent_class_rank).is_none()
        {
            return Err(
                "P-51.3.2.3 candidates require a name and a source-listed P-41 class".into(),
            );
        }
    }
    let best_rank = candidates
        .iter()
        .map(|candidate| candidate.selected_parent_class_rank)
        .min()
        .expect("nonempty candidates");
    let mut best = candidates
        .iter()
        .filter(|candidate| candidate.selected_parent_class_rank == best_rank);
    let winner = best.next().expect("minimum rank exists");
    if best.next().is_some() {
        return Err(
            "P-51.3.2.3 P-41 class seniority leaves equivalent parent/component choices".into(),
        );
    }
    Ok(winner)
}

pub fn p51_3_3_requires_substitutive_name(profile: P513MultiplicativeUseProfile) -> bool {
    // P-51.3.3: if any P-51.3.1 multiplicative criterion fails, the PIN is selected by
    // substitutive nomenclature principles instead.
    !p51_3_1_multiplicative_criteria_met(profile)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P5141AcyclicSkeletalReplacementProfile {
    pub heterounits: usize,
    pub unbranched_chain: bool,
    pub contains_carbon: bool,
    pub heteroatoms_part_of_principal_group: bool,
    pub suffix_group_count_preserved: bool,
    pub terminal_atomic_numbers: [u8; 2],
}

pub const P51_4_1_ALLOWED_TERMINAL_ATOMS: &[u8] = &[
    // P-51.4.1.4: acyclic skeletal-replacement heterochains may terminate at carbon or at these
    // heavier main-group atoms; this is broader than older carbon-terminated recommendations.
    6, 15, 33, 51, 83, 14, 32, 50, 82, 5, 13, 31, 49, 81,
];

pub fn p51_4_1_heterounit_count_for_chain(atomic_numbers: &[u8]) -> Option<usize> {
    let mut count = 0usize;
    let mut cursor = 0usize;
    while cursor < atomic_numbers.len() {
        if atomic_numbers[cursor] == 6 {
            cursor += 1;
            continue;
        }
        let start = cursor;
        while cursor < atomic_numbers.len() && atomic_numbers[cursor] != 6 {
            cursor += 1;
        }
        let run = &atomic_numbers[start..cursor];
        count += match run {
            // P-51.4.1.1, PDF pp. 434-435: a heterounit is a set having its own name, not an
            // atom count.  Thus disulfanediyl (-S-S-), disiloxane-1,3-diyl
            // (-SiH2-O-SiH2-), and dithioxanediyl (-S-O-S-) are each one heterounit.
            [16, 16] | [14, 8, 14] | [16, 8, 16] => 1,
            // The same paragraph explicitly treats -O-SiH2-O- and -O-S-O- as three
            // consecutive heterounits.
            [8, 14, 8] | [8, 16, 8] => 3,
            // A single skeletal heteroatom is one heterounit.
            [_] => 1,
            // HS-S-SH is the parent hydride trisulfane and is explicitly excluded as a
            // heterounit by P-51.4.1.1.
            [16, 16, 16] => return None,
            // P-51.4.1 defines a heterounit by the name of the whole set.  Until a
            // consecutive run has a source-backed decomposition, atom-counting it would
            // invent eligibility for a preferred skeletal-replacement name.
            _ => return None,
        };
    }
    Some(count)
}

pub fn p51_4_1_acyclic_skeletal_replacement_criteria_met(
    profile: P5141AcyclicSkeletalReplacementProfile,
) -> bool {
    // P-51.4.1.1: four or more eligible heterounits in an unbranched,
    // carbon-containing chain trigger skeletal replacement, provided atoms of
    // the principal characteristic group are not counted as heterounits.
    // P-51.4.1.3 preserves the number of suffix-expressed characteristic
    // groups, and P-51.4.1.4 restricts the two terminal atoms.
    profile.heterounits >= 4
        && profile.unbranched_chain
        && profile.contains_carbon
        && !profile.heteroatoms_part_of_principal_group
        && profile.suffix_group_count_preserved
        && profile
            .terminal_atomic_numbers
            .iter()
            .all(|z| P51_4_1_ALLOWED_TERMINAL_ATOMS.contains(z))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P5142CyclicSkeletalReplacementDomain {
    HeteromonocycleMoreThanTenRingAtoms,
    MetalReplacementRingBelowTenNotPin,
    HeterocyclicVonBaeyer,
    SaturatedHeterospiroParent,
    HeteropolycycleWithoutFusionParent,
    HeterophaneOrHeterofullerene,
    ParentChoiceBeforeReplacementPrefixInsertion,
    UnsaturatedHeteromonocycleNameTypeChoice,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P5142CyclicSkeletalReplacementProfile {
    pub domain: P5142CyclicSkeletalReplacementDomain,
    pub ring_atoms: usize,
    /// P-51.4.2.1 below-ten exception.
    pub replacement_is_group_1_to_12_metal: bool,
    /// P-51.4.2.3 applies only to saturated monocyclic spiro components.
    pub saturated_monocyclic_spiro_components_only: bool,
    /// P-51.4.2.4 applies only when a heterocyclic fusion parent is absent.
    pub heterocyclic_fusion_parent_available: bool,
}

pub fn p51_4_2_cyclic_skeletal_replacement_is_pin(
    profile: P5142CyclicSkeletalReplacementProfile,
) -> bool {
    match profile.domain {
        P5142CyclicSkeletalReplacementDomain::HeteromonocycleMoreThanTenRingAtoms => {
            profile.ring_atoms > 10
        }
        P5142CyclicSkeletalReplacementDomain::MetalReplacementRingBelowTenNotPin => {
            // P-51.4.2.1 permits this construction for general
            // nomenclature but explicitly says it is not a PIN.
            profile.ring_atoms < 10 && profile.replacement_is_group_1_to_12_metal && false
        }
        P5142CyclicSkeletalReplacementDomain::HeterocyclicVonBaeyer => profile.ring_atoms >= 3,
        P5142CyclicSkeletalReplacementDomain::SaturatedHeterospiroParent => {
            profile.ring_atoms >= 3 && profile.saturated_monocyclic_spiro_components_only
        }
        P5142CyclicSkeletalReplacementDomain::HeteropolycycleWithoutFusionParent => {
            profile.ring_atoms >= 3 && !profile.heterocyclic_fusion_parent_available
        }
        P5142CyclicSkeletalReplacementDomain::HeterophaneOrHeterofullerene
        | P5142CyclicSkeletalReplacementDomain::ParentChoiceBeforeReplacementPrefixInsertion => {
            profile.ring_atoms >= 3
        }
        P5142CyclicSkeletalReplacementDomain::UnsaturatedHeteromonocycleNameTypeChoice => {
            profile.ring_atoms > 10
        }
    }
}

pub fn p51_4_2_cyclic_skeletal_replacement_domains()
-> &'static [P5142CyclicSkeletalReplacementDomain] {
    // P-51.4.2.1-P-51.4.2.7: cyclic skeletal replacement is a set of routed domains, not a
    // fallback for every heterocycle.
    &[
        P5142CyclicSkeletalReplacementDomain::HeteromonocycleMoreThanTenRingAtoms,
        P5142CyclicSkeletalReplacementDomain::MetalReplacementRingBelowTenNotPin,
        P5142CyclicSkeletalReplacementDomain::HeterocyclicVonBaeyer,
        P5142CyclicSkeletalReplacementDomain::SaturatedHeterospiroParent,
        P5142CyclicSkeletalReplacementDomain::HeteropolycycleWithoutFusionParent,
        P5142CyclicSkeletalReplacementDomain::HeterophaneOrHeterofullerene,
        P5142CyclicSkeletalReplacementDomain::ParentChoiceBeforeReplacementPrefixInsertion,
        P5142CyclicSkeletalReplacementDomain::UnsaturatedHeteromonocycleNameTypeChoice,
    ]
}

pub fn p51_5_substitutive_method_required_for_pin(method: NomenclatureMethod) -> bool {
    // P-51.5: when conjunctive and substitutive analyses compete, the PIN is substitutive, including
    // multiplicative or skeletal-replacement forms when their own criteria are fulfilled.
    matches!(
        method,
        NomenclatureMethod::Substitutive
            | NomenclatureMethod::Multiplicative
            | NomenclatureMethod::SkeletalReplacement
    )
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P52ParentHydrideNameStatus {
    pub section: &'static str,
    pub preselected_name: &'static str,
    pub general_name: Option<&'static str>,
    pub note: &'static str,
}

pub const P52_1_1_MONONUCLEAR_PRESELECTED_NAMES: &[P52ParentHydrideNameStatus] = &[
    // P-52.1.1: phosphane/arsane/stibane/bismuthane are preselected; phosphine/arsine/stibine/
    // bismuthine are retained for general nomenclature only.
    P52ParentHydrideNameStatus {
        section: "P-52.1.1",
        preselected_name: "phosphane",
        general_name: Some("phosphine"),
        note: "PH3 mononuclear parent hydride",
    },
    P52ParentHydrideNameStatus {
        section: "P-52.1.1",
        preselected_name: "arsane",
        general_name: Some("arsine"),
        note: "AsH3 mononuclear parent hydride",
    },
    P52ParentHydrideNameStatus {
        section: "P-52.1.1",
        preselected_name: "stibane",
        general_name: Some("stibine"),
        note: "SbH3 mononuclear parent hydride",
    },
    P52ParentHydrideNameStatus {
        section: "P-52.1.1",
        preselected_name: "bismuthane",
        general_name: Some("bismuthine"),
        note: "BiH3 mononuclear parent hydride",
    },
];

pub const P52_1_2_POLYNUCLEAR_PRESELECTED_NAMES: &[P52ParentHydrideNameStatus] = &[
    // P-52.1.2: hydrazine is the preselected N2H4 name; diazane remains systematic general use.
    P52ParentHydrideNameStatus {
        section: "P-52.1.2",
        preselected_name: "hydrazine",
        general_name: Some("diazane"),
        note: "NH2-NH2 homogeneous acyclic polynuclear parent hydride",
    },
];

pub fn p52_preselected_parent_hydride_name(
    name: &str,
) -> Option<&'static P52ParentHydrideNameStatus> {
    let needle = name.trim().to_ascii_lowercase();
    P52_1_1_MONONUCLEAR_PRESELECTED_NAMES
        .iter()
        .chain(P52_1_2_POLYNUCLEAR_PRESELECTED_NAMES.iter())
        .find(|entry| {
            entry.preselected_name == needle || entry.general_name.is_some_and(|g| g == needle)
        })
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P5213AlternatingHeteroParentProfile {
    pub alternating_ab: bool,
    pub contains_carbon_as_a_or_b: bool,
    pub contains_halogen_as_a_or_b: bool,
    pub contains_nitrogen_as_a_or_b: bool,
    pub amine_characteristic_group_recognized: bool,
}

pub fn p52_1_3_heterogeneous_acyclic_preselection_applies(
    profile: P5213AlternatingHeteroParentProfile,
) -> bool {
    // P-52.1.3: alternating a(ba)n parent hydrides are preselected except where carbon or halogen
    // participates. Under the current recommendations an N atom that has amine character is
    // recognized as such, so the substitutive amine route wins instead of the old heterane route.
    profile.alternating_ab
        && !profile.contains_carbon_as_a_or_b
        && !profile.contains_halogen_as_a_or_b
        && !(profile.contains_nitrogen_as_a_or_b && profile.amine_characteristic_group_recognized)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P5214NonstandardBondingExample {
    pub section: &'static str,
    pub formula: &'static str,
    pub preselected_name: &'static str,
    pub rejected_general_name: Option<&'static str>,
}

pub const P52_1_4_NONSTANDARD_BONDING_PRESELECTED: &[P5214NonstandardBondingExample] = &[
    // P-52.1.4: nonstandard bonding numbers use lambda-marked preselected parent hydride names.
    P5214NonstandardBondingExample {
        section: "P-52.1.4",
        formula: "PH5",
        preselected_name: "λ5-phosphane",
        rejected_general_name: Some("phosphorane"),
    },
    P5214NonstandardBondingExample {
        section: "P-52.1.4",
        formula: "AsH5",
        preselected_name: "λ5-arsane",
        rejected_general_name: Some("arsorane"),
    },
    P5214NonstandardBondingExample {
        section: "P-52.1.4",
        formula: "SH4",
        preselected_name: "λ4-sulfane",
        rejected_general_name: Some("sulfurane"),
    },
    P5214NonstandardBondingExample {
        section: "P-52.1.4",
        formula: "SH6",
        preselected_name: "λ6-sulfane",
        rejected_general_name: Some("persulfurane"),
    },
    P5214NonstandardBondingExample {
        section: "P-52.1.4",
        formula: "IH3",
        preselected_name: "λ3-iodane",
        rejected_general_name: Some("iodinane"),
    },
    P5214NonstandardBondingExample {
        section: "P-52.1.4",
        formula: "IH5",
        preselected_name: "λ5-iodane",
        rejected_general_name: Some("periodinane"),
    },
    P5214NonstandardBondingExample {
        section: "P-52.1.4",
        formula: "SbH5",
        preselected_name: "λ5-stibane",
        rejected_general_name: Some("stiborane"),
    },
    P5214NonstandardBondingExample {
        section: "P-52.1.4",
        formula: "H4S3",
        preselected_name: "2λ4-trisulfane",
        rejected_general_name: None,
    },
];

pub fn p52_1_4_nonstandard_bonding_name(
    formula: &str,
) -> Option<&'static P5214NonstandardBondingExample> {
    P52_1_4_NONSTANDARD_BONDING_PRESELECTED
        .iter()
        .find(|entry| entry.formula == formula)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P5215HeteromonocyclePreselection {
    HantzschWidmanTenOrFewer,
    SkeletalReplacementMoreThanTen,
    CycloAlternativeGeneralOnly,
    FinalERequiredInPin,
}

pub fn p52_1_5_heteromonocycle_preselection(
    ring_atoms: usize,
) -> Result<P5215HeteromonocyclePreselection, String> {
    // P-52.1.5: Hantzsch-Widman names for noncarbon heteromonocycles keep final "e" in PINs;
    // rings above ten atoms use skeletal replacement, while cyclo names are general alternatives.
    match ring_atoms {
        3..=10 => Ok(P5215HeteromonocyclePreselection::HantzschWidmanTenOrFewer),
        11.. => Ok(P5215HeteromonocyclePreselection::SkeletalReplacementMoreThanTen),
        _ => Err("P-52.1.5 heteromonocycle parent needs at least three ring atoms".into()),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P5216VonBaeyerSpiroPreselection {
    HomogeneousHeteroVonBaeyerOrSpiro,
    AlternatingHeteroVonBaeyerOrSpiro,
    SkeletalReplacementGeneralAlternative,
}

pub fn p52_1_6_von_baeyer_spiro_preselection(
    alternating_heteroatoms: bool,
) -> P5216VonBaeyerSpiroPreselection {
    // P-52.1.6: homogeneous systems use bicyclo/spiro plus the total heteroatom hydride name;
    // alternating [ab]n systems use the skeletal-replacement a/b atom names in the source order.
    if alternating_heteroatoms {
        P5216VonBaeyerSpiroPreselection::AlternatingHeteroVonBaeyerOrSpiro
    } else {
        P5216VonBaeyerSpiroPreselection::HomogeneousHeteroVonBaeyerOrSpiro
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P5217FusedHeteropolycyclePreselection {
    FusionNomenclaturePreselected,
    SkeletalReplacementHydrocarbonFusionGeneralAlternative,
}

pub fn p52_1_7_fused_heteropolycycle_preselection(
    as_preferred_name: bool,
) -> P5217FusedHeteropolycyclePreselection {
    // P-52.1.7: fused heterobi/polycycles use fusion nomenclature for preselected names; prefixing
    // a-prefixes to the hydrocarbon fused system is reserved for general nomenclature.
    if as_preferred_name {
        P5217FusedHeteropolycyclePreselection::FusionNomenclaturePreselected
    } else {
        P5217FusedHeteropolycyclePreselection::SkeletalReplacementHydrocarbonFusionGeneralAlternative
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P5221HydrocarbonNameUse {
    PinParentHydride,
    PinButNoSubstitution,
    FusionComponentPin,
    GeneralOnly,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P5221HydrocarbonNameRule {
    pub section: &'static str,
    pub name: &'static str,
    pub use_class: P5221HydrocarbonNameUse,
    pub note: &'static str,
}

pub const P52_2_1_HYDROCARBON_NAME_RULES: &[P5221HydrocarbonNameRule] = &[
    // P-52.2.1.1: the first four alkane names are PIN parent hydrides.
    P5221HydrocarbonNameRule {
        section: "P-52.2.1",
        name: "methane",
        use_class: P5221HydrocarbonNameUse::PinParentHydride,
        note: "CH4 parent hydride",
    },
    P5221HydrocarbonNameRule {
        section: "P-52.2.1",
        name: "ethane",
        use_class: P5221HydrocarbonNameUse::PinParentHydride,
        note: "CH3-CH3 parent hydride",
    },
    P5221HydrocarbonNameRule {
        section: "P-52.2.1",
        name: "propane",
        use_class: P5221HydrocarbonNameUse::PinParentHydride,
        note: "CH3-CH2-CH3 parent hydride",
    },
    P5221HydrocarbonNameRule {
        section: "P-52.2.1",
        name: "butane",
        use_class: P5221HydrocarbonNameUse::PinParentHydride,
        note: "CH3-CH2-CH2-CH3 parent hydride",
    },
    P5221HydrocarbonNameRule {
        section: "P-52.2.1",
        name: "acetylene",
        use_class: P5221HydrocarbonNameUse::PinButNoSubstitution,
        note: "retained PIN for HCCH; substitution is not allowed for PINs",
    },
    // P-52.2.1.2: [n]annulene is PIN material as a fusion component, not benzene's PIN.
    P5221HydrocarbonNameRule {
        section: "P-52.2.1",
        name: "[n]annulene",
        use_class: P5221HydrocarbonNameUse::FusionComponentPin,
        note: "parent component in fusion nomenclature; monocycle name itself is general only",
    },
];

pub fn p52_2_1_hydrocarbon_name_rule(name: &str) -> Option<&'static P5221HydrocarbonNameRule> {
    let needle = name.trim().to_ascii_lowercase();
    P52_2_1_HYDROCARBON_NAME_RULES
        .iter()
        .find(|entry| entry.name == needle)
}

pub fn p52_2_1_cycloalkene_name_is_pin(generated_from_corresponding_cycloalkane: bool) -> bool {
    // P-52.2.1.2: preferred cycloalkene and cycloalkapolyene names are
    // generated from the corresponding cycloalkane names. This is separate
    // from the [n]annulene route, whose uses are restricted by this section.
    generated_from_corresponding_cycloalkane
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P5222HeteroNameRule {
    FormazanRetainedPin,
    HydrazinePreferredName,
    HantzschWidmanTenOrFewer,
    OxazoleRetainedGeneralOnly,
    FinalERequiredForPin,
}

pub fn p52_2_2_hetero_name_rules() -> &'static [P5222HeteroNameRule] {
    // P-52.2.2: retained heteroacyclic names and Hantzsch-Widman heteromonocycle spelling policy.
    &[
        P5222HeteroNameRule::FormazanRetainedPin,
        P5222HeteroNameRule::HydrazinePreferredName,
        P5222HeteroNameRule::HantzschWidmanTenOrFewer,
        P5222HeteroNameRule::OxazoleRetainedGeneralOnly,
        P5222HeteroNameRule::FinalERequiredForPin,
    ]
}

pub fn p52_2_2_preferred_hetero_name(name: &str) -> Option<&'static str> {
    // P-52.2.2.1: retained preferred acyclic parent names.
    // P-52.2.2.2: the locanted Hantzsch-Widman spelling, including final
    // "e", is the PIN; the unlocanted retained spellings remain general.
    match name.trim().to_ascii_lowercase().as_str() {
        "formazan" => Some("formazan"),
        "hydrazine" | "diazane" => Some("hydrazine"),
        "oxazole" | "1,3-oxazole" => Some("1,3-oxazole"),
        "isoxazole" | "1,2-oxazole" => Some("1,2-oxazole"),
        "thiazole" | "1,3-thiazole" => Some("1,3-thiazole"),
        "isothiazole" | "1,2-thiazole" => Some("1,2-thiazole"),
        _ => None,
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P5223LargeHeteromonocycleNameUse {
    SkeletalReplacementEnePin,
    AnnuleneGeneralOnly,
    IneFusionComponentPin,
    AnnuleneNotFusionComponent,
}

pub fn p52_2_3_large_unsaturated_heteromonocycle_use(
    ring_atoms: usize,
    maximum_noncumulative_double_bonds: bool,
    as_fusion_component: bool,
    using_annulene_name: bool,
) -> Result<P5223LargeHeteromonocycleNameUse, String> {
    // P-52.2.3: >10-member unsaturated heteromonocycles use skeletal-replacement ene/adiene PINs;
    // skeletal-replaced annulene names are general-only and never heterocyclic fusion components.
    if ring_atoms <= 10 {
        return Err("P-52.2.3 applies only above ten ring members".into());
    }
    if using_annulene_name {
        return Ok(if as_fusion_component {
            P5223LargeHeteromonocycleNameUse::AnnuleneNotFusionComponent
        } else {
            P5223LargeHeteromonocycleNameUse::AnnuleneGeneralOnly
        });
    }
    if as_fusion_component && maximum_noncumulative_double_bonds {
        Ok(P5223LargeHeteromonocycleNameUse::IneFusionComponentPin)
    } else {
        Ok(P5223LargeHeteromonocycleNameUse::SkeletalReplacementEnePin)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P5224FusionRule {
    RequiresAtLeastTwoFiveMemberOrLargerRings,
    UseVonBaeyerWhenFusionPinNotAllowed,
    LargeIneHeteromonocycleAllowedAsFusionComponent,
    SymmetricOddInterparentMultiparentSystem,
    LessSeniorParentMayBeSelectedToPermitFusion,
    BenzoHeterocycleMayBeSingleComponent,
    SkeletalReplacementOnlyForLimitedFusionCases,
    BridgeAfterProperFusionName,
}

pub fn p52_2_4_fusion_rules() -> &'static [P5224FusionRule] {
    &[
        // P-52.2.4.1
        P5224FusionRule::RequiresAtLeastTwoFiveMemberOrLargerRings,
        P5224FusionRule::UseVonBaeyerWhenFusionPinNotAllowed,
        // P-52.2.4.2
        P5224FusionRule::LargeIneHeteromonocycleAllowedAsFusionComponent,
        // P-52.2.4.3
        P5224FusionRule::SymmetricOddInterparentMultiparentSystem,
        // P-52.2.4.4
        P5224FusionRule::LessSeniorParentMayBeSelectedToPermitFusion,
        P5224FusionRule::BenzoHeterocycleMayBeSingleComponent,
        P5224FusionRule::SkeletalReplacementOnlyForLimitedFusionCases,
        P5224FusionRule::BridgeAfterProperFusionName,
    ]
}

pub fn p52_2_4_1_fusion_pin_allowed(ring_sizes: &[usize]) -> bool {
    // P-52.2.4.1: a preferred fusion name needs at least two rings of five or more members.
    ring_sizes.iter().filter(|&&size| size >= 5).count() >= 2
}

pub fn p52_2_4_2_large_heteromonocycle_fusion_component_allowed(
    ring_atoms: usize,
    maximum_noncumulative_double_bonds: bool,
    uses_ine_ending: bool,
    uses_annulene_name: bool,
) -> bool {
    // P-52.2.4.2: a >10-member heteromonocycle with the maximum number of
    // noncumulative double bonds can be an attached or parent fusion
    // component only in the source-prescribed "ine" form. A skeletal-
    // replacement [n]annulene name is excluded from fusion construction.
    ring_atoms > 10 && maximum_noncumulative_double_bonds && uses_ine_ending && !uses_annulene_name
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P52243MultiparentFusionProfile {
    pub possible_parent_components: usize,
    pub interparent_components: usize,
    pub interparent_order_symmetric: bool,
}

pub fn p52_2_4_3_treat_as_multiparent_fusion(profile: P52243MultiparentFusionProfile) -> bool {
    // P-52.2.4.3: three or more, and an odd number of, symmetrically ordered
    // interparent components between possible parents make the whole fused
    // system a multiparent system, with primed locants by interparent order.
    profile.possible_parent_components >= 2
        && profile.interparent_components >= 3
        && profile.interparent_components % 2 == 1
        && profile.interparent_order_symmetric
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P5225PhaneNameDecision {
    CyclicPhanePin,
    LinearPhanePin,
    FusedOrBridgedOrVonBaeyerPin,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P5225PhaneProfile {
    pub cyclic: bool,
    pub nodes: usize,
    pub rings_or_ring_systems: usize,
    pub terminal_rings_or_ring_systems: usize,
    pub mancude_ring_or_system_present: bool,
    pub rings_not_ortho_or_peri_fused_to_phane_ring: usize,
}

pub fn p52_2_5_phane_name_decision(profile: P5225PhaneProfile) -> P5225PhaneNameDecision {
    // P-52.2.5.1-P-52.2.5.3: phane names are preferred only when the cyclic/linear node, ring, and
    // mancude requirements are met; otherwise fused, bridged-fused, or von Baeyer naming wins.
    if profile.cyclic
        && profile.nodes >= 6
        && profile.rings_not_ortho_or_peri_fused_to_phane_ring >= 2
        && profile.mancude_ring_or_system_present
    {
        return P5225PhaneNameDecision::CyclicPhanePin;
    }
    if !profile.cyclic
        && profile.nodes >= 7
        && profile.rings_or_ring_systems >= 4
        && profile.terminal_rings_or_ring_systems >= 2
    {
        return P5225PhaneNameDecision::LinearPhanePin;
    }
    P5225PhaneNameDecision::FusedOrBridgedOrVonBaeyerPin
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P5226FullereneBase {
    C60Ih56,
    C70D5h6_56,
}

impl P5226FullereneBase {
    fn thresholds(self) -> (usize, usize) {
        match self {
            // P-52.2.6.1: modified C60 fullerene names require at least 31 C and 11 rings.
            P5226FullereneBase::C60Ih56 => (31, 11),
            // P-52.2.6.1: modified C70 fullerene names require at least 36 C and 13 rings.
            P5226FullereneBase::C70D5h6_56 => (36, 13),
        }
    }
}

pub fn p52_2_6_modified_fullerene_name_is_pin(
    base: P5226FullereneBase,
    carbon_atoms: usize,
    five_or_six_membered_rings: usize,
) -> bool {
    // P-52.2.6.1: use nor/seco/seconor fullerene names only when both size thresholds are met.
    let (min_carbon_atoms, min_rings) = base.thresholds();
    carbon_atoms >= min_carbon_atoms && five_or_six_membered_rings >= min_rings
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P5227RingAssemblyDecision {
    ParentHydrideAssemblyPin,
    BiphenylOrPolyphenylSpecialCase,
    CompositeLocantsForThreeOrMoreComponents,
    PhanePreferredForSevenOrMoreRings,
}

pub fn p52_2_7_ring_assembly_decision(
    identical_cyclic_systems: bool,
    component_count: usize,
    phenyl_assembly: bool,
) -> Result<P5227RingAssemblyDecision, String> {
    // P-52.2.7: identical cyclic assemblies use parent hydride names and explicit locants; benzene
    // is not used for biphenyl/polyphenyl, three or more components use composite locants, and
    // seven or more rings/ring systems route to phane names.
    if !identical_cyclic_systems || component_count < 2 {
        return Err("P-52.2.7 requires at least two identical cyclic systems".into());
    }
    if component_count >= 7 {
        Ok(P5227RingAssemblyDecision::PhanePreferredForSevenOrMoreRings)
    } else if phenyl_assembly {
        Ok(P5227RingAssemblyDecision::BiphenylOrPolyphenylSpecialCase)
    } else if component_count >= 3 {
        Ok(P5227RingAssemblyDecision::CompositeLocantsForThreeOrMoreComponents)
    } else {
        Ok(P5227RingAssemblyDecision::ParentHydrideAssemblyPin)
    }
}

pub fn p52_2_8_ring_selected_over_chain_as_parent_hydride(
    same_heteroatom_class: bool,
    same_principal_characteristic_group_count: bool,
) -> bool {
    // P-52.2.8: within the same heteroatom class and principal-group count, a ring is always the
    // PIN parent hydride; general nomenclature may still choose chain emphasis.
    same_heteroatom_class && same_principal_characteristic_group_count
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P53RetainedParentHydrideStatus {
    FullySubstitutablePreferredParent,
    LimitedSubstitutionPreferredParent,
    LimitedSubstitutionGeneralOnlyParent,
    NoLongerRecommendedRetainedParent,
    FusionComponentRetainedPreferred,
}

pub fn p53_retained_parent_hydride_status(name: &str) -> Option<P53RetainedParentHydrideStatus> {
    // P-53: retained parent hydride names differ by substitutability and recommendation status.
    match name.trim().to_ascii_lowercase().as_str() {
        "methane" | "ethane" | "propane" | "butane" => {
            Some(P53RetainedParentHydrideStatus::FullySubstitutablePreferredParent)
        }
        "benzene" | "naphthalene" | "anthracene" | "indene" | "1h-indene" => {
            Some(P53RetainedParentHydrideStatus::FusionComponentRetainedPreferred)
        }
        "toluene" | "xylene" | "1,2-xylene" | "1,3-xylene" | "1,4-xylene" => {
            Some(P53RetainedParentHydrideStatus::LimitedSubstitutionPreferredParent)
        }
        "mesitylene" => Some(P53RetainedParentHydrideStatus::LimitedSubstitutionGeneralOnlyParent),
        "cumene" | "cymene" => {
            Some(P53RetainedParentHydrideStatus::NoLongerRecommendedRetainedParent)
        }
        _ => None,
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P54HydrogenationMethod {
    ChangeAneToEneYne,
    HydroPrefixForMancudeSaturation,
    DehydroPrefixForMancudeDehydrogenation,
}

pub fn p54_1_hydrogenation_methods() -> &'static [P54HydrogenationMethod] {
    // P-54.1: three modification methods are available for parent hydride hydrogenation level.
    &[
        P54HydrogenationMethod::ChangeAneToEneYne,
        P54HydrogenationMethod::HydroPrefixForMancudeSaturation,
        P54HydrogenationMethod::DehydroPrefixForMancudeDehydrogenation,
    ]
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P54MonocyclicCarbocycleUnsaturationMethod {
    EneYnePin,
    AnnuleneGeneralOnly,
}

pub fn p54_2_monocyclic_carbocycle_unsaturation_method(
    using_annulene_name: bool,
) -> P54MonocyclicCarbocycleUnsaturationMethod {
    // P-54.2: ene/yne endings generate PINs; annulene names are general nomenclature here.
    if using_annulene_name {
        P54MonocyclicCarbocycleUnsaturationMethod::AnnuleneGeneralOnly
    } else {
        P54MonocyclicCarbocycleUnsaturationMethod::EneYnePin
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P543RingAssemblyHydrogenationDecision {
    HydroPrefixPin,
    BenzeneCyclohexaneTwoRingException,
    PhanePinWhenP5225Met,
}

pub fn p54_3_ring_assembly_hydrogenation_decision(
    two_ring_benzene_cyclohexane: bool,
    phane_conditions_met: bool,
) -> P543RingAssemblyHydrogenationDecision {
    // P-54.3: mixed mancude/saturated identical ring assemblies prefer hydro prefixes, except the
    // benzene/cyclohexane two-ring case; if P-52.2.5 phane conditions are met, phane wins.
    if phane_conditions_met {
        P543RingAssemblyHydrogenationDecision::PhanePinWhenP5225Met
    } else if two_ring_benzene_cyclohexane {
        P543RingAssemblyHydrogenationDecision::BenzeneCyclohexaneTwoRingException
    } else {
        P543RingAssemblyHydrogenationDecision::HydroPrefixPin
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P544HeterocycleHydrogenationRule {
    HantzschWidmanFullyUnsaturatedOrSaturatedPins,
    HydroPrefixPinForPartialUnsaturation,
    DehydroGeneralOnlyForHantzschWidmanHydrogenation,
    FinalERequiredForPin,
    SaturatedHeteromonocycleHantzschWidmanOrRetainedPin,
    HydroOrCycloSaturatedAlternativesGeneralOnly,
    RetainedFusionMancudePin,
    HydroPrefixPinForPartiallyOrFullySaturatedFusion,
    HydroPrefixDetachableButNotAlphabetized,
    PartiallySaturatedRetainedHeterocyclesGeneralOnly,
    DehydroPinForDehydrogenatedMancude,
    DehydroMayIntroduceMultipleBondsInGeneralNomenclature,
    DehydroDetachableButNotAlphabetized,
}

pub fn p54_4_hydrogenation_rules() -> &'static [P544HeterocycleHydrogenationRule] {
    &[
        // P-54.4.1
        P544HeterocycleHydrogenationRule::HantzschWidmanFullyUnsaturatedOrSaturatedPins,
        P544HeterocycleHydrogenationRule::HydroPrefixPinForPartialUnsaturation,
        P544HeterocycleHydrogenationRule::DehydroGeneralOnlyForHantzschWidmanHydrogenation,
        P544HeterocycleHydrogenationRule::FinalERequiredForPin,
        // P-54.4.2
        P544HeterocycleHydrogenationRule::SaturatedHeteromonocycleHantzschWidmanOrRetainedPin,
        P544HeterocycleHydrogenationRule::HydroOrCycloSaturatedAlternativesGeneralOnly,
        // P-54.4.3
        P544HeterocycleHydrogenationRule::RetainedFusionMancudePin,
        P544HeterocycleHydrogenationRule::HydroPrefixPinForPartiallyOrFullySaturatedFusion,
        P544HeterocycleHydrogenationRule::HydroPrefixDetachableButNotAlphabetized,
        P544HeterocycleHydrogenationRule::PartiallySaturatedRetainedHeterocyclesGeneralOnly,
        // P-54.4.4
        P544HeterocycleHydrogenationRule::DehydroPinForDehydrogenatedMancude,
        P544HeterocycleHydrogenationRule::DehydroMayIntroduceMultipleBondsInGeneralNomenclature,
        P544HeterocycleHydrogenationRule::DehydroDetachableButNotAlphabetized,
    ]
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P54HydrogenationLocantPriority {
    IndicatedHydrogen,
    AddedIndicatedHydrogen,
    Suffix,
    HydroOrDehydroPrefix,
}

pub fn p54_hydrogenation_locant_priority() -> &'static [P54HydrogenationLocantPriority] {
    // P-54.4 introductory box/P-54.4.3/P-54.4.4: lowest locants for
    // hydro/dehydro are assigned only after the parent numbering has given
    // priority to indicated H, added indicated H, and suffixes.
    &[
        P54HydrogenationLocantPriority::IndicatedHydrogen,
        P54HydrogenationLocantPriority::AddedIndicatedHydrogen,
        P54HydrogenationLocantPriority::Suffix,
        P54HydrogenationLocantPriority::HydroOrDehydroPrefix,
    ]
}

pub fn p54_hydro_dehydro_prefix_is_alphabetized(prefix: &str) -> Result<bool, String> {
    // P-54.4.3/P-54.4.4: hydro/dehydro are detachable hydrogenation prefixes but not alphabetized
    // with ordinary detachable substituent prefixes when modifying parent hydrides.
    match prefix.trim().to_ascii_lowercase().as_str() {
        "hydro" | "dehydro" => Ok(false),
        "" => Err("P-54 hydrogenation prefix cannot be empty".into()),
        _ => Ok(true),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P55RetainedFunctionalParentSubstitution {
    PreferredSubstitutionAllowed,
    PreferredSubstitutionProhibited,
    PreferredSubstitutionLimited,
    GeneralOnlyTraditionalUse,
}

pub fn p55_retained_functional_parent_substitution(
    name: &str,
) -> Option<P55RetainedFunctionalParentSubstitution> {
    // P-55: retained functional parent PIN use is sharply limited; anisole/tert-butoxy prohibit
    // substitution, while formic acid/formyl are limited. Other P-34.1 retained PIN parents remain
    // substitutable subject to characteristic-group seniority.
    match name.trim().to_ascii_lowercase().as_str() {
        "anisole" | "tert-butoxy" => {
            Some(P55RetainedFunctionalParentSubstitution::PreferredSubstitutionProhibited)
        }
        "formic acid" | "formyl" => {
            Some(P55RetainedFunctionalParentSubstitution::PreferredSubstitutionLimited)
        }
        value
            if p34_1_retained_functional_parent(value).is_ok_and(|record| {
                record.name_basis == P341FunctionalParentNameBasis::RetainedOrPreselected
            }) =>
        {
            Some(P55RetainedFunctionalParentSubstitution::PreferredSubstitutionAllowed)
        }
        _ => None,
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P56SuffixReplacementRule {
    PeroxolPreferredOverHydroperoxideFunctionalClass,
    ChalcogenPeroxolReplacesSulfenicAcidFamily,
    ImidamideReplacesAmidine,
    CarboximidamideReplacesCarboxamidine,
}

pub fn p56_suffix_replacement_rules() -> &'static [P56SuffixReplacementRule] {
    &[
        // P-56.1
        P56SuffixReplacementRule::PeroxolPreferredOverHydroperoxideFunctionalClass,
        // P-56.2
        P56SuffixReplacementRule::ChalcogenPeroxolReplacesSulfenicAcidFamily,
        // P-56.3
        P56SuffixReplacementRule::ImidamideReplacesAmidine,
        P56SuffixReplacementRule::CarboximidamideReplacesCarboxamidine,
    ]
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P562ChalcogenPeroxolSuffix {
    pub replaced_suffix_family: &'static str,
    pub preferred_suffix: &'static str,
    pub example_pin: &'static str,
}

pub const P56_2_CHALCOGEN_PEROXOL_SUFFIXES: &[P562ChalcogenPeroxolSuffix] = &[
    // P-56.2: discarded sulfenic-acid analogue suffixes are replaced by chalcogen peroxol suffixes.
    P562ChalcogenPeroxolSuffix {
        replaced_suffix_family: "sulfenic acid",
        preferred_suffix: "SO-thioperoxol",
        example_pin: "methane-SO-thioperoxol",
    },
    P562ChalcogenPeroxolSuffix {
        replaced_suffix_family: "selenoselenic acid",
        preferred_suffix: "diselenoperoxol",
        example_pin: "benzenediselenoperoxol",
    },
    P562ChalcogenPeroxolSuffix {
        replaced_suffix_family: "sulfenic/selenonic/telluronic analogues",
        preferred_suffix: "SeO-selenoperoxol",
        example_pin: "SeO-selenoperoxol family",
    },
    P562ChalcogenPeroxolSuffix {
        replaced_suffix_family: "sulfenic/selenonic/telluronic analogues",
        preferred_suffix: "dithioperoxol",
        example_pin: "dithioperoxol family",
    },
    P562ChalcogenPeroxolSuffix {
        replaced_suffix_family: "sulfenic/selenonic/telluronic analogues",
        preferred_suffix: "TeS-tellurothioperoxol",
        example_pin: "TeS-tellurothioperoxol family",
    },
    P562ChalcogenPeroxolSuffix {
        replaced_suffix_family: "sulfenic/selenonic/telluronic analogues",
        preferred_suffix: "SeTe-selenotelluroperoxol",
        example_pin: "SeTe-selenotelluroperoxol family",
    },
    P562ChalcogenPeroxolSuffix {
        replaced_suffix_family: "sulfenic/selenonic/telluronic analogues",
        preferred_suffix: "TeSe-telluroselenoperoxol",
        example_pin: "TeSe-telluroselenoperoxol family",
    },
];

pub fn p56_2_chalcogen_peroxol_suffix(suffix: &str) -> Option<&'static P562ChalcogenPeroxolSuffix> {
    let needle = suffix.trim().to_ascii_lowercase();
    P56_2_CHALCOGEN_PEROXOL_SUFFIXES
        .iter()
        .find(|entry| entry.preferred_suffix.eq_ignore_ascii_case(&needle))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P564DivalentPrefixEnding {
    RetainedMethyleneForCh2Diyl,
    RetainedEthyleneGeneralOnly,
    RetainedPhenylenePreferred,
    DiylForSeparatedFreeValences,
    YlideneForDoubleBondFreeValences,
    YleneGeneralOrCasOnly,
}

pub fn p56_4_divalent_prefix_ending(preferred_prefix: &str) -> Option<P564DivalentPrefixEnding> {
    // P-56.4: ylene is discarded for PIN divalent prefixes except retained methylene; diyl marks
    // separated free valences and ylidene marks double-bond free valences.
    match preferred_prefix.trim().to_ascii_lowercase().as_str() {
        "methylene" => Some(P564DivalentPrefixEnding::RetainedMethyleneForCh2Diyl),
        "ethylene" => Some(P564DivalentPrefixEnding::RetainedEthyleneGeneralOnly),
        "phenylene" => Some(P564DivalentPrefixEnding::RetainedPhenylenePreferred),
        value if value.ends_with("diyl") => {
            Some(P564DivalentPrefixEnding::DiylForSeparatedFreeValences)
        }
        value if value.ends_with("ylidene") => {
            Some(P564DivalentPrefixEnding::YlideneForDoubleBondFreeValences)
        }
        value if value.ends_with("ylene") => Some(P564DivalentPrefixEnding::YleneGeneralOrCasOnly),
        _ => None,
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P581PreferredNameCondition {
    ApplyParentSeniorityFromP45,
    ParentAndComponentsAllPreferred,
    GeneralOnlyWhenAnyComponentIsGeneralOnly,
}

pub fn p58_1_preferred_name_conditions() -> &'static [P581PreferredNameCondition] {
    &[
        // P-58.1
        P581PreferredNameCondition::ApplyParentSeniorityFromP45,
        P581PreferredNameCondition::ParentAndComponentsAllPreferred,
        P581PreferredNameCondition::GeneralOnlyWhenAnyComponentIsGeneralOnly,
    ]
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P581NameStatus {
    PreferredIupacName,
    GeneralNomenclatureOnly,
}

pub fn p58_1_name_status(
    parent_name_is_preferred: bool,
    component_names_are_preferred: &[bool],
) -> P581NameStatus {
    // P-58.1 (Blue Book 2013, p. 469): the selected parent and every component
    // used to construct the name must themselves be preferred for the result
    // to be a PIN.
    if parent_name_is_preferred && component_names_are_preferred.iter().all(|value| *value) {
        P581NameStatus::PreferredIupacName
    } else {
        P581NameStatus::GeneralNomenclatureOnly
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P582HydrogenNotationRule {
    IndicatedHydrogenAtFrontForSpiroBridgedAssembly,
    PreferredNamesMustCitePresentIndicatedHydrogen,
    LowestNonfusionPeripheralLocants,
    AddedIndicatedHydrogenAfterFeatureLocantInParentheses,
    AddedIndicatedHydrogenPreferredOverNondetachableHydro,
    OmitAddedIndicatedHydrogenWhenPairSimplyRemovesDoubleBond,
    PrefixesAfterHydrogenAccommodation,
}

pub fn p58_2_hydrogen_notation_rules() -> &'static [P582HydrogenNotationRule] {
    &[
        // P-58.2.1
        P582HydrogenNotationRule::IndicatedHydrogenAtFrontForSpiroBridgedAssembly,
        P582HydrogenNotationRule::PreferredNamesMustCitePresentIndicatedHydrogen,
        P582HydrogenNotationRule::LowestNonfusionPeripheralLocants,
        // P-58.2.2
        P582HydrogenNotationRule::AddedIndicatedHydrogenAfterFeatureLocantInParentheses,
        P582HydrogenNotationRule::AddedIndicatedHydrogenPreferredOverNondetachableHydro,
        P582HydrogenNotationRule::OmitAddedIndicatedHydrogenWhenPairSimplyRemovesDoubleBond,
        // P-58.2.4
        P582HydrogenNotationRule::PrefixesAfterHydrogenAccommodation,
    ]
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P5821IndicatedHydrogenCandidate {
    pub locants: Vec<u16>,
    pub all_nonfusion_peripheral: bool,
    pub noncumulative_double_bonds: usize,
    pub structurally_permissible: bool,
}

pub fn select_p58_2_1_indicated_hydrogen_candidate(
    candidates: &[P5821IndicatedHydrogenCandidate],
) -> Result<&P5821IndicatedHydrogenCandidate, String> {
    // P-58.2.1.1-.1.2 (Blue Book 2013, pp. 469-471): among permissible
    // representations retain the maximum number of noncumulative double bonds
    // and then choose the lowest nonfusion-peripheral indicated-H locants.
    let mut eligible = candidates
        .iter()
        .filter(|candidate| {
            candidate.structurally_permissible
                && candidate.all_nonfusion_peripheral
                && !candidate.locants.is_empty()
        })
        .collect::<Vec<_>>();
    if eligible.is_empty() {
        return Err("P-58.2.1 has no permissible nonfusion-peripheral H candidate".into());
    }
    eligible.sort_by(|left, right| {
        right
            .noncumulative_double_bonds
            .cmp(&left.noncumulative_double_bonds)
            .then_with(|| {
                let mut left_locants = left.locants.clone();
                let mut right_locants = right.locants.clone();
                left_locants.sort_unstable();
                right_locants.sort_unstable();
                left_locants.cmp(&right_locants)
            })
    });
    let best = eligible[0];
    if eligible.get(1).is_some_and(|other| {
        other.noncumulative_double_bonds == best.noncumulative_double_bonds && {
            let mut best_locants = best.locants.clone();
            let mut other_locants = other.locants.clone();
            best_locants.sort_unstable();
            other_locants.sort_unstable();
            best_locants == other_locants
        }
    }) {
        return Err("P-58.2.1 leaves an unresolved equivalent indicated-H candidate".into());
    }
    Ok(best)
}

pub fn p58_2_2_added_indicated_hydrogen_count(
    feature_positions_requiring_hydrogen: usize,
    parent_hydrogens_available: usize,
    feature_positions_that_pairwise_remove_double_bonds: usize,
) -> Result<usize, String> {
    // P-58.2.2.1-.2.3: added indicated H supplies feature positions not
    // supplied by parent H, except that a pair of features which simply
    // removes a double bond creates no added-H demand.
    if feature_positions_that_pairwise_remove_double_bonds % 2 != 0
        || feature_positions_that_pairwise_remove_double_bonds
            > feature_positions_requiring_hydrogen
    {
        return Err(
            "P-58.2.2 pairwise double-bond removal needs an even valid position count".into(),
        );
    }
    Ok(feature_positions_requiring_hydrogen
        .saturating_sub(feature_positions_that_pairwise_remove_double_bonds)
        .saturating_sub(parent_hydrogens_available))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P5823HydrogenAccommodationPriority {
    IndicatedHydrogenAccommodatesAllFeatures,
    RemainingIndicatedHydrogenLowestPeripheralLocants,
    AddedIndicatedHydrogenForUnaccommodatedFeatures,
    IndicatedHydrogenOutranksAddedIndicatedHydrogenForLowLocants,
    HydroPrefixesAfterHydrogenAndSuffixAccommodation,
}

pub fn p58_2_3_hydrogen_accommodation_priorities() -> &'static [P5823HydrogenAccommodationPriority]
{
    &[
        // P-58.2.3.1.1-.1.4
        P5823HydrogenAccommodationPriority::IndicatedHydrogenAccommodatesAllFeatures,
        P5823HydrogenAccommodationPriority::RemainingIndicatedHydrogenLowestPeripheralLocants,
        P5823HydrogenAccommodationPriority::AddedIndicatedHydrogenForUnaccommodatedFeatures,
        P5823HydrogenAccommodationPriority::IndicatedHydrogenOutranksAddedIndicatedHydrogenForLowLocants,
        P5823HydrogenAccommodationPriority::HydroPrefixesAfterHydrogenAndSuffixAccommodation,
    ]
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P5823HydrogenAccommodationPlan {
    pub indicated_hydrogens_used_for_features: usize,
    pub remaining_indicated_hydrogens: usize,
    pub added_indicated_hydrogens: usize,
}

pub fn p58_2_3_hydrogen_accommodation_plan(
    indicated_hydrogens: usize,
    feature_positions_requiring_hydrogen: usize,
    feature_positions_that_pairwise_remove_double_bonds: usize,
) -> Result<P5823HydrogenAccommodationPlan, String> {
    // P-58.2.3.1.1-.1.4 (Blue Book 2013, pp. 473-477): use indicated H
    // first, preserve any unused indicated H at permissible peripheral
    // positions, then add indicated H for the remaining feature sites.
    if feature_positions_that_pairwise_remove_double_bonds % 2 != 0 {
        return Err("P-58.2.3 pairwise removal must contain complete feature pairs".into());
    }
    let demand = feature_positions_requiring_hydrogen
        .checked_sub(feature_positions_that_pairwise_remove_double_bonds)
        .ok_or_else(|| "P-58.2.3 pairwise removal exceeds feature demand".to_string())?;
    let indicated_used = indicated_hydrogens.min(demand);
    Ok(P5823HydrogenAccommodationPlan {
        indicated_hydrogens_used_for_features: indicated_used,
        remaining_indicated_hydrogens: indicated_hydrogens - indicated_used,
        added_indicated_hydrogens: demand - indicated_used,
    })
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P5825HydroMethodStatus {
    AddedIndicatedHydrogenPreferredForPin,
    NondetachableHydroGeneralOnly,
}

pub fn p58_2_5_hydro_method_status(preferred_iupac_name: bool) -> P5825HydroMethodStatus {
    // P-58.2.5: nondetachable hydro prefixes are not used in PINs; preferred names use the
    // indicated/added-indicated-H method instead.
    if preferred_iupac_name {
        P5825HydroMethodStatus::AddedIndicatedHydrogenPreferredForPin
    } else {
        P5825HydroMethodStatus::NondetachableHydroGeneralOnly
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P583HomogeneousHeteroacyclicRule {
    TerminalSameHeteroatomFunctionalityExtendsChain,
    BreakChainForPrincipalCharacteristicGroupOrCompulsoryPrefix,
    BoronChainsRouteToP68112,
    ChalcogenChainsRouteToP684,
}

pub fn p58_3_homogeneous_heteroacyclic_rules() -> &'static [P583HomogeneousHeteroacyclicRule] {
    &[
        // P-58.3.1
        P583HomogeneousHeteroacyclicRule::TerminalSameHeteroatomFunctionalityExtendsChain,
        P583HomogeneousHeteroacyclicRule::BoronChainsRouteToP68112,
        P583HomogeneousHeteroacyclicRule::ChalcogenChainsRouteToP684,
        // P-58.3.2
        P583HomogeneousHeteroacyclicRule::BreakChainForPrincipalCharacteristicGroupOrCompulsoryPrefix,
    ]
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P583HomogeneousHeteroacyclicDecision {
    ExtendHomogeneousChain,
    BreakChainForSeniorFunction,
    RouteBoronChainToP68112,
    RouteChalcogenChainToP684,
}

pub fn p58_3_homogeneous_heteroacyclic_decision(
    chain_element: &str,
    has_principal_group_functional_parent_or_compulsory_prefix: bool,
) -> P583HomogeneousHeteroacyclicDecision {
    // P-58.3.2 (Blue Book 2013, pp. 478-479): recognize a senior function,
    // functional parent, or compulsory prefix even when that breaks the chain.
    if has_principal_group_functional_parent_or_compulsory_prefix {
        return P583HomogeneousHeteroacyclicDecision::BreakChainForSeniorFunction;
    }
    // P-58.3.1: same-element terminal functionality extends the chain; boron
    // and chalcogen chains are routed to their class-specific rules.
    match chain_element.trim().to_ascii_lowercase().as_str() {
        "boron" | "b" => P583HomogeneousHeteroacyclicDecision::RouteBoronChainToP68112,
        "oxygen" | "sulfur" | "selenium" | "tellurium" | "o" | "s" | "se" | "te" => {
            P583HomogeneousHeteroacyclicDecision::RouteChalcogenChainToP684
        }
        _ => P583HomogeneousHeteroacyclicDecision::ExtendHomogeneousChain,
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P591MethodologyStep {
    DetermineNomenclatureTypeAndOperations,
    DeterminePrincipalCharacteristicGroup,
    SelectParentHydrideOrFunctionalParent,
    NameParentAndPrincipalGroup,
    DetermineAffixesAndPrefixes,
    NameNonprincipalGroupsAsPrefixes,
    AssembleNameUsingP14AndP16,
    AddStereochemicalDescriptors,
    ApplyCharacteristicGroupPrefixRules,
    NumberNomenclaturalFeatures,
}

pub fn p59_1_general_methodology_steps() -> &'static [P591MethodologyStep] {
    &[
        // P-59.1.1
        P591MethodologyStep::DetermineNomenclatureTypeAndOperations,
        // P-59.1.2
        P591MethodologyStep::DeterminePrincipalCharacteristicGroup,
        // P-59.1.3
        P591MethodologyStep::SelectParentHydrideOrFunctionalParent,
        // P-59.1.4
        P591MethodologyStep::NameParentAndPrincipalGroup,
        // P-59.1.5
        P591MethodologyStep::DetermineAffixesAndPrefixes,
        // P-59.1.6
        P591MethodologyStep::NameNonprincipalGroupsAsPrefixes,
        // P-59.1.7
        P591MethodologyStep::AssembleNameUsingP14AndP16,
        // P-59.1.8
        P591MethodologyStep::AddStereochemicalDescriptors,
        // P-59.1.9
        P591MethodologyStep::ApplyCharacteristicGroupPrefixRules,
        // P-59.1.10
        P591MethodologyStep::NumberNomenclaturalFeatures,
    ]
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P591SubstitutiveNamePlan {
    pub parent_hydride: String,
    pub complete_suffix: Option<String>,
    pub prefixes: Vec<SubstitutivePrefix>,
    /// Fully rendered Chapter P-9 descriptors, without a trailing hyphen.
    pub stereochemical_descriptors: Vec<String>,
}

pub fn construct_p59_1_substitutive_name(
    plan: &P591SubstitutiveNamePlan,
) -> Result<String, String> {
    // P-59.1.3-.1.6 (Blue Book 2013, pp. 480-481): parent choice,
    // principal-group seniority, prefix derivation, and numbering are
    // upstream typed decisions. P-59.1.7 then joins those components through
    // the P-14/P-15 construction path and P-59.1.8 prepends P-9 descriptors.
    let functionalized_parent = match &plan.complete_suffix {
        Some(suffix) => p59_1_9_parent_with_suffix(&plan.parent_hydride, suffix)?,
        None if !plan.parent_hydride.trim().is_empty() => plan.parent_hydride.trim().to_string(),
        None => return Err("P-59.1 needs a selected parent hydride".into()),
    };
    let name = construct_substitutive_name(&functionalized_parent, &plan.prefixes)?;
    if plan
        .stereochemical_descriptors
        .iter()
        .any(|descriptor| descriptor.trim().is_empty())
    {
        return Err("P-59.1.8 stereochemical descriptors cannot be empty".into());
    }
    if plan.stereochemical_descriptors.is_empty() {
        Ok(name)
    } else {
        Ok(format!(
            "{}-{name}",
            plan.stereochemical_descriptors.join("-")
        ))
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P5919AlwaysPrefixGroup {
    pub group_family: &'static str,
    pub prefix: &'static str,
    pub source_note: &'static str,
}

pub const P59_1_9_ALWAYS_PREFIX_GROUPS: &[P5919AlwaysPrefixGroup] = &[
    // P-59.1.9/Table 5.1: these characteristic groups are always prefixes in substitutive names.
    P5919AlwaysPrefixGroup {
        group_family: "halogen",
        prefix: "bromo/chloro/fluoro/iodo",
        source_note: "Group 17 halogens",
    },
    P5919AlwaysPrefixGroup {
        group_family: "halogen oxide",
        prefix: "bromosyl/bromyl/perbromyl/chlorosyl/chloryl/perchloryl/fluorosyl/fluoryl/perfluoryl/iodosyl/iodyl/periodyl",
        source_note: "chalcogen analogues included",
    },
    P5919AlwaysPrefixGroup {
        group_family: "alkoxy and chalcogen analogues",
        prefix: "alkoxy/sulfanyl/selanyl/tellanyl",
        source_note: "R is an organic substituent",
    },
    P5919AlwaysPrefixGroup {
        group_family: "peroxy and chalcogen analogues",
        prefix: "alkylperoxy",
        source_note: "chalcogen analogues included",
    },
    P5919AlwaysPrefixGroup {
        group_family: "nitrogen prefixes",
        prefix: "diazo/azido/isocyanato/isocyano/nitroso/nitro",
        source_note: "isothiocyanato and isoselenocyanato included",
    },
    P5919AlwaysPrefixGroup {
        group_family: "chalcogenyl oxides",
        prefix: "alkanesulfinyl/alkanesulfonyl",
        source_note: "selenium/tellurium and chalcogen analogues included",
    },
];

pub fn p59_1_9_always_prefix_group(prefix: &str) -> Option<&'static P5919AlwaysPrefixGroup> {
    // P-59.1.9/Table 5.1: lookup is family-level because the table is generative for R groups and
    // chalcogen/halogen oxide analogues rather than a finite compound list.
    P59_1_9_ALWAYS_PREFIX_GROUPS
        .iter()
        .find(|entry| entry.prefix.split('/').any(|item| item == prefix.trim()))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P5919AlwaysPrefixFamily {
    FixedTableEntry,
    OrganicOxy,
    OrganicPeroxy,
    OrganicChalcogen,
    OrganicChalcogenylOxide,
}

pub fn p59_1_9_is_always_prefix(prefix: &str, family: P5919AlwaysPrefixFamily) -> bool {
    // P-59.1.9/Table 5.1 (Blue Book 2013, pp. 480-481): retain the
    // explicitly tabulated fixed prefixes and recognize the R-dependent
    // families generatively. This avoids pretending that `alkoxy` is a
    // literal compound prefix while still classifying methoxy or phenoxy.
    let normalized = prefix.trim().to_ascii_lowercase();
    const FIXED: &[&str] = &[
        "bromo",
        "bromosyl",
        "bromyl",
        "perbromyl",
        "chloro",
        "chlorosyl",
        "chloryl",
        "perchloryl",
        "fluoro",
        "fluorosyl",
        "fluoryl",
        "perfluoryl",
        "iodo",
        "iodosyl",
        "iodyl",
        "periodyl",
        "diazo",
        "azido",
        "isocyanato",
        "isothiocyanato",
        "isoselenocyanato",
        "isocyano",
        "nitroso",
        "nitro",
    ];
    match family {
        P5919AlwaysPrefixFamily::FixedTableEntry => FIXED.contains(&normalized.as_str()),
        P5919AlwaysPrefixFamily::OrganicOxy => {
            normalized.ends_with("oxy") && normalized != "hydroxy"
        }
        P5919AlwaysPrefixFamily::OrganicPeroxy => {
            normalized.ends_with("peroxy") && normalized != "hydroperoxy"
        }
        P5919AlwaysPrefixFamily::OrganicChalcogen => {
            normalized.ends_with("sulfanyl")
                || normalized.ends_with("selanyl")
                || normalized.ends_with("tellanyl")
        }
        P5919AlwaysPrefixFamily::OrganicChalcogenylOxide => {
            normalized.ends_with("sulfinyl")
                || normalized.ends_with("sulfonyl")
                || normalized.ends_with("seleninyl")
                || normalized.ends_with("selenonyl")
                || normalized.ends_with("tellurinyl")
                || normalized.ends_with("telluronyl")
        }
    }
}

pub fn p59_1_9_parent_with_suffix(
    parent_hydride: &str,
    complete_suffix: &str,
) -> Result<String, String> {
    // P-59.1.9 (Blue Book 2013, pp. 480-481): elide a terminal `e` only
    // when the complete suffix begins with a vowel. Intervening locants do
    // not affect that decision; a multiplicative prefix such as `di` does.
    let parent = parent_hydride.trim();
    let suffix = complete_suffix.trim();
    if parent.is_empty() || suffix.is_empty() {
        return Err("P-59.1.9 parent and complete suffix must be nonempty".into());
    }
    let first_suffix_letter = suffix
        .chars()
        .find(|character| character.is_ascii_alphabetic())
        .ok_or_else(|| "P-59.1.9 complete suffix needs an alphabetic component".to_string())?
        .to_ascii_lowercase();
    let elide_e =
        matches!(first_suffix_letter, 'a' | 'e' | 'i' | 'o' | 'u') && parent.ends_with('e');
    let stem = if elide_e {
        &parent[..parent.len() - 1]
    } else {
        parent
    };
    Ok(format!("{stem}{suffix}"))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P5919CompoundContext {
    NeutralCompound,
    RadicalOrIon,
    CompoundSubstituent,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P5919CharacteristicGroupCandidate {
    /// Stable characteristic-group kind, not an individual occurrence. Thus
    /// two hydroxy groups are one `hydroxy` kind whose suffix may be
    /// multiplied as `diol`.
    pub group_kind: String,
    pub prefix: String,
    pub complete_suffix: Option<String>,
    /// Lower values occur earlier in the P-41/P-42/P-43 seniority order.
    pub seniority_rank: usize,
    pub always_prefix: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P5919CharacteristicGroupRole {
    PrincipalSuffix,
    NonprincipalPrefix,
    AlwaysPrefix,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P5919CharacteristicGroupAssignment {
    pub group_kind: String,
    pub role: P5919CharacteristicGroupRole,
}

pub fn assign_p59_1_9_characteristic_group_roles(
    groups: &[P5919CharacteristicGroupCandidate],
    context: P5919CompoundContext,
) -> Result<Vec<P5919CharacteristicGroupAssignment>, String> {
    // P-59.1.9 (Blue Book 2013, pp. 480-481): Table 5.1 groups are
    // prefix-only. In an ordinary neutral compound, one and only one
    // suffix-capable characteristic-group kind is the principal suffix;
    // the earliest class in P-41/P-42/P-43 wins and every other kind is a
    // prefix. Radicals and ions are exempt from the "one suffix" mandate.
    // A compound substituent is stricter: all subsidiary characteristic
    // groups are prefixes because `yl`, `ylidene`, etc. express its free
    // valence instead.
    if groups.iter().any(|group| {
        group.group_kind.trim().is_empty()
            || group.prefix.trim().is_empty()
            || group
                .complete_suffix
                .as_ref()
                .is_some_and(|suffix| suffix.trim().is_empty())
            || (!group.always_prefix && group.complete_suffix.is_none())
    }) {
        return Err("P-59.1.9 characteristic-group candidates are incomplete".into());
    }
    let mut kinds = std::collections::BTreeSet::new();
    if groups
        .iter()
        .any(|group| !kinds.insert(group.group_kind.trim().to_ascii_lowercase()))
    {
        return Err("P-59.1.9 candidates must describe distinct group kinds".into());
    }

    let principal_kind = if context == P5919CompoundContext::NeutralCompound {
        let mut suffix_capable = groups
            .iter()
            .filter(|group| !group.always_prefix)
            .collect::<Vec<_>>();
        suffix_capable.sort_by_key(|group| group.seniority_rank);
        match suffix_capable.as_slice() {
            [] => None,
            [first, second, ..] if first.seniority_rank == second.seniority_rank => {
                return Err(
                    "P-59.1.9 principal characteristic-group seniority remains tied".into(),
                );
            }
            [first, ..] => Some(first.group_kind.as_str()),
        }
    } else {
        None
    };

    Ok(groups
        .iter()
        .map(|group| {
            let role = if group.always_prefix {
                P5919CharacteristicGroupRole::AlwaysPrefix
            } else if principal_kind == Some(group.group_kind.as_str()) {
                P5919CharacteristicGroupRole::PrincipalSuffix
            } else {
                P5919CharacteristicGroupRole::NonprincipalPrefix
            };
            P5919CharacteristicGroupAssignment {
                group_kind: group.group_kind.clone(),
                role,
            }
        })
        .collect())
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P59110NumberingFeature {
    FixedNumbering,
    Heteroatoms,
    IndicatedHydrogen,
    PrincipalGroupSuffix,
    AddedIndicatedHydrogen,
    SaturationOrUnsaturation,
    PrefixSubstituents,
}

pub fn p59_1_10_numbering_feature_order() -> &'static [P59110NumberingFeature] {
    &[
        // P-59.1.10
        P59110NumberingFeature::FixedNumbering,
        P59110NumberingFeature::Heteroatoms,
        P59110NumberingFeature::IndicatedHydrogen,
        P59110NumberingFeature::PrincipalGroupSuffix,
        P59110NumberingFeature::AddedIndicatedHydrogen,
        P59110NumberingFeature::SaturationOrUnsaturation,
        P59110NumberingFeature::PrefixSubstituents,
    ]
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P59110NumberingCandidate {
    pub name: String,
    pub violates_fixed_parent_numbering: bool,
    pub heteroatom_locants: Vec<usize>,
    pub indicated_hydrogen_locants: Vec<usize>,
    pub principal_suffix_locants: Vec<usize>,
    pub added_indicated_hydrogen_locants: Vec<usize>,
    pub saturation_or_unsaturation_locants: Vec<usize>,
    pub detachable_prefix_locants: Vec<usize>,
    pub first_cited_prefix_locants: Vec<usize>,
}

pub fn select_p59_numbering(
    candidates: &[P59110NumberingCandidate],
) -> Result<&P59110NumberingCandidate, String> {
    // P-59.1.10 and P-59.2.2-.2.5 (Blue Book 2013, pp. 481-493):
    // compare complete locant sets successively in the prescribed order.
    if candidates.is_empty()
        || candidates
            .iter()
            .any(|candidate| candidate.name.trim().is_empty())
    {
        return Err("P-59 numbering needs named candidates".into());
    }
    let mut ranked = candidates.iter().collect::<Vec<_>>();
    ranked.sort_by(|left, right| {
        left.violates_fixed_parent_numbering
            .cmp(&right.violates_fixed_parent_numbering)
            .then_with(|| compare_locant_sets(&left.heteroatom_locants, &right.heteroatom_locants))
            .then_with(|| {
                compare_locant_sets(
                    &left.indicated_hydrogen_locants,
                    &right.indicated_hydrogen_locants,
                )
            })
            .then_with(|| {
                compare_locant_sets(
                    &left.principal_suffix_locants,
                    &right.principal_suffix_locants,
                )
            })
            .then_with(|| {
                compare_locant_sets(
                    &left.added_indicated_hydrogen_locants,
                    &right.added_indicated_hydrogen_locants,
                )
            })
            // P-59.1.10(f), P-59.2.3 and P-59.2.4: saturation by
            // hydro/dehydro and unsaturation by ene/yne occupy the same
            // successive feature class before detachable prefixes.
            .then_with(|| {
                compare_locant_sets(
                    &left.saturation_or_unsaturation_locants,
                    &right.saturation_or_unsaturation_locants,
                )
            })
            // P-59.2.5: detachable prefixes are first considered together;
            // only a tie reaches the first-cited (alphanumerical) prefix.
            .then_with(|| {
                compare_locant_sets(
                    &left.detachable_prefix_locants,
                    &right.detachable_prefix_locants,
                )
            })
            .then_with(|| {
                compare_locant_sets(
                    &left.first_cited_prefix_locants,
                    &right.first_cited_prefix_locants,
                )
            })
    });
    if ranked.get(1).is_some_and(|other| {
        let best = ranked[0];
        best.violates_fixed_parent_numbering == other.violates_fixed_parent_numbering
            && compare_locant_sets(&best.heteroatom_locants, &other.heteroatom_locants)
                == Ordering::Equal
            && compare_locant_sets(
                &best.indicated_hydrogen_locants,
                &other.indicated_hydrogen_locants,
            ) == Ordering::Equal
            && compare_locant_sets(
                &best.principal_suffix_locants,
                &other.principal_suffix_locants,
            ) == Ordering::Equal
            && compare_locant_sets(
                &best.added_indicated_hydrogen_locants,
                &other.added_indicated_hydrogen_locants,
            ) == Ordering::Equal
            && compare_locant_sets(
                &best.saturation_or_unsaturation_locants,
                &other.saturation_or_unsaturation_locants,
            ) == Ordering::Equal
            && compare_locant_sets(
                &best.detachable_prefix_locants,
                &other.detachable_prefix_locants,
            ) == Ordering::Equal
            && compare_locant_sets(
                &best.first_cited_prefix_locants,
                &other.first_cited_prefix_locants,
            ) == Ordering::Equal
    }) {
        return Err("P-59 numbering remains tied after all prescribed features".into());
    }
    Ok(ranked[0])
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P5921ParentSelectionScenario {
    PurelyAcyclicUseP44PrincipalChain,
    PrincipalGroupOnlyInSubstitutedChainNameAsAcyclic,
    MultipleSeparatedChainsUseMostPrincipalGroupsThenPrincipalChain,
    SingleCyclicSystemContainingPrincipalGroup,
    MultipleCyclicSystemsUseSeniorRingSystem,
    ChainAndRingComparePrincipalGroupCountThenPreferRingOnTie,
    EqualOccurrencesPreferRingForPin,
    SubstitutedSubstituentUsesParentSubstituentWithAttachmentLowestLocant,
}

pub fn p59_2_1_parent_selection_scenarios() -> &'static [P5921ParentSelectionScenario] {
    &[
        // P-59.2.1.1-.1.8; repaired from PDF pages 482-487 after raw cache selected only TOC.
        P5921ParentSelectionScenario::PurelyAcyclicUseP44PrincipalChain,
        P5921ParentSelectionScenario::PrincipalGroupOnlyInSubstitutedChainNameAsAcyclic,
        P5921ParentSelectionScenario::MultipleSeparatedChainsUseMostPrincipalGroupsThenPrincipalChain,
        P5921ParentSelectionScenario::SingleCyclicSystemContainingPrincipalGroup,
        P5921ParentSelectionScenario::MultipleCyclicSystemsUseSeniorRingSystem,
        P5921ParentSelectionScenario::ChainAndRingComparePrincipalGroupCountThenPreferRingOnTie,
        P5921ParentSelectionScenario::EqualOccurrencesPreferRingForPin,
        P5921ParentSelectionScenario::SubstitutedSubstituentUsesParentSubstituentWithAttachmentLowestLocant,
    ]
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P5921ParentCandidate {
    pub name: String,
    pub cyclic: bool,
    pub principal_group_count: usize,
    /// Lower values are more senior under the applicable P-44 chain or P-2
    /// ring-system selector.
    pub parent_seniority_rank: usize,
    /// Used for the P-59.2.1.8 parent-substituent exception.
    pub attachment_locant: Option<usize>,
}

pub fn select_p59_2_1_parent(
    candidates: &[P5921ParentCandidate],
    preferred_iupac_name: bool,
    selecting_parent_substituent: bool,
) -> Result<&P5921ParentCandidate, String> {
    // P-59.2.1.1-.1.7 (Blue Book 2013, pp. 482-487): maximize occurrences
    // of the principal group. For a PIN, a cyclic system wins a chain/ring
    // tie; otherwise apply the appropriate P-44/P-2 seniority selector.
    if candidates.is_empty()
        || candidates.iter().any(|candidate| {
            candidate.name.trim().is_empty()
                || (selecting_parent_substituent && candidate.attachment_locant.is_none())
        })
    {
        return Err("P-59.2.1 parent candidates are incomplete".into());
    }
    let max_groups = candidates
        .iter()
        .map(|candidate| candidate.principal_group_count)
        .max()
        .expect("nonempty candidates");
    let mut eligible = candidates
        .iter()
        .filter(|candidate| candidate.principal_group_count == max_groups)
        .collect::<Vec<_>>();
    if preferred_iupac_name && eligible.iter().any(|candidate| candidate.cyclic) {
        eligible.retain(|candidate| candidate.cyclic);
    }
    eligible.sort_by_key(|candidate| {
        (
            candidate.parent_seniority_rank,
            if selecting_parent_substituent {
                candidate.attachment_locant.unwrap_or(usize::MAX)
            } else {
                0
            },
        )
    });
    if eligible.get(1).is_some_and(|other| {
        other.parent_seniority_rank == eligible[0].parent_seniority_rank
            && (!selecting_parent_substituent
                || other.attachment_locant == eligible[0].attachment_locant)
    }) {
        return Err("P-59.2.1 parent selection remains tied".into());
    }
    Ok(eligible[0])
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P592LocantPriorityRule {
    HeteroatomsBeforeSuffixesInFixedNumberedHeteroparents,
    SuffixesBeforeEneYneUnsaturation,
    HydroDehydroAfterSuffixAndAddedHydrogenForNumbering,
    EneYneAndHydroBeforeDetachablePrefixes,
    DetachablePrefixesTogetherThenAlphanumerical,
}

pub fn p59_2_locant_priority_rules() -> &'static [P592LocantPriorityRule] {
    &[
        // P-59.2.2
        P592LocantPriorityRule::HeteroatomsBeforeSuffixesInFixedNumberedHeteroparents,
        // P-59.2.3 repaired title/body: suffixes over unsaturation, then hydro/dehydro context.
        P592LocantPriorityRule::SuffixesBeforeEneYneUnsaturation,
        P592LocantPriorityRule::HydroDehydroAfterSuffixAndAddedHydrogenForNumbering,
        // P-59.2.4
        P592LocantPriorityRule::EneYneAndHydroBeforeDetachablePrefixes,
        // P-59.2.5
        P592LocantPriorityRule::DetachablePrefixesTogetherThenAlphanumerical,
    ]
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
    /// P-50/P-51: choose the preferred nomenclature construction before
    /// applying the later parent, suffix, prefix, locant, and spelling rules.
    PreferredNameMethodSelection,
    ParentHydrideNameSelection,
    HydrogenationMethodSelection,
    PrincipalCharacteristicGroup,
    CharacteristicGroupSeniority,
    SuffixPrincipalName,
    PrefixSubordinateName,
    MultiplicativeCharacteristicGroup,
    RetainedParentHydride,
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
        // P-50: the chapter first selects one preferred IUPAC name among
        // otherwise valid names produced by different nomenclature methods.
        "P-50" => Ok(PreferredRuleTopic::PreferredNameMethodSelection),
        "P-51.0" | "P-51.1.1" | "P-51.1.2" | "P-51.1.3" | "P-51.1.4" | "P-51.1.5" => {
            Ok(PreferredRuleTopic::PreferredNameMethodSelection)
        }
        "P-51.2.1" | "P-51.2.2" => Ok(PreferredRuleTopic::FunctionalClassName),
        "P-51.3.1" | "P-51.3.2" | "P-51.3.3" => {
            Ok(PreferredRuleTopic::MultiplicativeCharacteristicGroup)
        }
        "P-51.4.1" | "P-51.4.2" => Ok(PreferredRuleTopic::ReplacementOrModification),
        "P-51.5" => Ok(PreferredRuleTopic::PreferredNameMethodSelection),
        "P-52.1.1" | "P-52.1.2" | "P-52.1.3" | "P-52.1.4" | "P-52.1.5" | "P-52.1.6"
        | "P-52.1.7" | "P-52.2.1" | "P-52.2.2" | "P-52.2.3" | "P-52.2.4.1" | "P-52.2.4.2"
        | "P-52.2.4.3" | "P-52.2.4.4" | "P-52.2.5" | "P-52.2.6" | "P-52.2.7" | "P-52.2.8" => {
            Ok(PreferredRuleTopic::ParentHydrideNameSelection)
        }
        // P-53 is a retained-parent-name selection section. There is no
        // P-53.3.1 subsection in the source; that former id came from the
        // words "are not met" at the end of P-52.
        "P-53" => Ok(PreferredRuleTopic::RetainedParentHydride),
        "P-54.1" | "P-54.2" | "P-54.3" | "P-54.4.1" | "P-54.4.2" | "P-54.4.3" | "P-54.4.4" => {
            Ok(PreferredRuleTopic::HydrogenationMethodSelection)
        }
        "P-55" => Ok(PreferredRuleTopic::RetainedFunctionalParent),
        "P-56.1" | "P-56.2" | "P-56.3" | "P-56.4" => Ok(PreferredRuleTopic::SuffixPrincipalName),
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
    // P-33.1/P-33.2: functional suffixes express the principal characteristic group and are
    // exclusive in a preferred parent name; cumulative suffixes for radical/ionic states may be
    // combined. Derived preferred suffixes are still treated as functional suffix variants.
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
    // P-34.1: retained functional parent compounds are registered with their preferred/general
    // status here; class-specific substitution permissions are implemented in the P-6/P-10 paths.
    if name.is_empty() {
        return Err("P-34 retained functional parent name is empty".into());
    }
    if p34_1_retained_functional_parent(name).is_ok() {
        match name {
            // P-54.4.2: retained names for saturated cyclic/heterocyclic parent hydrides must stay
            // visible as cyclic retained-parent choices when hydrogenation state is selected.
            "benzoic acid" => Ok(FunctionalParentClass::RetainedCyclic),
            "phenol" | "anisole" | "aniline" => Ok(FunctionalParentClass::RetainedOrganicByClass),
            _ => Ok(FunctionalParentClass::RetainedOrganicAlphabetical),
        }
    } else {
        match name {
            // P-34.1.3/P-10: older retained functional parent names that are not in the P-34.1
            // exhaustive PIN/preselected table remain general/specialized retained names.
            "acetone" | "formaldehyde" => Ok(FunctionalParentClass::RetainedOrganicAlphabetical),
            "methanol" | "ethanol" => Ok(FunctionalParentClass::RetainedAcyclic),
            "cyclohexanol" => Ok(FunctionalParentClass::RetainedCyclic),
            _ => Ok(FunctionalParentClass::Systematic),
        }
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
    // P-35.0/P-35.1: characteristic-group prefixes are classified by free-valence operation;
    // P-32 supplies the same yl/ylidene/ylidyne suffix logic for unsaturated parent-derived groups.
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
        // P-32.1.1/P-12.2 preselected heteroatom-chain prefixes omit the
        // otherwise compulsory free-valence locant when symmetry fixes it.
        // These are morphological forms of real parent graphs, not retained
        // text aliases.
        if self.nondetachable_hydro.is_empty()
            && self.free_valences[0].order == FreeValenceOrder::Single
        {
            let locants = self
                .free_valences
                .iter()
                .map(|site| site.locant)
                .collect::<Vec<_>>();
            match (self.parent.as_str(), locants.as_slice()) {
                ("ethen", [1]) => return Ok("ethenyl".into()),
                ("diazen", [1]) => return Ok("diazenyl".into()),
                ("diazene", [1, 2]) => return Ok("diazenediyl".into()),
                ("distiben", [1]) => return Ok("distibenyl".into()),
                _ => {}
            }
        }
        if self.nondetachable_hydro.is_empty()
            && self.parent == "ethen"
            && self.free_valences
                == [FreeValence {
                    locant: 1,
                    order: FreeValenceOrder::Double,
                }]
        {
            return Ok("ethenylidene".into());
        }
        let hydro = if self.nondetachable_hydro.is_empty() {
            String::new()
        } else {
            // P-14.4/P-32.2: a following indicated-H descriptor retains its
            // own hyphen boundary (`dihydro-2H-pyran`); an ordinary parent is
            // joined directly (`dihydropyrazine`).
            let indicated_h_boundary = if self
                .parent
                .split_once("H-")
                .is_some_and(|(locant, _)| locant.chars().all(|ch| ch.is_ascii_digit()))
            {
                "-"
            } else {
                ""
            };
            format!(
                "{}-{}hydro{indicated_h_boundary}",
                self.nondetachable_hydro
                    .iter()
                    .map(usize::to_string)
                    .collect::<Vec<_>>()
                    .join(","),
                super::fundamentals::basic_numerical_term(self.nondetachable_hydro.len())?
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
        // P-32.1.1/P-12.2 inverse of the preselected, locant-suppressed
        // diazene and distibene substituent-prefix spellings.
        if let Some(order) = match name {
            "ethenyl" => Some(FreeValenceOrder::Single),
            "ethenylidene" => Some(FreeValenceOrder::Double),
            _ => None,
        } {
            return Ok(Self {
                parent: "ethen".into(),
                nondetachable_hydro: Vec::new(),
                free_valences: vec![FreeValence { locant: 1, order }],
            });
        }
        if let Some((parent, locants)) = match name {
            "diazenyl" => Some(("diazen", vec![1])),
            "diazenediyl" => Some(("diazene", vec![1, 2])),
            "distibenyl" => Some(("distiben", vec![1])),
            _ => None,
        } {
            return Ok(Self {
                parent: parent.into(),
                nondetachable_hydro: Vec::new(),
                free_valences: locants
                    .into_iter()
                    .map(|locant| FreeValence {
                        locant,
                        order: FreeValenceOrder::Single,
                    })
                    .collect(),
            });
        }
        let (stem, order) = [
            ("ylidene", FreeValenceOrder::Double),
            ("ylidyne", FreeValenceOrder::Triple),
            ("yl", FreeValenceOrder::Single),
        ]
        .into_iter()
        .find_map(|(ending, order)| name.strip_suffix(ending).map(|stem| (stem, order)))
        .ok_or("unrecognized substituent-group ending")?;
        let (stem, count) = parse_multiplier(stem);
        let stem = stem.strip_suffix('-').unwrap_or(stem);
        let (parent_with_hydro, locants) = stem
            .rsplit_once('-')
            .ok_or("substituent name lacks locants")?;
        let locants = parse_locants(locants)?;
        if locants.len() != count {
            return Err("free-valence multiplicity does not match locants".into());
        }
        let (nondetachable_hydro, parent) = if let Ok((locants, operation, parent)) =
            super::advanced::parse_hydrogenation_prefix(parent_with_hydro)
        {
            if operation != super::advanced::HydrogenationOperation::Hydro || locants.is_empty() {
                return Err(
                    "P-32.2 substituent groups require locanted nondetachable hydro".into(),
                );
            }
            (
                locants.into_iter().map(|locant| locant.number).collect(),
                parent.trim_start_matches('-').to_owned(),
            )
        } else {
            (Vec::new(), parent_with_hydro.into())
        };
        let value = Self {
            parent,
            nondetachable_hydro,
            free_valences: locants
                .into_iter()
                .map(|locant| FreeValence { locant, order })
                .collect(),
        };
        value.validate()?;
        Ok(value)
    }

    pub fn graph(&self) -> Result<ChemicalGraphV1, String> {
        // P-32.1.1-.3 + the relevant P-2 parent: the free-valence suffix is
        // applied to the numbered parent graph, not stored as an isolated
        // string. This public fragment path deliberately preserves radical
        // sites in ChemicalGraphV1.
        self.validate()?;
        let parent_name = restore_parent_terminal_e(&self.parent);
        let parent = if let Some(parent) = source_special_parent_graph(&parent_name)? {
            parent
        } else if let Ok(parent_ast) = super::parse_hydrocarbon_ast(&parent_name) {
            super::parser::graph_from_ast(&parent_ast)
                .map_err(|error| format!("P-32 parent graph construction failed: {error:?}"))?
        } else if let Ok(parent) = super::parse_acyclic_parent_hydride(&parent_name) {
            // P-32.1.1/P-12.2: preselected diazene, triazene, and
            // distibene prefixes are formed from the P-21 heteroatom parent
            // graph before its free valence is marked.
            parent.graph
        } else if let Ok(parent) =
            super::heteromonocycles::parse_retained_heteromonocycle(&parent_name)
        {
            // P-22.2.1 retained mancude rings such as 2H-pyran and
            // pyrazine are parent graphs for P-32.2.1 hydro prefixes.
            parent
        } else if let Ok(parent) = super::hantzsch_widman::parse_hantzsch_widman_name(&parent_name)
        {
            // P-32.2.1: the Hantzsch-Widman parent supplies the fixed
            // heteroatom and indicated-H numbering before hydro and
            // free-valence priorities are applied.
            parent.graph
        } else if let Ok(parent) = super::parse_p32_fixed_numbering_parent_graph(&parent_name) {
            // P-32.1.3: the embedded P-23/P-24 parent retains its cited
            // numbering even when that unsaturation locant would not be the
            // preferred locant set for the standalone parent.
            parent
        } else {
            super::parse_advanced_parent_modification(&parent_name)
                .map_err(|error| {
                    format!("P-32 parent hydride is not graph-constructible: {error:?}")
                })?
                .graph
        };
        let parent = if self.nondetachable_hydro.is_empty() {
            parent
        } else {
            if !self.nondetachable_hydro.len().is_multiple_of(2) {
                return Err("P-32.2 hydro locants must occur in atom pairs".into());
            }
            let bonds = self
                .nondetachable_hydro
                .chunks_exact(2)
                .map(|pair| {
                    let left = parent
                        .atoms
                        .iter()
                        .find(|atom| atom.id == format!("a{}", pair[0]))
                        .or_else(|| parent.atoms.get(pair[0] - 1))
                        .ok_or("P-32.2 hydro locant exceeds the parent")?
                        .id
                        .clone();
                    let right = parent
                        .atoms
                        .iter()
                        .find(|atom| atom.id == format!("a{}", pair[1]))
                        .or_else(|| parent.atoms.get(pair[1] - 1))
                        .ok_or("P-32.2 hydro locant exceeds the parent")?
                        .id
                        .clone();
                    Ok([left, right])
                })
                .collect::<Result<Vec<_>, String>>()?;
            let mut kekule_parent = parent;
            // P-32.2.1/P-31.2.3: a retained mancude heterocycle may be
            // stored in either equivalent Kekule form.  When the cited hydro
            // atom pair is the single bond of the stored form (as at 2,3 in
            // pyrazine), invert the alternating cycle before applying hydro;
            // the name is tied to fixed atom locants, not to an arbitrary
            // serialized double-bond placement.
            for endpoints in &bonds {
                let target = kekule_parent.bonds.iter().find(|bond| {
                    (bond.atoms[0] == endpoints[0] && bond.atoms[1] == endpoints[1])
                        || (bond.atoms[0] == endpoints[1] && bond.atoms[1] == endpoints[0])
                });
                if target.is_some_and(|bond| bond.kind == BondKind::Single)
                    && kekule_parent.bonds.len() == kekule_parent.atoms.len()
                    && kekule_parent
                        .bonds
                        .iter()
                        .all(|bond| matches!(bond.kind, BondKind::Single | BondKind::Double))
                {
                    for bond in &mut kekule_parent.bonds {
                        bond.kind = match bond.kind {
                            BondKind::Single => BondKind::Double,
                            BondKind::Double => BondKind::Single,
                            _ => unreachable!(),
                        };
                    }
                }
            }
            super::advanced::modify_hydrogenation_graph(
                &kekule_parent,
                &bonds,
                super::advanced::HydrogenationOperation::Hydro,
            )?
        };
        let atom_ids = self
            .free_valences
            .iter()
            .map(|free_valence| {
                parent
                    .atoms
                    .iter()
                    .find(|atom| atom.id == format!("a{}", free_valence.locant))
                    .or_else(|| parent.atoms.get(free_valence.locant - 1))
                    .map(|atom| atom.id.clone())
                    .ok_or_else(|| "P-32 free-valence locant exceeds the parent graph".to_owned())
            })
            .collect::<Result<Vec<_>, _>>()?;
        mark_p32_free_valences(&parent, &atom_ids, self.free_valences[0].order)
    }

    pub fn from_graph(graph: &ChemicalGraphV1) -> Result<Self, String> {
        // P-32.1.2/P-32.1.3 inverse: restore the hydrogens represented by
        // every free-valence site, name the P-2/P-31 parent, and transfer its
        // canonical numbering back through all topology isomorphisms.
        graph.validate()?;
        if let Some(candidate) = source_special_substituent_from_graph(graph)? {
            return Ok(candidate);
        }
        if let Some(candidate) = monocyclic_substituent_from_graph(graph)? {
            return Ok(candidate);
        }
        let radical_sites = graph
            .atoms
            .iter()
            .enumerate()
            .filter_map(|(index, atom)| (atom.radical != RadicalState::None).then_some(index))
            .collect::<Vec<_>>();
        if radical_sites.is_empty() {
            return Err("P-32 substituent graph has no marked free valence".into());
        }
        let radical = graph.atoms[radical_sites[0]].radical.clone();
        if radical_sites
            .iter()
            .any(|index| graph.atoms[*index].radical != radical)
        {
            return Err("P-32 mixed free-valence orders require separate suffix groups".into());
        }
        let orders: &[FreeValenceOrder] = match radical {
            RadicalState::Doublet => &[FreeValenceOrder::Single],
            RadicalState::Triplet => &[FreeValenceOrder::Double],
            RadicalState::Quartet => &[FreeValenceOrder::Triple],
            RadicalState::Singlet => {
                return Err(
                    "P-32 singlet radical state does not identify a free-valence suffix order"
                        .into(),
                );
            }
            RadicalState::None => unreachable!(),
        };
        let mut candidates = Vec::new();
        for order in orders {
            let increment = match order {
                FreeValenceOrder::Single => 1,
                FreeValenceOrder::Double => 2,
                FreeValenceOrder::Triple => 3,
            };
            let mut parent_graph = graph.clone();
            for index in &radical_sites {
                let atom = &mut parent_graph.atoms[*index];
                atom.radical = RadicalState::None;
                atom.implicit_hydrogens = atom
                    .implicit_hydrogens
                    .checked_add(increment)
                    .ok_or("P-32 restored parent hydrogen count overflows")?;
            }
            let parent_route = if let Ok(named) = super::name_hydrocarbon(&parent_graph) {
                if let Ok(ast) = super::parse_hydrocarbon_ast(&named.name) {
                    if matches!(
                        ast.parent,
                        super::parser::EnglishHydrocarbonParentAst::Bicyclo { .. }
                            | super::parser::EnglishHydrocarbonParentAst::Spiro { .. }
                    ) {
                        // P-32.1.3: cross-chapter P-23/P-24 parsers preserve
                        // the published parent locants in atom order.  The
                        // generic hydrocarbon AST graph is constitutionally
                        // correct but its internal atom order is not the
                        // fixed parent numbering required for transferring
                        // free-valence priorities.
                        let mut numbering_ast = ast.clone();
                        numbering_ast.double_bonds.clear();
                        numbering_ast.triple_bonds.clear();
                        super::parser::graph_from_ast(&numbering_ast)
                            .ok()
                            .map(|canonical| (named.name, canonical, Some(ast)))
                    } else {
                        super::parser::graph_from_ast(&ast)
                            .ok()
                            .map(|canonical| (named.name, canonical, Some(ast)))
                    }
                } else {
                    // P-23/P-24 parents modified under P-31 are named by the
                    // advanced route even when the broad hydrocarbon
                    // recognizer discovered their graph first.
                    super::parse_advanced_parent_modification(&named.name)
                        .ok()
                        .map(|parsed| (named.name, parsed.graph, None))
                }
            } else if let Ok(named) = super::name_acyclic_parent_hydride(&parent_graph) {
                super::parse_acyclic_parent_hydride(&named.name)
                    .ok()
                    .map(|parsed| (named.name, parsed.graph, None))
            } else if let Ok(named) = super::name_advanced_parent_modification(&parent_graph) {
                super::parse_advanced_parent_modification(&named.name)
                    .ok()
                    .map(|parsed| (named.name, parsed.graph, None))
            } else {
                None
            };
            let Some((named_parent, canonical_graph, canonical_ast)) = parent_route else {
                continue;
            };
            let parent_mappings = topology_isomorphisms(&canonical_graph, &parent_graph)?;
            for mapping in parent_mappings {
                let mut locants = radical_sites
                    .iter()
                    .map(|actual| {
                        mapping
                            .iter()
                            .position(|mapped| mapped == actual)
                            .map(|index| index + 1)
                            .ok_or_else(|| {
                                "P-32 parent numbering omitted a free valence".to_owned()
                            })
                    })
                    .collect::<Result<Vec<_>, _>>()?;
                locants.sort_unstable();
                locants.dedup();
                if locants.len() != radical_sites.len() {
                    continue;
                }
                let parent_stem = match canonical_ast.as_ref().map(|ast| &ast.parent) {
                    Some(super::parser::EnglishHydrocarbonParentAst::Acyclic { carbons })
                        if canonical_ast
                            .as_ref()
                            .is_some_and(|ast| ast.substituents.is_empty()) =>
                    {
                        // P-32.1.1: an acyclic substituent is not numbered by
                        // naming the radical-free alkene/alkyne first.  Free
                        // valence locants have priority, so the unsaturation
                        // locants must be rebuilt in every chain orientation
                        // being compared.
                        let (doubles, triples) = mapped_multiple_bond_locants(graph, &mapping)?;
                        render_acyclic_substituent_parent(
                            *carbons,
                            &doubles,
                            &triples,
                            locants.len(),
                        )?
                    }
                    Some(
                        parent @ (super::parser::EnglishHydrocarbonParentAst::Bicyclo { .. }
                        | super::parser::EnglishHydrocarbonParentAst::Spiro { .. }),
                    ) => {
                        let (doubles, triples) = mapped_multiple_bond_locants(graph, &mapping)?;
                        render_fixed_substituent_parent(parent, &doubles, &triples, locants.len())?
                    }
                    _ => remove_parent_terminal_e(&named_parent),
                };
                let candidate = Self {
                    parent: parent_stem,
                    free_valences: locants
                        .into_iter()
                        .map(|locant| FreeValence {
                            locant,
                            order: *order,
                        })
                        .collect(),
                    nondetachable_hydro: Vec::new(),
                };
                if candidate.graph()?.is_isomorphic_to(graph)? {
                    candidates.push(candidate);
                }
            }
        }
        candidates.sort_by_key(|candidate| {
            (
                candidate
                    .free_valences
                    .iter()
                    .map(|site| site.locant)
                    .collect::<Vec<_>>(),
                candidate.render().unwrap_or_default(),
            )
        });
        candidates.dedup();
        candidates
            .into_iter()
            .next()
            .ok_or("P-32 graph is not a supported hydrocarbon substituent group".into())
    }
}

fn mark_p32_free_valences(
    graph: &ChemicalGraphV1,
    atom_ids: &[String],
    order: FreeValenceOrder,
) -> Result<ChemicalGraphV1, String> {
    // P-32.2.1: `2,3-dihydropyrazine-1,4-diyl` places single free
    // valences on pyridine-like nitrogens that carry no removable hydrogen.
    // Those sites are produced from the nitrogen valence/lone-pair state;
    // ordinary carbon and hydrogen-bearing heteroatom sites retain the
    // standard hydrogen-removal operation.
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
            .find(|atom| atom.id == *id)
            .ok_or_else(|| format!("unknown atom {id}"))?;
        if order == FreeValenceOrder::Single
            && atom.atomic_number == 7
            && atom.implicit_hydrogens == 0
        {
            atom.radical = RadicalState::Doublet;
            continue;
        }
        atom.implicit_hydrogens = atom
            .implicit_hydrogens
            .checked_sub(hydrogens)
            .ok_or_else(|| format!("atom {id} lacks removable hydrogen"))?;
        atom.radical = match order {
            FreeValenceOrder::Single => RadicalState::Doublet,
            FreeValenceOrder::Double => RadicalState::Triplet,
            FreeValenceOrder::Triple => RadicalState::Quartet,
        };
    }
    output.validate()?;
    Ok(output)
}

fn source_special_parent_graph(name: &str) -> Result<Option<ChemicalGraphV1>, String> {
    // P-32.1.1/P-12.2 enumerates these four preselected heteroatom-chain
    // prefix families.  Their short parent spellings are not the systematic
    // P-21 saturated-chain spellings, so construct the cited unsaturated
    // parent graph explicitly and let the common free-valence operation do
    // the rest.
    if name == "1-azacyclododeca-1,5,7,9,11-pentaene" {
        return Ok(Some(aza_cycle_parent_graph(12, &[1, 5, 7, 9, 11])?));
    }
    if name == "1-azacyclotrideca-2,4,6,8,10-pentaene" {
        return Ok(Some(aza_cycle_parent_graph(13, &[2, 4, 6, 8, 10])?));
    }
    if name == "oxan" {
        return Ok(Some(
            super::hantzsch_widman::parse_hantzsch_widman_name("oxane")?.graph,
        ));
    }
    if name == "2-phenylethene" {
        // P-32.3 styryl preferred counterpart:
        // 2-phenylethen-1-yl.  Keep the phenyl ring and ethenyl free-valence
        // carrier in one attributed graph.
        let hydrogens = [2, 1, 0, 1, 1, 1, 1, 1];
        let atoms = hydrogens
            .iter()
            .enumerate()
            .map(|(index, implicit_hydrogens)| AtomV1 {
                id: format!("a{}", index + 1),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: *implicit_hydrogens,
            })
            .collect::<Vec<_>>();
        let bonds = [
            (1, 2, BondKind::Double),
            (2, 3, BondKind::Single),
            (3, 4, BondKind::Double),
            (4, 5, BondKind::Single),
            (5, 6, BondKind::Double),
            (6, 7, BondKind::Single),
            (7, 8, BondKind::Double),
            (8, 3, BondKind::Single),
        ];
        let graph = ChemicalGraphV1 {
            schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
            atoms,
            bonds: bonds
                .into_iter()
                .enumerate()
                .map(|(index, (left, right, kind))| BondV1 {
                    id: format!("b{}", index + 1),
                    atoms: [format!("a{left}"), format!("a{right}")],
                    kind,
                    dative_direction: None,
                })
                .collect(),
            stereo: Vec::new(),
            components: vec![ComponentV1 {
                id: "c1".into(),
                atoms: (1..=8).map(|locant| format!("a{locant}")).collect(),
                count: 1,
            }],
            assumptions: Vec::new(),
        };
        graph.validate()?;
        return Ok(Some(graph));
    }
    let (atomic_number, hydrogens, bonds): (u8, &[u8], &[(usize, usize, BondKind)]) = match name {
        "diazene" => (7, &[1, 1], &[(1, 2, BondKind::Double)]),
        "triaz-2-ene" => (
            7,
            &[2, 0, 1],
            &[(1, 2, BondKind::Single), (2, 3, BondKind::Double)],
        ),
        "distibene" => (51, &[1, 1], &[(1, 2, BondKind::Double)]),
        _ => return Ok(None),
    };
    let atoms = hydrogens
        .iter()
        .enumerate()
        .map(|(index, implicit_hydrogens)| AtomV1 {
            id: format!("a{}", index + 1),
            atomic_number,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: *implicit_hydrogens,
        })
        .collect::<Vec<_>>();
    let graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds: bonds
            .iter()
            .enumerate()
            .map(|(index, (left, right, kind))| BondV1 {
                id: format!("b{}", index + 1),
                atoms: [format!("a{left}"), format!("a{right}")],
                kind: *kind,
                dative_direction: None,
            })
            .collect(),
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: (1..=hydrogens.len())
                .map(|locant| format!("a{locant}"))
                .collect(),
            count: 1,
        }],
        assumptions: Vec::new(),
    };
    graph.validate()?;
    Ok(Some(graph))
}

fn aza_cycle_parent_graph(
    size: usize,
    double_bond_locants: &[usize],
) -> Result<ChemicalGraphV1, String> {
    // P-22/P-31 parent construction used by the two preferred P-32.2.1
    // aza-annulene alternatives. Bond locant n denotes n-(n+1), wrapping at
    // the ring end; implicit H follows the actual bond-order sum.
    let bonds = (1..=size)
        .map(|left| {
            let right = if left == size { 1 } else { left + 1 };
            BondV1 {
                id: format!("b{left}"),
                atoms: [format!("a{left}"), format!("a{right}")],
                kind: if double_bond_locants.contains(&left) {
                    BondKind::Double
                } else {
                    BondKind::Single
                },
                dative_direction: None,
            }
        })
        .collect::<Vec<_>>();
    let atoms = (1..=size)
        .map(|locant| {
            let order_sum = bonds
                .iter()
                .filter(|bond| bond.atoms.iter().any(|atom| atom == &format!("a{locant}")))
                .map(|bond| match bond.kind {
                    BondKind::Single => 1,
                    BondKind::Double => 2,
                    _ => unreachable!(),
                })
                .sum::<u8>();
            let atomic_number = if locant == 1 { 7 } else { 6 };
            let valence = if atomic_number == 7 { 3 } else { 4 };
            AtomV1 {
                id: format!("a{locant}"),
                atomic_number,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: valence - order_sum,
            }
        })
        .collect::<Vec<_>>();
    let graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: (1..=size).map(|locant| format!("a{locant}")).collect(),
            count: 1,
        }],
        assumptions: Vec::new(),
    };
    graph.validate()?;
    Ok(graph)
}

#[derive(Debug)]
pub struct P32SubstituentParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

const P3222_SOURCE_NAMES: &[&str] = &[
    "3,4-dihydronaphthalen-1-yl",
    "1,2-dihydroisoquinolin-3-yl",
    "1,2,3,4-tetrahydronaphthalene-4a,8a-diyl",
];

const P3223_SOURCE_NAMES: &[&str] = &[
    "1,3,4,5-tetrahydronaphthalen-4a(2H)-yl",
    "3,4-dihydroquinolin-2(1H)-ylidene",
    "5,6,7,8-tetrahydronaphthalen-2(4aH)-ylidene",
    "3a,4-dihydro-1H-isoindol-2(3H)-yl-1-ylidene",
];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum P324SystematicFamily {
    Indan,
    Indolin,
    Isoindolin,
    Chroman(u8),
    Isochroman(u8),
}

fn p324_systematic_names() -> Vec<(String, P324SystematicFamily, usize)> {
    // P-32.4/Table 3.2, PDF pp. 339-340: “also ... isomers” expands the
    // systematic preferred prefix across every listed free-valence locant.
    // The retained indan/chroman spellings remain general-only and therefore
    // are deliberately absent from this preferred-name list.
    let mut output = Vec::new();
    for locant in [1, 2, 4, 5] {
        output.push((
            format!("2,3-dihydro-1H-inden-{locant}-yl"),
            P324SystematicFamily::Indan,
            locant,
        ));
    }
    for locant in 1..=7 {
        output.push((
            format!("1,3-dihydro-2H-indol-{locant}-yl"),
            P324SystematicFamily::Indolin,
            locant,
        ));
    }
    for locant in [1, 2, 4, 5] {
        output.push((
            format!("2,3-dihydro-1H-isoindol-{locant}-yl"),
            P324SystematicFamily::Isoindolin,
            locant,
        ));
    }
    for (atomic_number, element, indicated_h) in [
        (8, "pyran", "2H-"),
        (16, "thiopyran", ""),
        (34, "selenopyran", "2H-"),
        (52, "telluropyran", "2H-"),
    ] {
        for locant in 2..=8 {
            output.push((
                format!("3,4-dihydro-{indicated_h}1-benzo{element}-{locant}-yl"),
                P324SystematicFamily::Chroman(atomic_number),
                locant,
            ));
        }
    }
    for (atomic_number, element, indicated_h) in [
        (8, "pyran", "1H-"),
        (16, "thiopyran", ""),
        (34, "selenopyran", "1H-"),
        (52, "telluropyran", "1H-"),
    ] {
        for locant in [1, 3, 4, 5, 6, 7, 8] {
            output.push((
                format!("3,4-dihydro-{indicated_h}2-benzo{element}-{locant}-yl"),
                P324SystematicFamily::Isochroman(atomic_number),
                locant,
            ));
        }
    }
    output
}

pub fn p32_4_systematic_preferred_prefixes() -> Vec<String> {
    p324_systematic_names()
        .into_iter()
        .map(|(name, _, _)| name)
        .collect()
}

pub fn name_p32_substituent_graph(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    // P-32 substituent groups necessarily contain at least one free-valence
    // site. Reject ordinary parent and whole-molecule graphs before any
    // fused-system matching so this early public route does not tax unrelated
    // nomenclature families.
    if graph
        .atoms
        .iter()
        .all(|atom| atom.radical == RadicalState::None)
    {
        return Err(NamingFailure::Unsupported {
            feature: "graph has no P-32 free-valence site".into(),
            rule_area: "P-32 substituent groups".into(),
        });
    }
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    for name in P3222_SOURCE_NAMES.iter().chain(P3223_SOURCE_NAMES) {
        let candidate =
            p32_polycyclic_source_graph(name).map_err(|feature| NamingFailure::Unsupported {
                feature,
                rule_area: "P-32.2 polycyclic substituent construction".into(),
            })?;
        if p324_graph_matches(&candidate, graph)
            .map_err(|message| NamingFailure::InvalidInput { message })?
        {
            let section = if P3222_SOURCE_NAMES.contains(name) {
                "P-32.2.2"
            } else {
                "P-32.2.3"
            };
            return Ok(p32_naming_result(name, section));
        }
    }
    if let Some(name) =
        name_p324_systematic_graph(graph).map_err(|feature| NamingFailure::Unsupported {
            feature,
            rule_area: "P-32.4 systematic polycyclic substituent construction".into(),
        })?
    {
        return Ok(p32_naming_result(&name, "P-32.4"));
    }
    let group =
        SubstituentGroupName::from_graph(graph).map_err(|feature| NamingFailure::Unsupported {
            feature,
            rule_area: "P-32 substituent groups".into(),
        })?;
    let name = if group.free_valences
        == [FreeValence {
            locant: 1,
            order: FreeValenceOrder::Single,
        }]
        && group.nondetachable_hydro.is_empty()
        && group.parent.starts_with("cyclo")
        && group.parent.ends_with("ane")
    {
        // P-57.1.5, PDF p. 466: a monovalent prefix obtained from an
        // unmodified cycloalkane is formed by replacing `ane` directly by
        // `yl` (`cyclopropyl`), rather than exposing the general P-32 form
        // `cyclopropane-1-yl`.
        format!(
            "{}yl",
            group
                .parent
                .strip_suffix("ane")
                .expect("P-57.1.5 branch checked the parent suffix")
        )
    } else {
        group
            .render()
            .map_err(|feature| NamingFailure::Unsupported {
                feature,
                rule_area: "P-32 substituent-group rendering".into(),
            })?
    };
    let section = if p32_2_1_source_heteromonocycle_groups()
        .iter()
        .any(|candidate| candidate == &group)
    {
        "P-32.2.1"
    } else {
        "P-32.1"
    };
    Ok(p32_naming_result(&name, section))
}

pub fn parse_p32_substituent_name(name: &str) -> Result<P32SubstituentParseResult, NamingFailure> {
    if super::p29_saturated_cyclic_prefixes::is_p29_saturated_cyclic_prefix(name) {
        // P-29.3.3/P-57.1.5: saturated cyclic prefixes have a dedicated
        // fixed-numbering/free-valence constructor.  Do not also reinterpret
        // them through the generic P-32 grammar, which can erase the
        // graph-level free-valence topology and create a false ambiguity.
        return Err(NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-29.3.3 saturated cyclic substituent prefixes".into(),
        });
    }
    let (graph, section) = if P3222_SOURCE_NAMES.contains(&name) {
        (p32_polycyclic_source_graph(name), "P-32.2.2")
    } else if P3223_SOURCE_NAMES.contains(&name) {
        (p32_polycyclic_source_graph(name), "P-32.2.3")
    } else if let Some((_, family, locant)) = p324_systematic_names()
        .into_iter()
        .find(|(candidate, _, _)| candidate == name)
    {
        (p324_systematic_graph(family, locant), "P-32.4")
    } else {
        (
            SubstituentGroupName::parse(name).and_then(|group| group.graph()),
            "P-32.1/P-32.2.1",
        )
    };
    let graph = graph.map_err(|feature| NamingFailure::Unsupported {
        feature,
        rule_area: "P-32 substituent groups".into(),
    })?;
    let named = name_p32_substituent_graph(&graph)?;
    if named.name != name {
        return Err(NamingFailure::Unsupported {
            feature: format!("noncanonical P-32 prefix; canonical form is {}", named.name),
            rule_area: section.into(),
        });
    }
    Ok(P32SubstituentParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

fn p324_systematic_graph(
    family: P324SystematicFamily,
    free_valence_locant: usize,
) -> Result<ChemicalGraphV1, String> {
    match family {
        P324SystematicFamily::Indan => fused_six_five_p324(
            None,
            &[("a4", "a5"), ("a6", "a7"), ("a7a", "a3a")],
            free_valence_locant,
        ),
        P324SystematicFamily::Indolin => fused_six_five_p324(
            Some(("a1", 7)),
            &[("a4", "a5"), ("a6", "a7"), ("a7a", "a3a")],
            free_valence_locant,
        ),
        P324SystematicFamily::Isoindolin => fused_six_five_p324(
            Some(("a2", 7)),
            &[("a4", "a5"), ("a6", "a7"), ("a7a", "a3a")],
            free_valence_locant,
        ),
        P324SystematicFamily::Chroman(atomic_number) => {
            fused_six_six_p324(("a1", atomic_number), free_valence_locant)
        }
        P324SystematicFamily::Isochroman(atomic_number) => {
            fused_six_six_p324(("a2", atomic_number), free_valence_locant)
        }
    }
}

fn name_p324_systematic_graph(graph: &ChemicalGraphV1) -> Result<Option<String>, String> {
    if graph
        .atoms
        .iter()
        .filter(|atom| atom.radical == RadicalState::Doublet)
        .count()
        != 1
        || graph
            .atoms
            .iter()
            .any(|atom| !matches!(atom.radical, RadicalState::None | RadicalState::Doublet))
    {
        return Ok(None);
    }
    let heteroatoms = graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number != 6)
        .map(|atom| atom.atomic_number)
        .collect::<Vec<_>>();
    let families = match (graph.atoms.len(), heteroatoms.as_slice()) {
        (9, []) => vec![P324SystematicFamily::Indan],
        (9, [7]) => vec![
            P324SystematicFamily::Indolin,
            P324SystematicFamily::Isoindolin,
        ],
        (10, [atomic_number]) if matches!(atomic_number, 8 | 16 | 34 | 52) => vec![
            P324SystematicFamily::Chroman(*atomic_number),
            P324SystematicFamily::Isochroman(*atomic_number),
        ],
        _ => return Ok(None),
    };
    if let Some(locant) = graph
        .atoms
        .iter()
        .find(|atom| atom.radical == RadicalState::Doublet)
        .and_then(|atom| atom.id.strip_prefix('a'))
        .and_then(|value| value.parse::<usize>().ok())
    {
        for &family in &families {
            if !p324_valid_locants(family).contains(&locant) {
                continue;
            }
            let candidate = p324_systematic_graph(family, locant)?;
            if p324_graph_matches(&candidate, graph)? {
                let name = p324_systematic_names()
                    .into_iter()
                    .find_map(|(name, candidate_family, candidate_locant)| {
                        (candidate_family == family && candidate_locant == locant).then_some(name)
                    })
                    .ok_or("P-32.4 canonical family/locant has no Table 3.2 spelling")?;
                return Ok(Some(name));
            }
        }
    }
    // Atom count and element composition reduce Table 3.2 to at most two
    // parent families. Exact graph isomorphism across their explicitly listed
    // locants then verifies topology, bond orders, hydrogens and free valence.
    for family in families {
        for &locant in p324_valid_locants(family) {
            let candidate = p324_systematic_graph(family, locant)?;
            if p324_graph_matches(&candidate, graph)? {
                let name = p324_systematic_names()
                    .into_iter()
                    .find_map(|(name, candidate_family, candidate_locant)| {
                        (candidate_family == family && candidate_locant == locant).then_some(name)
                    })
                    .ok_or("P-32.4 canonical family/locant has no Table 3.2 spelling")?;
                return Ok(Some(name));
            }
        }
    }
    Ok(None)
}

fn p324_graph_matches(
    canonical: &ChemicalGraphV1,
    actual: &ChemicalGraphV1,
) -> Result<bool, String> {
    if canonical.atoms.len() != actual.atoms.len() || canonical.bonds.len() != actual.bonds.len() {
        return Ok(false);
    }
    let same_attributed_ids = canonical.atoms.iter().all(|atom| {
        actual.atoms.iter().any(|other| {
            atom.id == other.id
                && atom.atomic_number == other.atomic_number
                && atom.isotope == other.isotope
                && atom.formal_charge == other.formal_charge
                && atom.radical == other.radical
                && atom.implicit_hydrogens == other.implicit_hydrogens
        })
    }) && canonical.bonds.iter().all(|bond| {
        actual.bonds.iter().any(|other| {
            bond.kind == other.kind
                && bond.dative_direction == other.dative_direction
                && (bond.atoms == other.atoms
                    || bond.atoms == [other.atoms[1].clone(), other.atoms[0].clone()])
        })
    });
    if same_attributed_ids {
        return Ok(true);
    }
    let adjacency = |graph: &ChemicalGraphV1| {
        let ids = graph
            .atoms
            .iter()
            .enumerate()
            .map(|(index, atom)| (atom.id.as_str(), index))
            .collect::<HashMap<_, _>>();
        let mut output = vec![Vec::<(usize, BondKind)>::new(); graph.atoms.len()];
        for bond in &graph.bonds {
            let left = ids[bond.atoms[0].as_str()];
            let right = ids[bond.atoms[1].as_str()];
            output[left].push((right, bond.kind));
            output[right].push((left, bond.kind));
        }
        output
    };
    let left = adjacency(canonical);
    let right = adjacency(actual);
    let bond_profile = |neighbors: &[(usize, BondKind)]| {
        let mut profile = neighbors
            .iter()
            .map(|(_, kind)| match kind {
                BondKind::Single => 1,
                BondKind::Double => 2,
                BondKind::Triple => 3,
                BondKind::Quadruple => 4,
                BondKind::Aromatic => 5,
                BondKind::Dative => 6,
            })
            .collect::<Vec<_>>();
        profile.sort_unstable();
        profile
    };
    let candidates = canonical
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| {
            actual
                .atoms
                .iter()
                .enumerate()
                .filter_map(|(other, other_atom)| {
                    (atom.atomic_number == other_atom.atomic_number
                        && atom.isotope == other_atom.isotope
                        && atom.formal_charge == other_atom.formal_charge
                        && atom.radical == other_atom.radical
                        && atom.implicit_hydrogens == other_atom.implicit_hydrogens
                        && bond_profile(&left[index]) == bond_profile(&right[other]))
                    .then_some(other)
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    if candidates.iter().any(Vec::is_empty) {
        return Ok(false);
    }
    let mut order = (0..canonical.atoms.len()).collect::<Vec<_>>();
    order.sort_by_key(|node| candidates[*node].len());
    let mut mapping = vec![None; canonical.atoms.len()];
    let mut used = vec![false; actual.atoms.len()];
    fn visit(
        depth: usize,
        order: &[usize],
        candidates: &[Vec<usize>],
        left: &[Vec<(usize, BondKind)>],
        right: &[Vec<(usize, BondKind)>],
        mapping: &mut [Option<usize>],
        used: &mut [bool],
    ) -> bool {
        if depth == order.len() {
            return true;
        }
        let node = order[depth];
        for &other in &candidates[node] {
            if used[other] {
                continue;
            }
            let compatible = mapping
                .iter()
                .enumerate()
                .all(|(mapped_node, mapped_other)| {
                    let Some(mapped_other) = mapped_other else {
                        return true;
                    };
                    let left_kind = left[node]
                        .iter()
                        .find_map(|(neighbor, kind)| (*neighbor == mapped_node).then_some(*kind));
                    let right_kind = right[other]
                        .iter()
                        .find_map(|(neighbor, kind)| (*neighbor == *mapped_other).then_some(*kind));
                    left_kind == right_kind
                });
            if !compatible {
                continue;
            }
            mapping[node] = Some(other);
            used[other] = true;
            if visit(depth + 1, order, candidates, left, right, mapping, used) {
                return true;
            }
            used[other] = false;
            mapping[node] = None;
        }
        false
    }
    Ok(visit(
        0,
        &order,
        &candidates,
        &left,
        &right,
        &mut mapping,
        &mut used,
    ))
}

fn p324_valid_locants(family: P324SystematicFamily) -> &'static [usize] {
    match family {
        P324SystematicFamily::Indan | P324SystematicFamily::Isoindolin => &[1, 2, 4, 5],
        P324SystematicFamily::Indolin => &[1, 2, 3, 4, 5, 6, 7],
        P324SystematicFamily::Chroman(_) => &[2, 3, 4, 5, 6, 7, 8],
        P324SystematicFamily::Isochroman(_) => &[1, 3, 4, 5, 6, 7, 8],
    }
}

fn fused_six_five_p324(
    heteroatom: Option<(&str, u8)>,
    doubles: &[(&str, &str)],
    free_valence_locant: usize,
) -> Result<ChemicalGraphV1, String> {
    let ids = ["a1", "a2", "a3", "a3a", "a4", "a5", "a6", "a7", "a7a"];
    let edges = [
        ("a1", "a2"),
        ("a2", "a3"),
        ("a3", "a3a"),
        ("a3a", "a7a"),
        ("a7a", "a1"),
        ("a3a", "a4"),
        ("a4", "a5"),
        ("a5", "a6"),
        ("a6", "a7"),
        ("a7", "a7a"),
    ];
    let radical_id = p324_locant_id(&ids, free_valence_locant)?;
    p32_source_graph(
        &ids,
        &edges,
        heteroatom,
        doubles,
        &[(radical_id, RadicalState::Doublet)],
    )
}

fn fused_six_six_p324(
    heteroatom: (&str, u8),
    free_valence_locant: usize,
) -> Result<ChemicalGraphV1, String> {
    let ids = ["a1", "a2", "a3", "a4", "a4a", "a5", "a6", "a7", "a8", "a8a"];
    let radical_id = p324_locant_id(&ids, free_valence_locant)?;
    fused_six_six_p32(
        Some(heteroatom),
        &[("a4a", "a5"), ("a6", "a7"), ("a8", "a8a")],
        &[(radical_id, RadicalState::Doublet)],
    )
}

fn p324_locant_id<'a>(ids: &'a [&str], locant: usize) -> Result<&'a str, String> {
    let id = format!("a{locant}");
    ids.iter()
        .copied()
        .find(|candidate| *candidate == id)
        .ok_or_else(|| format!("P-32.4 locant {locant} is outside the fused parent"))
}

fn p32_naming_result(name: &str, section: &str) -> NamingResult {
    let p57_decision = if name.contains("hydro")
        || name.contains("en-")
        || name.contains("yn-")
        || name.contains("enyl")
        || name.contains("ynyl")
    {
        RuleDecision {
            // P-57.1.6, PDF pp. 466-467: all preferred prefixes from
            // parents with modified hydrogenation are systematic P-32
            // forms; retained vinyl/allyl-style forms are general-only.
            rule_id: "en.iupac2013.p-57.1.6".into(),
            source_section: "P-57.1.6".into(),
            summary:
                "selected the systematic P-32 prefix for a parent hydride with modified hydrogenation"
                    .into(),
        }
    } else {
        RuleDecision {
            // P-57.1.5: unmodified cyclic parent-hydride prefixes use the
            // preferred cyclic systematic/retained construction.
            rule_id: "en.iupac2013.p-57.1.5".into(),
            source_section: "P-57.1.5".into(),
            summary:
                "selected the preferred prefix derived from an unmodified cyclic parent hydride"
                    .into(),
        }
    };
    let mut decisions = vec![
        RuleDecision {
            rule_id: format!(
                "en.iupac2013.{}",
                section.to_ascii_lowercase().replace('-', "")
            ),
            source_section: section.into(),
            summary: "constructed the numbered parent, hydrogenation state, indicated hydrogen and free valence as one graph".into(),
        },
        p57_decision,
    ];
    if matches!(
        name,
        "3,4-dihydroquinolin-2(1H)-ylidene" | "5,6,7,8-tetrahydronaphthalen-2(4aH)-ylidene"
    ) {
        // P-58.2.2.2, PDF p. 472: a suffix that removes two hydrogens at
        // one position may require added indicated hydrogen at another
        // position to describe the actual parent-hydride graph.
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-58.2.2".into(),
            source_section: "P-58.2.2".into(),
            summary:
                "added indicated hydrogen required by a divalent suffix operation on a mancude parent"
                    .into(),
        });
    }
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    }
}

fn p32_polycyclic_source_graph(name: &str) -> Result<ChemicalGraphV1, String> {
    // P-32.2.2-.3, PDF pp. 338-339: every source prefix below is rebuilt
    // from its fused-ring topology, bond orders, heteroatoms, implicit
    // hydrogens and radical sites. Names are not appendix aliases.
    match name {
        "3,4-dihydronaphthalen-1-yl" => fused_six_six_p32(
            None,
            &[("a1", "a2"), ("a4a", "a5"), ("a6", "a7"), ("a8", "a8a")],
            &[("a1", RadicalState::Doublet)],
        ),
        "1,2-dihydroisoquinolin-3-yl" => fused_six_six_p32(
            Some(("a2", 7)),
            &[("a3", "a4"), ("a4a", "a5"), ("a6", "a7"), ("a8", "a8a")],
            &[("a3", RadicalState::Doublet)],
        ),
        "1,2,3,4-tetrahydronaphthalene-4a,8a-diyl" => fused_six_six_p32(
            None,
            &[("a4a", "a5"), ("a6", "a7"), ("a8", "a8a")],
            &[
                ("a4a", RadicalState::Doublet),
                ("a8a", RadicalState::Doublet),
            ],
        ),
        "1,3,4,5-tetrahydronaphthalen-4a(2H)-yl" => fused_six_six_p32(
            None,
            &[("a6", "a7"), ("a8", "a8a"), ("a2", "a3")],
            &[("a4a", RadicalState::Doublet)],
        ),
        "3,4-dihydroquinolin-2(1H)-ylidene" => fused_six_six_p32(
            Some(("a1", 7)),
            &[("a4a", "a5"), ("a6", "a7"), ("a8", "a8a")],
            &[("a2", RadicalState::Triplet)],
        ),
        "5,6,7,8-tetrahydronaphthalen-2(4aH)-ylidene" => fused_six_six_p32(
            None,
            &[("a1", "a8a"), ("a3", "a4")],
            &[("a2", RadicalState::Triplet)],
        ),
        "3a,4-dihydro-1H-isoindol-2(3H)-yl-1-ylidene" => p3223_isoindole_graph(),
        _ => Err("unrecognized P-32.2.2/.3 source prefix".into()),
    }
}

fn fused_six_six_p32(
    heteroatom: Option<(&str, u8)>,
    doubles: &[(&str, &str)],
    radicals: &[(&str, RadicalState)],
) -> Result<ChemicalGraphV1, String> {
    let ids = ["a1", "a2", "a3", "a4", "a4a", "a5", "a6", "a7", "a8", "a8a"];
    let edges = [
        ("a1", "a2"),
        ("a2", "a3"),
        ("a3", "a4"),
        ("a4", "a4a"),
        ("a4a", "a8a"),
        ("a8a", "a1"),
        ("a4a", "a5"),
        ("a5", "a6"),
        ("a6", "a7"),
        ("a7", "a8"),
        ("a8", "a8a"),
    ];
    p32_source_graph(&ids, &edges, heteroatom, doubles, radicals)
}

fn p3223_isoindole_graph() -> Result<ChemicalGraphV1, String> {
    let ids = ["a1", "a2", "a3", "a3a", "a4", "a5", "a6", "a7", "a7a"];
    let edges = [
        ("a7a", "a1"),
        ("a1", "a2"),
        ("a2", "a3"),
        ("a3", "a3a"),
        ("a3a", "a7a"),
        ("a3a", "a4"),
        ("a4", "a5"),
        ("a5", "a6"),
        ("a6", "a7"),
        ("a7", "a7a"),
    ];
    p32_source_graph(
        &ids,
        &edges,
        Some(("a2", 7)),
        &[("a7a", "a1"), ("a5", "a6"), ("a7", "a7a")],
        &[("a2", RadicalState::Doublet), ("a1", RadicalState::Triplet)],
    )
}

fn p32_source_graph(
    ids: &[&str],
    edges: &[(&str, &str)],
    heteroatom: Option<(&str, u8)>,
    doubles: &[(&str, &str)],
    radicals: &[(&str, RadicalState)],
) -> Result<ChemicalGraphV1, String> {
    let mut graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: ids
            .iter()
            .map(|id| AtomV1 {
                id: (*id).into(),
                atomic_number: heteroatom
                    .filter(|(hetero_id, _)| hetero_id == id)
                    .map(|(_, number)| number)
                    .unwrap_or(6),
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 0,
            })
            .collect(),
        bonds: edges
            .iter()
            .enumerate()
            .map(|(index, (left, right))| BondV1 {
                id: format!("b{}", index + 1),
                atoms: [(*left).into(), (*right).into()],
                kind: if doubles.iter().any(|pair| {
                    (pair.0 == *left && pair.1 == *right) || (pair.0 == *right && pair.1 == *left)
                }) {
                    BondKind::Double
                } else {
                    BondKind::Single
                },
                dative_direction: None,
            })
            .collect(),
        stereo: Vec::new(),
        components: Vec::new(),
        assumptions: Vec::new(),
    };
    for atom in &mut graph.atoms {
        let valence = graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.iter().any(|id| id == &atom.id))
            .map(|bond| {
                if bond.kind == BondKind::Double {
                    2usize
                } else {
                    1
                }
            })
            .sum::<usize>();
        let target: usize = match atom.atomic_number {
            7 => 3,
            8 | 16 | 34 | 52 => 2,
            _ => 4,
        };
        atom.implicit_hydrogens = u8::try_from(target.saturating_sub(valence))
            .map_err(|_| "P-32 source implicit hydrogen overflow")?;
    }
    for (id, radical) in radicals {
        let atom = graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == *id)
            .ok_or("P-32 source free-valence atom is absent")?;
        let removed = match radical {
            RadicalState::Doublet => 1,
            RadicalState::Triplet => 2,
            RadicalState::Quartet => 3,
            _ => 0,
        };
        atom.implicit_hydrogens = atom.implicit_hydrogens.saturating_sub(removed);
        atom.radical = radical.clone();
    }
    graph.components.push(ComponentV1 {
        id: "p32-polycyclic-substituent".into(),
        atoms: graph.atoms.iter().map(|atom| atom.id.clone()).collect(),
        count: 1,
    });
    graph.validate()?;
    Ok(graph)
}

fn source_special_substituent_from_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<SubstituentGroupName>, String> {
    // P-32.1.1 inverse: the source list is exhaustive for these preselected
    // short forms, so recognize it as a finite family of attributed graphs
    // rather than guessing a hydrocarbon-style stem from atomic numbers.
    for candidate in [
        SubstituentGroupName {
            parent: "1-azacyclododeca-1,5,7,9,11-pentaen".into(),
            free_valences: vec![FreeValence {
                locant: 6,
                order: FreeValenceOrder::Single,
            }],
            nondetachable_hydro: Vec::new(),
        },
        SubstituentGroupName {
            parent: "1-azacyclotrideca-2,4,6,8,10-pentaen".into(),
            free_valences: vec![FreeValence {
                locant: 4,
                order: FreeValenceOrder::Single,
            }],
            nondetachable_hydro: Vec::new(),
        },
        SubstituentGroupName {
            parent: "2H-pyran".into(),
            free_valences: vec![FreeValence {
                locant: 3,
                order: FreeValenceOrder::Single,
            }],
            nondetachable_hydro: vec![3, 4],
        },
        SubstituentGroupName {
            parent: "oxan".into(),
            free_valences: vec![FreeValence {
                locant: 3,
                order: FreeValenceOrder::Double,
            }],
            nondetachable_hydro: Vec::new(),
        },
        SubstituentGroupName {
            parent: "pyrazine".into(),
            free_valences: vec![
                FreeValence {
                    locant: 1,
                    order: FreeValenceOrder::Single,
                },
                FreeValence {
                    locant: 4,
                    order: FreeValenceOrder::Single,
                },
            ],
            nondetachable_hydro: vec![2, 3],
        },
        SubstituentGroupName {
            parent: "ethen".into(),
            free_valences: vec![FreeValence {
                locant: 1,
                order: FreeValenceOrder::Single,
            }],
            nondetachable_hydro: Vec::new(),
        },
        SubstituentGroupName {
            parent: "ethen".into(),
            free_valences: vec![FreeValence {
                locant: 1,
                order: FreeValenceOrder::Double,
            }],
            nondetachable_hydro: Vec::new(),
        },
        SubstituentGroupName {
            parent: "2-phenylethen".into(),
            free_valences: vec![FreeValence {
                locant: 1,
                order: FreeValenceOrder::Single,
            }],
            nondetachable_hydro: Vec::new(),
        },
        SubstituentGroupName {
            parent: "diazen".into(),
            free_valences: vec![FreeValence {
                locant: 1,
                order: FreeValenceOrder::Single,
            }],
            nondetachable_hydro: Vec::new(),
        },
        SubstituentGroupName {
            parent: "diazene".into(),
            free_valences: vec![
                FreeValence {
                    locant: 1,
                    order: FreeValenceOrder::Single,
                },
                FreeValence {
                    locant: 2,
                    order: FreeValenceOrder::Single,
                },
            ],
            nondetachable_hydro: Vec::new(),
        },
        SubstituentGroupName {
            parent: "triaz-2-en".into(),
            free_valences: vec![FreeValence {
                locant: 1,
                order: FreeValenceOrder::Single,
            }],
            nondetachable_hydro: Vec::new(),
        },
        SubstituentGroupName {
            parent: "distiben".into(),
            free_valences: vec![FreeValence {
                locant: 1,
                order: FreeValenceOrder::Single,
            }],
            nondetachable_hydro: Vec::new(),
        },
    ] {
        if candidate.graph()?.is_isomorphic_to(graph)? {
            return Ok(Some(candidate));
        }
    }
    Ok(None)
}

pub fn p32_2_1_source_heteromonocycle_groups() -> Vec<SubstituentGroupName> {
    // P-32.2.1, PDF p. 338: graph-constructible preferred
    // Hantzsch-Widman examples. The two large aza-annulene alternatives are
    // handled by the P-22/P-31 large-ring route; these three exercise
    // indicated H, hydro, saturated-parent preference, and multiple free
    // valences in the Hantzsch-Widman route.
    vec![
        SubstituentGroupName {
            parent: "1-azacyclododeca-1,5,7,9,11-pentaen".into(),
            free_valences: vec![FreeValence {
                locant: 6,
                order: FreeValenceOrder::Single,
            }],
            nondetachable_hydro: Vec::new(),
        },
        SubstituentGroupName {
            parent: "1-azacyclotrideca-2,4,6,8,10-pentaen".into(),
            free_valences: vec![FreeValence {
                locant: 4,
                order: FreeValenceOrder::Single,
            }],
            nondetachable_hydro: Vec::new(),
        },
        SubstituentGroupName {
            parent: "2H-pyran".into(),
            free_valences: vec![FreeValence {
                locant: 3,
                order: FreeValenceOrder::Single,
            }],
            nondetachable_hydro: vec![3, 4],
        },
        SubstituentGroupName {
            parent: "oxan".into(),
            free_valences: vec![FreeValence {
                locant: 3,
                order: FreeValenceOrder::Double,
            }],
            nondetachable_hydro: Vec::new(),
        },
        SubstituentGroupName {
            parent: "pyrazine".into(),
            free_valences: vec![
                FreeValence {
                    locant: 1,
                    order: FreeValenceOrder::Single,
                },
                FreeValence {
                    locant: 4,
                    order: FreeValenceOrder::Single,
                },
            ],
            nondetachable_hydro: vec![2, 3],
        },
    ]
}

pub fn p32_3_preferred_group_for_retained_prefix(
    retained_prefix: &str,
) -> Result<SubstituentGroupName, String> {
    // P-32.3: connect every retained general-name prefix to the systematic
    // preferred free-valence graph named in the source, rather than exposing
    // only the retained/preferred spelling pair.
    let group = match retained_prefix {
        "vinyl" => SubstituentGroupName {
            parent: "ethen".into(),
            free_valences: vec![FreeValence {
                locant: 1,
                order: FreeValenceOrder::Single,
            }],
            nondetachable_hydro: Vec::new(),
        },
        "vinylidene" => SubstituentGroupName {
            parent: "ethen".into(),
            free_valences: vec![FreeValence {
                locant: 1,
                order: FreeValenceOrder::Double,
            }],
            nondetachable_hydro: Vec::new(),
        },
        "allyl" | "allylidene" | "allylidyne" => {
            let order = match retained_prefix {
                "allyl" => FreeValenceOrder::Single,
                "allylidene" => FreeValenceOrder::Double,
                "allylidyne" => FreeValenceOrder::Triple,
                _ => unreachable!(),
            };
            SubstituentGroupName {
                parent: "prop-2-en".into(),
                free_valences: vec![FreeValence { locant: 1, order }],
                nondetachable_hydro: Vec::new(),
            }
        }
        "isopropenyl" => SubstituentGroupName {
            parent: "prop-1-en".into(),
            free_valences: vec![FreeValence {
                locant: 2,
                order: FreeValenceOrder::Single,
            }],
            nondetachable_hydro: Vec::new(),
        },
        "styryl" => SubstituentGroupName {
            parent: "2-phenylethen".into(),
            free_valences: vec![FreeValence {
                locant: 1,
                order: FreeValenceOrder::Single,
            }],
            nondetachable_hydro: Vec::new(),
        },
        _ => return Err("P-32.3 retained prefix is not registered".into()),
    };
    Ok(group)
}

fn mapped_multiple_bond_locants(
    graph: &ChemicalGraphV1,
    canonical_to_actual: &[usize],
) -> Result<(Vec<usize>, Vec<usize>), String> {
    let actual_ids = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let mut doubles = Vec::new();
    let mut triples = Vec::new();
    for bond in &graph.bonds {
        if bond.kind == BondKind::Single {
            continue;
        }
        let actual_left = actual_ids[bond.atoms[0].as_str()];
        let actual_right = actual_ids[bond.atoms[1].as_str()];
        let left = canonical_to_actual
            .iter()
            .position(|actual| *actual == actual_left)
            .ok_or("P-32 fixed parent mapping omitted a bond endpoint")?
            + 1;
        let right = canonical_to_actual
            .iter()
            .position(|actual| *actual == actual_right)
            .ok_or("P-32 fixed parent mapping omitted a bond endpoint")?
            + 1;
        let target = match bond.kind {
            BondKind::Double => &mut doubles,
            BondKind::Triple => &mut triples,
            _ => return Err("P-32 fixed parent supports ordinary multiple bonds".into()),
        };
        target.push(left.min(right));
    }
    doubles.sort_unstable();
    triples.sort_unstable();
    Ok((doubles, triples))
}

fn render_acyclic_substituent_parent(
    carbons: usize,
    doubles: &[usize],
    triples: &[usize],
    free_valence_count: usize,
) -> Result<String, String> {
    // P-31.1.1 morphology as used by P-32.1.1.  The terminal e is retained
    // before a multiplied free-valence suffix (`diyl`, etc.) but is elided
    // before a single `yl`/`ylidene`/`ylidyne` suffix.
    let root = super::alkane::ALKANE_ROOTS
        .get(carbons)
        .ok_or("P-32.1.1 acyclic parent exceeds the hydrocarbon stem table")?;
    if doubles.is_empty() && triples.is_empty() {
        return Ok(format!("{root}an"));
    }
    let multiplied_unsaturation = doubles.len() > 1 || triples.len() > 1;
    // P-32.1.1, PDF p. 336: the printed multiple-free-valence prefix is
    // `hepta-1,6-diene-3,5-diyl`. The connecting `a` belongs to the
    // multiplied unsaturation ending and remains before a subsequent
    // multiplied free-valence suffix.
    let connecting_a = multiplied_unsaturation;
    let mut output = format!("{root}{}", if connecting_a { "a-" } else { "-" });
    if !doubles.is_empty() {
        output.push_str(
            &doubles
                .iter()
                .map(usize::to_string)
                .collect::<Vec<_>>()
                .join(","),
        );
        output.push('-');
        if doubles.len() > 1 {
            output.push_str(multiplier(doubles.len())?);
        }
        output.push_str(if triples.is_empty() {
            if free_valence_count == 1 { "en" } else { "ene" }
        } else {
            "en"
        });
    }
    if !doubles.is_empty() && !triples.is_empty() {
        output.push('-');
    }
    if !triples.is_empty() {
        output.push_str(
            &triples
                .iter()
                .map(usize::to_string)
                .collect::<Vec<_>>()
                .join(","),
        );
        output.push('-');
        if triples.len() > 1 {
            output.push_str(multiplier(triples.len())?);
        }
        output.push_str(if free_valence_count == 1 { "yn" } else { "yne" });
    }
    Ok(output)
}

fn render_fixed_substituent_parent(
    parent: &super::parser::EnglishHydrocarbonParentAst,
    doubles: &[usize],
    triples: &[usize],
    free_valence_count: usize,
) -> Result<String, String> {
    let (prefix, carbons) = match parent {
        super::parser::EnglishHydrocarbonParentAst::Bicyclo { bridges } => (
            format!("bicyclo[{}.{}.{}]", bridges[0], bridges[1], bridges[2]),
            bridges.iter().sum::<usize>() + 2,
        ),
        super::parser::EnglishHydrocarbonParentAst::Spiro { rings } => (
            format!("spiro[{}.{}]", rings[0], rings[1]),
            rings[0] + rings[1] + 1,
        ),
        _ => return Err("P-32 fixed-parent renderer requires bicyclo or spiro".into()),
    };
    let root = super::alkane::ALKANE_ROOTS
        .get(carbons)
        .ok_or("P-32 fixed parent exceeds the hydrocarbon stem table")?;
    let multiplied = doubles.len() > 1 || triples.len() > 1;
    let mut output = format!("{prefix}{root}{}", if multiplied { "a-" } else { "-" });
    if !doubles.is_empty() {
        output.push_str(
            &doubles
                .iter()
                .map(usize::to_string)
                .collect::<Vec<_>>()
                .join(","),
        );
        output.push('-');
        if doubles.len() > 1 {
            output.push_str(multiplier(doubles.len())?);
        }
        output.push_str(if triples.is_empty() {
            if free_valence_count == 1 { "en" } else { "ene" }
        } else {
            "en"
        });
    }
    if !doubles.is_empty() && !triples.is_empty() {
        output.push('-');
    }
    if !triples.is_empty() {
        output.push_str(
            &triples
                .iter()
                .map(usize::to_string)
                .collect::<Vec<_>>()
                .join(","),
        );
        output.push('-');
        if triples.len() > 1 {
            output.push_str(multiplier(triples.len())?);
        }
        output.push_str(if free_valence_count == 1 { "yn" } else { "yne" });
    }
    Ok(output)
}

fn monocyclic_substituent_from_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<SubstituentGroupName>, String> {
    // P-32.1.2: monocyclic modified parents are numbered with free valences
    // before unsaturation. Naming the radical-free parent first would reverse
    // that priority and is therefore explicitly avoided here.
    if graph.components.len() != 1
        || graph.components[0].count != 1
        || !graph.stereo.is_empty()
        || graph.atoms.len() < 3
        || graph.bonds.len() != graph.atoms.len()
        || graph.atoms.iter().any(|atom| {
            atom.atomic_number != 6
                || atom.isotope.is_some()
                || atom.formal_charge != 0
                || !matches!(atom.radical, RadicalState::None | RadicalState::Doublet)
        })
    {
        return Ok(None);
    }
    let ids = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let mut adjacency = vec![Vec::new(); graph.atoms.len()];
    let mut bond_kinds = HashMap::new();
    for bond in &graph.bonds {
        let left = ids[bond.atoms[0].as_str()];
        let right = ids[bond.atoms[1].as_str()];
        adjacency[left].push(right);
        adjacency[right].push(left);
        bond_kinds.insert((left.min(right), left.max(right)), bond.kind);
    }
    if adjacency.iter().any(|neighbors| neighbors.len() != 2)
        || graph
            .atoms
            .iter()
            .all(|atom| atom.radical == RadicalState::None)
    {
        return Ok(None);
    }
    let mut candidates = Vec::new();
    for start in 0..graph.atoms.len() {
        for next in adjacency[start].clone() {
            let mut order = vec![start, next];
            while order.len() < graph.atoms.len() {
                let current = *order.last().unwrap();
                let previous = order[order.len() - 2];
                let candidate = adjacency[current]
                    .iter()
                    .copied()
                    .find(|neighbor| *neighbor != previous && !order.contains(neighbor))
                    .or_else(|| {
                        (order.len() + 1 == graph.atoms.len())
                            .then(|| {
                                adjacency[current]
                                    .iter()
                                    .copied()
                                    .find(|neighbor| *neighbor != previous)
                            })
                            .flatten()
                    })
                    .ok_or("P-32.1.2 monocycle walk is discontinuous")?;
                order.push(candidate);
            }
            let free_locants = order
                .iter()
                .enumerate()
                .filter_map(|(position, atom)| {
                    (graph.atoms[*atom].radical == RadicalState::Doublet).then_some(position + 1)
                })
                .collect::<Vec<_>>();
            let mut doubles = Vec::new();
            let mut triples = Vec::new();
            for position in 0..order.len() {
                let left = order[position];
                let right = order[(position + 1) % order.len()];
                match bond_kinds[&(left.min(right), left.max(right))] {
                    BondKind::Single => {}
                    BondKind::Double => doubles.push(position + 1),
                    BondKind::Triple => triples.push(position + 1),
                    _ => return Ok(None),
                }
            }
            let mut multiple = doubles.clone();
            multiple.extend(&triples);
            multiple.sort_unstable();
            candidates.push((
                (free_locants.clone(), multiple, doubles.clone()),
                free_locants,
                doubles,
                triples,
            ));
        }
    }
    candidates.sort_by(|left, right| left.0.cmp(&right.0));
    let (_, free_locants, doubles, triples) = candidates.remove(0);
    let parent = render_monocyclic_substituent_parent(
        graph.atoms.len(),
        &doubles,
        &triples,
        free_locants.len(),
    )?;
    let candidate = SubstituentGroupName {
        parent,
        free_valences: free_locants
            .into_iter()
            .map(|locant| FreeValence {
                locant,
                order: FreeValenceOrder::Single,
            })
            .collect(),
        nondetachable_hydro: Vec::new(),
    };
    Ok(Some(candidate))
}

fn render_monocyclic_substituent_parent(
    carbons: usize,
    doubles: &[usize],
    triples: &[usize],
    free_valence_count: usize,
) -> Result<String, String> {
    let root = super::alkane::ALKANE_ROOTS
        .get(carbons)
        .ok_or("P-32.1.2 monocycle exceeds the hydrocarbon stem table")?;
    if doubles.is_empty() && triples.is_empty() {
        return Ok(format!("cyclo{root}ane"));
    }
    let multiplied = doubles.len() > 1 || triples.len() > 1;
    let mut output = format!("cyclo{root}{}", if multiplied { "a-" } else { "-" });
    if !doubles.is_empty() {
        output.push_str(
            &doubles
                .iter()
                .map(usize::to_string)
                .collect::<Vec<_>>()
                .join(","),
        );
        output.push('-');
        if doubles.len() > 1 {
            output.push_str(multiplier(doubles.len())?);
        }
        output.push_str(if triples.is_empty() {
            if free_valence_count == 1 { "en" } else { "ene" }
        } else {
            "en"
        });
    }
    if !doubles.is_empty() && !triples.is_empty() {
        output.push('-');
    }
    if !triples.is_empty() {
        output.push_str(
            &triples
                .iter()
                .map(usize::to_string)
                .collect::<Vec<_>>()
                .join(","),
        );
        output.push('-');
        if triples.len() > 1 {
            output.push_str(multiplier(triples.len())?);
        }
        output.push_str(if free_valence_count == 1 { "yn" } else { "yne" });
    }
    Ok(output)
}

fn restore_parent_terminal_e(parent: &str) -> String {
    if parent.ends_with("en") || parent.ends_with("yn") {
        format!("{parent}e")
    } else {
        parent.to_owned()
    }
}

fn remove_parent_terminal_e(parent: &str) -> String {
    if (parent.ends_with("ene") || parent.ends_with("yne")) && parent.len() > 1 {
        parent[..parent.len() - 1].to_owned()
    } else {
        parent.to_owned()
    }
}

fn topology_isomorphisms(
    canonical: &ChemicalGraphV1,
    actual: &ChemicalGraphV1,
) -> Result<Vec<Vec<usize>>, String> {
    if canonical.atoms.len() != actual.atoms.len() || canonical.bonds.len() != actual.bonds.len() {
        return Ok(Vec::new());
    }
    let adjacency = |graph: &ChemicalGraphV1| {
        let ids = graph
            .atoms
            .iter()
            .enumerate()
            .map(|(index, atom)| (atom.id.as_str(), index))
            .collect::<HashMap<_, _>>();
        let mut output = vec![Vec::new(); graph.atoms.len()];
        for bond in &graph.bonds {
            let left = ids[bond.atoms[0].as_str()];
            let right = ids[bond.atoms[1].as_str()];
            output[left].push((right, bond.kind));
            output[right].push((left, bond.kind));
        }
        output
    };
    let left = adjacency(canonical);
    let right = adjacency(actual);
    let candidates = left
        .iter()
        .enumerate()
        .map(|(index, neighbors)| {
            right
                .iter()
                .enumerate()
                .filter_map(|(other, other_neighbors)| {
                    (neighbors.len() == other_neighbors.len()
                        && canonical.atoms[index].atomic_number
                            == actual.atoms[other].atomic_number)
                        .then_some(other)
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let mut order = (0..left.len()).collect::<Vec<_>>();
    order.sort_by_key(|node| candidates[*node].len());
    let mut mapping = vec![None; left.len()];
    let mut used = vec![false; right.len()];
    let mut output = Vec::new();
    #[allow(clippy::too_many_arguments)]
    fn visit(
        depth: usize,
        order: &[usize],
        candidates: &[Vec<usize>],
        left: &[Vec<(usize, BondKind)>],
        right: &[Vec<(usize, BondKind)>],
        mapping: &mut [Option<usize>],
        used: &mut [bool],
        output: &mut Vec<Vec<usize>>,
    ) {
        if depth == order.len() {
            output.push(mapping.iter().map(|value| value.unwrap()).collect());
            return;
        }
        let node = order[depth];
        for candidate in &candidates[node] {
            if used[*candidate]
                || mapping.iter().enumerate().any(|(other, mapped)| {
                    mapped.is_some_and(|mapped| {
                        let left_bond = left[node].iter().any(|(neighbor, _)| *neighbor == other);
                        let right_bond = right[*candidate]
                            .iter()
                            .any(|(neighbor, _)| *neighbor == mapped);
                        left_bond != right_bond
                    })
                })
            {
                continue;
            }
            mapping[node] = Some(*candidate);
            used[*candidate] = true;
            visit(
                depth + 1,
                order,
                candidates,
                left,
                right,
                mapping,
                used,
                output,
            );
            used[*candidate] = false;
            mapping[node] = None;
        }
    }
    visit(
        0,
        &order,
        &candidates,
        &left,
        &right,
        &mut mapping,
        &mut used,
        &mut output,
    );
    Ok(output)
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
        atom.radical = match order {
            FreeValenceOrder::Single => RadicalState::Doublet,
            FreeValenceOrder::Double => RadicalState::Triplet,
            FreeValenceOrder::Triple => RadicalState::Quartet,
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
    TricarbonicAcid,
    DicarbonicAcid,
    CarbonicAcid,
    CyanicAcid,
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
    pub central_atomic_number: u8,
}

pub const CHARACTERISTIC_GROUP_SPECS: &[CharacteristicGroupSpec] = &[
    // P-41/P-42/P-43: these scores are an executable projection of the class/suffix seniority
    // stack for currently represented characteristic groups. They must preserve the source layers:
    // suffix acids in P-42.1 outrank carbon acids and noncarbon oxoacids; functional-replacement
    // analogues stay within the modified suffix order described in P-43.
    CharacteristicGroupSpec {
        group: CharacteristicGroup::CarboxylicAcid,
        suffix: "carboxylic acid",
        prefix: "carboxy",
        central_atomic_number: 6,
    },
    CharacteristicGroupSpec {
        group: CharacteristicGroup::SulfonicAcid,
        suffix: "sulfonic acid",
        prefix: "sulfo",
        central_atomic_number: 16,
    },
    CharacteristicGroupSpec {
        group: CharacteristicGroup::SulfinicAcid,
        suffix: "sulfinic acid",
        prefix: "sulfino",
        central_atomic_number: 16,
    },
    CharacteristicGroupSpec {
        group: CharacteristicGroup::TricarbonicAcid,
        suffix: "tricarbonic acid",
        prefix: "tricarbono",
        central_atomic_number: 6,
    },
    CharacteristicGroupSpec {
        group: CharacteristicGroup::DicarbonicAcid,
        suffix: "dicarbonic acid",
        prefix: "dicarbono",
        central_atomic_number: 6,
    },
    CharacteristicGroupSpec {
        group: CharacteristicGroup::CarbonicAcid,
        suffix: "carbonic acid",
        prefix: "carbono",
        central_atomic_number: 6,
    },
    CharacteristicGroupSpec {
        group: CharacteristicGroup::CyanicAcid,
        suffix: "cyanic acid",
        prefix: "cyanato",
        central_atomic_number: 6,
    },
    CharacteristicGroupSpec {
        group: CharacteristicGroup::PhosphonicAcid,
        suffix: "phosphonic acid",
        prefix: "phosphono",
        central_atomic_number: 15,
    },
    CharacteristicGroupSpec {
        group: CharacteristicGroup::Amide,
        suffix: "carboxamide",
        prefix: "carbamoyl",
        central_atomic_number: 6,
    },
    CharacteristicGroupSpec {
        group: CharacteristicGroup::Imidamide,
        suffix: "carboximidamide",
        prefix: "carboxamidine",
        central_atomic_number: 6,
    },
    CharacteristicGroupSpec {
        group: CharacteristicGroup::Carbonitrile,
        suffix: "carbonitrile",
        prefix: "cyano",
        central_atomic_number: 6,
    },
    CharacteristicGroupSpec {
        group: CharacteristicGroup::Aldehyde,
        suffix: "carbaldehyde",
        prefix: "formyl",
        central_atomic_number: 6,
    },
    CharacteristicGroupSpec {
        group: CharacteristicGroup::Ketone,
        suffix: "one",
        prefix: "oxo",
        central_atomic_number: 6,
    },
    CharacteristicGroupSpec {
        group: CharacteristicGroup::Alcohol,
        suffix: "ol",
        prefix: "hydroxy",
        central_atomic_number: 8,
    },
    CharacteristicGroupSpec {
        group: CharacteristicGroup::Hydroperoxide,
        suffix: "peroxol",
        prefix: "hydroperoxy",
        central_atomic_number: 8,
    },
    CharacteristicGroupSpec {
        group: CharacteristicGroup::Amine,
        suffix: "amine",
        prefix: "amino",
        central_atomic_number: 7,
    },
    CharacteristicGroupSpec {
        group: CharacteristicGroup::Imine,
        suffix: "imine",
        prefix: "imino",
        central_atomic_number: 7,
    },
];

pub fn characteristic_group_spec(group: CharacteristicGroup) -> &'static CharacteristicGroupSpec {
    CHARACTERISTIC_GROUP_SPECS
        .iter()
        .find(|s| s.group == group)
        .expect("closed characteristic-group table")
}

pub fn p41_characteristic_group_seniority_key(group: CharacteristicGroup) -> (u8, u8) {
    // P-41 Table 4.1 supplies the first coordinate.  Acid candidates all
    // share class 7 and are ordered by P-42.1-.5; functional-replacement
    // analogues within amides use the P-43 Table 4.4 order.  Keeping these
    // coordinates explicit prevents arbitrary integer "scores" from
    // accidentally interleaving classes when a new group is added.
    match group {
        CharacteristicGroup::CarboxylicAcid => (7, 1),
        CharacteristicGroup::SulfonicAcid => (7, 2),
        CharacteristicGroup::SulfinicAcid => (7, 3),
        CharacteristicGroup::TricarbonicAcid => (7, 10),
        CharacteristicGroup::DicarbonicAcid => (7, 11),
        CharacteristicGroup::CarbonicAcid => (7, 12),
        CharacteristicGroup::CyanicAcid => (7, 13),
        CharacteristicGroup::PhosphonicAcid => (7, 20),
        CharacteristicGroup::Amide => (11, 1),
        CharacteristicGroup::Imidamide => (11, 2),
        CharacteristicGroup::Carbonitrile => (14, 1),
        CharacteristicGroup::Aldehyde => (15, 1),
        CharacteristicGroup::Ketone => (16, 1),
        CharacteristicGroup::Alcohol => (17, 1),
        CharacteristicGroup::Hydroperoxide => (18, 1),
        CharacteristicGroup::Amine => (19, 1),
        CharacteristicGroup::Imine => (20, 1),
    }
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

fn p33_2_2_noncarbon_replacement_suffix(
    group: CharacteristicGroup,
    replacement: ChalcogenReplacement,
) -> Option<&'static str> {
    // P-33.2.2(3): replacement of the suffix chalcogen is not represented
    // by mechanically prefixing `thio`, `seleno`, or `telluro` to the basic
    // suffix. The traditional contracted spellings are part of the rule.
    match (group, replacement) {
        (CharacteristicGroup::Ketone, ChalcogenReplacement::Thio) => Some("thione"),
        (CharacteristicGroup::Ketone, ChalcogenReplacement::Seleno) => Some("selone"),
        (CharacteristicGroup::Ketone, ChalcogenReplacement::Telluro) => Some("tellone"),
        (CharacteristicGroup::Alcohol, ChalcogenReplacement::Thio) => Some("thiol"),
        (CharacteristicGroup::Alcohol, ChalcogenReplacement::Seleno) => Some("selenol"),
        (CharacteristicGroup::Alcohol, ChalcogenReplacement::Telluro) => Some("tellurol"),
        _ => None,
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
        let suffix = if self.locants.len() == 1 && self.replacements.len() == 1 {
            p33_2_2_noncarbon_replacement_suffix(self.group, self.replacements[0])
                .map(str::to_owned)
                .unwrap_or_else(|| {
                    format!(
                        "{}{}",
                        self.replacements[0].prefix(),
                        characteristic_group_spec(self.group).suffix
                    )
                })
        } else {
            format!(
                "{}{}{}",
                self.replacements
                    .iter()
                    .map(|replacement| replacement.prefix())
                    .collect::<String>(),
                multiplier(self.locants.len())?,
                characteristic_group_spec(self.group).suffix
            )
        };
        Ok(format!(
            "{}-{}-{}",
            self.parent,
            self.locants
                .iter()
                .map(usize::to_string)
                .collect::<Vec<_>>()
                .join(","),
            suffix
        ))
    }
    pub fn parse(name: &str) -> Result<Self, String> {
        // P-33.2.2(3): recognize contracted replacement suffixes before
        // basic suffixes (`thione` also ends in `one`, `thiol` in `ol`).
        for (suffix, group, replacement) in [
            (
                "tellurol",
                CharacteristicGroup::Alcohol,
                ChalcogenReplacement::Telluro,
            ),
            (
                "selenol",
                CharacteristicGroup::Alcohol,
                ChalcogenReplacement::Seleno,
            ),
            (
                "tellone",
                CharacteristicGroup::Ketone,
                ChalcogenReplacement::Telluro,
            ),
            (
                "thione",
                CharacteristicGroup::Ketone,
                ChalcogenReplacement::Thio,
            ),
            (
                "selone",
                CharacteristicGroup::Ketone,
                ChalcogenReplacement::Seleno,
            ),
            (
                "thiol",
                CharacteristicGroup::Alcohol,
                ChalcogenReplacement::Thio,
            ),
        ] {
            if let Some(stem) = name.strip_suffix(suffix) {
                let stem = stem.strip_suffix('-').unwrap_or(stem);
                let (parent, locants) = stem
                    .rsplit_once('-')
                    .ok_or("functional name lacks locants")?;
                let locants = parse_locants(locants)?;
                if locants.len() != 1 {
                    return Err(
                        "contracted P-33.2.2 replacement suffix requires one cited locant".into(),
                    );
                }
                return Ok(Self {
                    parent: parent.to_owned(),
                    group,
                    locants,
                    replacements: vec![replacement],
                });
            }
        }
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
        .min_by_key(|group| p41_characteristic_group_seniority_key(*group))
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

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P40NameUseContext {
    PreferredIupacName,
    GeneralPublicationRecommendation,
    JustifiedCommunicationName,
}

pub fn p40_name_use_context_rank(context: P40NameUseContext) -> usize {
    // P-40: P-4 constructs preferred IUPAC names. Special-purpose communication names can be
    // justified, but they are not the general publication recommendation implemented here.
    match context {
        P40NameUseContext::PreferredIupacName => 0,
        P40NameUseContext::GeneralPublicationRecommendation => 1,
        P40NameUseContext::JustifiedCommunicationName => 2,
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P41SeniorityClassKind {
    RadicalOrIon,
    PrincipalCharacteristicGroup,
    SeniorAtomParentHydride,
    CarbonParentHydride,
    ReplacementParentOrSubstituent,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P41SeniorityClass {
    pub rank: u8,
    pub label: &'static str,
    pub kind: P41SeniorityClassKind,
    pub senior_atom_order: &'static [u8],
}

macro_rules! p41_class {
    ($rank:expr, $label:expr, $kind:expr) => {
        P41SeniorityClass {
            rank: $rank,
            label: $label,
            kind: $kind,
            senior_atom_order: &[],
        }
    };
    ($rank:expr, $label:expr, $kind:expr, $order:expr) => {
        P41SeniorityClass {
            rank: $rank,
            label: $label,
            kind: $kind,
            senior_atom_order: $order,
        }
    };
}

pub const P41_SENIORITY_CLASSES: &[P41SeniorityClass] = &[
    // P-41 Table 4.1: lower rank is senior. The table-level class order is kept separate from
    // later P-44 parent tie-breaks so suffix/parent-hydride decisions use the same source order.
    p41_class!(1, "radicals", P41SeniorityClassKind::RadicalOrIon),
    p41_class!(2, "radical anions", P41SeniorityClassKind::RadicalOrIon),
    p41_class!(3, "radical cations", P41SeniorityClassKind::RadicalOrIon),
    p41_class!(4, "anions", P41SeniorityClassKind::RadicalOrIon),
    p41_class!(5, "zwitterions", P41SeniorityClassKind::RadicalOrIon),
    p41_class!(6, "cations", P41SeniorityClassKind::RadicalOrIon),
    p41_class!(
        7,
        "acids",
        P41SeniorityClassKind::PrincipalCharacteristicGroup
    ),
    p41_class!(
        8,
        "anhydrides",
        P41SeniorityClassKind::PrincipalCharacteristicGroup
    ),
    p41_class!(
        9,
        "esters",
        P41SeniorityClassKind::PrincipalCharacteristicGroup
    ),
    p41_class!(
        10,
        "acid halides and pseudohalides",
        P41SeniorityClassKind::PrincipalCharacteristicGroup
    ),
    p41_class!(
        11,
        "amides",
        P41SeniorityClassKind::PrincipalCharacteristicGroup
    ),
    p41_class!(
        12,
        "hydrazides",
        P41SeniorityClassKind::PrincipalCharacteristicGroup
    ),
    p41_class!(
        13,
        "imides",
        P41SeniorityClassKind::PrincipalCharacteristicGroup
    ),
    p41_class!(
        14,
        "nitriles",
        P41SeniorityClassKind::PrincipalCharacteristicGroup
    ),
    p41_class!(
        15,
        "aldehydes",
        P41SeniorityClassKind::PrincipalCharacteristicGroup
    ),
    p41_class!(
        16,
        "ketones",
        P41SeniorityClassKind::PrincipalCharacteristicGroup
    ),
    p41_class!(
        17,
        "hydroxy compounds",
        P41SeniorityClassKind::PrincipalCharacteristicGroup
    ),
    p41_class!(
        18,
        "hydroperoxides",
        P41SeniorityClassKind::PrincipalCharacteristicGroup
    ),
    p41_class!(
        19,
        "amines",
        P41SeniorityClassKind::PrincipalCharacteristicGroup
    ),
    p41_class!(
        20,
        "imines",
        P41SeniorityClassKind::PrincipalCharacteristicGroup
    ),
    p41_class!(
        21,
        "nitrogen parent hydrides",
        P41SeniorityClassKind::SeniorAtomParentHydride,
        &[7]
    ),
    p41_class!(
        22,
        "phosphorus parent hydrides",
        P41SeniorityClassKind::SeniorAtomParentHydride,
        &[15]
    ),
    p41_class!(
        23,
        "arsenic parent hydrides",
        P41SeniorityClassKind::SeniorAtomParentHydride,
        &[33]
    ),
    p41_class!(
        24,
        "antimony parent hydrides",
        P41SeniorityClassKind::SeniorAtomParentHydride,
        &[51]
    ),
    p41_class!(
        25,
        "bismuth parent hydrides",
        P41SeniorityClassKind::SeniorAtomParentHydride,
        &[83]
    ),
    p41_class!(
        26,
        "silicon parent hydrides",
        P41SeniorityClassKind::SeniorAtomParentHydride,
        &[14]
    ),
    p41_class!(
        27,
        "germanium parent hydrides",
        P41SeniorityClassKind::SeniorAtomParentHydride,
        &[32]
    ),
    p41_class!(
        28,
        "tin parent hydrides",
        P41SeniorityClassKind::SeniorAtomParentHydride,
        &[50]
    ),
    p41_class!(
        29,
        "lead parent hydrides",
        P41SeniorityClassKind::SeniorAtomParentHydride,
        &[82]
    ),
    p41_class!(
        30,
        "boron parent hydrides",
        P41SeniorityClassKind::SeniorAtomParentHydride,
        &[5]
    ),
    p41_class!(
        31,
        "aluminium parent hydrides",
        P41SeniorityClassKind::SeniorAtomParentHydride,
        &[13]
    ),
    p41_class!(
        32,
        "gallium parent hydrides",
        P41SeniorityClassKind::SeniorAtomParentHydride,
        &[31]
    ),
    p41_class!(
        33,
        "indium parent hydrides",
        P41SeniorityClassKind::SeniorAtomParentHydride,
        &[49]
    ),
    p41_class!(
        34,
        "thallium parent hydrides",
        P41SeniorityClassKind::SeniorAtomParentHydride,
        &[81]
    ),
    p41_class!(
        35,
        "oxygen parent hydrides",
        P41SeniorityClassKind::SeniorAtomParentHydride,
        &[8]
    ),
    p41_class!(
        36,
        "sulfur parent hydrides",
        P41SeniorityClassKind::SeniorAtomParentHydride,
        &[16]
    ),
    p41_class!(
        37,
        "selenium parent hydrides",
        P41SeniorityClassKind::SeniorAtomParentHydride,
        &[34]
    ),
    p41_class!(
        38,
        "tellurium parent hydrides",
        P41SeniorityClassKind::SeniorAtomParentHydride,
        &[52]
    ),
    p41_class!(
        39,
        "lambda halogen parent hydrides",
        P41SeniorityClassKind::SeniorAtomParentHydride,
        &[9, 17, 35, 53]
    ),
    p41_class!(
        40,
        "carbon rings and chains",
        P41SeniorityClassKind::CarbonParentHydride,
        &[6]
    ),
    p41_class!(
        41,
        "ethers and chalcogen analogues",
        P41SeniorityClassKind::ReplacementParentOrSubstituent,
        &[8, 16, 34, 52]
    ),
    p41_class!(
        42,
        "peroxides and chalcogen analogues",
        P41SeniorityClassKind::ReplacementParentOrSubstituent,
        &[8, 16, 34, 52]
    ),
    p41_class!(
        43,
        "lambda1 halogen substituents",
        P41SeniorityClassKind::ReplacementParentOrSubstituent,
        &[9, 17, 35, 53]
    ),
];

pub fn p41_seniority_class_by_rank(rank: u8) -> Option<&'static P41SeniorityClass> {
    // P-41: expose the full Table 4.1 class order for source-backed rule traces.
    P41_SENIORITY_CLASSES
        .iter()
        .find(|class| class.rank == rank)
}

pub fn p41_seniority_class_rank(label: &str) -> Option<u8> {
    let needle = label.trim().to_ascii_lowercase();
    P41_SENIORITY_CLASSES
        .iter()
        .find(|class| class.label == needle)
        .map(|class| class.rank)
}

pub fn p41_class_senior_atom_rank(atomic_number: u8) -> Option<usize> {
    // P-41 classes 21-40: parent hydride senior atom order is not periodic-table order.
    P41_CLASS_SENIOR_ATOM_ORDER
        .iter()
        .position(|candidate| *candidate == atomic_number)
}

pub const P41_ACID_HALIDE_PSEUDOHALIDE_ORDER: &[&str] = &[
    "F", "Cl", "Br", "I", "N3", "CN", "NC", "NCO", "NCS", "NCSe", "NCTe", "CNO",
];

pub fn p41_acid_halide_pseudohalide_rank(group: &str) -> Option<usize> {
    // P-41 Table 4.1, class 10: compare the corresponding acid first; when
    // that ties, F > Cl > Br > I and then N3 > CN > NC > NCO > NCS >
    // NCSe > NCTe > CNO. This is a class-seniority order, not alphabetic
    // citation order.
    P41_ACID_HALIDE_PSEUDOHALIDE_ORDER
        .iter()
        .position(|candidate| *candidate == group)
}

pub fn compare_p41_class10_acid_derivatives(
    left_corresponding_acid: &P42OxoAcidSeniorityProfile,
    left_halide_or_pseudohalide: &str,
    right_corresponding_acid: &P42OxoAcidSeniorityProfile,
    right_halide_or_pseudohalide: &str,
) -> Result<Ordering, String> {
    let left_group = p41_acid_halide_pseudohalide_rank(left_halide_or_pseudohalide)
        .ok_or("P-41 class 10 left group is not a source-listed halide or pseudohalide")?;
    let right_group = p41_acid_halide_pseudohalide_rank(right_halide_or_pseudohalide)
        .ok_or("P-41 class 10 right group is not a source-listed halide or pseudohalide")?;
    // P-41 Table 4.1 class 10: corresponding-acid seniority is the first
    // coordinate. F/Cl/.../CNO is consulted only after that acid comparison
    // ties.
    Ok(
        compare_complete_p42_oxo_acid_profiles(left_corresponding_acid, right_corresponding_acid)
            .then_with(|| left_group.cmp(&right_group)),
    )
}

pub fn p41_lambda_halogen_rank(atomic_number: u8) -> Option<usize> {
    // P-41 classes 39 and 43 both use F > Cl > Br > I.
    [9_u8, 17, 35, 53]
        .iter()
        .position(|candidate| *candidate == atomic_number)
}

pub fn p41_class41_chalcogen_function_rank(
    atomic_number: u8,
    oxidation_level: u8,
) -> Option<usize> {
    // P-41 class 41: ether first; then, element by element, sulfide,
    // sulfoxide, sulfone, followed by the corresponding Se and Te series.
    // `oxidation_level` is 0 for ether/chalcogenide, 1 for oxide, and 2 for
    // dioxide. Oxygen has only the ether coordinate in this class.
    match (atomic_number, oxidation_level) {
        (8, 0) => Some(0),
        (16, 0..=2) => Some(1 + usize::from(oxidation_level)),
        (34, 0..=2) => Some(4 + usize::from(oxidation_level)),
        (52, 0..=2) => Some(7 + usize::from(oxidation_level)),
        _ => None,
    }
}

pub fn compare_p41_class42_chalcogen_counts(left: [usize; 4], right: [usize; 4]) -> Ordering {
    // P-41 class 42: maximize the count of the senior chalcogen in the
    // sequence O > S > Se > Te, not merely the total atom count.
    right.cmp(&left)
}

pub fn compare_p41_class8_anhydrides(
    functional_class_names: bool,
    left_is_cyclic: bool,
    right_is_cyclic: bool,
    left_corresponding_acid: &P42OxoAcidSeniorityProfile,
    right_corresponding_acid: &P42OxoAcidSeniorityProfile,
) -> Ordering {
    // P-41 class 8: in functional-class nomenclature a cyclic anhydride is
    // senior to a noncyclic one; otherwise inherit the corresponding-acid
    // seniority from the complete P-42 profile. Caller-assigned integer
    // ranks cannot preserve the class-specific P-42.3-.5 cascade.
    functional_class_names
        .then(|| right_is_cyclic.cmp(&left_is_cyclic))
        .unwrap_or(Ordering::Equal)
        .then_with(|| {
            compare_complete_p42_oxo_acid_profiles(
                left_corresponding_acid,
                right_corresponding_acid,
            )
        })
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum P41AcidDerivativeClassRoute {
    Anhydride8,
    Ester9,
    Amide11,
    Imide13,
    Heterocycle16,
}

pub fn p41_anhydride_class_route(
    cyclic: bool,
    corresponding_acid_has_retained_name: bool,
) -> P41AcidDerivativeClassRoute {
    // P-41 Table 4.1 class 8: acyclic anhydrides use the functional class;
    // only the specified cyclic anhydrides corresponding to retained acids
    // remain there. Other cyclic anhydrides are heterocycles.
    if cyclic && !corresponding_acid_has_retained_name {
        P41AcidDerivativeClassRoute::Heterocycle16
    } else {
        P41AcidDerivativeClassRoute::Anhydride8
    }
}

pub fn p41_ester_class_route(cyclic: bool) -> P41AcidDerivativeClassRoute {
    // P-41 Table 4.1 class 9: noncyclic esters use functional-class names;
    // lactones and other cyclic esters are named as heterocycles.
    if cyclic {
        P41AcidDerivativeClassRoute::Heterocycle16
    } else {
        P41AcidDerivativeClassRoute::Ester9
    }
}

pub fn p41_amide_class_route(cyclic: bool) -> P41AcidDerivativeClassRoute {
    // P-41 Table 4.1 class 11: cyclic amides are named as heterocycles.
    if cyclic {
        P41AcidDerivativeClassRoute::Heterocycle16
    } else {
        P41AcidDerivativeClassRoute::Amide11
    }
}

pub fn p41_imide_class_route(
    cyclic: bool,
    derived_from_retained_organic_di_or_polybasic_acid: bool,
) -> Result<P41AcidDerivativeClassRoute, String> {
    // P-41 Table 4.1 class 13 includes only this restricted cyclic retained-
    // acid domain. Do not admit a generic structure merely because a caller
    // labels it "imide".
    if cyclic && derived_from_retained_organic_di_or_polybasic_acid {
        Ok(P41AcidDerivativeClassRoute::Imide13)
    } else {
        Err(
            "P-41 class 13 is restricted to cyclic imides derived from retained organic di- or polybasic acids"
                .into(),
        )
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum P41CorrespondingAcidDerivedClass {
    Amide11,
    Hydrazide12,
}

impl P41CorrespondingAcidDerivedClass {
    pub const fn class_rank(self) -> u8 {
        match self {
            Self::Amide11 => 11,
            Self::Hydrazide12 => 12,
        }
    }
}

pub fn compare_p41_corresponding_acid_derivatives(
    class: P41CorrespondingAcidDerivedClass,
    left_corresponding_acid: &P42OxoAcidSeniorityProfile,
    right_corresponding_acid: &P42OxoAcidSeniorityProfile,
) -> Ordering {
    // P-41 Table 4.1 classes 11 and 12 explicitly inherit the complete
    // order of their corresponding acids. Class 9 does not state this
    // within-class criterion here and is deliberately absent. Keep a typed
    // class coordinate so callers cannot extend the rule by assumption.
    debug_assert!(matches!(class.class_rank(), 11 | 12));
    compare_complete_p42_oxo_acid_profiles(left_corresponding_acid, right_corresponding_acid)
}

pub fn compare_senior_atoms_by_p41_class_order(left: &[u8], right: &[u8]) -> Ordering {
    // P-44.1.2, PDF pp. 369-371: one occurrence of the senior atom is
    // sufficient to choose the parent-hydride class.  Counts of that atom
    // are not a criterion here.  Comparing the complete sorted vectors made
    // `[P]` incorrectly senior to `[P, P]` solely because the shorter vector
    // is lexicographically smaller.
    let left_key = left
        .iter()
        .map(|z| p41_class_senior_atom_rank(*z).unwrap_or(usize::MAX))
        .min()
        .unwrap_or(usize::MAX);
    let right_key = right
        .iter()
        .map(|z| p41_class_senior_atom_rank(*z).unwrap_or(usize::MAX))
        .min()
        .unwrap_or(usize::MAX);
    left_key.cmp(&right_key)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P42AcidSeniorityClass {
    SuffixAcid7a,
    CarbonAcid7b,
    NoncarbonSubstitutableHydrogen7c,
    NoncarbonDerivativeParent7d,
    OtherMonobasicOxoAcid7e,
}

pub const P42_ACID_CLASS_ORDER: &[P42AcidSeniorityClass] = &[
    P42AcidSeniorityClass::SuffixAcid7a,
    P42AcidSeniorityClass::CarbonAcid7b,
    P42AcidSeniorityClass::NoncarbonSubstitutableHydrogen7c,
    P42AcidSeniorityClass::NoncarbonDerivativeParent7d,
    P42AcidSeniorityClass::OtherMonobasicOxoAcid7e,
];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P42AcidFamily {
    pub section: &'static str,
    pub class: P42AcidSeniorityClass,
    pub label: &'static str,
    pub suffixes: &'static [&'static str],
}

pub const P42_SUFFIX_ACID_FAMILIES_7A: &[P42AcidFamily] = &[
    // P-42.1: suffix acids are the senior acid suborder; carbonic/polycarbonic acids are excluded.
    P42AcidFamily {
        section: "P-42.1",
        class: P42AcidSeniorityClass::SuffixAcid7a,
        label: "carboxylic and oic acids",
        suffixes: &["carboxylic acid", "oic acid"],
    },
    P42AcidFamily {
        section: "P-42.1",
        class: P42AcidSeniorityClass::SuffixAcid7a,
        label: "sulfonic acids",
        suffixes: &["sulfonic acid"],
    },
    P42AcidFamily {
        section: "P-42.1",
        class: P42AcidSeniorityClass::SuffixAcid7a,
        label: "sulfinic acids",
        suffixes: &["sulfinic acid"],
    },
    P42AcidFamily {
        section: "P-42.1",
        class: P42AcidSeniorityClass::SuffixAcid7a,
        label: "selenonic acids",
        suffixes: &["selenonic acid"],
    },
    P42AcidFamily {
        section: "P-42.1",
        class: P42AcidSeniorityClass::SuffixAcid7a,
        label: "seleninic acids",
        suffixes: &["seleninic acid"],
    },
    P42AcidFamily {
        section: "P-42.1",
        class: P42AcidSeniorityClass::SuffixAcid7a,
        label: "telluronic acids",
        suffixes: &["telluronic acid"],
    },
    P42AcidFamily {
        section: "P-42.1",
        class: P42AcidSeniorityClass::SuffixAcid7a,
        label: "tellurinic acids",
        suffixes: &["tellurinic acid"],
    },
];

pub const P42_CARBON_ACIDS_7B: &[P42AcidFamily] = &[
    // P-42.2: carbon acids without substitutable hydrogen are class 7b, below suffix acids.
    P42AcidFamily {
        section: "P-42.2",
        class: P42AcidSeniorityClass::CarbonAcid7b,
        // P-41 Table 4.1/P-42.2 print the decreasing concrete order
        // tricarbonic acid, dicarbonic acid, carbonic acid, cyanic acid.
        // "Polycarbonic acids" is the category heading, not an extra
        // candidate ahead of tricarbonic acid.
        label: "tricarbonic acid",
        suffixes: &["tricarbonic acid"],
    },
    P42AcidFamily {
        section: "P-42.2",
        class: P42AcidSeniorityClass::CarbonAcid7b,
        label: "dicarbonic acid",
        suffixes: &["dicarbonic acid"],
    },
    P42AcidFamily {
        section: "P-42.2",
        class: P42AcidSeniorityClass::CarbonAcid7b,
        label: "carbonic acid",
        suffixes: &["carbonic acid"],
    },
    P42AcidFamily {
        section: "P-42.2",
        class: P42AcidSeniorityClass::CarbonAcid7b,
        label: "cyanic acid",
        suffixes: &["cyanic acid"],
    },
];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P42NoncarbonOxoAcidCriterion {
    CentralAtomOrder,
    MaximumCentralAtoms,
    HomopolyacidOrIsopolyacid,
    ContiguousCentralAtoms,
    MaximumAcidicHydroxyGroups,
    HighestOxidationNumber,
}

pub const P42_3_CENTRAL_ATOM_ORDER: &[u8] = &[7, 15, 33, 51, 5];
pub const P42_4_CENTRAL_ATOM_ORDER: &[u8] = &[15, 33, 51, 14, 5, 16, 34, 52];
pub const P42_5_CENTRAL_ATOM_ORDER: &[u8] = &[7, 9, 17, 35, 53];

pub fn p42_noncarbon_oxo_acid_criteria(
    class: P42AcidSeniorityClass,
) -> Option<&'static [P42NoncarbonOxoAcidCriterion]> {
    // P-42.3/P-42.4/P-42.5: each noncarbon oxoacid class has its own central-atom order and
    // then source-listed count/connectivity/acidic hydroxy/oxidation-state tie-breaks.
    match class {
        P42AcidSeniorityClass::NoncarbonSubstitutableHydrogen7c
        | P42AcidSeniorityClass::NoncarbonDerivativeParent7d => Some(&[
            P42NoncarbonOxoAcidCriterion::CentralAtomOrder,
            P42NoncarbonOxoAcidCriterion::MaximumCentralAtoms,
            P42NoncarbonOxoAcidCriterion::HomopolyacidOrIsopolyacid,
            P42NoncarbonOxoAcidCriterion::ContiguousCentralAtoms,
            P42NoncarbonOxoAcidCriterion::MaximumAcidicHydroxyGroups,
            P42NoncarbonOxoAcidCriterion::HighestOxidationNumber,
        ]),
        P42AcidSeniorityClass::OtherMonobasicOxoAcid7e => Some(&[
            P42NoncarbonOxoAcidCriterion::CentralAtomOrder,
            P42NoncarbonOxoAcidCriterion::HighestOxidationNumber,
        ]),
        _ => None,
    }
}

pub fn p42_central_atom_rank(class: P42AcidSeniorityClass, atomic_number: u8) -> Option<usize> {
    // P-42.3: N>P>As>Sb>B. P-42.4: P>As>Sb>Si>B>S>Se>Te. P-42.5: N>F>Cl>Br>I.
    let order = match class {
        P42AcidSeniorityClass::NoncarbonSubstitutableHydrogen7c => P42_3_CENTRAL_ATOM_ORDER,
        P42AcidSeniorityClass::NoncarbonDerivativeParent7d => P42_4_CENTRAL_ATOM_ORDER,
        P42AcidSeniorityClass::OtherMonobasicOxoAcid7e => P42_5_CENTRAL_ATOM_ORDER,
        _ => return None,
    };
    order
        .iter()
        .position(|candidate| *candidate == atomic_number)
}

pub fn p42_acid_class_rank(class: P42AcidSeniorityClass) -> usize {
    // P-42.1-P-42.5: acid seniority is a suborder within P-41 class 7, not a generic element sort.
    P42_ACID_CLASS_ORDER
        .iter()
        .position(|candidate| *candidate == class)
        .expect("closed P-42 acid class table")
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P42OxoAcidSeniorityProfile {
    pub name: String,
    pub class: P42AcidSeniorityClass,
    /// Actual source family label inside 7a (P-42.1) or 7b (P-42.2).
    /// Noncarbon classes 7c-7e leave this unset and use their central-atom
    /// cascades. The rank is derived from the closed source table; callers
    /// cannot assign an unexplained integer seniority.
    pub family: Option<String>,
    pub central_atomic_number: u8,
    pub central_atom_count: usize,
    pub homopolyacid_or_isopolyacid: bool,
    pub maximum_contiguous_central_atoms: usize,
    pub acidic_hydroxy_groups: usize,
    pub central_atom_oxidation_number: i8,
}

fn p42_profile_family_rank(profile: &P42OxoAcidSeniorityProfile) -> Option<usize> {
    let family = profile.family.as_deref()?;
    let table = match profile.class {
        P42AcidSeniorityClass::SuffixAcid7a => P42_SUFFIX_ACID_FAMILIES_7A,
        P42AcidSeniorityClass::CarbonAcid7b => P42_CARBON_ACIDS_7B,
        _ => return None,
    };
    table
        .iter()
        .position(|candidate| candidate.label.eq_ignore_ascii_case(family))
}

pub fn compare_complete_p42_oxo_acid_profiles(
    left: &P42OxoAcidSeniorityProfile,
    right: &P42OxoAcidSeniorityProfile,
) -> Ordering {
    let class_order = p42_acid_class_rank(left.class).cmp(&p42_acid_class_rank(right.class));
    if !class_order.is_eq() {
        return class_order;
    }
    if matches!(
        left.class,
        P42AcidSeniorityClass::SuffixAcid7a | P42AcidSeniorityClass::CarbonAcid7b
    ) {
        return p42_profile_family_rank(left).cmp(&p42_profile_family_rank(right));
    }
    p42_noncarbon_oxo_acid_criteria(left.class)
        .into_iter()
        .flatten()
        .find_map(|criterion| {
            let ordering = compare_p42_oxo_acid_profiles(left, right, *criterion);
            (!ordering.is_eq()).then_some(ordering)
        })
        .unwrap_or(Ordering::Equal)
}

pub fn compare_p42_oxo_acid_profiles(
    left: &P42OxoAcidSeniorityProfile,
    right: &P42OxoAcidSeniorityProfile,
    criterion: P42NoncarbonOxoAcidCriterion,
) -> Ordering {
    match criterion {
        P42NoncarbonOxoAcidCriterion::CentralAtomOrder => {
            let rank = |profile: &P42OxoAcidSeniorityProfile| {
                p42_central_atom_rank(profile.class, profile.central_atomic_number)
                    .unwrap_or(usize::MAX)
            };
            rank(left).cmp(&rank(right))
        }
        P42NoncarbonOxoAcidCriterion::MaximumCentralAtoms => {
            right.central_atom_count.cmp(&left.central_atom_count)
        }
        P42NoncarbonOxoAcidCriterion::HomopolyacidOrIsopolyacid => right
            .homopolyacid_or_isopolyacid
            .cmp(&left.homopolyacid_or_isopolyacid),
        P42NoncarbonOxoAcidCriterion::ContiguousCentralAtoms => right
            .maximum_contiguous_central_atoms
            .cmp(&left.maximum_contiguous_central_atoms),
        P42NoncarbonOxoAcidCriterion::MaximumAcidicHydroxyGroups => {
            right.acidic_hydroxy_groups.cmp(&left.acidic_hydroxy_groups)
        }
        P42NoncarbonOxoAcidCriterion::HighestOxidationNumber => right
            .central_atom_oxidation_number
            .cmp(&left.central_atom_oxidation_number),
    }
}

pub fn select_p42_senior_oxo_acid<'a>(
    candidates: &'a [P42OxoAcidSeniorityProfile],
) -> Result<&'a P42OxoAcidSeniorityProfile, String> {
    if candidates.is_empty() {
        return Err("P-42 oxoacid seniority selection needs candidates".into());
    }
    for candidate in candidates {
        if candidate.name.trim().is_empty() {
            return Err("P-42 oxoacid candidates require a name".into());
        }
        match candidate.class {
            P42AcidSeniorityClass::SuffixAcid7a => {
                if p42_profile_family_rank(candidate).is_none() {
                    return Err(
                        "P-42.1 suffix-acid profile requires an actual source family label".into(),
                    );
                }
            }
            P42AcidSeniorityClass::CarbonAcid7b => {
                if p42_profile_family_rank(candidate).is_none() {
                    return Err(
                        "P-42.2 carbon-acid profile requires an actual source family label".into(),
                    );
                }
            }
            P42AcidSeniorityClass::NoncarbonSubstitutableHydrogen7c
            | P42AcidSeniorityClass::NoncarbonDerivativeParent7d
            | P42AcidSeniorityClass::OtherMonobasicOxoAcid7e => {
                if candidate.family.is_some()
                    || p42_central_atom_rank(candidate.class, candidate.central_atomic_number)
                        .is_none()
                {
                    return Err(
                        "P-42.3-.5 noncarbon acids require a source-listed central atom and no family rank"
                            .into(),
                    );
                }
                if candidate.central_atom_count == 0
                    || candidate.maximum_contiguous_central_atoms == 0
                    || candidate.maximum_contiguous_central_atoms > candidate.central_atom_count
                    || candidate.acidic_hydroxy_groups == 0
                {
                    return Err(
                        "P-42.3-.5 profiles require positive, internally consistent central-atom and acidic-group counts"
                            .into(),
                    );
                }
                if candidate.class == P42AcidSeniorityClass::OtherMonobasicOxoAcid7e
                    && (candidate.central_atom_count != 1 || candidate.acidic_hydroxy_groups != 1)
                {
                    return Err("P-42.5 profiles are mononuclear monobasic oxoacids".into());
                }
            }
        }
    }
    let mut survivors = candidates.iter().collect::<Vec<_>>();
    let best_class = survivors
        .iter()
        .map(|candidate| p42_acid_class_rank(candidate.class))
        .min()
        .expect("nonempty");
    survivors.retain(|candidate| p42_acid_class_rank(candidate.class) == best_class);
    if survivors.len() == 1 {
        return Ok(survivors[0]);
    }
    let class = survivors[0].class;
    if matches!(
        class,
        P42AcidSeniorityClass::SuffixAcid7a | P42AcidSeniorityClass::CarbonAcid7b
    ) {
        let best_family = survivors
            .iter()
            .filter_map(|candidate| p42_profile_family_rank(candidate))
            .min()
            .expect("nonempty");
        survivors.retain(|candidate| p42_profile_family_rank(candidate) == Some(best_family));
        if survivors.len() == 1 {
            return Ok(survivors[0]);
        }
        return Err("P-42 family order leaves equivalent acid parents".into());
    }
    let criteria = p42_noncarbon_oxo_acid_criteria(class).ok_or_else(|| {
        "P-42 represented suffix/carbon acid needs its family suborder".to_owned()
    })?;
    for criterion in criteria {
        let best = survivors
            .iter()
            .copied()
            .min_by(|left, right| compare_p42_oxo_acid_profiles(left, right, *criterion))
            .expect("nonempty");
        survivors
            .retain(|candidate| compare_p42_oxo_acid_profiles(candidate, best, *criterion).is_eq());
        if survivors.len() == 1 {
            return Ok(survivors[0]);
        }
    }
    Err("P-42 criteria leave equivalent acid parents; a later applicable rule is required".into())
}

pub fn p42_characteristic_group_acid_class(
    group: CharacteristicGroup,
) -> Option<P42AcidSeniorityClass> {
    // P-42.1 puts carboxylic/sulfonic/sulfinic and their chalcogen analogues in 7a; P-42.3 puts
    // phosphonic/phosphinic families in 7c. Carbonic/cyanic and 7d/7e inorganic oxoacids are
    // recorded in rule atoms but are not represented by CharacteristicGroup variants yet.
    match group {
        CharacteristicGroup::CarboxylicAcid
        | CharacteristicGroup::SulfonicAcid
        | CharacteristicGroup::SulfinicAcid => Some(P42AcidSeniorityClass::SuffixAcid7a),
        CharacteristicGroup::TricarbonicAcid
        | CharacteristicGroup::DicarbonicAcid
        | CharacteristicGroup::CarbonicAcid
        | CharacteristicGroup::CyanicAcid => Some(P42AcidSeniorityClass::CarbonAcid7b),
        CharacteristicGroup::PhosphonicAcid => {
            Some(P42AcidSeniorityClass::NoncarbonSubstitutableHydrogen7c)
        }
        _ => None,
    }
}

pub fn compare_characteristic_groups_by_p41_seniority(
    left: CharacteristicGroup,
    right: CharacteristicGroup,
) -> Ordering {
    // P-41/P-43.0: represented characteristic groups compare by the source seniority stack,
    // including modified suffix families where this kernel has explicit group variants.
    p41_characteristic_group_seniority_key(left).cmp(&p41_characteristic_group_seniority_key(right))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P43FunctionalReplacementTokenKind {
    Peroxy,
    Thioperoxy,
    Dithioperoxy,
    Thio,
    Seleno,
    Telluro,
    Imido,
    Hydrazono,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P43FunctionalReplacementToken {
    pub rank: u8,
    pub kind: P43FunctionalReplacementTokenKind,
    pub prefix_form: &'static str,
    pub infix_form: &'static str,
    pub replacement_meaning: &'static str,
}

pub const P43_1_FUNCTIONAL_REPLACEMENT_TOKENS: &[P43FunctionalReplacementToken] = &[
    // P-43.1 Table 4.2: replacement tokens are ordered by decreasing seniority.
    P43FunctionalReplacementToken {
        rank: 1,
        kind: P43FunctionalReplacementTokenKind::Peroxy,
        prefix_form: "peroxy",
        infix_form: "peroxo",
        replacement_meaning: "O replaced by OO",
    },
    P43FunctionalReplacementToken {
        rank: 2,
        kind: P43FunctionalReplacementTokenKind::Thioperoxy,
        prefix_form: "thioperoxy",
        infix_form: "thioperoxo",
        replacement_meaning: "O replaced by OS or SO",
    },
    P43FunctionalReplacementToken {
        rank: 3,
        kind: P43FunctionalReplacementTokenKind::Dithioperoxy,
        prefix_form: "dithioperoxy",
        infix_form: "dithioperoxo",
        replacement_meaning: "O replaced by SS",
    },
    P43FunctionalReplacementToken {
        rank: 4,
        kind: P43FunctionalReplacementTokenKind::Thio,
        prefix_form: "thio",
        infix_form: "thio",
        replacement_meaning: "O or =O replaced by S or =S",
    },
    P43FunctionalReplacementToken {
        rank: 5,
        kind: P43FunctionalReplacementTokenKind::Seleno,
        prefix_form: "seleno",
        infix_form: "seleno",
        replacement_meaning: "O or =O replaced by Se or =Se",
    },
    P43FunctionalReplacementToken {
        rank: 6,
        kind: P43FunctionalReplacementTokenKind::Telluro,
        prefix_form: "telluro",
        infix_form: "telluro",
        replacement_meaning: "O or =O replaced by Te or =Te",
    },
    P43FunctionalReplacementToken {
        rank: 7,
        kind: P43FunctionalReplacementTokenKind::Imido,
        prefix_form: "imido",
        infix_form: "imido",
        replacement_meaning: "=O replaced by =NH",
    },
    P43FunctionalReplacementToken {
        rank: 8,
        kind: P43FunctionalReplacementTokenKind::Hydrazono,
        prefix_form: "hydrazono",
        infix_form: "hydrazono",
        replacement_meaning: "=O replaced by =NNH2",
    },
];

pub fn p43_1_functional_replacement_token(
    kind: P43FunctionalReplacementTokenKind,
) -> &'static P43FunctionalReplacementToken {
    // P-43.1: suffix constructors use the source-ranked token instead of ad hoc spelling.
    P43_1_FUNCTIONAL_REPLACEMENT_TOKENS
        .iter()
        .find(|token| token.kind == kind)
        .expect("closed P-43.1 functional replacement token table")
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P43ReplaceableOxygenCriterion {
    MaximumOxygenThenSulfurSeleniumTelluriumImidoHydrazono,
    MaximumAtomsInPeroxyOrChalcogenPeroxyGroups,
    OxygenBeforeChalcogenInAcidicHydroxySites,
}

pub const P43_1_REPLACEABLE_OXYGEN_CRITERIA: &[P43ReplaceableOxygenCriterion] = &[
    // P-43.1: when several oxygen atoms can be replaced, choose by the source-listed priority.
    P43ReplaceableOxygenCriterion::MaximumOxygenThenSulfurSeleniumTelluriumImidoHydrazono,
    P43ReplaceableOxygenCriterion::MaximumAtomsInPeroxyOrChalcogenPeroxyGroups,
    P43ReplaceableOxygenCriterion::OxygenBeforeChalcogenInAcidicHydroxySites,
];

pub fn p43_1_replaceable_oxygen_criteria() -> &'static [P43ReplaceableOxygenCriterion] {
    P43_1_REPLACEABLE_OXYGEN_CRITERIA
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P43ReplacementSeniorityProfile {
    pub name: String,
    /// Actual P-43 Table 4.4 family name. Its rank is derived from the
    /// source table instead of accepted as a caller-assigned integer.
    pub suffix_family: String,
    /// Actual Table 4.3 suffix name for a listed acid replacement analogue.
    pub acid_replacement_analogue: Option<String>,
    /// Counts in the P-43.1 comparison sequence O, S, Se, Te, =NH,
    /// =NNH2.  These are atoms/groups remaining in the resulting suffix
    /// environment, not counts of spelling tokens.
    pub oxygen: usize,
    pub sulfur: usize,
    pub selenium: usize,
    pub tellurium: usize,
    pub imido: usize,
    pub hydrazono: usize,
    /// P-43.1(b): counts of O, S, Se, and Te atoms in -OO- and
    /// chalcogen-peroxy groups, in precisely that seniority order.  A scalar
    /// total is insufficient because an oxygen occurrence must be compared
    /// before any number of sulfur occurrences.
    pub peroxy_group_atoms_by_element: [usize; 4],
    /// Atomic numbers at acidic hydroxy/chalcogenol sites.
    pub acidic_hydroxy_site_atoms: Vec<u8>,
}

fn p43_replacement_count_vector(profile: &P43ReplacementSeniorityProfile) -> [usize; 6] {
    [
        profile.oxygen,
        profile.sulfur,
        profile.selenium,
        profile.tellurium,
        profile.imido,
        profile.hydrazono,
    ]
}

fn p43_acidic_site_count_vector(profile: &P43ReplacementSeniorityProfile) -> [usize; 4] {
    [8_u8, 16, 34, 52].map(|atomic_number| {
        profile
            .acidic_hydroxy_site_atoms
            .iter()
            .filter(|candidate| **candidate == atomic_number)
            .count()
    })
}

pub fn compare_p43_replacement_profiles(
    left: &P43ReplacementSeniorityProfile,
    right: &P43ReplacementSeniorityProfile,
    criterion: P43ReplaceableOxygenCriterion,
) -> Ordering {
    match criterion {
        P43ReplaceableOxygenCriterion::MaximumOxygenThenSulfurSeleniumTelluriumImidoHydrazono => {
            p43_replacement_count_vector(right).cmp(&p43_replacement_count_vector(left))
        }
        P43ReplaceableOxygenCriterion::MaximumAtomsInPeroxyOrChalcogenPeroxyGroups => right
            .peroxy_group_atoms_by_element
            .cmp(&left.peroxy_group_atoms_by_element),
        P43ReplaceableOxygenCriterion::OxygenBeforeChalcogenInAcidicHydroxySites => {
            p43_acidic_site_count_vector(right).cmp(&p43_acidic_site_count_vector(left))
        }
    }
}

fn validate_p43_replacement_profile(
    candidate: &P43ReplacementSeniorityProfile,
) -> Result<(), String> {
    let family_rank = p43_suffix_family_rank(&candidate.suffix_family)
        .ok_or("P-43 profile requires an actual Table 4.4 suffix-family name")?;
    if let Some(analogue_name) = &candidate.acid_replacement_analogue {
        let analogue = P43_1_TABLE_4_3_ACID_REPLACEMENT_ANALOGUES
            .iter()
            .find(|entry| entry.suffix_name.eq_ignore_ascii_case(analogue_name))
            .ok_or("P-43 profile requires an actual Table 4.3 analogue suffix name")?;
        let family = p43_suffix_family_by_rank(family_rank).expect("rank came from table");
        if family.family.trim_end_matches('s') != analogue.acid_family
            || !candidate.name.eq_ignore_ascii_case(analogue.suffix_name)
        {
            return Err(
                "P-43 Table 4.3 analogue must match both the candidate suffix and its Table 4.4 family"
                    .into(),
            );
        }
    }
    if candidate.name.trim().is_empty()
        || candidate
            .acidic_hydroxy_site_atoms
            .iter()
            .any(|atom| ![8, 16, 34, 52].contains(atom))
    {
        return Err("P-43 replacement profiles require a name and O/S/Se/Te acidic sites".into());
    }
    Ok(())
}

pub fn compare_complete_p43_replacement_profiles(
    left: &P43ReplacementSeniorityProfile,
    right: &P43ReplacementSeniorityProfile,
) -> Result<Ordering, String> {
    validate_p43_replacement_profile(left)?;
    validate_p43_replacement_profile(right)?;
    let family = p43_suffix_family_rank(&left.suffix_family)
        .cmp(&p43_suffix_family_rank(&right.suffix_family));
    if !family.is_eq() {
        return Ok(family);
    }
    match (
        left.acid_replacement_analogue.as_deref(),
        right.acid_replacement_analogue.as_deref(),
    ) {
        (Some(left), Some(right)) => {
            let analogue = p43_table_4_3_acid_replacement_analogue_rank(left)
                .cmp(&p43_table_4_3_acid_replacement_analogue_rank(right));
            if !analogue.is_eq() {
                return Ok(analogue);
            }
        }
        (None, None) => {}
        _ => {
            return Err(
                "P-43 cannot compare a listed acid analogue with an unranked analogue".into(),
            );
        }
    }
    for criterion in P43_1_REPLACEABLE_OXYGEN_CRITERIA {
        let ordering = compare_p43_replacement_profiles(left, right, *criterion);
        if !ordering.is_eq() {
            return Ok(ordering);
        }
    }
    Ok(Ordering::Equal)
}

pub fn select_p43_senior_replacement<'a>(
    candidates: &'a [P43ReplacementSeniorityProfile],
) -> Result<&'a P43ReplacementSeniorityProfile, String> {
    if candidates.is_empty() {
        return Err("P-43 replacement seniority selection needs candidates".into());
    }
    let mut survivors = candidates.iter().collect::<Vec<_>>();
    for candidate in &survivors {
        validate_p43_replacement_profile(candidate)?;
    }
    let best_family = survivors
        .iter()
        .map(|candidate| {
            p43_suffix_family_rank(&candidate.suffix_family)
                .expect("validated Table 4.4 suffix family")
        })
        .min()
        .expect("nonempty");
    survivors
        .retain(|candidate| p43_suffix_family_rank(&candidate.suffix_family) == Some(best_family));
    if survivors.len() == 1 {
        return Ok(survivors[0]);
    }
    let analogue_count = survivors
        .iter()
        .filter(|candidate| candidate.acid_replacement_analogue.is_some())
        .count();
    if analogue_count != 0 && analogue_count != survivors.len() {
        return Err("P-43 cannot compare a listed acid analogue with an unranked analogue".into());
    }
    if analogue_count == survivors.len() {
        let best_analogue = survivors
            .iter()
            .filter_map(|candidate| {
                candidate
                    .acid_replacement_analogue
                    .as_deref()
                    .and_then(p43_table_4_3_acid_replacement_analogue_rank)
            })
            .min()
            .expect("all survivors carry an acid-analogue rank");
        survivors.retain(|candidate| {
            candidate
                .acid_replacement_analogue
                .as_deref()
                .and_then(p43_table_4_3_acid_replacement_analogue_rank)
                == Some(best_analogue)
        });
        if survivors.len() == 1 {
            return Ok(survivors[0]);
        }
    }
    for criterion in P43_1_REPLACEABLE_OXYGEN_CRITERIA {
        let best = survivors
            .iter()
            .copied()
            .min_by(|left, right| compare_p43_replacement_profiles(left, right, *criterion))
            .expect("nonempty");
        survivors.retain(|candidate| {
            compare_p43_replacement_profiles(candidate, best, *criterion).is_eq()
        });
        if survivors.len() == 1 {
            return Ok(survivors[0]);
        }
    }
    Err(
        "P-43 replacement criteria leave equivalent suffix environments; a later applicable rule is required"
            .into(),
    )
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P43SuffixFamily {
    pub rank: u8,
    pub family: &'static str,
    pub p41_class_rank: u8,
}

macro_rules! p43_family {
    ($rank:expr, $family:expr, $p41:expr) => {
        P43SuffixFamily {
            rank: $rank,
            family: $family,
            p41_class_rank: $p41,
        }
    };
}

pub const P43_SUFFIX_FAMILY_ORDER: &[P43SuffixFamily] = &[
    // P-43.1 Table 4.4: modified suffix families are seniority-ranked before less senior P-41
    // characteristic-group classes are considered.
    p43_family!(1, "carboxylic acids", 7),
    p43_family!(2, "carboximidic acids", 7),
    p43_family!(3, "carbohydrazonic acids", 7),
    p43_family!(4, "sulfonic acids", 7),
    p43_family!(5, "sulfonimidic acids", 7),
    p43_family!(6, "sulfonodiimidic acids", 7),
    p43_family!(7, "sulfonohydrazonic acids", 7),
    p43_family!(8, "sulfonodihydrazonic acids", 7),
    p43_family!(9, "sulfinic acids", 7),
    p43_family!(10, "sulfinimidic acids", 7),
    p43_family!(11, "sulfinohydrazonic acids", 7),
    p43_family!(12, "selenonic acids", 7),
    p43_family!(13, "seleninic acids", 7),
    p43_family!(14, "telluronic acids", 7),
    p43_family!(15, "tellurinic acids", 7),
    p43_family!(16, "carboxamides", 11),
    p43_family!(17, "carboximidamides", 11),
    p43_family!(18, "carbohydrazonamides", 11),
    p43_family!(19, "sulfonamides", 11),
    p43_family!(20, "sulfonimidamides", 11),
    p43_family!(21, "sulfonodiimidamides", 11),
    p43_family!(22, "sulfonohydrazonamides", 11),
    p43_family!(23, "sulfonodihydrazonamides", 11),
    p43_family!(24, "sulfinamides", 11),
    p43_family!(25, "sulfinimidamides", 11),
    p43_family!(26, "sulfinohydrazonamides", 11),
    p43_family!(27, "selenonamides", 11),
    p43_family!(28, "seleninamides", 11),
    p43_family!(29, "telluronamides", 11),
    p43_family!(30, "tellurinamides", 11),
    p43_family!(31, "carbohydrazides", 12),
    p43_family!(32, "carboximidohydrazides", 12),
    p43_family!(33, "carbohydrazonohydrazides", 12),
    p43_family!(34, "sulfonohydrazides", 12),
    p43_family!(35, "sulfonimidohydrazides", 12),
    p43_family!(36, "sulfonodiimidohydrazides", 12),
    p43_family!(37, "sulfonohydrazonohydrazides", 12),
    p43_family!(38, "sulfonodihydrazonohydrazides", 12),
    p43_family!(39, "sulfinohydrazides", 12),
    p43_family!(40, "sulfinimidohydrazides", 12),
    p43_family!(41, "sulfinohydrazonohydrazides", 12),
    p43_family!(42, "selenonohydrazides", 12),
    p43_family!(43, "seleninohydrazides", 12),
    p43_family!(44, "telluronohydrazides", 12),
    p43_family!(45, "tellurinohydrazides", 12),
    p43_family!(46, "nitriles", 14),
    p43_family!(47, "aldehydes", 15),
    p43_family!(48, "ketones, pseudoketones, and heterones", 16),
    p43_family!(49, "hydroxy compounds", 17),
    p43_family!(50, "hydroperoxides", 18),
    p43_family!(51, "amines", 19),
    p43_family!(52, "imines", 20),
];

pub fn p43_suffix_family_by_rank(rank: u8) -> Option<&'static P43SuffixFamily> {
    // P-43.0/P-43.1: modified suffix selection can resolve to this source table by rank.
    P43_SUFFIX_FAMILY_ORDER
        .iter()
        .find(|family| family.rank == rank)
}

pub fn p43_suffix_family_rank(family: &str) -> Option<u8> {
    let needle = family.trim().to_ascii_lowercase();
    P43_SUFFIX_FAMILY_ORDER
        .iter()
        .find(|entry| entry.family == needle)
        .map(|entry| entry.rank)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P43AcidReplacementAnalogue {
    pub rank: u8,
    pub acid_family: &'static str,
    pub suffix_name: &'static str,
    pub replacement_signature: &'static str,
}

macro_rules! p43_acid_analogue {
    ($rank:expr, $family:expr, $name:expr, $signature:expr) => {
        P43AcidReplacementAnalogue {
            rank: $rank,
            acid_family: $family,
            suffix_name: $name,
            replacement_signature: $signature,
        }
    };
}

pub const P43_1_TABLE_4_3_ACID_REPLACEMENT_ANALOGUES: &[P43AcidReplacementAnalogue] = &[
    // P-43.1 Table 4.3: carboxylic and sulfonic acid suffix analogues are source-ranked by the
    // kind/count of replacement atoms. This table is a code-facing ledger for suffix constructors;
    // graph pattern generation remains separate from the source seniority order.
    p43_acid_analogue!(1, "carboxylic acid", "carboxylic acid", "COOH"),
    p43_acid_analogue!(2, "carboxylic acid", "carboperoxoic acid", "3O"),
    p43_acid_analogue!(
        3,
        "carboxylic acid",
        "carboperoxothioic OO-acid",
        "2O,1S;OO"
    ),
    p43_acid_analogue!(
        4,
        "carboxylic acid",
        "carboperoxoselenoic acid",
        "2O,1Se;OO"
    ),
    p43_acid_analogue!(
        5,
        "carboxylic acid",
        "carbo(thioperoxoic) SO-acid",
        "2O,1S;OS;OH"
    ),
    p43_acid_analogue!(
        6,
        "carboxylic acid",
        "carbo(thioperoxoic) OS-acid",
        "2O,1S;OS;SH"
    ),
    p43_acid_analogue!(
        7,
        "carboxylic acid",
        "carbo(selenoperoxoic) SeO-acid",
        "2O,1Se;OSe;OH"
    ),
    p43_acid_analogue!(
        8,
        "carboxylic acid",
        "carbo(selenoperoxoic) OSe-acid",
        "2O,1Se;OSe;SeH"
    ),
    p43_acid_analogue!(
        9,
        "carboxylic acid",
        "carbothio(thioperoxoic) SO-acid",
        "1O,2S;OS;OH"
    ),
    p43_acid_analogue!(
        10,
        "carboxylic acid",
        "carbothio(thioperoxoic) OS-acid",
        "1O,2S;OS;SH"
    ),
    p43_acid_analogue!(
        11,
        "carboxylic acid",
        "carboseleno(thioperoxoic) OS-acid",
        "1O,1S,1Se;OS;SH"
    ),
    p43_acid_analogue!(
        12,
        "carboxylic acid",
        "carbo(selenoperoxo)thioic SeO-acid",
        "1O,1S,1Se;OSe;OH"
    ),
    p43_acid_analogue!(
        13,
        "carboxylic acid",
        "carbo(selenoperoxo)thioic OSe-acid",
        "1O,1S,1Se;OSe;SeH"
    ),
    p43_acid_analogue!(
        14,
        "carboxylic acid",
        "carbo(dithioperoxo)thioic acid",
        "3S"
    ),
    p43_acid_analogue!(
        15,
        "carboxylic acid",
        "carbo(diselenoperoxo)selenoic acid",
        "3Se"
    ),
    p43_acid_analogue!(
        16,
        "carboxylic acid",
        "carbo(ditelluroperoxo)telluroic acid",
        "3Te"
    ),
    p43_acid_analogue!(17, "carboxylic acid", "carbothioic O-acid", "1O,1S;OH"),
    p43_acid_analogue!(18, "carboxylic acid", "carbothioic S-acid", "1O,1S;SH"),
    p43_acid_analogue!(19, "carboxylic acid", "carbodithioic acid", "2S"),
    p43_acid_analogue!(
        20,
        "carboxylic acid",
        "carboselenothioic S-acid",
        "1S,1Se;SH"
    ),
    p43_acid_analogue!(
        21,
        "carboxylic acid",
        "carboselenothioic Se-acid",
        "1S,1Se;SeH"
    ),
    p43_acid_analogue!(22, "carboxylic acid", "carbodiselenoic acid", "2Se"),
    p43_acid_analogue!(
        23,
        "carboxylic acid",
        "carboselenotelluroic Se-acid",
        "1Se,1Te;SeH"
    ),
    p43_acid_analogue!(24, "carboxylic acid", "carboditelluroic acid", "2Te"),
    p43_acid_analogue!(25, "carboximidic acid", "carboximidic acid", "O,1N"),
    p43_acid_analogue!(
        26,
        "carboximidic acid",
        "carboximidoperoxoic acid",
        "2O,1N;OO"
    ),
    p43_acid_analogue!(
        27,
        "carboximidic acid",
        "carboximido(thioperoxoic) SO-acid",
        "1O,1S,1N;OS;OH"
    ),
    p43_acid_analogue!(
        28,
        "carboximidic acid",
        "carboximido(thioperoxoic) OS-acid",
        "1O,1S,1N;OS;SH"
    ),
    p43_acid_analogue!(
        29,
        "carboximidic acid",
        "carbo(dithioperoxo)imidic acid",
        "2S,1N;SS"
    ),
    p43_acid_analogue!(
        30,
        "carboximidic acid",
        "carboximido(selenothioperoxoic) SeS-acid",
        "1S,1Se,1N;SSe;SH"
    ),
    p43_acid_analogue!(31, "carboximidic acid", "carboximidothioic acid", "1S,1N"),
    p43_acid_analogue!(
        32,
        "carboximidic acid",
        "carboximidoselenoic acid",
        "1Se,1N"
    ),
    p43_acid_analogue!(
        33,
        "carboximidic acid",
        "carboximidotelluroic acid",
        "1Te,1N"
    ),
    p43_acid_analogue!(34, "carbohydrazonic acid", "carbohydrazonic acid", "O,1NN"),
    p43_acid_analogue!(
        35,
        "carbohydrazonic acid",
        "carbohydrazonoperoxoic acid",
        "2O,1NN;OO"
    ),
    p43_acid_analogue!(
        36,
        "carbohydrazonic acid",
        "carbohydrazono(thioperoxoic) SO-acid",
        "1O,1S,1NN;OS;OH"
    ),
    p43_acid_analogue!(
        37,
        "carbohydrazonic acid",
        "carbohydrazono(thioperoxoic) OS-acid",
        "1O,1S,1NN;OS;SH"
    ),
    p43_acid_analogue!(
        38,
        "carbohydrazonic acid",
        "carbo(ditelluroperoxo)hydrazonic acid",
        "2Te,1NN;TeTe"
    ),
    p43_acid_analogue!(39, "sulfonic acid", "sulfonic acid", "SO2OH"),
    p43_acid_analogue!(40, "sulfonic acid", "sulfonoperoxoic acid", "4O"),
    p43_acid_analogue!(
        41,
        "sulfonic acid",
        "sulfonoperoxothioic OO-acid",
        "3O,1S;OO"
    ),
    p43_acid_analogue!(
        42,
        "sulfonic acid",
        "sulfonoperoxoselenoic OO-acid",
        "3O,1Se;OO"
    ),
    p43_acid_analogue!(
        43,
        "sulfonic acid",
        "sulfono(thioperoxoic) SO-acid",
        "3O,1S;OS;OH"
    ),
    p43_acid_analogue!(
        44,
        "sulfonic acid",
        "sulfono(thioperoxoic) OS-acid",
        "3O,1S;OS;SH"
    ),
    p43_acid_analogue!(
        45,
        "sulfonic acid",
        "sulfonoperoxodithioic OO-acid",
        "2O,2S;OO"
    ),
    p43_acid_analogue!(
        46,
        "sulfonic acid",
        "sulfonothio(thioperoxoic) SO-acid",
        "2O,2S;OS;OH"
    ),
    p43_acid_analogue!(
        47,
        "sulfonic acid",
        "sulfonoperoxoselenothioic OO-acid",
        "2O,1S,1Se;OO"
    ),
    p43_acid_analogue!(
        48,
        "sulfonic acid",
        "sulfono(dithioperoxo)diselenoic acid",
        "2S,2Se;SS"
    ),
    p43_acid_analogue!(
        49,
        "sulfonic acid",
        "sulfono(diselenoperoxo)dithioic acid",
        "2S,2Se;SeSe"
    ),
    p43_acid_analogue!(
        50,
        "sulfonic acid",
        "sulfono(ditelluroperoxo)ditelluroic acid",
        "4Te"
    ),
    p43_acid_analogue!(51, "sulfonic acid", "sulfonothioic O-acid", "2O,1S;OH"),
    p43_acid_analogue!(52, "sulfonic acid", "sulfonothioic S-acid", "2O,1S;SH"),
    p43_acid_analogue!(53, "sulfonic acid", "sulfonoselenoic Se-acid", "2O,1Se;SeH"),
    p43_acid_analogue!(54, "sulfonic acid", "sulfonodithioic O-acid", "1O,2S;OH"),
    p43_acid_analogue!(55, "sulfonic acid", "sulfonodithioic S-acid", "1O,2S;SH"),
    p43_acid_analogue!(
        56,
        "sulfonic acid",
        "sulfonoselenotelluroic O-acid",
        "1O,1Se,1Te;OH"
    ),
    p43_acid_analogue!(
        57,
        "sulfonic acid",
        "sulfonoselenotelluroic Se-acid",
        "1O,1Se,1Te;SeH"
    ),
    p43_acid_analogue!(
        58,
        "sulfonic acid",
        "sulfonoselenotelluroic Te-acid",
        "1O,1Se,1Te;TeH"
    ),
    p43_acid_analogue!(59, "sulfonic acid", "sulfonotrithioic acid", "3S"),
    p43_acid_analogue!(60, "sulfonimidic acid", "sulfonimidic acid", "O,1N"),
    p43_acid_analogue!(
        61,
        "sulfonimidic acid",
        "sulfonimidoperoxoic acid",
        "3O,1N;OO"
    ),
    p43_acid_analogue!(
        62,
        "sulfonimidic acid",
        "sulfonimidoperoxothioic OO-acid",
        "2O,1S,1N;OO"
    ),
    p43_acid_analogue!(
        63,
        "sulfonimidic acid",
        "sulfonimido(thioperoxoic) SO-acid",
        "2O,1S,1N;OS;OH"
    ),
    p43_acid_analogue!(
        64,
        "sulfonimidic acid",
        "sulfonimido(thioperoxoic) OS-acid",
        "2O,1S,1N;OS;SH"
    ),
    p43_acid_analogue!(
        65,
        "sulfonimidic acid",
        "sulfonimidothioic O-acid",
        "1O,1S,1N;OH"
    ),
    p43_acid_analogue!(
        66,
        "sulfonimidic acid",
        "sulfonimidothioic S-acid",
        "1O,1S,1N;SH"
    ),
    p43_acid_analogue!(67, "sulfonimidic acid", "sulfonimidodithioic acid", "2S,1N"),
    p43_acid_analogue!(
        68,
        "sulfonimidic acid",
        "sulfonimidoselenothioic S-acid",
        "1S,1Se,1N;SH"
    ),
    p43_acid_analogue!(
        69,
        "sulfonimidic acid",
        "sulfonimidoselenothioic Se-acid",
        "1S,1Se,1N;SeH"
    ),
    p43_acid_analogue!(
        70,
        "sulfonimidic acid",
        "sulfonimidoditelluroic acid",
        "2Te,1N"
    ),
    p43_acid_analogue!(71, "sulfonodiimidic acid", "sulfonodiimidic acid", "O,2N"),
    p43_acid_analogue!(
        72,
        "sulfonodiimidic acid",
        "sulfonodiimidoperoxoic acid",
        "2O,2N;OO"
    ),
    p43_acid_analogue!(
        73,
        "sulfonodiimidic acid",
        "sulfonodiimido(thioperoxoic) SO-acid",
        "1O,1S,2N;OS;OH"
    ),
    p43_acid_analogue!(
        74,
        "sulfonodiimidic acid",
        "sulfonodiimido(thioperoxoic) OS-acid",
        "1O,1S,2N;OS;SH"
    ),
    p43_acid_analogue!(
        75,
        "sulfonodiimidic acid",
        "sulfonodiimidoselenoic acid",
        "1Se,2N"
    ),
    p43_acid_analogue!(
        76,
        "sulfonodiimidic acid",
        "sulfonodiimidotelluroic acid",
        "1Te,2N"
    ),
    p43_acid_analogue!(
        77,
        "sulfonohydrazonic acid",
        "sulfonohydrazonic acid",
        "O,1NN"
    ),
    p43_acid_analogue!(
        78,
        "sulfonohydrazonic acid",
        "sulfonohydrazonoperoxoic acid",
        "3O,1NN;OO"
    ),
    p43_acid_analogue!(
        79,
        "sulfonohydrazonic acid",
        "sulfonohydrazonoperoxothioic acid",
        "2O,1S,1NN;OO"
    ),
    p43_acid_analogue!(
        80,
        "sulfonohydrazonic acid",
        "sulfonohydrazonothioic O-acid",
        "1O,1S,1NN;OH"
    ),
    p43_acid_analogue!(
        81,
        "sulfonohydrazonic acid",
        "sulfonohydrazonothioic S-acid",
        "1O,1S,1NN;SH"
    ),
    p43_acid_analogue!(
        82,
        "sulfonodihydrazonic acid",
        "sulfonodihydrazonic acid",
        "O,2NN"
    ),
    p43_acid_analogue!(
        83,
        "sulfonodihydrazonic acid",
        "sulfonodihydrazonoperoxoic acid",
        "2O,2NN;OO"
    ),
    p43_acid_analogue!(
        84,
        "sulfonodihydrazonic acid",
        "sulfonodihydrazono(thioperoxoic) SO-acid",
        "1O,1S,2NN;SO;OH"
    ),
    p43_acid_analogue!(
        85,
        "sulfonodihydrazonic acid",
        "sulfonodihydrazonothioic acid",
        "1S,2NN"
    ),
];

pub fn p43_table_4_3_acid_replacement_analogue_by_rank(
    rank: u8,
) -> Option<&'static P43AcidReplacementAnalogue> {
    // P-43.1 Table 4.3: expose the source order directly so suffix-family code does not infer
    // seniority from spelling or element order.
    P43_1_TABLE_4_3_ACID_REPLACEMENT_ANALOGUES
        .iter()
        .find(|analogue| analogue.rank == rank)
}

pub fn p43_table_4_3_acid_replacement_analogue_rank(suffix_name: &str) -> Option<u8> {
    let needle = suffix_name.trim().to_ascii_lowercase();
    P43_1_TABLE_4_3_ACID_REPLACEMENT_ANALOGUES
        .iter()
        .find(|entry| entry.suffix_name.eq_ignore_ascii_case(&needle))
        .map(|entry| entry.rank)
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

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum MultiplicativeNameUse {
    Multiplicative,
    Substitutive,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P451MultiplicativeCandidate {
    pub name: String,
    pub name_use: MultiplicativeNameUse,
    /// P-45.1.1 explicitly excludes alkanes from this multiplicative
    /// preference; their repeated-parent names remain substitutive.
    pub parent_is_alkane: bool,
    pub identical_parent_count: usize,
    pub identical_linking_bonds: bool,
    pub symmetrically_substituted_units: bool,
    pub identical_substituent_locants: bool,
    pub identical_configurations: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P451EligibilityProfile {
    pub identical_parent_structures: usize,
    pub parent_structures_are_alkanes: bool,
    pub identical_linking_bonds: bool,
    pub symmetrically_substituted_units: bool,
    pub identical_substituent_locants: bool,
    pub identical_configurations: bool,
}

impl From<P451EligibilityProfile> for P513MultiplicativeUseProfile {
    fn from(value: P451EligibilityProfile) -> Self {
        Self {
            identical_parent_structures: value.identical_parent_structures,
            parent_structures_are_alkanes: value.parent_structures_are_alkanes,
            identical_linking_bonds: value.identical_linking_bonds,
            symmetrically_substituted_units: value.symmetrically_substituted_units,
            identical_substituent_locants: value.identical_substituent_locants,
            identical_configurations: value.identical_configurations,
        }
    }
}

pub fn p45_1_single_center_eligibility(
    graph: &ChemicalGraphV1,
    center_atom_id: &str,
    attachment_locants: &[&str],
) -> Result<P451EligibilityProfile, String> {
    p45_1_center_subgraph_eligibility(graph, &[center_atom_id], attachment_locants)
}

pub fn p45_1_center_subgraph_eligibility(
    graph: &ChemicalGraphV1,
    center_atom_ids: &[&str],
    attachment_locants: &[&str],
) -> Result<P451EligibilityProfile, String> {
    // P-45.1.1: derive the eligibility predicates from the molecular graph,
    // rather than accepting caller assertions. The central multiplicative
    // group may contain one or more atoms; every boundary link must lead to a
    // distinct rooted occurrence of the multiplied parent.
    graph.validate()?;
    if center_atom_ids.is_empty() {
        return Err("P-45.1 central multiplicative subgraph cannot be empty".into());
    }
    let atom_index = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let center = center_atom_ids
        .iter()
        .map(|id| {
            atom_index
                .get(*id)
                .copied()
                .ok_or("P-45.1 central multiplicative atom is absent")
        })
        .collect::<Result<HashSet<_>, _>>()?;
    let center_bonds = graph
        .bonds
        .iter()
        .filter(|bond| {
            let left = center.contains(&atom_index[bond.atoms[0].as_str()]);
            let right = center.contains(&atom_index[bond.atoms[1].as_str()]);
            left ^ right
        })
        .collect::<Vec<_>>();
    if center_bonds.len() < 2 || center_bonds.len() != attachment_locants.len() {
        return Err(
            "P-45.1 central-subgraph analysis requires one locant for each of at least two links"
                .into(),
        );
    }
    let identical_linking_bonds = center_bonds.iter().all(|bond| {
        bond.kind == center_bonds[0].kind
            && bond.dative_direction == center_bonds[0].dative_direction
    });

    let mut adjacency = vec![Vec::new(); graph.atoms.len()];
    for bond in &graph.bonds {
        let left = atom_index[bond.atoms[0].as_str()];
        let right = atom_index[bond.atoms[1].as_str()];
        if !center.contains(&left) && !center.contains(&right) {
            adjacency[left].push(right);
            adjacency[right].push(left);
        }
    }
    let mut seen = center.clone();
    let mut branches = Vec::new();
    let mut stereo_branches = Vec::new();
    let mut branch_nodes = Vec::new();
    for bond in &center_bonds {
        let root_id = bond
            .atoms
            .iter()
            .find(|atom| !center.contains(&atom_index[atom.as_str()]))
            .expect("a bond has two distinct endpoints");
        let root = atom_index[root_id.as_str()];
        if seen.contains(&root) {
            return Err("P-45.1 central links must lead to distinct parent occurrences".into());
        }
        let mut queue = VecDeque::from([root]);
        let mut nodes = HashSet::new();
        seen.insert(root);
        while let Some(node) = queue.pop_front() {
            nodes.insert(node);
            for neighbor in &adjacency[node] {
                if seen.insert(*neighbor) {
                    queue.push_back(*neighbor);
                }
            }
        }
        let mut atoms = nodes
            .iter()
            .map(|node| graph.atoms[*node].clone())
            .collect::<Vec<_>>();
        // Root marking makes the isomorphism attachment-aware. Mass 65535 is
        // an internal comparison marker and never leaves this temporary graph.
        atoms
            .iter_mut()
            .find(|atom| atom.id == *root_id)
            .expect("branch root is retained")
            .isotope = Some(u16::MAX);
        let bonds = graph
            .bonds
            .iter()
            .filter(|candidate| {
                candidate
                    .atoms
                    .iter()
                    .all(|id| nodes.contains(&atom_index[id.as_str()]))
            })
            .cloned()
            .collect::<Vec<_>>();
        let component_atoms = atoms.iter().map(|atom| atom.id.clone()).collect();
        let branch = ChemicalGraphV1 {
            schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
            atoms,
            bonds,
            stereo: Vec::new(),
            components: vec![ComponentV1 {
                id: "p45-branch".into(),
                atoms: component_atoms,
                count: 1,
            }],
            assumptions: Vec::new(),
        };
        let node_ids = nodes
            .iter()
            .map(|node| graph.atoms[*node].id.as_str())
            .collect::<HashSet<_>>();
        let branch_bond_ids = branch
            .bonds
            .iter()
            .map(|bond| bond.id.as_str())
            .collect::<HashSet<_>>();
        let branch_stereo = graph
            .stereo
            .iter()
            .filter(|stereo| match stereo {
                StereoElementV1::Tetrahedral {
                    center, references, ..
                } => {
                    node_ids.contains(center.as_str())
                        && references.iter().all(|reference| match reference {
                            StereoReferenceV1::Atom(atom) => node_ids.contains(atom.as_str()),
                            StereoReferenceV1::ImplicitHydrogen => true,
                        })
                }
                StereoElementV1::DoubleBond {
                    bond,
                    left_reference,
                    right_reference,
                    ..
                } => {
                    branch_bond_ids.contains(bond.as_str())
                        && node_ids.contains(left_reference.as_str())
                        && node_ids.contains(right_reference.as_str())
                }
                _ => false,
            })
            .cloned()
            .collect::<Vec<_>>();
        let mut stereo_branch = branch.clone();
        stereo_branch.stereo = branch_stereo;
        stereo_branches.push(stereo_branch);
        branches.push(branch);
        branch_nodes.push(nodes);
    }
    if seen.len() != graph.atoms.len() {
        return Err(
            "P-45.1 central-subgraph analysis found atoms outside the multiplied branches".into(),
        );
    }
    let symmetrically_substituted_units = branches[1..]
        .iter()
        .map(|branch| branches[0].is_isomorphic_to(branch))
        .collect::<Result<Vec<_>, _>>()?
        .into_iter()
        .all(|same| same);
    let normalized_locant = |locant: &&str| {
        locant
            .chars()
            .filter(|character| !matches!(character, '\'' | '′' | '″'))
            .collect::<String>()
    };
    let locants = attachment_locants
        .iter()
        .map(normalized_locant)
        .collect::<Vec<_>>();
    let identical_substituent_locants = locants[1..].iter().all(|locant| locant == &locants[0]);
    let parent_structures_are_alkanes = branches.iter().all(|branch| {
        branch.atoms.iter().all(|atom| {
            atom.atomic_number == 6 && atom.formal_charge == 0 && atom.radical == RadicalState::None
        }) && branch
            .bonds
            .iter()
            .all(|bond| bond.kind == BondKind::Single)
            && branch.bonds.len() + 1 == branch.atoms.len()
    });
    let configuration_sequences = branch_nodes
        .iter()
        .map(|nodes| {
            let atom_ids = nodes
                .iter()
                .map(|node| graph.atoms[*node].id.as_str())
                .collect::<HashSet<_>>();
            super::stereo::p45_prefix_stereodescriptors(graph, &atom_ids)
                .map_err(|error| format!("P-45.6 could not derive branch configuration: {error:?}"))
        })
        .collect::<Result<Vec<_>, _>>()?;
    // P-45.6.2: compare configuration under the same root-marked graph
    // isomorphism used for the repeated parent, rather than comparing an
    // atom-order-dependent descriptor list. This admits genuinely
    // identical mixed multi-centre sequences (for example R,S / R,S) and
    // rejects R,S / S,R unless a root-preserving stereochemical
    // automorphism actually makes them identical.
    let all_stereo_is_internal = stereo_branches
        .iter()
        .zip(&configuration_sequences)
        .all(|(branch, sequence)| branch.stereo.len() == sequence.len());
    let identical_configurations = if all_stereo_is_internal {
        stereo_branches[1..]
            .iter()
            .map(|branch| stereo_branches[0].is_isomorphic_to(branch))
            .collect::<Result<Vec<_>, _>>()?
            .into_iter()
            .all(|same| same)
    } else {
        // A stereogenic unit whose carrier crosses the multiplicative
        // centre cannot be placed into a disconnected branch graph. A
        // single such descriptor is still directly comparable; more than
        // one is rejected until the centre-link mapping is represented.
        configuration_sequences
            .iter()
            .all(|sequence| sequence.len() <= 1)
            && configuration_sequences[1..]
                .iter()
                .all(|sequence| sequence == &configuration_sequences[0])
    };
    Ok(P451EligibilityProfile {
        identical_parent_structures: branches.len(),
        parent_structures_are_alkanes,
        identical_linking_bonds,
        symmetrically_substituted_units,
        identical_substituent_locants,
        identical_configurations,
    })
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P451RepeatedParentDecomposition {
    /// Connected central multiplicative group left after the repeated
    /// peripheral parent occurrences are removed.
    pub center_atom_ids: Vec<String>,
    /// Rooted parent occurrences. The first atom in each occurrence is the
    /// atom directly bonded to the central multiplicative group.
    pub occurrence_atom_ids: Vec<Vec<String>>,
    pub linking_bond_kind: BondKind,
}

#[derive(Debug, Clone)]
struct P451BridgeSide {
    root: usize,
    blocked: usize,
    bond_kind: BondKind,
    nodes: HashSet<usize>,
    rooted_graph: ChemicalGraphV1,
}

fn p45_1_bridge_sides(graph: &ChemicalGraphV1) -> Result<Vec<P451BridgeSide>, String> {
    // P-45.1.1: every repeated parent occurrence is joined to the central
    // multiplicative group through a linking bond.  A complete peripheral
    // occurrence therefore lies on one side of a graph bridge.  Enumerating
    // both orientations of every bridge discovers candidates independently
    // of atom order and without guessing a fixed source-example centre.
    let atom_index = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let mut adjacency = vec![Vec::<(usize, usize)>::new(); graph.atoms.len()];
    for (bond_index, bond) in graph.bonds.iter().enumerate() {
        let left = atom_index[bond.atoms[0].as_str()];
        let right = atom_index[bond.atoms[1].as_str()];
        adjacency[left].push((right, bond_index));
        adjacency[right].push((left, bond_index));
    }
    let mut discovery = vec![usize::MAX; graph.atoms.len()];
    let mut low = vec![usize::MAX; graph.atoms.len()];
    let mut time = 0usize;
    let mut bridges = HashSet::new();
    fn visit(
        node: usize,
        parent_bond: Option<usize>,
        adjacency: &[Vec<(usize, usize)>],
        discovery: &mut [usize],
        low: &mut [usize],
        time: &mut usize,
        bridges: &mut HashSet<usize>,
    ) {
        discovery[node] = *time;
        low[node] = *time;
        *time += 1;
        for &(neighbor, bond_index) in &adjacency[node] {
            if Some(bond_index) == parent_bond {
                continue;
            }
            if discovery[neighbor] == usize::MAX {
                visit(
                    neighbor,
                    Some(bond_index),
                    adjacency,
                    discovery,
                    low,
                    time,
                    bridges,
                );
                low[node] = low[node].min(low[neighbor]);
                if low[neighbor] > discovery[node] {
                    bridges.insert(bond_index);
                }
            } else {
                low[node] = low[node].min(discovery[neighbor]);
            }
        }
    }
    for node in 0..graph.atoms.len() {
        if discovery[node] == usize::MAX {
            visit(
                node,
                None,
                &adjacency,
                &mut discovery,
                &mut low,
                &mut time,
                &mut bridges,
            );
        }
    }

    let mut sides = Vec::new();
    for bond_index in bridges {
        let bond = &graph.bonds[bond_index];
        let endpoints = [
            (
                atom_index[bond.atoms[0].as_str()],
                atom_index[bond.atoms[1].as_str()],
            ),
            (
                atom_index[bond.atoms[1].as_str()],
                atom_index[bond.atoms[0].as_str()],
            ),
        ];
        for (root, blocked) in endpoints {
            let mut nodes = HashSet::new();
            let mut queue = VecDeque::from([root]);
            while let Some(node) = queue.pop_front() {
                if !nodes.insert(node) {
                    continue;
                }
                for &(neighbor, candidate_bond) in &adjacency[node] {
                    if candidate_bond != bond_index && !nodes.contains(&neighbor) {
                        queue.push_back(neighbor);
                    }
                }
            }
            if nodes.len() + 1 >= graph.atoms.len() {
                continue;
            }
            let mut atoms = nodes
                .iter()
                .map(|node| graph.atoms[*node].clone())
                .collect::<Vec<_>>();
            // P-45.1.1: root marking makes structural identity sensitive to
            // the actual point through which each parent occurrence is linked.
            atoms
                .iter_mut()
                .find(|atom| atom.id == graph.atoms[root].id)
                .expect("bridge-side root is retained")
                .isotope = Some(u16::MAX);
            let branch_bonds = graph
                .bonds
                .iter()
                .filter(|candidate| {
                    candidate
                        .atoms
                        .iter()
                        .all(|id| nodes.contains(&atom_index[id.as_str()]))
                })
                .cloned()
                .collect::<Vec<_>>();
            let component_atoms = atoms.iter().map(|atom| atom.id.clone()).collect();
            sides.push(P451BridgeSide {
                root,
                blocked,
                bond_kind: bond.kind,
                nodes,
                rooted_graph: ChemicalGraphV1 {
                    schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
                    atoms,
                    bonds: branch_bonds,
                    stereo: Vec::new(),
                    components: vec![ComponentV1 {
                        id: "p45-discovered-parent".into(),
                        atoms: component_atoms,
                        count: 1,
                    }],
                    assumptions: Vec::new(),
                },
            });
        }
    }
    Ok(sides)
}

fn p45_1_center_site_classes(
    graph: &ChemicalGraphV1,
    sides: &[P451BridgeSide],
    occurrences: &[usize],
) -> Result<Vec<Vec<usize>>, String> {
    let occurrence_nodes = occurrences
        .iter()
        .flat_map(|index| sides[*index].nodes.iter().copied())
        .collect::<HashSet<_>>();
    if occurrences
        .iter()
        .any(|index| occurrence_nodes.contains(&sides[*index].blocked))
    {
        return Ok(Vec::new());
    }
    let center_nodes = (0..graph.atoms.len())
        .filter(|node| !occurrence_nodes.contains(node))
        .collect::<HashSet<_>>();
    if center_nodes.is_empty() {
        return Ok(Vec::new());
    }
    // P-15.3.1.2.1.1: an acyclic hydrocarbon polyyl group such as
    // ethene-1,1,2-triyl is itself one simple central multiplicative group.
    // Its free-valence sites need not be automorphically equivalent; this is
    // the explicit topology used by the trianiline example in P-45.1.2.
    // (The P-15.3.4.2 alkane exclusion concerns multiplied parent units, not
    // the central multiplicative group.)
    let center_bond_count = graph
        .bonds
        .iter()
        .filter(|bond| {
            bond.atoms.iter().all(|id| {
                graph
                    .atoms
                    .iter()
                    .position(|atom| atom.id == *id)
                    .is_some_and(|node| center_nodes.contains(&node))
            })
        })
        .count();
    if center_nodes
        .iter()
        .all(|node| graph.atoms[*node].atomic_number == 6)
        && center_bond_count + 1 == center_nodes.len()
    {
        return Ok(vec![occurrences.to_vec()]);
    }
    let atom_index = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let rooted_center = |marked: usize| {
        let mut atoms = center_nodes
            .iter()
            .map(|node| graph.atoms[*node].clone())
            .collect::<Vec<_>>();
        atoms
            .iter_mut()
            .find(|atom| atom.id == graph.atoms[marked].id)
            .expect("marked central attachment atom is retained")
            .isotope = Some(u16::MAX);
        let bonds = graph
            .bonds
            .iter()
            .filter(|bond| {
                bond.atoms
                    .iter()
                    .all(|id| center_nodes.contains(&atom_index[id.as_str()]))
            })
            .cloned()
            .collect::<Vec<_>>();
        let component_atoms = atoms.iter().map(|atom| atom.id.clone()).collect();
        ChemicalGraphV1 {
            schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
            atoms,
            bonds,
            stereo: Vec::new(),
            components: vec![ComponentV1 {
                id: "p45-discovered-center".into(),
                atoms: component_atoms,
                count: 1,
            }],
            assumptions: Vec::new(),
        }
    };
    let mut classes: Vec<(ChemicalGraphV1, Vec<usize>)> = Vec::new();
    for occurrence in occurrences {
        let rooted = rooted_center(sides[*occurrence].blocked);
        let mut placed = false;
        for (representative, members) in &mut classes {
            if representative.is_isomorphic_to(&rooted)? {
                members.push(*occurrence);
                placed = true;
                break;
            }
        }
        if !placed {
            classes.push((rooted, vec![*occurrence]));
        }
    }
    Ok(classes.into_iter().map(|(_, members)| members).collect())
}

fn p45_1_build_decomposition(
    graph: &ChemicalGraphV1,
    sides: &[P451BridgeSide],
    occurrences: &[usize],
) -> Option<P451RepeatedParentDecomposition> {
    if occurrences.len() < 2 {
        return None;
    }
    let occurrence_nodes = occurrences
        .iter()
        .flat_map(|index| sides[*index].nodes.iter().copied())
        .collect::<HashSet<_>>();
    if occurrences
        .iter()
        .any(|index| occurrence_nodes.contains(&sides[*index].blocked))
    {
        return None;
    }
    let mut center = (0..graph.atoms.len())
        .filter(|node| !occurrence_nodes.contains(node))
        .collect::<Vec<_>>();
    if center.is_empty() {
        return None;
    }
    center.sort_unstable();
    let mut occurrence_atom_ids = occurrences
        .iter()
        .map(|index| {
            let side = &sides[*index];
            let mut ids = side
                .nodes
                .iter()
                .filter(|node| **node != side.root)
                .map(|node| graph.atoms[*node].id.clone())
                .collect::<Vec<_>>();
            ids.sort();
            ids.insert(0, graph.atoms[side.root].id.clone());
            ids
        })
        .collect::<Vec<_>>();
    occurrence_atom_ids.sort();
    Some(P451RepeatedParentDecomposition {
        center_atom_ids: center
            .into_iter()
            .map(|node| graph.atoms[node].id.clone())
            .collect(),
        occurrence_atom_ids,
        linking_bond_kind: sides[occurrences[0]].bond_kind,
    })
}

pub fn p45_1_discover_repeated_parent_decompositions(
    graph: &ChemicalGraphV1,
) -> Result<Vec<P451RepeatedParentDecomposition>, String> {
    discover_repeated_parent_sides(graph,CentralDiscovery::EquivalentSites)
}
// P-15.3/P-45.1: a typed centre supplies its actual parent/centre
// boundary bonds before repeated-side discovery. An identical side on a
// different chemical port must not greedily absorb or hide these parents.
pub(crate) struct P451ParentBoundary {pub root:String,pub central_atom:String}
pub(crate) fn p45_1_repeated_parents_at_port_groups(
    graph:&ChemicalGraphV1,groups:&[Vec<P451ParentBoundary>],
)->Result<Vec<P451RepeatedParentDecomposition>,String> {
    graph.validate()?;
    let sides=p45_1_bridge_sides(graph)?;
    let mut result=Vec::new();
    for group in groups {
        let selected=sides.iter().filter(|side|group.iter().any(|p|
            graph.atoms[side.root].id==p.root&&graph.atoms[side.blocked].id==p.central_atom))
            .cloned().collect::<Vec<_>>();
        result.extend(discover_from_bridge_sides(graph,&selected,CentralDiscovery::StructuralCandidates)?);
    }
    Ok(result)
}
#[derive(Clone,Copy)]
enum CentralDiscovery {EquivalentSites,StructuralCandidates}
fn discover_repeated_parent_sides(
    graph:&ChemicalGraphV1,scope:CentralDiscovery,
)->Result<Vec<P451RepeatedParentDecomposition>,String> {
    graph.validate()?;
    let sides = p45_1_bridge_sides(graph)?;
    discover_from_bridge_sides(graph,&sides,scope)
}
fn discover_from_bridge_sides(
    graph:&ChemicalGraphV1,sides:&[P451BridgeSide],scope:CentralDiscovery,
)->Result<Vec<P451RepeatedParentDecomposition>,String> {
    let mut decompositions = Vec::new();
    for seed_index in 0..sides.len() {
        let seed = &sides[seed_index];
        let mut occurrences = vec![seed_index];
        for candidate_index in (seed_index + 1)..sides.len() {
            let candidate = &sides[candidate_index];
            if candidate.bond_kind != seed.bond_kind
                || candidate.nodes.len() != seed.nodes.len()
                || occurrences
                    .iter()
                    .any(|index| !sides[*index].nodes.is_disjoint(&candidate.nodes))
            {
                continue;
            }
            if seed
                .rooted_graph
                .is_isomorphic_to(&candidate.rooted_graph)?
            {
                occurrences.push(candidate_index);
            }
        }
        if occurrences.len() < 2 {
            continue;
        }
        // Legacy untyped consumers conservatively retain equivalent-site
        // discovery. This is sufficient, not necessary: typed consumers may
        // prove an asymmetric centre and identical successive branches from
        // an actual mapped group. Never grant eligibility from raw discovery.
        let mut pending = vec![occurrences];
        while let Some(candidate_occurrences) = pending.pop() {
            let classes = match scope {
                CentralDiscovery::EquivalentSites=>p45_1_center_site_classes(graph,&sides,&candidate_occurrences)?,
                CentralDiscovery::StructuralCandidates=>vec![candidate_occurrences.clone()],
            };
            if classes.len() == 1 && classes[0].len() == candidate_occurrences.len() {
                if let Some(decomposition) =
                    p45_1_build_decomposition(graph, &sides, &candidate_occurrences)
                    && !decompositions
                        .iter()
                        .any(|existing: &P451RepeatedParentDecomposition| {
                            existing.occurrence_atom_ids == decomposition.occurrence_atom_ids
                        })
                {
                    decompositions.push(decomposition);
                }
            } else {
                pending.extend(classes.into_iter().filter(|class| class.len() >= 2));
            }
        }
    }
    decompositions.sort_by(|left, right| {
        right
            .occurrence_atom_ids
            .len()
            .cmp(&left.occurrence_atom_ids.len())
            .then_with(|| left.occurrence_atom_ids.cmp(&right.occurrence_atom_ids))
    });
    Ok(decompositions)
}

impl P451MultiplicativeCandidate {
    pub fn satisfies_p45_1_1(&self) -> bool {
        // P-45.1.1: multiplicative nomenclature is preferred only when identical parent
        // structures are linked by identical bonds, noncentral units are symmetrically
        // substituted, and substituent/suffix locants on identical units match.
        matches!(self.name_use, MultiplicativeNameUse::Multiplicative)
            && !self.parent_is_alkane
            && self.identical_linking_bonds
            && self.symmetrically_substituted_units
            && self.identical_substituent_locants
            // P-45.6.2: multiplicative nomenclature is configuration
            // dependent; corresponding stereogenic units must have identical
            // configurations. This is vacuously true for achiral candidates.
            && self.identical_configurations
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum P451Criterion {
    MultiplicativeOverSubstitutiveWhenAllowed,
    GreaterNumberOfMultipliedParentStructures,
}

pub const P45_1_MULTIPLICATIVE_CRITERIA: &[P451Criterion] = &[
    // P-45.1.1-P-45.1.2: first decide whether multiplicative nomenclature is allowed and senior;
    // if several multiplied parents are possible, choose the more numerous parent structure.
    P451Criterion::MultiplicativeOverSubstitutiveWhenAllowed,
    P451Criterion::GreaterNumberOfMultipliedParentStructures,
];

pub fn compare_p45_1_multiplicative_candidates(
    left: &P451MultiplicativeCandidate,
    right: &P451MultiplicativeCandidate,
    criterion: P451Criterion,
) -> Ordering {
    match criterion {
        P451Criterion::MultiplicativeOverSubstitutiveWhenAllowed => {
            // P-45.1.1: an ineligible multiplicative construction is not
            // merely tied with the substitutive construction.  It must lose;
            // otherwise P-45.1.2's parent-count comparison can resurrect an
            // invalid multiplicative name.
            let rank = |candidate: &P451MultiplicativeCandidate| match candidate.name_use {
                MultiplicativeNameUse::Multiplicative if candidate.satisfies_p45_1_1() => 0,
                MultiplicativeNameUse::Substitutive => 1,
                MultiplicativeNameUse::Multiplicative => 2,
            };
            rank(left).cmp(&rank(right))
        }
        P451Criterion::GreaterNumberOfMultipliedParentStructures => {
            // P-45.1.2 starts with parent structures that already satisfy
            // multiplicative nomenclature.  Ordinary substitutive (or
            // ineligible multiplicative) candidates do not acquire a
            // fictitious advantage from this count.
            let count = |candidate: &P451MultiplicativeCandidate| {
                candidate
                    .satisfies_p45_1_1()
                    .then_some(candidate.identical_parent_count)
            };
            count(right).cmp(&count(left))
        }
    }
}

pub fn select_p45_1_multiplicative_candidate<'a>(
    candidates: &'a [P451MultiplicativeCandidate],
) -> Result<&'a P451MultiplicativeCandidate, String> {
    if candidates.is_empty() {
        return Err("P-45.1 multiplicative-name selection needs candidates".into());
    }
    if candidates.iter().any(|candidate| {
        candidate.name.trim().is_empty()
            || candidate.identical_parent_count == 0
            || (candidate.name_use == MultiplicativeNameUse::Multiplicative
                && candidate.identical_parent_count < 2)
    }) {
        return Err(
            "P-45.1 candidates require names; multiplicative candidates require at least two identical parents"
                .into(),
        );
    }
    let mut survivors = candidates.iter().collect::<Vec<_>>();
    for criterion in P45_1_MULTIPLICATIVE_CRITERIA {
        let best = survivors
            .iter()
            .copied()
            .min_by(|a, b| compare_p45_1_multiplicative_candidates(a, b, *criterion))
            .expect("nonempty");
        survivors.retain(|candidate| {
            compare_p45_1_multiplicative_candidates(candidate, best, *criterion).is_eq()
        });
        if survivors.len() == 1 {
            return Ok(survivors[0]);
        }
    }
    Err(
        "P-45.1 criteria leave equivalent multiplicative constructions; continue with P-45.2"
            .into(),
    )
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P45PrefixIsotopicUnit {
    pub atomic_number: u8,
    pub mass_number: u16,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P45PrefixSubstituent {
    pub name: String,
    /// P-45.2/P-45.3/P-45.4 use the complete P-14 locant domain. This must
    /// retain element locants such as N, primed locants, fused locants, and
    /// compound/composite locants instead of coercing every site to usize.
    pub locant: Locant,
    pub citation_index: usize,
    /// Nonstandard bonding number of the substituent atom directly
    /// connected to the parent, if that directly attached atom is a
    /// lambda-designated atom. Internal lambda atoms in a compound or
    /// complex prefix are not recorded here (P-45.3.1-.2).
    pub directly_attached_bonding_number: Option<u8>,
    /// Every isotopically modified atom or group inside this substituent.
    /// P-45.4.2-.3 may need more than one nuclide from the same prefix; a
    /// pair of optional scalar fields loses that information.
    pub isotopic_units: Vec<P45PrefixIsotopicUnit>,
    /// All configuration descriptors belonging to this cited prefix, in
    /// their order of appearance. P-45.6 examples may carry more than one
    /// stereogenic unit inside one substituent.
    pub stereodescriptors: Vec<&'static str>,
    pub hydro_or_dehydro: bool,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P45NameSelectionProfile {
    pub name: String,
    pub prefix_substituents: Vec<P45PrefixSubstituent>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum P45NameSelectionCriterion {
    MaximumPrefixSubstituents,
    LowerPrefixSubstituentLocants,
    LowerPrefixSubstituentLocantsInCitationOrder,
    MaximumHigherBondingNumberPrefixes,
    LowerHigherBondingNumberPrefixLocants,
    LowestIsotopicallyModifiedPrefixLocants,
    LowestHigherAtomicNumberNuclidePrefixLocants,
    LowestHigherMassNumberNuclidePrefixLocants,
    EarlierAlphanumericalName,
    AlphabeticStereochemicalDescriptorRBeforeS,
}

pub const P45_NAME_SELECTION_CRITERIA: &[P45NameSelectionCriterion] = &[
    // P-45.2.1-P-45.6.3: same-parent names are narrowed by prefix count, locants, isotope and
    // stereochemical tie-breaks. P-45.2 excludes hydro/dehydro prefixes from these prefix counts.
    P45NameSelectionCriterion::MaximumPrefixSubstituents,
    P45NameSelectionCriterion::LowerPrefixSubstituentLocants,
    P45NameSelectionCriterion::LowerPrefixSubstituentLocantsInCitationOrder,
    P45NameSelectionCriterion::MaximumHigherBondingNumberPrefixes,
    P45NameSelectionCriterion::LowerHigherBondingNumberPrefixLocants,
    P45NameSelectionCriterion::LowestIsotopicallyModifiedPrefixLocants,
    P45NameSelectionCriterion::LowestHigherAtomicNumberNuclidePrefixLocants,
    P45NameSelectionCriterion::LowestHigherMassNumberNuclidePrefixLocants,
    P45NameSelectionCriterion::EarlierAlphanumericalName,
    P45NameSelectionCriterion::AlphabeticStereochemicalDescriptorRBeforeS,
];

fn p45_prefixes(profile: &P45NameSelectionProfile) -> Vec<&P45PrefixSubstituent> {
    profile
        .prefix_substituents
        .iter()
        .filter(|substituent| !substituent.hydro_or_dehydro)
        .collect()
}

fn p45_prefix_locants(profile: &P45NameSelectionProfile) -> Vec<Locant> {
    p45_prefixes(profile)
        .iter()
        .map(|substituent| substituent.locant.clone())
        .collect()
}

fn p45_prefix_locants_in_citation_order(profile: &P45NameSelectionProfile) -> Vec<Locant> {
    let mut keyed = p45_prefixes(profile)
        .iter()
        .map(|substituent| (substituent.citation_index, substituent.locant.clone()))
        .collect::<Vec<_>>();
    keyed.sort_by(|left, right| {
        left.0.cmp(&right.0).then_with(|| {
            compare_typed_locant_sets(
                std::slice::from_ref(&left.1),
                std::slice::from_ref(&right.1),
            )
            .expect("P-45 selector validates typed locants before comparison")
        })
    });
    keyed.into_iter().map(|(_, locant)| locant).collect()
}

fn compare_p45_locant_sets(left: &[Locant], right: &[Locant]) -> Ordering {
    compare_typed_locant_sets(left, right)
        .expect("P-45 selector validates typed locants before comparison")
}

fn compare_p45_locant_sequences(left: &[Locant], right: &[Locant]) -> Ordering {
    left.iter()
        .zip(right)
        .map(|(left, right)| {
            compare_typed_locant_sets(std::slice::from_ref(left), std::slice::from_ref(right))
                .expect("P-45 selector validates typed locants before comparison")
        })
        .find(|ordering| !ordering.is_eq())
        .unwrap_or_else(|| left.len().cmp(&right.len()))
}

fn p45_bonding_numbers(left: &P45NameSelectionProfile, right: &P45NameSelectionProfile) -> Vec<u8> {
    let mut numbers = p45_prefixes(left)
        .into_iter()
        .chain(p45_prefixes(right))
        .filter_map(|substituent| substituent.directly_attached_bonding_number)
        .collect::<Vec<_>>();
    numbers.sort_unstable_by(|a, b| b.cmp(a));
    numbers.dedup();
    numbers
}

fn compare_p45_bonding_number_counts(
    left: &P45NameSelectionProfile,
    right: &P45NameSelectionProfile,
) -> Ordering {
    // P-45.3.1: compare counts at each bonding number in decreasing
    // bonding-number order.  Each candidate's private maximum is not a
    // common coordinate: one lambda-5 prefix must not tie one lambda-3.
    for bonding_number in p45_bonding_numbers(left, right) {
        let count = |profile: &P45NameSelectionProfile| {
            p45_prefixes(profile)
                .iter()
                .filter(|substituent| {
                    substituent.directly_attached_bonding_number == Some(bonding_number)
                })
                .count()
        };
        let ordering = count(right).cmp(&count(left));
        if !ordering.is_eq() {
            return ordering;
        }
    }
    Ordering::Equal
}

fn compare_p45_bonding_number_locants(
    left: &P45NameSelectionProfile,
    right: &P45NameSelectionProfile,
) -> Ordering {
    // P-45.3.2: after the counts tie, minimize locants for each decreasing
    // bonding-number class rather than only for each candidate's own maximum.
    for bonding_number in p45_bonding_numbers(left, right) {
        let locants = |profile: &P45NameSelectionProfile| {
            p45_prefixes(profile)
                .iter()
                .filter_map(|substituent| {
                    (substituent.directly_attached_bonding_number == Some(bonding_number))
                        .then_some(substituent.locant.clone())
                })
                .collect::<Vec<_>>()
        };
        let ordering = compare_p45_locant_sets(&locants(left), &locants(right));
        if !ordering.is_eq() {
            return ordering;
        }
    }
    Ordering::Equal
}

fn p45_isotope_locants(profile: &P45NameSelectionProfile) -> Vec<Locant> {
    p45_prefixes(profile)
        .iter()
        .filter(|substituent| !substituent.isotopic_units.is_empty())
        .map(|substituent| substituent.locant.clone())
        .collect()
}

fn p45_isotope_locants_by_atomic_number(
    profile: &P45NameSelectionProfile,
) -> Vec<(u8, Vec<Locant>)> {
    let mut atomic_numbers = p45_prefixes(profile)
        .iter()
        .flat_map(|substituent| {
            substituent
                .isotopic_units
                .iter()
                .map(|unit| unit.atomic_number)
        })
        .collect::<Vec<_>>();
    atomic_numbers.sort_unstable_by(|left, right| right.cmp(left));
    atomic_numbers.dedup();
    atomic_numbers
        .into_iter()
        .map(|atomic_number| {
            (
                atomic_number,
                p45_prefixes(profile)
                    .iter()
                    .flat_map(|substituent| {
                        substituent.isotopic_units.iter().filter_map(|unit| {
                            (unit.atomic_number == atomic_number)
                                .then_some(substituent.locant.clone())
                        })
                    })
                    .collect(),
            )
        })
        .collect()
}

fn p45_isotope_locants_by_mass_number(
    profile: &P45NameSelectionProfile,
) -> Vec<((u8, u16), Vec<Locant>)> {
    let mut nuclides = p45_prefixes(profile)
        .iter()
        .flat_map(|substituent| {
            substituent
                .isotopic_units
                .iter()
                .map(|unit| (unit.atomic_number, unit.mass_number))
        })
        .collect::<Vec<_>>();
    nuclides.sort_unstable_by(|left, right| right.cmp(left));
    nuclides.dedup();
    nuclides
        .into_iter()
        .map(|nuclide| {
            (
                nuclide,
                p45_prefixes(profile)
                    .iter()
                    .flat_map(|substituent| {
                        substituent.isotopic_units.iter().filter_map(|unit| {
                            (unit.atomic_number == nuclide.0 && unit.mass_number == nuclide.1)
                                .then_some(substituent.locant.clone())
                        })
                    })
                    .collect(),
            )
        })
        .collect()
}

fn compare_p45_grouped_locants<K: Ord + Clone>(
    left: &[(K, Vec<Locant>)],
    right: &[(K, Vec<Locant>)],
) -> Ordering {
    let mut keys = left
        .iter()
        .map(|(key, _)| key.clone())
        .chain(right.iter().map(|(key, _)| key.clone()))
        .collect::<Vec<_>>();
    keys.sort_by(|left, right| right.cmp(left));
    keys.dedup();
    for key in keys {
        let left_locants = left
            .iter()
            .find_map(|(candidate, locants)| (candidate == &key).then_some(locants.as_slice()))
            .unwrap_or(&[]);
        let right_locants = right
            .iter()
            .find_map(|(candidate, locants)| (candidate == &key).then_some(locants.as_slice()))
            .unwrap_or(&[]);
        let ordering = compare_p45_locant_sets(left_locants, right_locants);
        if !ordering.is_eq() {
            return ordering;
        }
    }
    Ordering::Equal
}

fn p45_stereodescriptor_key(profile: &P45NameSelectionProfile) -> Vec<u8> {
    let mut keyed = p45_prefixes(profile)
        .iter()
        .flat_map(|substituent| {
            substituent.stereodescriptors.iter().enumerate().filter_map(
                |(descriptor_index, descriptor)| {
                    let rank = match *descriptor {
                        // P-45.6.3 is specifically the R/S alphabetic
                        // comparison. E/Z parent-structure priority was
                        // already applied by P-44.4.1.12.
                        "R" | "r" => 0,
                        "S" | "s" => 1,
                        _ => return None,
                    };
                    Some((substituent.citation_index, descriptor_index, rank))
                },
            )
        })
        .collect::<Vec<_>>();
    keyed.sort_unstable();
    keyed.into_iter().map(|(_, _, rank)| rank).collect()
}

pub fn compare_p45_name_selection_profiles(
    left: &P45NameSelectionProfile,
    right: &P45NameSelectionProfile,
    criterion: P45NameSelectionCriterion,
) -> Ordering {
    match criterion {
        P45NameSelectionCriterion::MaximumPrefixSubstituents => {
            p45_prefixes(right).len().cmp(&p45_prefixes(left).len())
        }
        P45NameSelectionCriterion::LowerPrefixSubstituentLocants => {
            compare_p45_locant_sets(&p45_prefix_locants(left), &p45_prefix_locants(right))
        }
        P45NameSelectionCriterion::LowerPrefixSubstituentLocantsInCitationOrder => {
            compare_p45_locant_sequences(
                &p45_prefix_locants_in_citation_order(left),
                &p45_prefix_locants_in_citation_order(right),
            )
        }
        P45NameSelectionCriterion::MaximumHigherBondingNumberPrefixes => {
            compare_p45_bonding_number_counts(left, right)
        }
        P45NameSelectionCriterion::LowerHigherBondingNumberPrefixLocants => {
            compare_p45_bonding_number_locants(left, right)
        }
        P45NameSelectionCriterion::LowestIsotopicallyModifiedPrefixLocants => {
            compare_p45_locant_sets(&p45_isotope_locants(left), &p45_isotope_locants(right))
        }
        P45NameSelectionCriterion::LowestHigherAtomicNumberNuclidePrefixLocants => {
            compare_p45_grouped_locants(
                &p45_isotope_locants_by_atomic_number(left),
                &p45_isotope_locants_by_atomic_number(right),
            )
        }
        P45NameSelectionCriterion::LowestHigherMassNumberNuclidePrefixLocants => {
            compare_p45_grouped_locants(
                &p45_isotope_locants_by_mass_number(left),
                &p45_isotope_locants_by_mass_number(right),
            )
        }
        P45NameSelectionCriterion::EarlierAlphanumericalName => {
            compare_iupac_alphanumerical_names(&left.name, &right.name)
        }
        P45NameSelectionCriterion::AlphabeticStereochemicalDescriptorRBeforeS => {
            p45_stereodescriptor_key(left).cmp(&p45_stereodescriptor_key(right))
        }
    }
}

pub fn select_p45_name<'a>(
    candidates: &'a [P45NameSelectionProfile],
    criteria: &[P45NameSelectionCriterion],
) -> Result<&'a P45NameSelectionProfile, String> {
    if candidates.is_empty() || criteria.is_empty() {
        return Err("P-45 name selection needs candidates and criteria".into());
    }
    for candidate in candidates {
        if candidate.name.trim().is_empty() {
            return Err("P-45 candidate name cannot be empty".into());
        }
        let mut citation_indices = candidate
            .prefix_substituents
            .iter()
            .map(|substituent| substituent.citation_index)
            .collect::<Vec<_>>();
        citation_indices.sort_unstable();
        if citation_indices
            .iter()
            .copied()
            .enumerate()
            .any(|(expected, actual)| expected != actual)
        {
            return Err(
                "P-45 prefix citation indices must be unique and contiguous in name order".into(),
            );
        }
        for substituent in &candidate.prefix_substituents {
            compare_typed_locant_sets(
                std::slice::from_ref(&substituent.locant),
                std::slice::from_ref(&substituent.locant),
            )?;
            if substituent.name.trim().is_empty()
                || substituent.directly_attached_bonding_number == Some(0)
                || substituent
                    .isotopic_units
                    .iter()
                    .any(|unit| unit.atomic_number == 0 || unit.mass_number == 0)
                || substituent.stereodescriptors.iter().any(|descriptor| {
                    !matches!(
                        *descriptor,
                        "E" | "Z" | "R" | "S" | "r" | "s" | "cis" | "trans"
                    )
                })
            {
                return Err(
                    "P-45 prefixes require a name, valid bonding number, complete isotope identity, and a recognized stereodescriptor"
                        .into(),
                );
            }
        }
    }
    let mut survivors = candidates.iter().collect::<Vec<_>>();
    for criterion in criteria {
        let best = survivors
            .iter()
            .copied()
            .min_by(|a, b| compare_p45_name_selection_profiles(a, b, *criterion))
            .expect("nonempty");
        survivors.retain(|candidate| {
            compare_p45_name_selection_profiles(candidate, best, *criterion).is_eq()
        });
        if survivors.len() == 1 {
            return Ok(survivors[0]);
        }
    }
    Err("P-45 criteria leave equivalent names after the supplied source criteria".into())
}

/// One complete Chapter P-4 candidate after construction has produced both
/// its parent-structure facts and its complete-name facts.
///
/// P-46 is intentionally not another field here: it selects the principal
/// chain *inside each compound acyclic substituent* before that substituent
/// is recorded in `name_selection.prefix_substituents`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P4PreferredNameSelectionProfile {
    pub parent: P44CompleteParentProfile,
    pub multiplicative: P451MultiplicativeCandidate,
    pub name_selection: P45NameSelectionProfile,
}

fn validate_p4_preferred_name_profile(
    profile: &P4PreferredNameSelectionProfile,
) -> Result<(), String> {
    validate_p44_complete_parent(&profile.parent)?;
    if profile.multiplicative.name != profile.name_selection.name {
        return Err(
            "P-45.1 and P-45.2-.6 profiles must identify the same complete name candidate".into(),
        );
    }
    // Singleton selection exercises the complete section validators without
    // inventing a ranking decision.
    select_p45_1_multiplicative_candidate(std::slice::from_ref(&profile.multiplicative))?;
    select_p45_name(
        std::slice::from_ref(&profile.name_selection),
        P45_NAME_SELECTION_CRITERIA,
    )?;
    Ok(())
}

/// Compare complete name candidates in the source order P-41/P-44, then
/// P-45.1, then P-45.2 through P-45.6.
pub fn compare_p4_preferred_name_profiles(
    left: &P4PreferredNameSelectionProfile,
    right: &P4PreferredNameSelectionProfile,
) -> Result<Ordering, String> {
    validate_p4_preferred_name_profile(left)?;
    validate_p4_preferred_name_profile(right)?;

    let parent_order = compare_p44_complete_parent_profiles(&left.parent, &right.parent)?;
    if !parent_order.is_eq() {
        return Ok(parent_order);
    }
    for criterion in P45_1_MULTIPLICATIVE_CRITERIA {
        let order = compare_p45_1_multiplicative_candidates(
            &left.multiplicative,
            &right.multiplicative,
            *criterion,
        );
        if !order.is_eq() {
            return Ok(order);
        }
    }
    for criterion in P45_NAME_SELECTION_CRITERIA {
        let order = compare_p45_name_selection_profiles(
            &left.name_selection,
            &right.name_selection,
            *criterion,
        );
        if !order.is_eq() {
            return Ok(order);
        }
    }
    Ok(Ordering::Equal)
}

/// Execute the complete parent/name-selection portion of Chapter P-4.
///
/// This prevents P-45 prefix or spelling criteria from running before P-44
/// has exhausted the structural parent criteria, and prevents raw spelling
/// from resolving a tie not authorized by the source.
pub fn select_p4_preferred_name(
    candidates: &[P4PreferredNameSelectionProfile],
) -> Result<&P4PreferredNameSelectionProfile, String> {
    if candidates.is_empty() {
        return Err("Chapter P-4 preferred-name selection needs candidates".into());
    }
    for candidate in candidates {
        validate_p4_preferred_name_profile(candidate)?;
    }
    let mut best = &candidates[0];
    for candidate in &candidates[1..] {
        if compare_p4_preferred_name_profiles(candidate, best)?.is_lt() {
            best = candidate;
        }
    }
    let mut tied = Vec::new();
    for candidate in candidates {
        if compare_p4_preferred_name_profiles(candidate, best)?.is_eq() {
            tied.push(candidate);
        }
    }
    if tied.len() == 1 {
        Ok(tied[0])
    } else {
        Err(
            "Chapter P-4 criteria leave equivalent complete names; no raw-spelling fallback is authorized"
                .into(),
        )
    }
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
    let mut ordered = substituents.iter().collect::<Vec<_>>();
    ordered.sort_by(|left, right| {
        // P-46.1.13 delegates to P-14.5 *alphanumerical* order. Stripping
        // numerical components would make distinct compound substituents
        // such as 2-methylbutyl and 3-methylbutyl indistinguishable.
        compare_iupac_alphanumerical_names(&left.name, &right.name)
            .then_with(|| left.locant.cmp(&right.locant))
    });
    ordered
        .into_iter()
        .map(|substituent| substituent.locant)
        .collect()
}

fn isotope_or_stereo_enclosure(interior: &[char]) -> bool {
    if !interior.iter().any(|character| character.is_ascii_digit()) {
        return false;
    }
    let mut index = 0;
    let mut saw_descriptor = false;
    while index < interior.len() {
        let character = interior[index];
        if !character.is_ascii_alphabetic() {
            if character.is_ascii_digit()
                || matches!(character, ',' | '-' | '\'' | '′' | '’' | ' ' | ';' | ':')
            {
                index += 1;
                continue;
            }
            return false;
        }
        let start = index;
        index += 1;
        while index < interior.len() && interior[index].is_ascii_alphabetic() {
            index += 1;
        }
        let word = interior[start..index].iter().collect::<String>();
        let element_or_upper_descriptor = word
            .chars()
            .next()
            .is_some_and(|first| first.is_ascii_uppercase())
            && word.len() <= 3
            && word.chars().skip(1).all(|rest| rest.is_ascii_lowercase());
        let lowercase_descriptor = matches!(word.as_str(), "r" | "s" | "cis" | "trans");
        if !(element_or_upper_descriptor || lowercase_descriptor) {
            return false;
        }
        saw_descriptor = true;
    }
    saw_descriptor
}

fn ignored_descriptor_positions(characters: &[char]) -> Vec<bool> {
    let mut ignored = vec![false; characters.len()];
    let mut stack = Vec::new();
    for (index, character) in characters.iter().copied().enumerate() {
        if matches!(character, '(' | '[' | '{') {
            stack.push((character, index));
            continue;
        }
        let matching_open = match character {
            ')' => Some('('),
            ']' => Some('['),
            '}' => Some('{'),
            _ => None,
        };
        let Some(open) = matching_open else {
            continue;
        };
        let Some(position) = stack.iter().rposition(|(candidate, _)| *candidate == open) else {
            continue;
        };
        let (_, start) = stack.remove(position);
        if isotope_or_stereo_enclosure(&characters[start + 1..index]) {
            for ignored_position in &mut ignored[start + 1..index] {
                *ignored_position = true;
            }
        }
    }
    ignored
}

fn numerical_tokens_in_order(value: &str) -> Vec<usize> {
    let mut out = Vec::new();
    let characters = value.chars().collect::<Vec<_>>();
    let ignored = ignored_descriptor_positions(&characters);
    let mut index = 0;
    while index < characters.len() {
        match characters[index] {
            character if character.is_ascii_digit() => {
                let start = index;
                while index < characters.len() && characters[index].is_ascii_digit() {
                    index += 1;
                }
                // P-45.5: only numerical name-body locants enter this
                // comparison. Complete isotope and configuration
                // descriptors are handled by P-45.4/P-45.6, and a digit
                // immediately following λ is a bonding number already
                // compared by P-45.3 rather than a locant.
                let lambda_bonding_number = start
                    .checked_sub(1)
                    .is_some_and(|before| characters[before] == 'λ');
                if !ignored[start]
                    && !lambda_bonding_number
                    && let Ok(number) = characters[start..index].iter().collect::<String>().parse()
                {
                    out.push(number);
                }
            }
            _ => index += 1,
        }
    }
    out
}

pub fn compare_iupac_alphanumerical_names(left: &str, right: &str) -> Ordering {
    iupac_alphanumerical_letter_key(left)
        .cmp(&iupac_alphanumerical_letter_key(right))
        .then_with(|| numerical_tokens_in_order(left).cmp(&numerical_tokens_in_order(right)))
}

fn mathematical_italic_latin(character: char) -> Option<char> {
    let code = character as u32;
    for (start, base, count) in [
        (0x1D434, b'A', 26_u32), // mathematical italic capitals
        (0x1D44E, b'a', 26_u32), // mathematical italic lowercase
        (0x1D468, b'A', 26_u32), // mathematical bold italic capitals
        (0x1D482, b'a', 26_u32), // mathematical bold italic lowercase
    ] {
        if code >= start && code < start + count {
            return char::from_u32(u32::from(base) + code - start);
        }
    }
    None
}

fn iupac_alphanumerical_letter_key(value: &str) -> (String, String) {
    // P-45.5, PDF p. 417: compare alphabetic letters in appearance order,
    // all roman letters before non-locant italic letters. Italic element
    // locants (`N-`, `O-`, ...), and the letter in a compound locant such as
    // `4a`, do not enter the alphabetic stream. Element symbols such as Br
    // do enter as their letters B-r.
    let characters = value.chars().collect::<Vec<_>>();
    let ignored_enclosed_letters = ignored_descriptor_positions(&characters);
    let is_locant_letter = |index: usize| {
        let character = characters[index];
        let previous = index
            .checked_sub(1)
            .and_then(|i| characters.get(i))
            .copied();
        let next = characters.get(index + 1).copied();
        previous.is_some_and(|candidate| candidate.is_ascii_digit())
            || (character.is_ascii_uppercase()
                && previous
                    .is_none_or(|candidate| matches!(candidate, '(' | '[' | '{' | ',' | '-' | ' '))
                && next.is_some_and(|candidate| matches!(candidate, ',' | '-' | '\'' | '′' | '’')))
    };
    let mut roman = String::new();
    let mut italic = String::new();
    for (index, character) in characters.iter().copied().enumerate() {
        if ignored_enclosed_letters[index] {
            continue;
        }
        if character.is_ascii_alphabetic() {
            if !is_locant_letter(index) {
                roman.push(character.to_ascii_lowercase());
            }
        } else if let Some(mapped) = mathematical_italic_latin(character)
            && !is_locant_letter(index)
        {
            italic.push(mapped.to_ascii_lowercase());
        }
    }
    (roman, italic)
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
    // P-45.5 is an explicit, context-dependent criterion above, not an
    // automatic extra rule after the caller's cascade. These profiles do not
    // carry atom mappings proving symmetry, so an unresolved tie stays unresolved.
    Err("parent tie-break criteria leave unresolved candidates; supply the applicable later criterion or structural equivalence proof".into())
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum P46SubstituentMethod {
    AlkylMethod1,
    AlkanylMethod2,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P46Heteroatom {
    pub locant: usize,
    pub atomic_number: u8,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P46NonstandardBondingAtom {
    pub locant: usize,
    pub bonding_number: u8,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P46IsotopicUnit {
    pub locant: usize,
    pub atomic_number: u8,
    pub mass_number: u16,
    /// Identity of the isotopically modified substituent atom or group that
    /// contains this nuclide. Multiple nuclides in one group share an id and
    /// count once under the final alternative in P-46.2.2.
    pub modified_substituent_group: Option<usize>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P46PrincipalSubstituentChainProfile {
    pub name: String,
    pub method: P46SubstituentMethod,
    pub skeletal_atoms: usize,
    pub heteroatoms: Vec<P46Heteroatom>,
    pub multiple_bonds: usize,
    pub double_bonds: usize,
    pub multiple_bond_locants: Vec<usize>,
    pub double_bond_locants: Vec<usize>,
    pub free_valences: Vec<FreeValence>,
    pub nonstandard_bonding_atoms: Vec<P46NonstandardBondingAtom>,
    pub substituents: Vec<SubstituentLocant>,
    /// Atoms of substituent groups directly attached to the candidate chain,
    /// including ordinary and nonstandard bonding numbers. P-46.1.11-.12
    /// compare the count and (for method 2) locants belonging to the highest
    /// bonding number present; omitting the ordinary atoms would make a
    /// standard-only comparison impossible.
    pub high_bonding_number_substituents: Vec<P46NonstandardBondingAtom>,
    pub isotopic_units: Vec<P46IsotopicUnit>,
    pub z_double_bonds: usize,
    pub r_chirality_centers: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum P46PrincipalChainCriterion {
    GreaterHeteroatomsMethod2Only,
    GreaterSkeletalAtoms,
    GreaterSeniorHeteroatoms,
    GreaterMultipleBondsThenDoubleBonds,
    GreaterNonstandardBondingAtomsThenHigherBondingNumber,
    LowestHeteroatomLocantsMethod2Only,
    LowestSeniorHeteroatomLocantsMethod2Only,
    LowestFreeValenceLocantsYlYlideneYlidyne,
    LowestMultipleBondLocantsThenDoubleBondLocants,
    LowestNonstandardBondingAtomLocantsThenHigherBondingNumber,
    GreatestSubstituentCount,
    GreatestHighestBondingNumberSubstituentCount,
    LowestHighestBondingNumberSubstituentLocantsMethod2Only,
    LowestSubstituentLocants,
    LowestLocantsForAlphabeticallyEarlierSubstituents,
    GreaterIsotopicallyModifiedAtomCount,
    GreaterHigherMassNumberOrModifiedSubstituentCount,
    LowestIsotopicallyModifiedLocants,
    GreaterZDoubleBondCount,
    GreaterRChiralityCenterCount,
}

pub const P46_PRINCIPAL_CHAIN_CRITERIA: &[P46PrincipalChainCriterion] = &[
    // P-46.1.1-P-46.1.13: criterion (a) and several heteroatom locant criteria are restricted
    // to alkanyl method (2); method (1) chains compare equal for those restricted criteria.
    P46PrincipalChainCriterion::GreaterHeteroatomsMethod2Only,
    P46PrincipalChainCriterion::GreaterSkeletalAtoms,
    P46PrincipalChainCriterion::GreaterSeniorHeteroatoms,
    P46PrincipalChainCriterion::GreaterMultipleBondsThenDoubleBonds,
    P46PrincipalChainCriterion::GreaterNonstandardBondingAtomsThenHigherBondingNumber,
    P46PrincipalChainCriterion::LowestHeteroatomLocantsMethod2Only,
    P46PrincipalChainCriterion::LowestSeniorHeteroatomLocantsMethod2Only,
    P46PrincipalChainCriterion::LowestFreeValenceLocantsYlYlideneYlidyne,
    P46PrincipalChainCriterion::LowestMultipleBondLocantsThenDoubleBondLocants,
    P46PrincipalChainCriterion::LowestNonstandardBondingAtomLocantsThenHigherBondingNumber,
    P46PrincipalChainCriterion::GreatestSubstituentCount,
    // P-46.1.12, PDF pp. 424-425: first minimize the complete set of
    // substituent locants. Only after that criterion ties do the
    // high-bonding-number refinements apply. Reversing these coordinates
    // incorrectly changes the printed phosphanyl examples.
    P46PrincipalChainCriterion::LowestSubstituentLocants,
    P46PrincipalChainCriterion::GreatestHighestBondingNumberSubstituentCount,
    P46PrincipalChainCriterion::LowestHighestBondingNumberSubstituentLocantsMethod2Only,
    P46PrincipalChainCriterion::LowestLocantsForAlphabeticallyEarlierSubstituents,
    P46PrincipalChainCriterion::GreaterIsotopicallyModifiedAtomCount,
    P46PrincipalChainCriterion::GreaterHigherMassNumberOrModifiedSubstituentCount,
    P46PrincipalChainCriterion::LowestIsotopicallyModifiedLocants,
    P46PrincipalChainCriterion::GreaterZDoubleBondCount,
    P46PrincipalChainCriterion::GreaterRChiralityCenterCount,
];

pub fn p46_heteroatom_rank(atomic_number: u8) -> Option<usize> {
    // P-46.1.3/P-46.1.7: O>S>Se>Te>N>P>As>Sb>Bi>Si>Ge>Sn>Pb>B>Al>Ga>In>Tl.
    P44_3_ACYCLIC_HETEROATOM_ORDER
        .iter()
        .position(|candidate| *candidate == atomic_number)
}

fn p46_method2_only(profile: &P46PrincipalSubstituentChainProfile) -> bool {
    matches!(profile.method, P46SubstituentMethod::AlkanylMethod2)
}

fn p46_heteroatom_locants(profile: &P46PrincipalSubstituentChainProfile) -> Vec<usize> {
    let mut locants = profile
        .heteroatoms
        .iter()
        .map(|heteroatom| heteroatom.locant)
        .collect::<Vec<_>>();
    locants.sort_unstable();
    locants
}

fn p46_heteroatom_count_vector(profile: &P46PrincipalSubstituentChainProfile) -> Vec<usize> {
    count_by_order(
        &profile
            .heteroatoms
            .iter()
            .map(|heteroatom| heteroatom.atomic_number)
            .collect::<Vec<_>>(),
        P44_3_ACYCLIC_HETEROATOM_ORDER,
    )
}

fn p46_heteroatom_locants_by_order(profile: &P46PrincipalSubstituentChainProfile) -> Vec<usize> {
    let mut keyed = profile
        .heteroatoms
        .iter()
        .filter_map(|heteroatom| {
            p46_heteroatom_rank(heteroatom.atomic_number).map(|rank| (rank, heteroatom.locant))
        })
        .collect::<Vec<_>>();
    keyed.sort_unstable();
    keyed.into_iter().map(|(_, locant)| locant).collect()
}

fn compare_p46_nonstandard_bonding_number_counts(
    left: &P46PrincipalSubstituentChainProfile,
    right: &P46PrincipalSubstituentChainProfile,
) -> Ordering {
    let mut numbers = left
        .nonstandard_bonding_atoms
        .iter()
        .chain(&right.nonstandard_bonding_atoms)
        .map(|atom| atom.bonding_number)
        .collect::<Vec<_>>();
    numbers.sort_unstable_by(|a, b| b.cmp(a));
    numbers.dedup();
    for bonding_number in numbers {
        let count = |profile: &P46PrincipalSubstituentChainProfile| {
            profile
                .nonstandard_bonding_atoms
                .iter()
                .filter(|atom| atom.bonding_number == bonding_number)
                .count()
        };
        let ordering = count(right).cmp(&count(left));
        if !ordering.is_eq() {
            return ordering;
        }
    }
    Ordering::Equal
}

fn p46_nonstandard_locants(profile: &P46PrincipalSubstituentChainProfile) -> Vec<usize> {
    let mut locants = profile
        .nonstandard_bonding_atoms
        .iter()
        .map(|atom| atom.locant)
        .collect::<Vec<_>>();
    locants.sort_unstable();
    locants
}

fn p46_nonstandard_bonding_at_locants(
    profile: &P46PrincipalSubstituentChainProfile,
) -> Vec<(usize, std::cmp::Reverse<u8>)> {
    let mut keyed = profile
        .nonstandard_bonding_atoms
        .iter()
        .map(|atom| (atom.locant, std::cmp::Reverse(atom.bonding_number)))
        .collect::<Vec<_>>();
    keyed.sort_unstable();
    keyed
}

fn p46_highest_substituent_bonding_number(
    left: &P46PrincipalSubstituentChainProfile,
    right: &P46PrincipalSubstituentChainProfile,
) -> Option<u8> {
    left.high_bonding_number_substituents
        .iter()
        .chain(&right.high_bonding_number_substituents)
        .map(|substituent| substituent.bonding_number)
        .max()
}

fn p46_high_bonding_substituent_locants(
    profile: &P46PrincipalSubstituentChainProfile,
    bonding_number: u8,
) -> Vec<usize> {
    let mut locants = profile
        .high_bonding_number_substituents
        .iter()
        .filter_map(|substituent| {
            (substituent.bonding_number == bonding_number).then_some(substituent.locant)
        })
        .collect::<Vec<_>>();
    locants.sort_unstable();
    locants
}

fn compare_p46_isotope_mass_counts(
    left: &P46PrincipalSubstituentChainProfile,
    right: &P46PrincipalSubstituentChainProfile,
) -> Ordering {
    // P-46.2.2, PDF p. 425: after P-46.2.1 has tied the total number of
    // isotopically modified atoms, compare the *number of nuclides* at the
    // highest mass number present in either candidate, then continue through
    // lower mass numbers.  Comparing raw mass-number lists would incorrectly
    // treat a mass value as though it were a count.
    let mut masses = left
        .isotopic_units
        .iter()
        .chain(&right.isotopic_units)
        .map(|unit| unit.mass_number)
        .collect::<Vec<_>>();
    masses.sort_unstable_by(|a, b| b.cmp(a));
    masses.dedup();
    for mass_number in masses {
        let left_count = left
            .isotopic_units
            .iter()
            .filter(|unit| unit.mass_number == mass_number)
            .count();
        let right_count = right
            .isotopic_units
            .iter()
            .filter(|unit| unit.mass_number == mass_number)
            .count();
        let ordering = right_count.cmp(&left_count);
        if !ordering.is_eq() {
            return ordering;
        }
    }

    // The final alternative in P-46.2.2 prefers the chain containing the
    // greater number of isotopically modified substituent atoms or groups.
    let modified_substituent_count = |profile: &P46PrincipalSubstituentChainProfile| {
        profile
            .isotopic_units
            .iter()
            .filter_map(|unit| unit.modified_substituent_group)
            .collect::<std::collections::HashSet<_>>()
            .len()
    };
    modified_substituent_count(right).cmp(&modified_substituent_count(left))
}

fn compare_p46_isotope_numbering(
    left: &P46PrincipalSubstituentChainProfile,
    right: &P46PrincipalSubstituentChainProfile,
) -> Ordering {
    let locants = |profile: &P46PrincipalSubstituentChainProfile| {
        let mut values = profile
            .isotopic_units
            .iter()
            .map(|unit| unit.locant)
            .collect::<Vec<_>>();
        values.sort_unstable();
        values
    };
    let first = lower_set(&locants(left), &locants(right));
    if !first.is_eq() {
        return first;
    }

    let mut atomic_numbers = left
        .isotopic_units
        .iter()
        .chain(&right.isotopic_units)
        .map(|unit| unit.atomic_number)
        .collect::<Vec<_>>();
    atomic_numbers.sort_unstable_by(|a, b| b.cmp(a));
    atomic_numbers.dedup();
    for atomic_number in atomic_numbers {
        let locants_for = |profile: &P46PrincipalSubstituentChainProfile| {
            let mut values = profile
                .isotopic_units
                .iter()
                .filter_map(|unit| (unit.atomic_number == atomic_number).then_some(unit.locant))
                .collect::<Vec<_>>();
            values.sort_unstable();
            values
        };
        let ordering = lower_set(&locants_for(left), &locants_for(right));
        if !ordering.is_eq() {
            return ordering;
        }
    }

    let mut nuclides = left
        .isotopic_units
        .iter()
        .chain(&right.isotopic_units)
        .map(|unit| (unit.atomic_number, unit.mass_number))
        .collect::<Vec<_>>();
    nuclides.sort_unstable_by(|left, right| right.cmp(left));
    nuclides.dedup();
    for (atomic_number, mass_number) in nuclides {
        let locants_for = |profile: &P46PrincipalSubstituentChainProfile| {
            let mut values = profile
                .isotopic_units
                .iter()
                .filter_map(|unit| {
                    (unit.atomic_number == atomic_number && unit.mass_number == mass_number)
                        .then_some(unit.locant)
                })
                .collect::<Vec<_>>();
            values.sort_unstable();
            values
        };
        let ordering = lower_set(&locants_for(left), &locants_for(right));
        if !ordering.is_eq() {
            return ordering;
        }
    }
    Ordering::Equal
}

pub fn compare_p46_principal_chain_profiles(
    left: &P46PrincipalSubstituentChainProfile,
    right: &P46PrincipalSubstituentChainProfile,
    criterion: P46PrincipalChainCriterion,
) -> Ordering {
    match criterion {
        P46PrincipalChainCriterion::GreaterHeteroatomsMethod2Only => {
            if p46_method2_only(left) && p46_method2_only(right) {
                right.heteroatoms.len().cmp(&left.heteroatoms.len())
            } else {
                Ordering::Equal
            }
        }
        P46PrincipalChainCriterion::GreaterSkeletalAtoms => {
            right.skeletal_atoms.cmp(&left.skeletal_atoms)
        }
        // P-46.1 criterion (c)/P-46.1.3 applies to both construction
        // methods. Only criterion (a), the unqualified total heteroatom
        // count, is restricted to method (2).
        P46PrincipalChainCriterion::GreaterSeniorHeteroatoms => {
            p46_heteroatom_count_vector(right).cmp(&p46_heteroatom_count_vector(left))
        }
        P46PrincipalChainCriterion::GreaterMultipleBondsThenDoubleBonds => right
            .multiple_bonds
            .cmp(&left.multiple_bonds)
            .then_with(|| right.double_bonds.cmp(&left.double_bonds)),
        P46PrincipalChainCriterion::GreaterNonstandardBondingAtomsThenHigherBondingNumber => right
            .nonstandard_bonding_atoms
            .len()
            .cmp(&left.nonstandard_bonding_atoms.len())
            .then_with(|| compare_p46_nonstandard_bonding_number_counts(left, right)),
        P46PrincipalChainCriterion::LowestHeteroatomLocantsMethod2Only => {
            if p46_method2_only(left) && p46_method2_only(right) {
                lower_set(
                    &p46_heteroatom_locants(left),
                    &p46_heteroatom_locants(right),
                )
            } else {
                Ordering::Equal
            }
        }
        P46PrincipalChainCriterion::LowestSeniorHeteroatomLocantsMethod2Only => {
            if p46_method2_only(left) && p46_method2_only(right) {
                p46_heteroatom_locants_by_order(left).cmp(&p46_heteroatom_locants_by_order(right))
            } else {
                Ordering::Equal
            }
        }
        P46PrincipalChainCriterion::LowestFreeValenceLocantsYlYlideneYlidyne => [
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
        P46PrincipalChainCriterion::LowestMultipleBondLocantsThenDoubleBondLocants => {
            lower_set(&left.multiple_bond_locants, &right.multiple_bond_locants)
                .then_with(|| lower_set(&left.double_bond_locants, &right.double_bond_locants))
        }
        P46PrincipalChainCriterion::LowestNonstandardBondingAtomLocantsThenHigherBondingNumber => {
            lower_set(
                &p46_nonstandard_locants(left),
                &p46_nonstandard_locants(right),
            )
            .then_with(|| {
                p46_nonstandard_bonding_at_locants(left)
                    .cmp(&p46_nonstandard_bonding_at_locants(right))
            })
        }
        P46PrincipalChainCriterion::GreatestSubstituentCount => {
            right.substituents.len().cmp(&left.substituents.len())
        }
        P46PrincipalChainCriterion::GreatestHighestBondingNumberSubstituentCount => {
            let Some(bonding_number) = p46_highest_substituent_bonding_number(left, right) else {
                return Ordering::Equal;
            };
            let count = |profile: &P46PrincipalSubstituentChainProfile| {
                profile
                    .high_bonding_number_substituents
                    .iter()
                    .filter(|substituent| substituent.bonding_number == bonding_number)
                    .count()
            };
            count(right).cmp(&count(left))
        }
        P46PrincipalChainCriterion::LowestHighestBondingNumberSubstituentLocantsMethod2Only => {
            if !(p46_method2_only(left) && p46_method2_only(right)) {
                Ordering::Equal
            } else if let Some(bonding_number) = p46_highest_substituent_bonding_number(left, right)
            {
                p46_high_bonding_substituent_locants(left, bonding_number)
                    .cmp(&p46_high_bonding_substituent_locants(right, bonding_number))
            } else {
                Ordering::Equal
            }
        }
        P46PrincipalChainCriterion::LowestSubstituentLocants => lower_set(
            &substituent_locants(&left.substituents),
            &substituent_locants(&right.substituents),
        ),
        P46PrincipalChainCriterion::LowestLocantsForAlphabeticallyEarlierSubstituents => {
            alphabetized_substituent_locants(&left.substituents)
                .cmp(&alphabetized_substituent_locants(&right.substituents))
        }
        P46PrincipalChainCriterion::GreaterIsotopicallyModifiedAtomCount => {
            // P-46.2.1 concerns isotopically modified atoms *in the
            // principal substituent chain*. Modified atoms/groups in a
            // substituent attached to that chain are deliberately deferred
            // to the final alternative in P-46.2.2.
            let chain_atom_count = |profile: &P46PrincipalSubstituentChainProfile| {
                profile
                    .isotopic_units
                    .iter()
                    .filter(|unit| unit.modified_substituent_group.is_none())
                    .count()
            };
            chain_atom_count(right).cmp(&chain_atom_count(left))
        }
        P46PrincipalChainCriterion::GreaterHigherMassNumberOrModifiedSubstituentCount => {
            compare_p46_isotope_mass_counts(left, right)
        }
        P46PrincipalChainCriterion::LowestIsotopicallyModifiedLocants => {
            // P-14.4(i), PDF pp. 74-75, applied after the P-46.2
            // principal-chain content criteria: equivalent numberings give
            // the lowest locants to all modified atoms/groups, then to the
            // nuclide of higher atomic number, then to the higher mass number.
            compare_p46_isotope_numbering(left, right)
        }
        P46PrincipalChainCriterion::GreaterZDoubleBondCount => {
            right.z_double_bonds.cmp(&left.z_double_bonds)
        }
        P46PrincipalChainCriterion::GreaterRChiralityCenterCount => {
            right.r_chirality_centers.cmp(&left.r_chirality_centers)
        }
    }
}

pub fn select_p46_principal_chain<'a>(
    candidates: &'a [P46PrincipalSubstituentChainProfile],
    criteria: &[P46PrincipalChainCriterion],
) -> Result<&'a P46PrincipalSubstituentChainProfile, String> {
    if candidates.is_empty() || criteria.is_empty() {
        return Err(
            "P-46 principal substituent-chain selection needs candidates and criteria".into(),
        );
    }
    for candidate in candidates {
        validate_p46_principal_chain_profile(candidate)?;
    }
    let mut survivors = candidates.iter().collect::<Vec<_>>();
    for criterion in criteria {
        let best = survivors
            .iter()
            .copied()
            .min_by(|a, b| compare_p46_principal_chain_profiles(a, b, *criterion))
            .expect("nonempty");
        survivors.retain(|candidate| {
            compare_p46_principal_chain_profiles(candidate, best, *criterion).is_eq()
        });
        if survivors.len() == 1 {
            return Ok(survivors[0]);
        }
    }
    Err("P-46 criteria leave equivalent principal chains; no spelling-based criterion is authorized".into())
}

fn validate_p46_principal_chain_profile(
    profile: &P46PrincipalSubstituentChainProfile,
) -> Result<(), String> {
    // P-46.0/P-46.1: every recorded locant belongs to the candidate
    // principal chain and is one-based. A malformed profile must not acquire
    // seniority merely because zero sorts before a source-valid locant.
    if profile.name.trim().is_empty() || profile.skeletal_atoms == 0 {
        return Err("P-46 principal chain requires a name and at least one skeletal atom".into());
    }
    let valid_locant = |locant: usize| (1..=profile.skeletal_atoms).contains(&locant);
    if profile
        .heteroatoms
        .iter()
        .any(|atom| !valid_locant(atom.locant) || p46_heteroatom_rank(atom.atomic_number).is_none())
        || {
            let locants = profile
                .heteroatoms
                .iter()
                .map(|atom| atom.locant)
                .collect::<std::collections::HashSet<_>>();
            locants.len() != profile.heteroatoms.len()
        }
    {
        return Err("P-46 heteroatom entries need supported atoms at valid chain locants".into());
    }
    if profile.multiple_bonds != profile.multiple_bond_locants.len()
        || profile.double_bonds != profile.double_bond_locants.len()
        || profile.double_bonds > profile.multiple_bonds
        || profile
            .multiple_bond_locants
            .iter()
            .chain(&profile.double_bond_locants)
            .any(|locant| *locant == 0 || *locant >= profile.skeletal_atoms)
        || {
            let locants = profile
                .multiple_bond_locants
                .iter()
                .copied()
                .collect::<std::collections::HashSet<_>>();
            locants.len() != profile.multiple_bond_locants.len()
        }
        || profile
            .double_bond_locants
            .iter()
            .any(|locant| !profile.multiple_bond_locants.contains(locant))
    {
        return Err("P-46 multiple-bond counts and chain locants are inconsistent".into());
    }
    if profile.free_valences.is_empty()
        || profile
            .free_valences
            .iter()
            .any(|site| !valid_locant(site.locant))
    {
        return Err(
            "P-46 principal substituent chains require free valences at valid chain locants".into(),
        );
    }
    if profile.method == P46SubstituentMethod::AlkylMethod1
        && profile.free_valences.iter().any(|site| site.locant != 1)
    {
        // P-46.0 defines method (1) through alkyl groups, whose suffix free
        // valence is at position 1. Method (2) alkanyl groups supply the
        // alternative nonterminal locants.
        return Err("P-46 method (1) requires every suffix free valence at locant 1".into());
    }
    if profile.method == P46SubstituentMethod::AlkanylMethod2
        && profile
            .free_valences
            .iter()
            .any(|site| matches!(site.order, FreeValenceOrder::Triple))
    {
        // P-46.0, PDF p. 420: method (2) defines `yl` and `ylidene`, not
        // `ylidyne`. The statement that a *simple* alkanyl group excludes
        // position 1 must not reject printed compound method-(2) names such
        // as the heteroacyclic `...decan-1-yl` examples in P-46.1.1.
        return Err("P-46 method (2) does not define an ylidyne free valence".into());
    }
    if profile
        .nonstandard_bonding_atoms
        .iter()
        .chain(&profile.high_bonding_number_substituents)
        .any(|atom| !valid_locant(atom.locant) || atom.bonding_number == 0)
        || profile.substituents.iter().any(|substituent| {
            substituent.name.trim().is_empty() || !valid_locant(substituent.locant)
        })
    {
        return Err("P-46 bonding-number and substituent entries need valid chain locants".into());
    }
    if profile.isotopic_units.iter().any(|unit| {
        !valid_locant(unit.locant)
            || unit.mass_number == 0
            || unit.atomic_number == 0
            || unit.modified_substituent_group == Some(0)
    }) {
        return Err("P-46 isotope entries require chain locants and nuclide identifiers".into());
    }
    if profile.z_double_bonds > profile.double_bonds
        || profile.r_chirality_centers > profile.skeletal_atoms
    {
        return Err("P-46 stereogenic counts exceed the candidate chain".into());
    }
    Ok(())
}

pub fn select_p46_preferred_principal_chain(
    candidates: &[P46PrincipalSubstituentChainProfile],
) -> Result<&P46PrincipalSubstituentChainProfile, String> {
    // P-46.1-.3: public preferred-chain selection always exhausts the
    // complete source order. Callers that need one comparator for an
    // explanatory trace can still use `compare_p46_principal_chain_profiles`.
    select_p46_principal_chain(candidates, P46_PRINCIPAL_CHAIN_CRITERIA)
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
        // P-44.1.1: the senior parent maximizes occurrences of the principal characteristic group
        // or senior parent hydride before later tie-breakers such as suffix locants.
        ParentCriterion::PrincipalGroups => right.principal_groups.cmp(&left.principal_groups),
        // P-44.1.2.2: when the relevant class is the same and a ring competes with a chain, the
        // preferred method gives the ring/ring system seniority; contextual chain names remain
        // possible as nonpreferred alternatives.
        ParentCriterion::Rings => right.rings.cmp(&left.rings),
        ParentCriterion::SkeletalAtoms => right.skeletal_atoms.cmp(&left.skeletal_atoms),
        ParentCriterion::Heteroatoms => right.heteroatoms.len().cmp(&left.heteroatoms.len()),
        // P-44.1.2: senior atoms use the P-41 class order, and a single senior atom is enough to
        // give seniority when the parent choice is between atoms/classes.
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
    // P-44.0: parent-structure selection is an ordered seniority cascade: classes first, then ring
    // and chain-specific rules, then criteria common to rings and chains. The caller supplies the
    // relevant section-specific criterion sequence; this helper applies it without averaging ties.
    if candidates.is_empty() || criteria.is_empty() {
        return Err("parent selection needs candidates and criteria".into());
    }
    for candidate in candidates {
        let locants_are_positive = candidate
            .indicated_hydrogen_locants
            .iter()
            .chain(&candidate.replacement_locants)
            .chain(&candidate.suffix_locants)
            .chain(&candidate.attachment_locants)
            .chain(&candidate.unsaturation_locants)
            .chain(&candidate.isotope_locants)
            .all(|locant| *locant > 0);
        if candidate.name.trim().is_empty()
            || candidate.skeletal_atoms == 0
            || candidate.heteroatoms.len() > candidate.skeletal_atoms
            || !locants_are_positive
        {
            return Err(
                "P-44 parent candidates require a name, skeletal scope, and positive locants"
                    .into(),
            );
        }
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
    Err(
        "P-44 parent criteria leave equivalent structures; continue with the applicable later rule"
            .into(),
    )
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
    if candidates.is_empty() {
        return Err("preferred-name candidates are empty".into());
    }
    if candidates
        .iter()
        .any(|candidate| candidate.name.trim().is_empty())
    {
        return Err("preferred-name candidates require a name".into());
    }
    let mut survivors = candidates.iter().collect::<Vec<_>>();
    let comparisons: [fn(&PreferredNameCandidate, &PreferredNameCandidate) -> Ordering; 3] = [
        |left: &PreferredNameCandidate, right: &PreferredNameCandidate| {
            left.method.cmp(&right.method)
        },
        |left: &PreferredNameCandidate, right: &PreferredNameCandidate| {
            lower_set(&left.isotopic_locants, &right.isotopic_locants)
        },
        |left: &PreferredNameCandidate, right: &PreferredNameCandidate| {
            left.stereodescriptors.cmp(&right.stereodescriptors)
        },
    ];
    for compare in comparisons {
        let best = survivors
            .iter()
            .copied()
            .min_by(|left, right| compare(left, right))
            .expect("nonempty");
        survivors.retain(|candidate| compare(candidate, best).is_eq());
        if survivors.len() == 1 {
            return Ok(survivors[0]);
        }
    }
    Err(
        "preferred-name criteria leave equivalent candidates; raw name spelling is not an authorized tie-break"
            .into(),
    )
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NameConstructionPlan {
    /// When present, atom-mapped structure is authoritative; lexical fields are legacy display hints.
    pub structure: Option<super::plan::MappedNamePlan>,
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
        if let Some(structure) = &self.structure {
            return structure
                .render()
                .map(|result| result.name)
                .map_err(|e| format!("{e:?}"));
        }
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
            structure: None,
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
