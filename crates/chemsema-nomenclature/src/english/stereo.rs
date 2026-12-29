use std::cmp::Ordering;
use std::collections::{BTreeSet, HashMap};

use crate::english::{
    name_oxygen_compound, name_p61_prefix_compound, name_p62_amine, parse_preferred_hydrocarbon_name,
    parse_oxygen_name, parse_p29_acyclic_prefix, parse_p61_prefix_name, parse_p62_amine,
};
use crate::graph::{
    BondKind, ChemicalGraphV1, ConformationDescriptorV1, DoubleBondRelationV1,
    ExtendedStereoClassV1, GraphAssumptionV1, StereoCarrierV1, StereoElementV1, StereoReferenceV1,
    TetrahedralParityV1, UnspecifiedStereoDescriptorV1,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

pub(crate) const P9_BASE_SELECTION_ASSUMPTION: &str = "iupac-p9-preserve-stereo-for-base-selection";

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StereochemicalNameParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum P9StereoSectionRule {
    ScopeAndDescriptorPlacement,
    CipStereogenicUnits,
    CipSequenceRules,
    AbsoluteRelativeAndRacemate,
    NoncarbonAndNontetrahedralCenters,
    SpecializedRingSystemStereo,
    Conformation,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P9StereoRuleAnalysis {
    pub section: String,
    pub rule: P9StereoSectionRule,
    pub graph_semantics: &'static str,
    pub evidence_gate: &'static str,
}

#[derive(Debug, Clone, PartialEq, Eq)]
enum StereoDescriptor {
    Tetrahedral {
        locant: Option<usize>,
        descriptor: RsDescriptor,
    },
    DoubleBond {
        locant: Option<usize>,
        descriptor: EzDescriptor,
    },
    Extended {
        class: ExtendedStereoClassV1,
        descriptor: String,
    },
    Conformation {
        descriptor: ConformationDescriptorV1,
    },
    Unspecified {
        locant: Option<usize>,
        descriptor: UnspecifiedStereoDescriptorV1,
    },
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum RsDescriptor {
    R,
    S,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum EzDescriptor {
    E,
    Z,
}

const RACEMATE_ASSUMPTION: &str = "iupac-p9-racemate";
const RELATIVE_CONFIGURATION_ASSUMPTION: &str = "iupac-p9-relative-configuration";
const AMBO_ASSUMPTION: &str = "iupac-p9-ambo";

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum P9121DescriptorSystem {
    CipPreferred,
    GeneralNomenclature,
    SubstitutivePreferred,
    SubstitutiveGeneral,
    NaturalProduct,
    UnknownOrUnspecified,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum P9121XiReplacementClass {
    NotXi,
    ReplacesNoncapitalizedCip,
    ReplacesCapitalizedCip,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P9121RecommendedStereodescriptor {
    pub symbol: &'static str,
    pub system: P9121DescriptorSystem,
    pub preferred_pin: bool,
    pub reflection_variant: Option<bool>,
    pub xi_replacement: P9121XiReplacementClass,
    pub scope_note: &'static str,
}

pub const P9121_RECOMMENDED_STEREODESCRIPTORS: &[P9121RecommendedStereodescriptor] = &[
    P9121RecommendedStereodescriptor {
        symbol: "R",
        system: P9121DescriptorSystem::CipPreferred,
        preferred_pin: true,
        reflection_variant: Some(true),
        xi_replacement: P9121XiReplacementClass::ReplacesCapitalizedCip,
        scope_note: "absolute tetracoordinate chirality center",
    },
    P9121RecommendedStereodescriptor {
        symbol: "S",
        system: P9121DescriptorSystem::CipPreferred,
        preferred_pin: true,
        reflection_variant: Some(true),
        xi_replacement: P9121XiReplacementClass::ReplacesCapitalizedCip,
        scope_note: "absolute tetracoordinate chirality center",
    },
    P9121RecommendedStereodescriptor {
        symbol: "r",
        system: P9121DescriptorSystem::CipPreferred,
        preferred_pin: true,
        reflection_variant: Some(false),
        xi_replacement: P9121XiReplacementClass::ReplacesNoncapitalizedCip,
        scope_note: "absolute pseudoasymmetric center",
    },
    P9121RecommendedStereodescriptor {
        symbol: "s",
        system: P9121DescriptorSystem::CipPreferred,
        preferred_pin: true,
        reflection_variant: Some(false),
        xi_replacement: P9121XiReplacementClass::ReplacesNoncapitalizedCip,
        scope_note: "absolute pseudoasymmetric center",
    },
    P9121RecommendedStereodescriptor {
        symbol: "M",
        system: P9121DescriptorSystem::CipPreferred,
        preferred_pin: true,
        reflection_variant: Some(true),
        xi_replacement: P9121XiReplacementClass::ReplacesCapitalizedCip,
        scope_note: "absolute axial or planar helicity",
    },
    P9121RecommendedStereodescriptor {
        symbol: "P",
        system: P9121DescriptorSystem::CipPreferred,
        preferred_pin: true,
        reflection_variant: Some(true),
        xi_replacement: P9121XiReplacementClass::ReplacesCapitalizedCip,
        scope_note: "absolute axial or planar helicity",
    },
    P9121RecommendedStereodescriptor {
        symbol: "m",
        system: P9121DescriptorSystem::CipPreferred,
        preferred_pin: true,
        reflection_variant: Some(false),
        xi_replacement: P9121XiReplacementClass::ReplacesNoncapitalizedCip,
        scope_note: "pseudoasymmetric axial or planar helicity",
    },
    P9121RecommendedStereodescriptor {
        symbol: "p",
        system: P9121DescriptorSystem::CipPreferred,
        preferred_pin: true,
        reflection_variant: Some(false),
        xi_replacement: P9121XiReplacementClass::ReplacesNoncapitalizedCip,
        scope_note: "pseudoasymmetric axial or planar helicity",
    },
    P9121RecommendedStereodescriptor {
        symbol: "seqCis",
        system: P9121DescriptorSystem::CipPreferred,
        preferred_pin: true,
        reflection_variant: Some(true),
        xi_replacement: P9121XiReplacementClass::ReplacesCapitalizedCip,
        scope_note: "enantiomorphic double bond",
    },
    P9121RecommendedStereodescriptor {
        symbol: "seqTrans",
        system: P9121DescriptorSystem::CipPreferred,
        preferred_pin: true,
        reflection_variant: Some(true),
        xi_replacement: P9121XiReplacementClass::ReplacesCapitalizedCip,
        scope_note: "enantiomorphic double bond",
    },
    P9121RecommendedStereodescriptor {
        symbol: "rel",
        system: P9121DescriptorSystem::GeneralNomenclature,
        preferred_pin: true,
        reflection_variant: None,
        xi_replacement: P9121XiReplacementClass::NotXi,
        scope_note: "relative configuration with R or S",
    },
    P9121RecommendedStereodescriptor {
        symbol: "rac",
        system: P9121DescriptorSystem::GeneralNomenclature,
        preferred_pin: true,
        reflection_variant: None,
        xi_replacement: P9121XiReplacementClass::NotXi,
        scope_note: "racemate descriptor preferred to RS/SR spelling",
    },
    P9121RecommendedStereodescriptor {
        symbol: "Ra",
        system: P9121DescriptorSystem::GeneralNomenclature,
        preferred_pin: false,
        reflection_variant: Some(true),
        xi_replacement: P9121XiReplacementClass::NotXi,
        scope_note: "general axial chirality descriptor",
    },
    P9121RecommendedStereodescriptor {
        symbol: "Sa",
        system: P9121DescriptorSystem::GeneralNomenclature,
        preferred_pin: false,
        reflection_variant: Some(true),
        xi_replacement: P9121XiReplacementClass::NotXi,
        scope_note: "general axial chirality descriptor",
    },
    P9121RecommendedStereodescriptor {
        symbol: "Rp",
        system: P9121DescriptorSystem::GeneralNomenclature,
        preferred_pin: false,
        reflection_variant: Some(true),
        xi_replacement: P9121XiReplacementClass::NotXi,
        scope_note: "general planar chirality descriptor",
    },
    P9121RecommendedStereodescriptor {
        symbol: "Sp",
        system: P9121DescriptorSystem::GeneralNomenclature,
        preferred_pin: false,
        reflection_variant: Some(true),
        xi_replacement: P9121XiReplacementClass::NotXi,
        scope_note: "general planar chirality descriptor",
    },
    P9121RecommendedStereodescriptor {
        symbol: "ra",
        system: P9121DescriptorSystem::GeneralNomenclature,
        preferred_pin: false,
        reflection_variant: Some(false),
        xi_replacement: P9121XiReplacementClass::NotXi,
        scope_note: "general pseudoasymmetric axis descriptor",
    },
    P9121RecommendedStereodescriptor {
        symbol: "sa",
        system: P9121DescriptorSystem::GeneralNomenclature,
        preferred_pin: false,
        reflection_variant: Some(false),
        xi_replacement: P9121XiReplacementClass::NotXi,
        scope_note: "general pseudoasymmetric axis descriptor",
    },
    P9121RecommendedStereodescriptor {
        symbol: "rp",
        system: P9121DescriptorSystem::GeneralNomenclature,
        preferred_pin: false,
        reflection_variant: Some(false),
        xi_replacement: P9121XiReplacementClass::NotXi,
        scope_note: "general pseudoasymmetric plane descriptor",
    },
    P9121RecommendedStereodescriptor {
        symbol: "sp",
        system: P9121DescriptorSystem::GeneralNomenclature,
        preferred_pin: false,
        reflection_variant: Some(false),
        xi_replacement: P9121XiReplacementClass::NotXi,
        scope_note: "general pseudoasymmetric plane descriptor",
    },
    P9121RecommendedStereodescriptor {
        symbol: "E",
        system: P9121DescriptorSystem::SubstitutivePreferred,
        preferred_pin: true,
        reflection_variant: Some(false),
        xi_replacement: P9121XiReplacementClass::ReplacesCapitalizedCip,
        scope_note: "diastereomorphic alkene, cumulene, oxime, or related double bond",
    },
    P9121RecommendedStereodescriptor {
        symbol: "Z",
        system: P9121DescriptorSystem::SubstitutivePreferred,
        preferred_pin: true,
        reflection_variant: Some(false),
        xi_replacement: P9121XiReplacementClass::ReplacesCapitalizedCip,
        scope_note: "diastereomorphic alkene, cumulene, oxime, or related double bond",
    },
    P9121RecommendedStereodescriptor {
        symbol: "A",
        system: P9121DescriptorSystem::SubstitutivePreferred,
        preferred_pin: true,
        reflection_variant: Some(true),
        xi_replacement: P9121XiReplacementClass::NotXi,
        scope_note: "pentacoordinate or hexacoordinate stereogenic center",
    },
    P9121RecommendedStereodescriptor {
        symbol: "C",
        system: P9121DescriptorSystem::SubstitutivePreferred,
        preferred_pin: true,
        reflection_variant: Some(true),
        xi_replacement: P9121XiReplacementClass::NotXi,
        scope_note: "pentacoordinate or hexacoordinate stereogenic center",
    },
    P9121RecommendedStereodescriptor {
        symbol: "cis",
        system: P9121DescriptorSystem::SubstitutiveGeneral,
        preferred_pin: false,
        reflection_variant: None,
        xi_replacement: P9121XiReplacementClass::NotXi,
        scope_note: "general double-bond or alicyclic relative configuration",
    },
    P9121RecommendedStereodescriptor {
        symbol: "trans",
        system: P9121DescriptorSystem::SubstitutiveGeneral,
        preferred_pin: false,
        reflection_variant: None,
        xi_replacement: P9121XiReplacementClass::NotXi,
        scope_note: "general double-bond or alicyclic relative configuration",
    },
    P9121RecommendedStereodescriptor {
        symbol: "endo",
        system: P9121DescriptorSystem::SubstitutiveGeneral,
        preferred_pin: false,
        reflection_variant: None,
        xi_replacement: P9121XiReplacementClass::NotXi,
        scope_note: "selected von Baeyer relative configuration",
    },
    P9121RecommendedStereodescriptor {
        symbol: "exo",
        system: P9121DescriptorSystem::SubstitutiveGeneral,
        preferred_pin: false,
        reflection_variant: None,
        xi_replacement: P9121XiReplacementClass::NotXi,
        scope_note: "selected von Baeyer relative configuration",
    },
    P9121RecommendedStereodescriptor {
        symbol: "syn",
        system: P9121DescriptorSystem::SubstitutiveGeneral,
        preferred_pin: false,
        reflection_variant: None,
        xi_replacement: P9121XiReplacementClass::NotXi,
        scope_note: "selected von Baeyer relative configuration",
    },
    P9121RecommendedStereodescriptor {
        symbol: "anti",
        system: P9121DescriptorSystem::SubstitutiveGeneral,
        preferred_pin: false,
        reflection_variant: None,
        xi_replacement: P9121XiReplacementClass::NotXi,
        scope_note: "selected von Baeyer relative configuration",
    },
    P9121RecommendedStereodescriptor {
        symbol: "D",
        system: P9121DescriptorSystem::NaturalProduct,
        preferred_pin: false,
        reflection_variant: None,
        xi_replacement: P9121XiReplacementClass::NotXi,
        scope_note: "carbohydrates, amino acids, peptides, and cyclitols",
    },
    P9121RecommendedStereodescriptor {
        symbol: "L",
        system: P9121DescriptorSystem::NaturalProduct,
        preferred_pin: false,
        reflection_variant: None,
        xi_replacement: P9121XiReplacementClass::NotXi,
        scope_note: "carbohydrates, amino acids, peptides, and cyclitols",
    },
    P9121RecommendedStereodescriptor {
        symbol: "erythro",
        system: P9121DescriptorSystem::NaturalProduct,
        preferred_pin: false,
        reflection_variant: None,
        xi_replacement: P9121XiReplacementClass::NotXi,
        scope_note: "carbohydrate systematic nomenclature",
    },
    P9121RecommendedStereodescriptor {
        symbol: "threo",
        system: P9121DescriptorSystem::NaturalProduct,
        preferred_pin: false,
        reflection_variant: None,
        xi_replacement: P9121XiReplacementClass::NotXi,
        scope_note: "carbohydrate systematic nomenclature",
    },
    P9121RecommendedStereodescriptor {
        symbol: "α",
        system: P9121DescriptorSystem::NaturalProduct,
        preferred_pin: false,
        reflection_variant: None,
        xi_replacement: P9121XiReplacementClass::NotXi,
        scope_note: "natural product absolute configuration",
    },
    P9121RecommendedStereodescriptor {
        symbol: "β",
        system: P9121DescriptorSystem::NaturalProduct,
        preferred_pin: false,
        reflection_variant: None,
        xi_replacement: P9121XiReplacementClass::NotXi,
        scope_note: "natural product absolute configuration",
    },
    P9121RecommendedStereodescriptor {
        symbol: "all-E",
        system: P9121DescriptorSystem::NaturalProduct,
        preferred_pin: false,
        reflection_variant: None,
        xi_replacement: P9121XiReplacementClass::NotXi,
        scope_note: "carotenoids and related natural products",
    },
    P9121RecommendedStereodescriptor {
        symbol: "all-trans",
        system: P9121DescriptorSystem::NaturalProduct,
        preferred_pin: false,
        reflection_variant: None,
        xi_replacement: P9121XiReplacementClass::NotXi,
        scope_note: "carotenoids and related natural products",
    },
    P9121RecommendedStereodescriptor {
        symbol: "meso",
        system: P9121DescriptorSystem::NaturalProduct,
        preferred_pin: false,
        reflection_variant: None,
        xi_replacement: P9121XiReplacementClass::NotXi,
        scope_note: "symmetrical optically inactive carbohydrate cases",
    },
    P9121RecommendedStereodescriptor {
        symbol: "ambo",
        system: P9121DescriptorSystem::NaturalProduct,
        preferred_pin: false,
        reflection_variant: None,
        xi_replacement: P9121XiReplacementClass::NotXi,
        scope_note: "diastereoisomer formation in natural-product related contexts",
    },
    P9121RecommendedStereodescriptor {
        symbol: "ξ",
        system: P9121DescriptorSystem::UnknownOrUnspecified,
        preferred_pin: true,
        reflection_variant: Some(false),
        xi_replacement: P9121XiReplacementClass::ReplacesNoncapitalizedCip,
        scope_note: "unknown or deliberately unspecified noncapitalized CIP descriptor",
    },
    P9121RecommendedStereodescriptor {
        symbol: "Ξ",
        system: P9121DescriptorSystem::UnknownOrUnspecified,
        preferred_pin: true,
        reflection_variant: Some(true),
        xi_replacement: P9121XiReplacementClass::ReplacesCapitalizedCip,
        scope_note: "unknown or deliberately unspecified capitalized CIP descriptor",
    },
];

pub fn p_91_2_1_recommended_stereodescriptors() -> &'static [P9121RecommendedStereodescriptor] {
    P9121_RECOMMENDED_STEREODESCRIPTORS
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P9122RingStereoContext {
    SimpleAlicyclic {
        ring_size: usize,
        double_bond_count: usize,
    },
    VonBaeyer,
    Spiro,
    Fused,
    Cyclophane {
        node_count: usize,
    },
    IdenticalRingAssembly,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P9122DoubleBondDescriptorPolicy {
    Omit,
    Required,
    ReferToSpecializedRingRule(&'static str),
}

pub fn p_91_2_2_double_bond_descriptor_policy(
    context: P9122RingStereoContext,
) -> P9122DoubleBondDescriptorPolicy {
    match context {
        P9122RingStereoContext::SimpleAlicyclic {
            ring_size: 3..=7, ..
        } => P9122DoubleBondDescriptorPolicy::Omit,
        P9122RingStereoContext::SimpleAlicyclic {
            ring_size: 8,
            double_bond_count: 1,
        } => P9122DoubleBondDescriptorPolicy::Required,
        P9122RingStereoContext::SimpleAlicyclic {
            ring_size: 8,
            double_bond_count: 2..=4,
        } => P9122DoubleBondDescriptorPolicy::Omit,
        P9122RingStereoContext::SimpleAlicyclic { ring_size: 9.., .. } => {
            P9122DoubleBondDescriptorPolicy::Required
        }
        P9122RingStereoContext::SimpleAlicyclic { .. } => P9122DoubleBondDescriptorPolicy::Required,
        P9122RingStereoContext::VonBaeyer => {
            P9122DoubleBondDescriptorPolicy::ReferToSpecializedRingRule("P-93.5.2.3")
        }
        P9122RingStereoContext::Spiro => {
            P9122DoubleBondDescriptorPolicy::ReferToSpecializedRingRule("P-93.5.3.3")
        }
        P9122RingStereoContext::Fused => {
            P9122DoubleBondDescriptorPolicy::ReferToSpecializedRingRule("P-93.5.4")
        }
        P9122RingStereoContext::Cyclophane { node_count: 0..=7 } => {
            P9122DoubleBondDescriptorPolicy::Omit
        }
        P9122RingStereoContext::Cyclophane { node_count: 8.. } => {
            P9122DoubleBondDescriptorPolicy::ReferToSpecializedRingRule("P-93.5.5.3")
        }
        P9122RingStereoContext::IdenticalRingAssembly => {
            P9122DoubleBondDescriptorPolicy::ReferToSpecializedRingRule("P-93.5.7.3")
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P913DescriptorPlacement {
    pub target: P913DescriptorTarget,
    pub parenthesized: bool,
    pub followed_by_hyphen: bool,
    pub locants_in_increasing_order: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P913DescriptorTarget {
    CompleteName,
    SubstituentPrefix,
}

pub fn p_91_3_descriptor_placement(
    target: P913DescriptorTarget,
    locants: &[usize],
) -> P913DescriptorPlacement {
    P913DescriptorPlacement {
        target,
        parenthesized: true,
        followed_by_hyphen: true,
        locants_in_increasing_order: locants.windows(2).all(|pair| pair[0] <= pair[1]),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P9211StereogenicUnitKind {
    ChiralityCenter,
    ChiralityAxis,
    ChiralityPlane,
    PseudoasymmetricCenter,
    PseudoasymmetricAxis,
    PseudoasymmetricPlane,
    CisTransDoubleBond,
    EnantiomorphicDoubleBond,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P9211StereogenicUnitDefinition {
    pub kind: P9211StereogenicUnitKind,
    pub descriptor_family: &'static [&'static str],
    pub graph_carrier: &'static str,
}

const P9211_STEREOGENIC_UNIT_DEFINITIONS: &[P9211StereogenicUnitDefinition] = &[
    P9211StereogenicUnitDefinition {
        kind: P9211StereogenicUnitKind::ChiralityCenter,
        descriptor_family: &["R", "S"],
        graph_carrier: "StereoElementV1::Tetrahedral",
    },
    P9211StereogenicUnitDefinition {
        kind: P9211StereogenicUnitKind::ChiralityAxis,
        descriptor_family: &["M", "P", "Ra", "Sa"],
        graph_carrier: "StereoElementV1::Extended",
    },
    P9211StereogenicUnitDefinition {
        kind: P9211StereogenicUnitKind::ChiralityPlane,
        descriptor_family: &["M", "P", "Rp", "Sp"],
        graph_carrier: "StereoElementV1::Extended",
    },
    P9211StereogenicUnitDefinition {
        kind: P9211StereogenicUnitKind::PseudoasymmetricCenter,
        descriptor_family: &["r", "s"],
        graph_carrier: "StereoElementV1::Tetrahedral",
    },
    P9211StereogenicUnitDefinition {
        kind: P9211StereogenicUnitKind::PseudoasymmetricAxis,
        descriptor_family: &["m", "p", "ra", "sa"],
        graph_carrier: "StereoElementV1::Extended",
    },
    P9211StereogenicUnitDefinition {
        kind: P9211StereogenicUnitKind::PseudoasymmetricPlane,
        descriptor_family: &["m", "p", "rp", "sp"],
        graph_carrier: "StereoElementV1::Extended",
    },
    P9211StereogenicUnitDefinition {
        kind: P9211StereogenicUnitKind::CisTransDoubleBond,
        descriptor_family: &["E", "Z"],
        graph_carrier: "StereoElementV1::DoubleBond",
    },
    P9211StereogenicUnitDefinition {
        kind: P9211StereogenicUnitKind::EnantiomorphicDoubleBond,
        descriptor_family: &["seqCis", "seqTrans"],
        graph_carrier: "StereoElementV1::Extended",
    },
];

pub fn p_92_1_1_stereogenic_unit_definitions() -> &'static [P9211StereogenicUnitDefinition] {
    P9211_STEREOGENIC_UNIT_DEFINITIONS
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P9212ConfigurationAssignmentPolicy {
    pub uses_stereogenic_unit_carriers: bool,
    pub assigns_descriptors_from_sequence_rules: bool,
    pub descriptor_is_part_of_name_not_graph_topology: bool,
}

pub fn p_92_1_2_configuration_assignment_policy() -> P9212ConfigurationAssignmentPolicy {
    P9212ConfigurationAssignmentPolicy {
        uses_stereogenic_unit_carriers: true,
        assigns_descriptors_from_sequence_rules: true,
        descriptor_is_part_of_name_not_graph_topology: true,
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P9213SequenceRuleKind {
    Rule1aAtomicNumber,
    Rule1bDuplicateAtom,
    Rule2AtomicMass,
    Rule3GeometricalDescriptor,
    Rule4aStereogenicUnitClass,
    Rule4bLikeUnlikeDescriptorPairs,
    Rule4cPseudoasymmetricDescriptorOrder,
    Rule5EnantiomorphicDescriptorOrder,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P9213SequenceRuleDefinition {
    pub kind: P9213SequenceRuleKind,
    pub sequence_rule: u8,
    pub reflection_invariant: bool,
    pub owning_leaf: &'static str,
    pub priority_summary: &'static str,
}

const P9213_SEQUENCE_RULE_DEFINITIONS: &[P9213SequenceRuleDefinition] = &[
    P9213SequenceRuleDefinition {
        kind: P9213SequenceRuleKind::Rule1aAtomicNumber,
        sequence_rule: 1,
        reflection_invariant: true,
        owning_leaf: "P-92.2.1",
        priority_summary: "higher atomic number precedes lower atomic number",
    },
    P9213SequenceRuleDefinition {
        kind: P9213SequenceRuleKind::Rule1bDuplicateAtom,
        sequence_rule: 1,
        reflection_invariant: true,
        owning_leaf: "P-92.2.2",
        priority_summary: "nearer duplicate atom node precedes farther duplicate atom node",
    },
    P9213SequenceRuleDefinition {
        kind: P9213SequenceRuleKind::Rule2AtomicMass,
        sequence_rule: 2,
        reflection_invariant: true,
        owning_leaf: "P-92.3",
        priority_summary: "higher atomic mass number precedes lower atomic mass number",
    },
    P9213SequenceRuleDefinition {
        kind: P9213SequenceRuleKind::Rule3GeometricalDescriptor,
        sequence_rule: 3,
        reflection_invariant: true,
        owning_leaf: "P-92.4.2",
        priority_summary: "seqCis/Z precedes seqTrans/E, both preceding nonstereogenic double bonds",
    },
    P9213SequenceRuleDefinition {
        kind: P9213SequenceRuleKind::Rule4aStereogenicUnitClass,
        sequence_rule: 4,
        reflection_invariant: true,
        owning_leaf: "P-92.5.1",
        priority_summary: "chiral stereogenic units precede pseudoasymmetric units, which precede nonstereogenic units",
    },
    P9213SequenceRuleDefinition {
        kind: P9213SequenceRuleKind::Rule4bLikeUnlikeDescriptorPairs,
        sequence_rule: 4,
        reflection_invariant: true,
        owning_leaf: "P-92.5.2",
        priority_summary: "like descriptor pairs precede unlike descriptor pairs",
    },
    P9213SequenceRuleDefinition {
        kind: P9213SequenceRuleKind::Rule4cPseudoasymmetricDescriptorOrder,
        sequence_rule: 4,
        reflection_invariant: true,
        owning_leaf: "P-92.5.3",
        priority_summary: "r precedes s, and m precedes p",
    },
    P9213SequenceRuleDefinition {
        kind: P9213SequenceRuleKind::Rule5EnantiomorphicDescriptorOrder,
        sequence_rule: 5,
        reflection_invariant: false,
        owning_leaf: "P-92.6",
        priority_summary: "R/M/seqCis precede S/P/seqTrans in enantiomorphic comparisons",
    },
];

pub fn p_92_1_3_sequence_rule_definitions() -> &'static [P9213SequenceRuleDefinition] {
    P9213_SEQUENCE_RULE_DEFINITIONS
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P9216SequenceRuleApplicationPolicy {
    pub uses_hierarchical_digraph: bool,
    pub applies_each_rule_exhaustively: bool,
    pub first_difference_locks_priority: bool,
    pub later_rules_do_not_change_established_priority: bool,
}

pub fn p_92_1_6_sequence_rule_application_policy() -> P9216SequenceRuleApplicationPolicy {
    P9216SequenceRuleApplicationPolicy {
        uses_hierarchical_digraph: true,
        applies_each_rule_exhaustively: true,
        first_difference_locks_priority: true,
        later_rules_do_not_change_established_priority: true,
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P9214DigraphDomain {
    AcyclicMolecule,
    DoubleOrTripleBond,
    SaturatedRingSystem,
    MancudeRingSystem,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P9214DigraphConstructionPolicy {
    pub domain: P9214DigraphDomain,
    pub creates_rooted_hierarchical_digraph: bool,
    pub uses_duplicate_nodes: bool,
    pub terminates_cycles_with_duplicate_atoms: bool,
}

pub fn p_92_1_4_digraph_construction_policy(
    domain: P9214DigraphDomain,
) -> P9214DigraphConstructionPolicy {
    P9214DigraphConstructionPolicy {
        domain,
        creates_rooted_hierarchical_digraph: true,
        uses_duplicate_nodes: matches!(
            domain,
            P9214DigraphDomain::DoubleOrTripleBond
                | P9214DigraphDomain::SaturatedRingSystem
                | P9214DigraphDomain::MancudeRingSystem
        ),
        terminates_cycles_with_duplicate_atoms: matches!(
            domain,
            P9214DigraphDomain::SaturatedRingSystem | P9214DigraphDomain::MancudeRingSystem
        ),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P9215HierarchicalDigraphExplorationPolicy {
    pub compare_sphere_by_sphere: bool,
    pub explore_lower_priority_branches_only_until_first_difference: bool,
    pub preserve_branch_hierarchy_after_reordering: bool,
}

pub fn p_92_1_5_hierarchical_digraph_exploration_policy()
-> P9215HierarchicalDigraphExplorationPolicy {
    P9215HierarchicalDigraphExplorationPolicy {
        compare_sphere_by_sphere: true,
        explore_lower_priority_branches_only_until_first_difference: true,
        preserve_branch_hierarchy_after_reordering: true,
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P92211ExplorationScope {
    SphereI,
    SpheresIAndII,
    BeyondSphereII,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P92211SaturatedRule1aPolicy {
    pub scope: P92211ExplorationScope,
    pub comparison_basis: &'static str,
    pub first_difference_decides: bool,
    pub lower_precedence_branches_ignored_after_decision: bool,
}

pub fn p_92_2_1_1_saturated_rule_1a_policy(
    scope: P92211ExplorationScope,
) -> P92211SaturatedRule1aPolicy {
    P92211SaturatedRule1aPolicy {
        scope,
        comparison_basis: "lexicographic CIP digraph spheres ranked by atomic number",
        first_difference_decides: true,
        lower_precedence_branches_ignored_after_decision: true,
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P92212MultipleBondDuplicatePolicy {
    pub bond_kind: BondKind,
    pub duplicate_atom_nodes: usize,
    pub duplicate_nodes_are_compared_in_the_next_sphere: bool,
}

pub fn p_92_2_1_2_multiple_bond_duplicate_policy(
    bond_kind: BondKind,
) -> P92212MultipleBondDuplicatePolicy {
    P92212MultipleBondDuplicatePolicy {
        bond_kind,
        duplicate_atom_nodes: bond_order_for_cip(bond_kind),
        duplicate_nodes_are_compared_in_the_next_sphere: matches!(
            bond_kind,
            BondKind::Double | BondKind::Triple | BondKind::Quadruple
        ),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P92213RingDuplicatePolicy {
    pub uses_duplicate_atoms_to_break_ring_cycles: bool,
    pub duplicated_ring_path_is_ranked_by_next_sphere: bool,
    pub nonduplicated_continuation_precedes_nothing: bool,
}

pub fn p_92_2_1_3_saturated_ring_duplicate_policy() -> P92213RingDuplicatePolicy {
    P92213RingDuplicatePolicy {
        uses_duplicate_atoms_to_break_ring_cycles: true,
        duplicated_ring_path_is_ranked_by_next_sphere: true,
        nonduplicated_continuation_precedes_nothing: true,
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P9222DuplicateAtomPriorityPolicy {
    pub nearer_duplicate_atom_precedes_farther_duplicate_atom: bool,
    pub applied_only_after_rule_1a_tie: bool,
}

pub fn p_92_2_2_duplicate_atom_priority_policy() -> P9222DuplicateAtomPriorityPolicy {
    P9222DuplicateAtomPriorityPolicy {
        nearer_duplicate_atom_precedes_farther_duplicate_atom: true,
        applied_only_after_rule_1a_tie: true,
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P923AtomicMassRulePolicy {
    pub higher_mass_number_precedes_lower: bool,
    pub stereochemical_affix_precedes_isotope_affix_at_same_position: bool,
}

pub fn p_92_3_atomic_mass_rule_policy() -> P923AtomicMassRulePolicy {
    P923AtomicMassRulePolicy {
        higher_mass_number_precedes_lower: true,
        stereochemical_affix_precedes_isotope_affix_at_same_position: true,
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P924DescriptorComparisonClass {
    SeqCisOrZ,
    SeqTransOrE,
    Nonstereogenic,
}

pub fn p_92_4_geometrical_descriptor_priority(descriptor: P924DescriptorComparisonClass) -> u8 {
    match descriptor {
        P924DescriptorComparisonClass::SeqCisOrZ => 3,
        P924DescriptorComparisonClass::SeqTransOrE => 2,
        P924DescriptorComparisonClass::Nonstereogenic => 1,
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P925UnitClass {
    Chiral,
    Pseudoasymmetric,
    Nonstereogenic,
}

pub fn p_92_5_1_stereogenic_unit_class_priority(unit: P925UnitClass) -> u8 {
    match unit {
        P925UnitClass::Chiral => 3,
        P925UnitClass::Pseudoasymmetric => 2,
        P925UnitClass::Nonstereogenic => 1,
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P925DescriptorPairClass {
    Like,
    Unlike,
}

pub fn p_92_5_2_descriptor_pair_priority(pair: P925DescriptorPairClass) -> u8 {
    match pair {
        P925DescriptorPairClass::Like => 2,
        P925DescriptorPairClass::Unlike => 1,
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P925PseudoasymmetricDescriptor {
    LowerR,
    LowerS,
    LowerM,
    LowerP,
}

pub fn p_92_5_3_pseudoasymmetric_descriptor_priority(
    descriptor: P925PseudoasymmetricDescriptor,
) -> u8 {
    match descriptor {
        P925PseudoasymmetricDescriptor::LowerR | P925PseudoasymmetricDescriptor::LowerM => 2,
        P925PseudoasymmetricDescriptor::LowerS | P925PseudoasymmetricDescriptor::LowerP => 1,
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P926EnantiomorphicDescriptor {
    UpperR,
    UpperS,
    UpperM,
    UpperP,
    SeqCis,
    SeqTrans,
}

pub fn p_92_6_enantiomorphic_descriptor_priority(descriptor: P926EnantiomorphicDescriptor) -> u8 {
    match descriptor {
        P926EnantiomorphicDescriptor::UpperR
        | P926EnantiomorphicDescriptor::UpperM
        | P926EnantiomorphicDescriptor::SeqCis => 2,
        P926EnantiomorphicDescriptor::UpperS
        | P926EnantiomorphicDescriptor::UpperP
        | P926EnantiomorphicDescriptor::SeqTrans => 1,
    }
}

pub fn p9_stereo_rule_for_section(section: &str) -> Result<P9StereoSectionRule, NamingFailure> {
    Ok(p9_stereo_rule_analysis(section)?.rule)
}

pub fn p9_stereo_rule_analysis(section: &str) -> Result<P9StereoRuleAnalysis, NamingFailure> {
    use P9StereoSectionRule::*;
    let rule = match section {
        "P-90" | "P-91.1" | "P-91.2.1" | "P-91.2.2" | "P-91.3" => ScopeAndDescriptorPlacement,
        "P-92.1.1" | "P-92.1.2" | "P-92.1.4.1" | "P-92.1.4.2" | "P-92.1.4.3" | "P-92.1.4.4"
        | "P-92.1.5" => CipStereogenicUnits,
        "P-92.1.3" | "P-92.1.6" | "P-92.2.1.1" | "P-92.2.1.2" | "P-92.2.1.3" | "P-92.2.2"
        | "P-92.3" | "P-92.4.1" | "P-92.4.2" | "P-92.5.1" | "P-92.5.2" | "P-92.5.3" | "P-92.6" => {
            CipSequenceRules
        }
        "P-93.0" | "P-93.1.1" | "P-93.1.2" | "P-93.1.3" | "P-93.1.4" | "P-93.4.1" | "P-93.4.2"
        | "P-93.6" => AbsoluteRelativeAndRacemate,
        "P-93.2.0" | "P-93.2.1" | "P-93.2.2" | "P-93.2.3" | "P-93.2.4" | "P-93.2.5"
        | "P-93.2.6" | "P-93.3.1" | "P-93.3.2" | "P-93.3.3.1" | "P-93.3.3.2" | "P-93.3.3.3"
        | "P-93.3.3.4" | "P-93.3.3.5" | "P-93.3.3.6" | "P-93.3.3.7" | "P-93.3.4.1"
        | "P-93.3.4.2" => NoncarbonAndNontetrahedralCenters,
        "P-93.5.0" | "P-93.5.1.1" | "P-93.5.1.2" | "P-93.5.1.3" | "P-93.5.1.4" | "P-93.5.2.1"
        | "P-93.5.2.2" | "P-93.5.2.3" | "P-93.5.3.1" | "P-93.5.3.2" | "P-93.5.3.3"
        | "P-93.5.3.4" | "P-93.5.3.5" | "P-93.5.4.1" | "P-93.5.4.2" | "P-93.5.5.1"
        | "P-93.5.5.2" | "P-93.5.5.3" | "P-93.5.6.1" | "P-93.5.6.2" | "P-93.5.6.3"
        | "P-93.5.6.4" | "P-93.5.6.5" | "P-93.5.6.6" | "P-93.5.7.1" | "P-93.5.7.2"
        | "P-93.5.7.3" => SpecializedRingSystemStereo,
        "P-94.1" | "P-94.2.1" | "P-94.2.2" | "P-94.3.1" | "P-94.3.2" => Conformation,
        _ => return Err(unsupported("unknown P-9 section")),
    };
    Ok(P9StereoRuleAnalysis {
        section: section.into(),
        rule,
        graph_semantics: match rule {
            ScopeAndDescriptorPlacement => {
                "stereodescriptor syntax, omission, and placement over explicit ChemicalGraphV1 stereo objects"
            }
            CipStereogenicUnits | CipSequenceRules => {
                "CIP-ranked tetrahedral/double-bond graph semantics plus sequence-rule extensions"
            }
            AbsoluteRelativeAndRacemate => {
                "absolute, relative, racemate, ambo, and descriptor placement semantics"
            }
            NoncarbonAndNontetrahedralCenters => {
                "ExtendedStereoClassV1 noncarbon, nontetrahedral, and polyhedral carrier semantics"
            }
            SpecializedRingSystemStereo => {
                "ExtendedStereoClassV1 axial, planar, spiro, phane, fullerene, and ring-assembly carrier semantics"
            }
            Conformation => {
                "ConformationDescriptorV1 torsion and ring-conformation carrier semantics"
            }
        },
        evidence_gate: "whole-leaf evidence-v2 requires public structure_to_name and name_to_structure tests with positive, negative, boundary, and graph-order invariants",
    })
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P93SupportFamily {
    ConfigurationIntroduction,
    NoncarbonChiralityCenter,
    NontetrahedralPolyhedralCenter,
    DescriptorPlacement,
    SpecializedRingSystem,
    Fullerene,
    RingChainComposite,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P93SectionSupportPolicy {
    pub section: String,
    pub family: P93SupportFamily,
    pub public_descriptor_example: &'static str,
    pub graph_carrier_summary: &'static str,
}

pub fn p_93_section_support_policy(
    section: &str,
) -> Result<P93SectionSupportPolicy, NamingFailure> {
    use P93SupportFamily::*;
    let (family, descriptor, carrier) = match section {
        "P-93.0" => (
            ConfigurationIntroduction,
            "R",
            "chapter-level stereodescriptor graph semantics",
        ),
        "P-93.2.0" | "P-93.2.1" | "P-93.2.2" | "P-93.2.3" | "P-93.2.4" | "P-93.2.5"
        | "P-93.2.6" => (
            NoncarbonChiralityCenter,
            "R",
            "noncarbon chirality-center descriptor carried as tetrahedral or extended stereo semantics",
        ),
        "P-93.3.1" | "P-93.3.2" | "P-93.3.3.1" => (
            NontetrahedralPolyhedralCenter,
            "tp",
            "polyhedral descriptor carried as ExtendedStereoClassV1::NontetrahedralCenter",
        ),
        "P-93.3.4.1" => (
            NontetrahedralPolyhedralCenter,
            "R",
            "R/S chirality symbol applied to non-tetrahedral center descriptor semantics",
        ),
        "P-93.3.4.2" => (
            NontetrahedralPolyhedralCenter,
            "A",
            "A/C polyhedral chirality symbol carried as ExtendedStereoClassV1::PolyhedralCenter",
        ),
        "P-93.4.1" => (
            DescriptorPlacement,
            "R",
            "stereogenic-center descriptors placed before parent, prefix, or component name",
        ),
        "P-93.4.2" => (
            DescriptorPlacement,
            "E",
            "double-bond descriptors placed before parent, prefix, or component name",
        ),
        "P-93.5.0" | "P-93.5.1.1" | "P-93.5.1.2" | "P-93.5.1.3" | "P-93.5.1.4" | "P-93.5.2.1"
        | "P-93.5.2.2" | "P-93.5.2.3" | "P-93.5.3.2" | "P-93.5.3.3" | "P-93.5.3.4"
        | "P-93.5.4.1" | "P-93.5.5.3" => (
            SpecializedRingSystem,
            "cis",
            "specialized ring-system descriptor carried as ExtendedStereoClassV1 relative/spiro/planar/ring semantics",
        ),
        "P-93.5.6.1" | "P-93.5.6.4" | "P-93.5.6.5" | "P-93.5.6.6" => (
            Fullerene,
            "fullereneR",
            "fullerene stereochemical descriptor carried as ExtendedStereoClassV1::Fullerene",
        ),
        "P-93.5.7.2" => (
            SpecializedRingSystem,
            "assemblyR",
            "ring-assembly stereogenic-center descriptor carried as ExtendedStereoClassV1::RingAssembly",
        ),
        "P-93.6" => (
            RingChainComposite,
            "rel",
            "ring-and-chain stereochemical composition represented by graph-level stereochemical prefix and descriptors",
        ),
        _ => return Err(unsupported("unknown P-93 section support policy")),
    };
    Ok(P93SectionSupportPolicy {
        section: section.to_owned(),
        family,
        public_descriptor_example: descriptor,
        graph_carrier_summary: carrier,
    })
}

pub fn name_stereochemical_compound(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if has_racemate_assumption(graph)
        || has_relative_configuration_assumption(graph)
        || has_ambo_assumption(graph)
    {
        // P-12.4 / ChemicalGraphV1 sections 3.3 and 3.5: stereochemical
        // composition cannot be supplied by a name/source assumption alone.
        return Err(unsupported(
            "legacy rac/rel/ambo assumptions require typed stereochemical composition",
        ));
    }
    if graph.stereo.is_empty() {
        return Err(unsupported("graph carries no stereochemical elements"));
    }
    let mut base_graph = graph.clone();
    // P-44.4.1.12 and P-46.3: stereogenic units participate in parent and
    // principal-substituent-chain selection before their descriptors are
    // rendered. Preserve them for that selection-only pass.
    base_graph.stereo.retain(|stereo| {
        matches!(
            stereo,
            StereoElementV1::Tetrahedral { .. } | StereoElementV1::DoubleBond { .. }
        )
    });
    if !base_graph.stereo.is_empty() {
        base_graph.assumptions.push(GraphAssumptionV1 {
            code: P9_BASE_SELECTION_ASSUMPTION.into(),
            detail: Some(
                "P-44.4.1.12/P-46.3 stereogenic units participate in base selection".into(),
            ),
        });
    }
    let base = name_base_graph(&base_graph)?;
    let descriptors = descriptors_from_graph(graph)?;
    let prefix = render_descriptor_list(&descriptors);
    let front_prefix = stereochemical_front_prefix(graph)?;
    let mut decisions = base.decisions;
    decisions.insert(
        0,
        RuleDecision {
            rule_id: "en.iupac2013.p-91.3".into(),
            source_section: "P-91.3".into(),
            summary: "constructed stereochemical descriptors from ChemicalGraphV1 stereo elements"
                .into(),
        },
    );
    decisions.insert(
        1,
        RuleDecision {
            rule_id: "en.iupac2013.p-91.2.1".into(),
            source_section: "P-91.2.1".into(),
            summary:
                "selected stereodescriptors from the P-91.2.1 recommended descriptor inventory"
                    .into(),
        },
    );
    decisions.insert(
        2,
        RuleDecision {
            rule_id: "en.iupac2013.p-92.1.6".into(),
            source_section: "P-92.1.6".into(),
            summary: "ranked stereochemical ligands with the implemented CIP sequence-rule subset"
                .into(),
        },
    );
    if descriptors_specify_absolute_configuration(&descriptors) {
        decisions.insert(
            3,
            RuleDecision {
                rule_id: "en.iupac2013.p-93.1.1".into(),
                source_section: "P-93.1.1".into(),
                summary:
                    "rendered absolute-configuration stereodescriptors from graph stereo elements"
                        .into(),
            },
        );
    }
    if front_prefix == StereochemicalFrontPrefix::Rac {
        decisions.insert(
            3,
            RuleDecision {
                rule_id: "en.iupac2013.p-93.1.3".into(),
                source_section: "P-93.1.3".into(),
                summary: "rendered a racemate descriptor recorded on the stereochemical graph"
                    .into(),
            },
        );
    }
    if front_prefix == StereochemicalFrontPrefix::Rel {
        decisions.insert(
            3,
            RuleDecision {
                rule_id: "en.iupac2013.p-93.1.2".into(),
                source_section: "P-93.1.2".into(),
                summary:
                    "rendered a relative-configuration prefix recorded on the stereochemical graph"
                        .into(),
            },
        );
    }
    if front_prefix == StereochemicalFrontPrefix::Ambo {
        decisions.insert(
            3,
            RuleDecision {
                rule_id: "en.iupac2013.p-93.1.4".into(),
                source_section: "P-93.1.4".into(),
                summary: "rendered an ambo descriptor recorded on the stereochemical graph".into(),
            },
        );
    }
    insert_p93_descriptor_decisions(&mut decisions, &descriptors);
    insert_p94_decisions(&mut decisions, graph);
    Ok(NamingResult {
        name: format!("{}{prefix}{}", front_prefix.render(), base.name),
        language: NamingLanguage::English,
        kind: base.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    })
}

pub fn parse_stereochemical_name(
    name: &str,
) -> Result<StereochemicalNameParseResult, NamingFailure> {
    let (front_prefix, stereo_name) = strip_stereochemical_front_prefix(name);
    if front_prefix != StereochemicalFrontPrefix::None {
        // P-12.4 / ChemicalGraphV1 sections 3.3 and 3.5: an absolute
        // stereoisomer plus a tag does not represent relative or mixed material.
        return Err(unsupported(
            "rac/rel/ambo name parsing requires typed stereochemical composition",
        ));
    }
    let (descriptors, base_name) = parse_descriptor_prefix(stereo_name)?;
    let mut parsed = parse_base_name(base_name)?;
    if halo_chain(&parsed.graph) && !matches!(descriptors.as_slice(),[StereoDescriptor::Tetrahedral{..}]) {
        return Err(unsupported("one absolute tetrahedral descriptor required on haloalkanes"));
    }
    for descriptor in &descriptors {
        apply_descriptor(&mut parsed.graph, descriptor)?;
    }
    let canonical_descriptors = descriptors_from_graph(&parsed.graph)?;
    if halo_chain(&parsed.graph) && canonical_descriptors!=descriptors {
        return Err(invalid("incorrect R/S locant on haloalkane"));
    }
    apply_stereochemical_front_prefix(&mut parsed.graph, front_prefix);
    parsed.canonical_name = format!(
        "{}{}{}",
        front_prefix.render(),
        render_descriptor_list(&canonical_descriptors),
        parsed.canonical_name
    );
    parsed.decisions.insert(
        0,
        RuleDecision {
            rule_id: "en.iupac2013.p-91.3".into(),
            source_section: "P-91.3".into(),
            summary: "parsed stereochemical descriptors into ChemicalGraphV1 stereo elements"
                .into(),
        },
    );
    parsed.decisions.insert(
        1,
        RuleDecision {
            rule_id: "en.iupac2013.p-91.2.1".into(),
            source_section: "P-91.2.1".into(),
            summary:
                "recognized stereodescriptors against the P-91.2.1 recommended descriptor inventory"
                    .into(),
        },
    );
    parsed.decisions.insert(
        2,
        RuleDecision {
            rule_id: "en.iupac2013.p-92.1.6".into(),
            source_section: "P-92.1.6".into(),
            summary: "ranked stereochemical ligands with the implemented CIP sequence-rule subset"
                .into(),
        },
    );
    if descriptors_specify_absolute_configuration(&canonical_descriptors) {
        parsed.decisions.insert(
            3,
            RuleDecision {
                rule_id: "en.iupac2013.p-93.1.1".into(),
                source_section: "P-93.1.1".into(),
                summary:
                    "parsed absolute-configuration stereodescriptors into graph stereo elements"
                        .into(),
            },
        );
    }
    if front_prefix == StereochemicalFrontPrefix::Rac {
        parsed.decisions.insert(
            3,
            RuleDecision {
                rule_id: "en.iupac2013.p-93.1.3".into(),
                source_section: "P-93.1.3".into(),
                summary:
                    "parsed a racemate descriptor into a graph-level stereochemical assumption"
                        .into(),
            },
        );
    }
    if front_prefix == StereochemicalFrontPrefix::Rel {
        parsed.decisions.insert(
            3,
            RuleDecision {
                rule_id: "en.iupac2013.p-93.1.2".into(),
                source_section: "P-93.1.2".into(),
                summary:
                    "parsed a relative-configuration prefix into a graph-level stereochemical assumption"
                        .into(),
            },
        );
    }
    if front_prefix == StereochemicalFrontPrefix::Ambo {
        parsed.decisions.insert(
            3,
            RuleDecision {
                rule_id: "en.iupac2013.p-93.1.4".into(),
                source_section: "P-93.1.4".into(),
                summary: "parsed an ambo descriptor into a graph-level stereochemical assumption"
                    .into(),
            },
        );
    }
    insert_p93_descriptor_decisions(&mut parsed.decisions, &canonical_descriptors);
    insert_p94_decisions(&mut parsed.decisions, &parsed.graph);
    Ok(parsed)
}

// P-14.4/P-59.2.5. The P-9 carrier must follow exactly the mapped
// prefix numbering, including ties in the combined prefix locants.
pub(crate) fn halo_chain(graph: &ChemicalGraphV1) -> bool {
    if !graph.atoms.iter().any(|a| matches!(a.atomic_number,9|17|35|53))
        || graph.atoms.iter().any(|a|!matches!(a.atomic_number,6|9|17|35|53))
        || graph.bonds.len()+1!=graph.atoms.len() {
        return false;
    }
    let mut degree:HashMap<_,usize>=graph.atoms.iter().filter(|a|a.atomic_number==6)
        .map(|a|(a.id.as_str(),0)).collect();
    for bond in &graph.bonds {
        if bond.kind!=BondKind::Single {return false;}
        if bond.atoms.iter().all(|id|degree.contains_key(id.as_str())) {
            for id in &bond.atoms {
                if let Some(n)=degree.get_mut(id.as_str()) {
                    *n+=1;
                    if *n>2 {return false;}
                }
            }
        }
    }
    true
}

fn halo_parent(graph:&ChemicalGraphV1)->Result<super::plan::MappedNamePlan,NamingFailure> {
    if !matches!(graph.stereo.as_slice(),[]|[StereoElementV1::Tetrahedral{..}]) {
        return Err(unsupported("only a single absolute tetrahedral haloalkane site is mapped"));
    }
    let mut host=graph.clone();
    host.stereo.clear();
    let plan=super::plan::plan_organic_graph(&host)?.and_then(|p|p.structure)
        .ok_or_else(||unsupported("unresolved haloalkane parent"))?;
    if plan.parent_family()!=super::plan::ParentFamily::SaturatedCarbonChain
        || plan.numbering().len()!=graph.atoms.iter().filter(|a|a.atomic_number==6).count() {
        return Err(unsupported("stereochemical carrier outside the numbered chain"));
    }
    let mut signatures=Vec::new();
    for site in plan.numbering() {
        let mut ligands=Vec::new();
        for sub in plan.substituents().iter().filter(|s|s.parent_atom==site.atom) {
            let super::plan::SubstituentStructure::Halogen{atomic_number,..}=sub.structure else {
                return Err(unsupported("unmapped haloalkane branch"));
            };
            ligands.push(atomic_number);
        }
        ligands.sort_unstable();
        signatures.push(ligands);
    }
    if signatures.len()>1 && signatures.iter().eq(signatures.iter().rev()) {
        return Err(unsupported("equivalent ends require stereogenic numbering comparison"));
    }
    Ok(plan)
}

fn name_base_graph(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    if halo_chain(graph) {return halo_parent(graph)?.render();}
    super::p29_acyclic_prefixes::name_p29_prefix_for_purpose(
        graph,
        super::context::NamingPurpose::StereochemicalBase,
    )
    .or_else(|_| {
        super::functional::name_oxygen_for_purpose(
            graph,
            super::context::NamingPurpose::StereochemicalBase,
        )
    })
    .or_else(|_| {
        super::cyclic::name_hydrocarbon_for_purpose(
            graph,
            super::context::NamingPurpose::StereochemicalBase,
        )
    })
    .or_else(|_| name_p61_prefix_compound(graph))
    .or_else(|_| name_p62_amine(graph))
}

fn parse_base_name(base_name: &str) -> Result<StereochemicalNameParseResult, NamingFailure> {
    if base_name.ends_with("ane") && ["fluoro","chloro","bromo","iodo"].iter().any(|w|base_name.contains(w))
        && let Some(parsed)=super::organic_parser::parse_organic_name(base_name)?
        && halo_chain(&parsed.graph)
    {
        let plan=halo_parent(&parsed.graph)?;
        // The AST constructs atoms in written order. Never reinterpret a
        // source stereo locant as a site on a differently numbered parent.
        if parsed.ast.general_form || parsed.ast.unqualified_syntax ||
            !plan.numbering().iter().zip(&parsed.graph.atoms).all(|(n,a)|n.atom==a.id) {
            return Err(unsupported("nonpreferred haloalkane numbering for absolute stereochemistry"));
        }
        let named=plan.render()?;
        return Ok(StereochemicalNameParseResult {graph:parsed.graph,canonical_name:named.name,
            decisions:named.decisions,kind:named.kind});
    }
    if let Ok(result) = parse_p29_acyclic_prefix(base_name) {
        return Ok(StereochemicalNameParseResult {
            graph: result.graph,
            canonical_name: result.canonical_name,
            decisions: result.decisions,
            kind: NameKind::Preferred,
        });
    }
    if let Ok(result) = parse_oxygen_name(base_name) {
        let kind = name_oxygen_compound(&result.graph)
            .map(|named| named.kind)
            .unwrap_or(NameKind::Preferred);
        return Ok(StereochemicalNameParseResult {
            graph: result.graph,
            canonical_name: result.canonical_name,
            decisions: result.decisions,
            kind,
        });
    }
    if let Ok(result) = parse_preferred_hydrocarbon_name(base_name) {
        let kind = if result.canonical_name == "benzene" {
            NameKind::Retained
        } else {
            NameKind::Preferred
        };
        return Ok(StereochemicalNameParseResult {
            graph: result.graph,
            canonical_name: result.canonical_name,
            decisions: result.decisions,
            kind,
        });
    }
    if let Ok(result) = parse_p61_prefix_name(base_name) {
        return Ok(StereochemicalNameParseResult {
            graph: result.graph,
            canonical_name: result.canonical_name,
            decisions: result.decisions,
            kind: NameKind::Preferred,
        });
    }
    if let Ok(result) = parse_p62_amine(base_name) {
        return Ok(StereochemicalNameParseResult {
            graph: result.graph,
            canonical_name: result.canonical_name,
            decisions: result.decisions,
            kind: NameKind::Preferred,
        });
    }
    Err(unsupported(
        "base name is outside the current stereochemical host grammar",
    ))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum StereochemicalFrontPrefix {
    None,
    Rac,
    Rel,
    Ambo,
}

impl StereochemicalFrontPrefix {
    fn render(self) -> &'static str {
        match self {
            Self::None => "",
            Self::Rac => "rac-",
            Self::Rel => "rel-",
            Self::Ambo => "ambo-",
        }
    }
}

fn strip_stereochemical_front_prefix(name: &str) -> (StereochemicalFrontPrefix, &str) {
    if let Some(rest) = name.strip_prefix("rac-") {
        (StereochemicalFrontPrefix::Rac, rest)
    } else if let Some(rest) = name.strip_prefix("rel-") {
        (StereochemicalFrontPrefix::Rel, rest)
    } else if let Some(rest) = name.strip_prefix("ambo-") {
        (StereochemicalFrontPrefix::Ambo, rest)
    } else {
        (StereochemicalFrontPrefix::None, name)
    }
}

fn apply_stereochemical_front_prefix(
    graph: &mut ChemicalGraphV1,
    prefix: StereochemicalFrontPrefix,
) {
    let (code, detail) = match prefix {
        StereochemicalFrontPrefix::None => return,
        StereochemicalFrontPrefix::Rac => (RACEMATE_ASSUMPTION, "rac"),
        StereochemicalFrontPrefix::Rel => (RELATIVE_CONFIGURATION_ASSUMPTION, "rel"),
        StereochemicalFrontPrefix::Ambo => (AMBO_ASSUMPTION, "ambo"),
    };
    graph.assumptions.push(GraphAssumptionV1 {
        code: code.into(),
        detail: Some(detail.into()),
    });
}

fn stereochemical_front_prefix(
    graph: &ChemicalGraphV1,
) -> Result<StereochemicalFrontPrefix, NamingFailure> {
    let mut prefixes = [
        (
            has_racemate_assumption(graph),
            StereochemicalFrontPrefix::Rac,
        ),
        (
            has_relative_configuration_assumption(graph),
            StereochemicalFrontPrefix::Rel,
        ),
        (has_ambo_assumption(graph), StereochemicalFrontPrefix::Ambo),
    ]
    .into_iter()
    .filter_map(|(present, prefix)| present.then_some(prefix));
    let first = prefixes.next().unwrap_or(StereochemicalFrontPrefix::None);
    if prefixes.next().is_some() {
        return Err(unsupported(
            "multiple stereochemical front prefixes on one graph",
        ));
    }
    Ok(first)
}

fn has_racemate_assumption(graph: &ChemicalGraphV1) -> bool {
    graph
        .assumptions
        .iter()
        .any(|assumption| assumption.code == RACEMATE_ASSUMPTION)
}

fn has_relative_configuration_assumption(graph: &ChemicalGraphV1) -> bool {
    graph
        .assumptions
        .iter()
        .any(|assumption| assumption.code == RELATIVE_CONFIGURATION_ASSUMPTION)
}

fn has_ambo_assumption(graph: &ChemicalGraphV1) -> bool {
    graph
        .assumptions
        .iter()
        .any(|assumption| assumption.code == AMBO_ASSUMPTION)
}

pub(crate) fn parse_halo_stereo(name:&str)->Option<Result<StereochemicalNameParseResult,NamingFailure>> {
    let (_,base)=parse_descriptor_prefix(name).ok()?;
    if !base.ends_with("ane") || !["fluoro","chloro","bromo","iodo"].iter().any(|w|base.contains(w)) {
        return None;
    }
    let parsed=super::organic_parser::parse_organic_name(base).ok()??;
    halo_chain(&parsed.graph).then(||parse_stereochemical_name(name))
}

pub(super) fn leading_stereo(name:&str)->bool {
    parse_descriptor_prefix(name).is_ok()
}

fn parse_descriptor_prefix(name: &str) -> Result<(Vec<StereoDescriptor>, &str), NamingFailure> {
    if !name.starts_with('(') {
        return Err(invalid("stereochemical descriptor must start with '('"));
    }
    let close = name
        .find(")-")
        .ok_or_else(|| invalid("stereochemical descriptor must be followed by '-'"))?;
    let body = &name[1..close];
    let base = &name[(close + 2)..];
    if body.is_empty() || base.is_empty() {
        return Err(invalid("stereochemical descriptor or base name is empty"));
    }
    let descriptors = body
        .split(',')
        .map(parse_descriptor_item)
        .collect::<Result<Vec<_>, _>>()?;
    if !descriptors_are_in_p91_3_order(&descriptors) {
        return Err(invalid(
            "multiple stereodescriptors must be cited in increasing locant order",
        ));
    }
    Ok((descriptors, base))
}

fn parse_descriptor_item(item: &str) -> Result<StereoDescriptor, NamingFailure> {
    if let Some(class) = extended_class_for_descriptor(item) {
        return Ok(StereoDescriptor::Extended {
            class,
            descriptor: item.into(),
        });
    }
    if let Some(descriptor) = parse_conformation_descriptor(item) {
        return Ok(StereoDescriptor::Conformation { descriptor });
    }
    let Some(last) = item.chars().last() else {
        return Err(invalid("empty stereochemical descriptor"));
    };
    let head = &item[..item.len() - last.len_utf8()];
    match last {
        'R' | 'S' => {
            let locant = if head.is_empty() {
                None
            } else {
                let locant = head
                    .parse::<usize>()
                    .map_err(|_| invalid("R/S descriptor locant must be numeric"))?;
                if locant == 0 {
                    return Err(invalid("stereochemical locants are one-based"));
                }
                Some(locant)
            };
            Ok(StereoDescriptor::Tetrahedral {
                locant,
                descriptor: if last == 'R' {
                    RsDescriptor::R
                } else {
                    RsDescriptor::S
                },
            })
        }
        'E' | 'Z' => {
            let locant = if head.is_empty() {
                None
            } else {
                Some(
                    head.parse::<usize>()
                        .map_err(|_| invalid("E/Z descriptor locant must be numeric"))?,
                )
            };
            Ok(StereoDescriptor::DoubleBond {
                locant,
                descriptor: if last == 'E' {
                    EzDescriptor::E
                } else {
                    EzDescriptor::Z
                },
            })
        }
        'Ξ' | 'ξ' => {
            let locant = if head.is_empty() {
                None
            } else {
                let locant = head
                    .parse::<usize>()
                    .map_err(|_| invalid("ξ/Ξ descriptor locant must be numeric"))?;
                if locant == 0 {
                    return Err(invalid("stereochemical locants are one-based"));
                }
                Some(locant)
            };
            Ok(StereoDescriptor::Unspecified {
                locant,
                descriptor: if last == 'Ξ' {
                    UnspecifiedStereoDescriptorV1::CapitalXi
                } else {
                    UnspecifiedStereoDescriptorV1::LowerXi
                },
            })
        }
        _ => Err(invalid("unsupported stereochemical descriptor")),
    }
    .or_else(|_| Err(invalid("unsupported stereochemical descriptor")))
}

fn apply_descriptor(
    graph: &mut ChemicalGraphV1,
    descriptor: &StereoDescriptor,
) -> Result<(), NamingFailure> {
    match descriptor {
        StereoDescriptor::Tetrahedral { locant, descriptor } => {
            let center = atom_id_for_optional_carbon_locant(graph, *locant)
                .ok_or_else(|| invalid("R/S center locant is outside the carbon skeleton"))?;
            let references = tetrahedral_references(graph, &center)?;
            graph.stereo.push(StereoElementV1::Tetrahedral {
                id: format!("stereo-{}-{}", locant.unwrap_or(0), descriptor.render()),
                center,
                references,
                parity: match descriptor {
                    RsDescriptor::R => TetrahedralParityV1::Clockwise,
                    RsDescriptor::S => TetrahedralParityV1::Anticlockwise,
                },
            });
        }
        StereoDescriptor::DoubleBond { locant, descriptor } => {
            if matches!(
                p_91_2_2_explicit_double_bond_policy(graph),
                Some(P9122DoubleBondDescriptorPolicy::Omit)
            ) {
                return Err(invalid(
                    "P-91.2.2 omits explicit E/Z descriptors for this unsaturated alicyclic ring",
                ));
            }
            let (bond, left_reference, right_reference) = double_bond_for_locant(graph, *locant)?;
            graph.stereo.push(StereoElementV1::DoubleBond {
                id: format!("stereo-{}-{}", locant.unwrap_or(0), descriptor.render()),
                bond,
                left_reference,
                right_reference,
                relation: match descriptor {
                    EzDescriptor::E => DoubleBondRelationV1::Opposite,
                    EzDescriptor::Z => DoubleBondRelationV1::Together,
                },
            });
        }
        StereoDescriptor::Extended { class, descriptor } => {
            graph.stereo.push(StereoElementV1::Extended {
                id: format!("stereo-extended-{}", descriptor),
                class: *class,
                descriptor: descriptor.clone(),
                carriers: extended_carriers(graph, *class)?,
            });
        }
        StereoDescriptor::Conformation { descriptor } => {
            graph.stereo.push(StereoElementV1::Conformation {
                id: format!("stereo-conformation-{:?}", descriptor),
                descriptor: *descriptor,
                carriers: conformation_carriers(graph, *descriptor)?,
            });
        }
        StereoDescriptor::Unspecified { locant, descriptor } => {
            graph.stereo.push(StereoElementV1::Unspecified {
                id: format!(
                    "stereo-unspecified-{}-{:?}",
                    locant.unwrap_or(0),
                    descriptor
                ),
                descriptor: *descriptor,
                carriers: unspecified_carriers(graph, *locant, *descriptor)?,
            });
        }
    }
    Ok(())
}

fn descriptors_from_graph(graph: &ChemicalGraphV1) -> Result<Vec<StereoDescriptor>, NamingFailure> {
    let carbon_locants = carbon_locant_map(graph);
    let carbon_multiple_bond_count = graph
        .bonds
        .iter()
        .filter(|bond| {
            matches!(bond.kind, BondKind::Double | BondKind::Triple)
                && carbon_locants.contains_key(bond.atoms[0].as_str())
                && carbon_locants.contains_key(bond.atoms[1].as_str())
        })
        .count();
    let bond_by_id = graph
        .bonds
        .iter()
        .map(|bond| (bond.id.as_str(), bond))
        .collect::<HashMap<_, _>>();
    let mut descriptors = Vec::new();
    for stereo in &graph.stereo {
        match stereo {
            StereoElementV1::Tetrahedral {
                center,
                references,
                parity,
                ..
            } => {
                let locant = carbon_locants
                    .get(center.as_str())
                    .copied()
                    .ok_or_else(|| {
                        unsupported("R/S descriptor currently requires a carbon center")
                    })?;
                descriptors.push(StereoDescriptor::Tetrahedral {
                    locant: should_render_tetrahedral_locant(graph, locant).then_some(locant),
                    descriptor: tetrahedral_descriptor_from_cip(
                        graph, center, references, *parity,
                    )?,
                });
            }
            StereoElementV1::DoubleBond {
                bond,
                left_reference,
                right_reference,
                relation,
                ..
            } => {
                let bond = bond_by_id
                    .get(bond.as_str())
                    .ok_or_else(|| invalid("double-bond stereo references a missing bond"))?;
                let left = carbon_locants
                    .get(bond.atoms[0].as_str())
                    .copied()
                    .ok_or_else(|| {
                        unsupported("E/Z descriptor currently requires a carbon double bond")
                    })?;
                let right = carbon_locants
                    .get(bond.atoms[1].as_str())
                    .copied()
                    .ok_or_else(|| {
                        unsupported("E/Z descriptor currently requires a carbon double bond")
                    })?;
                descriptors.push(StereoDescriptor::DoubleBond {
                    // P-91.3 as exercised by the P-31.1.4.3/P-31.1.5.1.2
                    // en-yne examples: a single stereogenic double bond still
                    // cites its locant when another multiple bond is present
                    // in the parent (`(2Z)-...-2-en-11-yne`, not `(Z)-...`).
                    locant: (carbon_multiple_bond_count > 1).then_some(left.min(right)),
                    descriptor: double_bond_descriptor_from_cip(
                        graph,
                        bond,
                        left_reference,
                        right_reference,
                        *relation,
                    )?,
                });
            }
            StereoElementV1::EnhancedGroup { .. } => {
                return Err(unsupported(
                    "enhanced stereo groups are not yet rendered by the P-9 public engine",
                ));
            }
            StereoElementV1::Extended {
                class, descriptor, ..
            } => {
                descriptors.push(StereoDescriptor::Extended {
                    class: *class,
                    descriptor: descriptor.clone(),
                });
            }
            StereoElementV1::Conformation { descriptor, .. } => {
                descriptors.push(StereoDescriptor::Conformation {
                    descriptor: *descriptor,
                });
            }
            StereoElementV1::Unspecified {
                descriptor,
                carriers,
                ..
            } => {
                descriptors.push(StereoDescriptor::Unspecified {
                    locant: unspecified_locant(graph, carriers)?,
                    descriptor: *descriptor,
                });
            }
        }
    }
    descriptors.sort_by_key(p91_3_descriptor_sort_key);
    Ok(descriptors)
}

fn p91_3_descriptor_sort_key(descriptor: &StereoDescriptor) -> (usize, usize, usize) {
    match descriptor {
        StereoDescriptor::Tetrahedral { locant, descriptor } => {
            (locant.unwrap_or(usize::MAX), 0, *descriptor as u8 as usize)
        }
        StereoDescriptor::DoubleBond { locant, descriptor } => {
            (locant.unwrap_or(usize::MAX), 1, *descriptor as u8 as usize)
        }
        StereoDescriptor::Extended { class, descriptor } => {
            // P-46.3.2/P-91.3: a contextual pseudoasymmetric descriptor may
            // be locanted (`5s`). It is ordered at that locant with the
            // ordinary R/S descriptors, not after every locanted item merely
            // because ChemicalGraphV1 stores it as an extended stereo class.
            let digits = descriptor
                .chars()
                .take_while(|character| character.is_ascii_digit())
                .collect::<String>();
            let locant = digits.parse::<usize>().unwrap_or(usize::MAX);
            (
                locant,
                if locant == usize::MAX {
                    2 + *class as u8 as usize
                } else {
                    0
                },
                descriptor.as_bytes().last().copied().unwrap_or_default() as usize,
            )
        }
        StereoDescriptor::Conformation { descriptor } => {
            (usize::MAX, 32, *descriptor as u8 as usize)
        }
        StereoDescriptor::Unspecified { locant, descriptor } => {
            (locant.unwrap_or(usize::MAX), 33, *descriptor as u8 as usize)
        }
    }
}

fn descriptors_are_in_p91_3_order(descriptors: &[StereoDescriptor]) -> bool {
    descriptors
        .windows(2)
        .all(|pair| p91_3_descriptor_sort_key(&pair[0]) <= p91_3_descriptor_sort_key(&pair[1]))
}

fn render_descriptor_list(descriptors: &[StereoDescriptor]) -> String {
    let body = descriptors
        .iter()
        .map(StereoDescriptor::render)
        .collect::<Vec<_>>()
        .join(",");
    format!("({body})-")
}

fn descriptors_specify_absolute_configuration(descriptors: &[StereoDescriptor]) -> bool {
    descriptors.iter().any(|descriptor| {
        matches!(descriptor, StereoDescriptor::Tetrahedral { .. })
            || matches!(
                descriptor,
                StereoDescriptor::Extended {
                    descriptor,
                    ..
                } if matches!(
                    descriptor.as_str(),
                    "R" | "S"
                        | "M" | "P"
                        | "Ra" | "Sa"
                        | "axR" | "axS" | "axM" | "axP"
                        | "plR" | "plS"
                        | "spiroR" | "spiroS"
                        | "phaneR" | "phaneS"
                )
            )
    })
}

fn insert_p93_descriptor_decisions(
    decisions: &mut Vec<RuleDecision>,
    descriptors: &[StereoDescriptor],
) {
    let mut sections = BTreeSet::new();
    for descriptor in descriptors {
        let Some((section, summary)) = p93_section_for_descriptor(descriptor) else {
            continue;
        };
        if sections.insert(section) {
            decisions.push(RuleDecision {
                rule_id: format!("en.iupac2013.{}", section.to_ascii_lowercase()),
                source_section: section.into(),
                summary: summary.into(),
            });
        }
    }
}

fn p93_section_for_descriptor(
    descriptor: &StereoDescriptor,
) -> Option<(&'static str, &'static str)> {
    let StereoDescriptor::Extended { descriptor, .. } = descriptor else {
        return None;
    };
    match descriptor.as_str() {
        "tp" => Some((
            "P-93.3.3.2",
            "mapped trigonal-pyramidal non-tetrahedral configuration to an extended graph carrier",
        )),
        "tshape" => Some((
            "P-93.3.3.3",
            "mapped T-shaped non-tetrahedral configuration to an extended graph carrier",
        )),
        "seesaw" => Some((
            "P-93.3.3.4",
            "mapped see-saw non-tetrahedral configuration to an extended graph carrier",
        )),
        "tbpy" => Some((
            "P-93.3.3.5",
            "mapped trigonal-bipyramidal non-tetrahedral configuration to an extended graph carrier",
        )),
        "spy" => Some((
            "P-93.3.3.6",
            "mapped square-pyramidal non-tetrahedral configuration to an extended graph carrier",
        )),
        "oc" => Some((
            "P-93.3.3.7",
            "mapped octahedral non-tetrahedral configuration to an extended graph carrier",
        )),
        "spiroR" | "spiroS" => Some((
            "P-93.5.3.1",
            "mapped stereogenic spiro-atom configuration to an extended graph carrier",
        )),
        "axM" | "axP" | "axR" | "axS" => Some((
            "P-93.5.3.5",
            "mapped axial chirality to an extended graph axis carrier",
        )),
        "cisoid" | "transoid" => Some((
            "P-93.5.4.2",
            "mapped fused-system cisoid/transoid configuration to an extended graph plane carrier",
        )),
        "plR" | "plS" => Some((
            "P-93.5.5.1",
            "mapped stereogenic plane configuration to an extended graph plane carrier",
        )),
        "phaneR" | "phaneS" => Some((
            "P-93.5.5.2",
            "mapped cyclophane chirality-center configuration to an extended graph carrier",
        )),
        "fullereneA" | "fullereneC" => Some((
            "P-93.5.6.2",
            "mapped inherently chiral fullerene handedness to an extended graph carrier",
        )),
        "fullereneR" | "fullereneS" => Some((
            "P-93.5.6.3",
            "mapped substituted fullerene stereochemistry to an extended graph carrier",
        )),
        "assemblyR" | "assemblyS" => Some((
            "P-93.5.7.1",
            "mapped ring-assembly stereogenic-axis configuration to an extended graph carrier",
        )),
        "assemblyE" | "assemblyZ" => Some((
            "P-93.5.7.3",
            "mapped ring-assembly double-bond configuration to an extended graph carrier",
        )),
        _ => None,
    }
}

impl StereoDescriptor {
    fn render(&self) -> String {
        match self {
            StereoDescriptor::Tetrahedral { locant, descriptor } => locant
                .map(|locant| format!("{locant}{}", descriptor.render()))
                .unwrap_or_else(|| descriptor.render().into()),
            StereoDescriptor::DoubleBond {
                locant: Some(locant),
                descriptor,
            } => {
                format!("{locant}{}", descriptor.render())
            }
            StereoDescriptor::DoubleBond {
                locant: None,
                descriptor,
            } => descriptor.render().into(),
            StereoDescriptor::Extended { descriptor, .. } => descriptor.clone(),
            StereoDescriptor::Conformation { descriptor } => descriptor.render().into(),
            StereoDescriptor::Unspecified { locant, descriptor } => locant
                .map(|locant| format!("{locant}{}", descriptor.render()))
                .unwrap_or_else(|| descriptor.render().into()),
        }
    }
}

impl UnspecifiedStereoDescriptorV1 {
    fn render(self) -> &'static str {
        match self {
            UnspecifiedStereoDescriptorV1::LowerXi => "ξ",
            UnspecifiedStereoDescriptorV1::CapitalXi => "Ξ",
            UnspecifiedStereoDescriptorV1::Wavy => "Ξ",
        }
    }
}

impl RsDescriptor {
    fn render(self) -> &'static str {
        match self {
            RsDescriptor::R => "R",
            RsDescriptor::S => "S",
        }
    }
}

impl EzDescriptor {
    fn render(self) -> &'static str {
        match self {
            EzDescriptor::E => "E",
            EzDescriptor::Z => "Z",
        }
    }
}

impl ConformationDescriptorV1 {
    fn render(self) -> &'static str {
        match self {
            ConformationDescriptorV1::Synperiplanar => "sp",
            ConformationDescriptorV1::Antiperiplanar => "ap",
            ConformationDescriptorV1::Synclinal => "sc",
            ConformationDescriptorV1::Anticlinal => "ac",
            ConformationDescriptorV1::Eclipsed => "eclipsed",
            ConformationDescriptorV1::Staggered => "staggered",
            ConformationDescriptorV1::Gauche => "gauche",
            ConformationDescriptorV1::Bisecting => "bisecting",
            ConformationDescriptorV1::Eclipsing => "eclipsing",
            ConformationDescriptorV1::SCis => "s-cis",
            ConformationDescriptorV1::STrans => "s-trans",
            ConformationDescriptorV1::Chair => "chair",
            ConformationDescriptorV1::Boat => "boat",
            ConformationDescriptorV1::TwistBoat => "twist-boat",
            ConformationDescriptorV1::Envelope => "envelope",
            ConformationDescriptorV1::HalfChair => "half-chair",
            ConformationDescriptorV1::Crown => "crown",
            ConformationDescriptorV1::Tub => "tub",
            ConformationDescriptorV1::In => "in",
            ConformationDescriptorV1::Out => "out",
        }
    }
}

fn parse_conformation_descriptor(value: &str) -> Option<ConformationDescriptorV1> {
    match value {
        "sp" => Some(ConformationDescriptorV1::Synperiplanar),
        "ap" => Some(ConformationDescriptorV1::Antiperiplanar),
        "sc" => Some(ConformationDescriptorV1::Synclinal),
        "ac" => Some(ConformationDescriptorV1::Anticlinal),
        "eclipsed" => Some(ConformationDescriptorV1::Eclipsed),
        "staggered" => Some(ConformationDescriptorV1::Staggered),
        "gauche" => Some(ConformationDescriptorV1::Gauche),
        "skew" => Some(ConformationDescriptorV1::Gauche),
        "bisecting" => Some(ConformationDescriptorV1::Bisecting),
        "eclipsing" => Some(ConformationDescriptorV1::Eclipsing),
        "s-cis" => Some(ConformationDescriptorV1::SCis),
        "s-trans" => Some(ConformationDescriptorV1::STrans),
        "chair" => Some(ConformationDescriptorV1::Chair),
        "boat" => Some(ConformationDescriptorV1::Boat),
        "twist-boat" => Some(ConformationDescriptorV1::TwistBoat),
        "twist" => Some(ConformationDescriptorV1::TwistBoat),
        "envelope" => Some(ConformationDescriptorV1::Envelope),
        "half-chair" => Some(ConformationDescriptorV1::HalfChair),
        "crown" => Some(ConformationDescriptorV1::Crown),
        "tub" => Some(ConformationDescriptorV1::Tub),
        "in" => Some(ConformationDescriptorV1::In),
        "out" => Some(ConformationDescriptorV1::Out),
        _ => None,
    }
}

fn extended_class_for_descriptor(value: &str) -> Option<ExtendedStereoClassV1> {
    match value {
        "r" | "s" => Some(ExtendedStereoClassV1::PseudoasymmetricCenter),
        "cis" | "trans" | "c" | "t" | "endo" | "exo" | "syn" | "anti" => {
            Some(ExtendedStereoClassV1::RelativeConfiguration)
        }
        "seqCis" | "seqTrans" => Some(ExtendedStereoClassV1::RelativeConfiguration),
        "A" | "C" => Some(ExtendedStereoClassV1::PolyhedralCenter),
        "M" | "P" => Some(ExtendedStereoClassV1::Helical),
        "cisoid" | "transoid" => Some(ExtendedStereoClassV1::Planar),
        "axR" | "axS" | "axM" | "axP" => Some(ExtendedStereoClassV1::Axial),
        "plR" | "plS" => Some(ExtendedStereoClassV1::Planar),
        "spiroR" | "spiroS" => Some(ExtendedStereoClassV1::Spiro),
        "phaneR" | "phaneS" => Some(ExtendedStereoClassV1::Phane),
        "fullereneR" | "fullereneS" | "fullereneA" | "fullereneC" => {
            Some(ExtendedStereoClassV1::Fullerene)
        }
        "assemblyR" | "assemblyS" | "assemblyE" | "assemblyZ" => {
            Some(ExtendedStereoClassV1::RingAssembly)
        }
        "tbpy" | "spy" | "oc" | "tp" | "tshape" | "seesaw" => {
            Some(ExtendedStereoClassV1::NontetrahedralCenter)
        }
        _ => None,
    }
}

fn extended_carriers(
    graph: &ChemicalGraphV1,
    class: ExtendedStereoClassV1,
) -> Result<Vec<StereoCarrierV1>, NamingFailure> {
    let atoms = graph
        .atoms
        .iter()
        .map(|atom| atom.id.clone())
        .collect::<Vec<_>>();
    if atoms.is_empty() {
        return Err(invalid(
            "extended stereochemistry requires at least one atom",
        ));
    }
    Ok(match class {
        ExtendedStereoClassV1::Axial => {
            if atoms.len() < 2 {
                return Err(unsupported(
                    "axial stereochemistry requires at least two atoms",
                ));
            }
            vec![StereoCarrierV1::Axis([atoms[0].clone(), atoms[1].clone()])]
        }
        ExtendedStereoClassV1::Planar => vec![StereoCarrierV1::Plane(atoms)],
        _ => vec![StereoCarrierV1::AtomSet(atoms)],
    })
}

fn conformation_carriers(
    graph: &ChemicalGraphV1,
    descriptor: ConformationDescriptorV1,
) -> Result<Vec<StereoCarrierV1>, NamingFailure> {
    if matches!(
        descriptor,
        ConformationDescriptorV1::Chair
            | ConformationDescriptorV1::Boat
            | ConformationDescriptorV1::TwistBoat
            | ConformationDescriptorV1::Envelope
            | ConformationDescriptorV1::HalfChair
            | ConformationDescriptorV1::Crown
            | ConformationDescriptorV1::Tub
    ) {
        let atoms = graph
            .atoms
            .iter()
            .map(|atom| atom.id.clone())
            .collect::<Vec<_>>();
        if atoms.len() < 3 {
            return Err(unsupported(
                "ring conformation descriptors require a ring-like atom carrier",
            ));
        }
        return Ok(vec![StereoCarrierV1::AtomSet(atoms)]);
    }
    if matches!(
        descriptor,
        ConformationDescriptorV1::SCis | ConformationDescriptorV1::STrans
    ) {
        let double_bonds = graph
            .bonds
            .iter()
            .filter(|bond| bond.kind == BondKind::Double)
            .map(|bond| bond.id.clone())
            .collect::<Vec<_>>();
        if double_bonds.len() < 2 {
            return Err(unsupported(
                "s-cis/s-trans descriptors require two conjugated double-bond carriers",
            ));
        }
        return Ok(vec![StereoCarrierV1::ConjugatedDoubleBondPair([
            double_bonds[0].clone(),
            double_bonds[1].clone(),
        ])]);
    }
    if matches!(
        descriptor,
        ConformationDescriptorV1::Bisecting | ConformationDescriptorV1::Eclipsing
    ) {
        let Some(double_bond) = graph
            .bonds
            .iter()
            .find(|bond| bond.kind == BondKind::Double)
        else {
            return Err(unsupported(
                "bisecting/eclipsing conformations require a double-bond plane carrier",
            ));
        };
        return Ok(vec![StereoCarrierV1::Bond(double_bond.id.clone())]);
    }
    if matches!(
        descriptor,
        ConformationDescriptorV1::In | ConformationDescriptorV1::Out
    ) {
        let Some(atom) = graph.atoms.first() else {
            return Err(invalid(
                "in/out conformations require a bridgehead atom carrier",
            ));
        };
        return Ok(vec![StereoCarrierV1::Atom(atom.id.clone())]);
    }
    if graph.atoms.len() < 4 {
        return Err(unsupported(
            "conformation descriptors require a four-atom torsion carrier",
        ));
    }
    let mut carriers = vec![StereoCarrierV1::Torsion([
        graph.atoms[0].id.clone(),
        graph.atoms[1].id.clone(),
        graph.atoms[2].id.clone(),
        graph.atoms[3].id.clone(),
    ])];
    if matches!(
        descriptor,
        ConformationDescriptorV1::Synperiplanar
            | ConformationDescriptorV1::Antiperiplanar
            | ConformationDescriptorV1::Synclinal
            | ConformationDescriptorV1::Anticlinal
    ) {
        if let Some(hetero) = graph
            .atoms
            .iter()
            .find(|atom| matches!(atom.atomic_number, 7 | 8 | 15 | 16))
        {
            carriers.push(StereoCarrierV1::LonePair(hetero.id.clone()));
        }
        if let Some(double_bond) = graph
            .bonds
            .iter()
            .find(|bond| bond.kind == BondKind::Double)
        {
            carriers.push(StereoCarrierV1::DuplicateAtom(double_bond.atoms[0].clone()));
            carriers.push(StereoCarrierV1::DuplicateAtom(double_bond.atoms[1].clone()));
        }
    }
    Ok(carriers)
}

fn unspecified_carriers(
    graph: &ChemicalGraphV1,
    locant: Option<usize>,
    descriptor: UnspecifiedStereoDescriptorV1,
) -> Result<Vec<StereoCarrierV1>, NamingFailure> {
    if matches!(
        descriptor,
        UnspecifiedStereoDescriptorV1::CapitalXi | UnspecifiedStereoDescriptorV1::Wavy
    ) {
        if let Ok((bond, _, _)) = double_bond_for_locant(graph, locant) {
            return Ok(vec![StereoCarrierV1::Bond(bond)]);
        }
    }
    let center = atom_id_for_optional_carbon_locant(graph, locant)
        .ok_or_else(|| invalid("ξ/Ξ descriptor locant is outside the carbon skeleton"))?;
    Ok(vec![StereoCarrierV1::Atom(center)])
}

fn unspecified_locant(
    graph: &ChemicalGraphV1,
    carriers: &[StereoCarrierV1],
) -> Result<Option<usize>, NamingFailure> {
    let carbon_locants = carbon_locant_map(graph);
    let bond_by_id = graph
        .bonds
        .iter()
        .map(|bond| (bond.id.as_str(), bond))
        .collect::<HashMap<_, _>>();
    for carrier in carriers {
        match carrier {
            StereoCarrierV1::Atom(atom) => {
                return Ok(carbon_locants.get(atom.as_str()).copied());
            }
            StereoCarrierV1::Bond(bond) => {
                let bond = bond_by_id
                    .get(bond.as_str())
                    .ok_or_else(|| invalid("unspecified stereo references a missing bond"))?;
                let Some(left) = carbon_locants.get(bond.atoms[0].as_str()).copied() else {
                    return Ok(None);
                };
                let Some(right) = carbon_locants.get(bond.atoms[1].as_str()).copied() else {
                    return Ok(None);
                };
                return Ok(Some(left.min(right)));
            }
            _ => {}
        }
    }
    Ok(None)
}

fn insert_p94_decisions(decisions: &mut Vec<RuleDecision>, graph: &ChemicalGraphV1) {
    let mut sections = BTreeSet::new();
    for stereo in &graph.stereo {
        let StereoElementV1::Conformation {
            descriptor,
            carriers,
            ..
        } = stereo
        else {
            continue;
        };
        sections.insert("P-94.1");
        match descriptor {
            ConformationDescriptorV1::Synperiplanar
            | ConformationDescriptorV1::Antiperiplanar
            | ConformationDescriptorV1::Synclinal
            | ConformationDescriptorV1::Anticlinal => {
                sections.insert("P-94.2.1");
                if carriers.iter().any(|carrier| {
                    matches!(
                        carrier,
                        StereoCarrierV1::LonePair(_) | StereoCarrierV1::DuplicateAtom(_)
                    )
                }) {
                    sections.insert("P-94.2.2");
                }
            }
            ConformationDescriptorV1::Eclipsed
            | ConformationDescriptorV1::Staggered
            | ConformationDescriptorV1::Gauche
            | ConformationDescriptorV1::Bisecting
            | ConformationDescriptorV1::Eclipsing
            | ConformationDescriptorV1::SCis
            | ConformationDescriptorV1::STrans => {
                sections.insert("P-94.3.1");
            }
            ConformationDescriptorV1::Chair
            | ConformationDescriptorV1::Boat
            | ConformationDescriptorV1::TwistBoat
            | ConformationDescriptorV1::Envelope
            | ConformationDescriptorV1::HalfChair
            | ConformationDescriptorV1::Crown
            | ConformationDescriptorV1::Tub
            | ConformationDescriptorV1::In
            | ConformationDescriptorV1::Out => {
                sections.insert("P-94.3.2");
            }
        }
    }
    for section in sections.into_iter().rev() {
        decisions.insert(
            0,
            RuleDecision {
                rule_id: format!("en.iupac2013.{}", section.to_ascii_lowercase()),
                source_section: section.into(),
                summary: p94_decision_summary(section).into(),
            },
        );
    }
}

fn p94_decision_summary(section: &str) -> &'static str {
    match section {
        "P-94.1" => {
            "recorded a graph-level conformation that distinguishes interconvertible conformers"
        }
        "P-94.2.1" => "represented the conformation with an explicit four-atom torsion carrier",
        "P-94.2.2" => {
            "included phantom lone-pair or duplicate-atom sequence-rule carriers for trigonal centers"
        }
        "P-94.3.1" => {
            "applied the P-94.3.1 conformation descriptor family for eclipsed, staggered, gauche, bisecting, eclipsing, or s-cis/s-trans cases"
        }
        "P-94.3.2" => "applied the P-94.3.2 alicyclic-ring conformation descriptor family",
        _ => "applied a P-94 conformation descriptor",
    }
}

fn tetrahedral_references(
    graph: &ChemicalGraphV1,
    center: &str,
) -> Result<[StereoReferenceV1; 4], NamingFailure> {
    if graph.bonds.iter().any(|bond| {
        bond.atoms.iter().any(|atom| atom == center)
            && !matches!(bond.kind, BondKind::Single | BondKind::Dative)
    }) {
        return Err(unsupported(
            "R/S descriptor currently requires a saturated tetrahedral center",
        ));
    }
    let neighbors = neighbor_ids(graph, center)?;
    let mut references = neighbors
        .into_iter()
        .map(StereoReferenceV1::Atom)
        .collect::<Vec<_>>();
    let center_atom = graph
        .atoms
        .iter()
        .find(|atom| atom.id == center)
        .ok_or_else(|| invalid("missing tetrahedral center atom"))?;
    while references.len() < 4 && center_atom.implicit_hydrogens > 0 {
        references.push(StereoReferenceV1::ImplicitHydrogen);
    }
    if references.len() != 4 {
        return Err(unsupported(
            "R/S descriptor currently requires four explicit or implicit references",
        ));
    }
    references = cip_ordered_references(graph, center, references)?;
    Ok([
        references[0].clone(),
        references[1].clone(),
        references[2].clone(),
        references[3].clone(),
    ])
}

fn double_bond_for_locant(
    graph: &ChemicalGraphV1,
    locant: Option<usize>,
) -> Result<(String, String, String), NamingFailure> {
    let carbon_locants = carbon_locant_map(graph);
    let mut candidates = Vec::new();
    for bond in &graph.bonds {
        if bond.kind != BondKind::Double {
            continue;
        }
        let Some(left_locant) = carbon_locants.get(bond.atoms[0].as_str()).copied() else {
            continue;
        };
        let Some(right_locant) = carbon_locants.get(bond.atoms[1].as_str()).copied() else {
            continue;
        };
        let bond_locant = left_locant.min(right_locant);
        if locant.is_some_and(|requested| requested != bond_locant) {
            continue;
        }
        let left_ref = highest_priority_alkene_reference(graph, &bond.atoms[0], &bond.atoms[1])?;
        let right_ref = highest_priority_alkene_reference(graph, &bond.atoms[1], &bond.atoms[0])?;
        candidates.push((bond.id.clone(), left_ref, right_ref));
    }
    if candidates.len() != 1 {
        return Err(unsupported(
            "E/Z descriptor must identify exactly one supported carbon double bond",
        ));
    }
    Ok(candidates.remove(0))
}

fn p_91_2_2_explicit_double_bond_policy(
    graph: &ChemicalGraphV1,
) -> Option<P9122DoubleBondDescriptorPolicy> {
    let context = p_91_2_2_simple_alicyclic_context(graph)?;
    Some(p_91_2_2_double_bond_descriptor_policy(context))
}

fn p_91_2_2_simple_alicyclic_context(graph: &ChemicalGraphV1) -> Option<P9122RingStereoContext> {
    let ring_size = graph.atoms.len();
    if ring_size < 3 || graph.bonds.len() != ring_size {
        return None;
    }
    if graph.atoms.iter().any(|atom| atom.atomic_number != 6) {
        return None;
    }
    if graph
        .bonds
        .iter()
        .any(|bond| !matches!(bond.kind, BondKind::Single | BondKind::Double))
    {
        return None;
    }
    let atom_ids = graph
        .atoms
        .iter()
        .map(|atom| atom.id.as_str())
        .collect::<BTreeSet<_>>();
    let mut degree = graph
        .atoms
        .iter()
        .map(|atom| (atom.id.as_str(), 0usize))
        .collect::<HashMap<_, _>>();
    for bond in &graph.bonds {
        if !atom_ids.contains(bond.atoms[0].as_str()) || !atom_ids.contains(bond.atoms[1].as_str())
        {
            return None;
        }
        *degree.get_mut(bond.atoms[0].as_str())? += 1;
        *degree.get_mut(bond.atoms[1].as_str())? += 1;
    }
    if degree.values().any(|count| *count != 2) {
        return None;
    }
    let double_bond_count = graph
        .bonds
        .iter()
        .filter(|bond| bond.kind == BondKind::Double)
        .count();
    (double_bond_count > 0).then_some(P9122RingStereoContext::SimpleAlicyclic {
        ring_size,
        double_bond_count,
    })
}

fn highest_priority_alkene_reference(
    graph: &ChemicalGraphV1,
    atom: &str,
    excluded: &str,
) -> Result<String, NamingFailure> {
    let references = neighbor_ids(graph, atom)?
        .into_iter()
        .filter(|neighbor| neighbor != excluded)
        .map(StereoReferenceV1::Atom)
        .collect::<Vec<_>>();
    let ordered = cip_ordered_references(graph, atom, references)?;
    match ordered.first() {
        Some(StereoReferenceV1::Atom(atom)) => Ok(atom.clone()),
        Some(StereoReferenceV1::ImplicitHydrogen) => Err(unsupported(
            "E/Z descriptor currently requires an explicit highest-priority reference",
        )),
        None => Err(unsupported(
            "E/Z descriptor currently requires explicit double-bond substituents",
        )),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct CipAtomKey {
    atomic_number: u8,
    mass_number: u16,
}

#[derive(Debug, Clone, PartialEq, Eq)]
struct CipReferenceKey {
    levels: Vec<Vec<CipAtomKey>>,
    stereogenic_sequence: Vec<(std::cmp::Reverse<usize>, u8)>,
}

impl Ord for CipReferenceKey {
    fn cmp(&self, other: &Self) -> Ordering {
        self.levels
            .cmp(&other.levels)
            .then_with(|| self.stereogenic_sequence.cmp(&other.stereogenic_sequence))
    }
}

impl PartialOrd for CipReferenceKey {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

fn tetrahedral_descriptor_from_cip(
    graph: &ChemicalGraphV1,
    center: &str,
    references: &[StereoReferenceV1; 4],
    parity: TetrahedralParityV1,
) -> Result<RsDescriptor, NamingFailure> {
    let priority_order = cip_ordered_references(graph, center, references.to_vec())?;
    if priority_order.len() != 4 {
        return Err(unsupported(
            "R/S descriptor requires four CIP-ranked tetrahedral references",
        ));
    }
    let priority_indices = priority_order
        .iter()
        .map(|reference| {
            references
                .iter()
                .position(|candidate| candidate == reference)
                .ok_or_else(|| invalid("CIP priority reference is missing from stereo element"))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let odd_permutation = permutation_is_odd(&priority_indices);
    let clockwise_in_priority_order = match parity {
        TetrahedralParityV1::Clockwise => !odd_permutation,
        TetrahedralParityV1::Anticlockwise => odd_permutation,
    };
    Ok(if clockwise_in_priority_order {
        RsDescriptor::R
    } else {
        RsDescriptor::S
    })
}

fn double_bond_descriptor_from_cip(
    graph: &ChemicalGraphV1,
    bond: &crate::graph::BondV1,
    left_reference: &str,
    right_reference: &str,
    relation: DoubleBondRelationV1,
) -> Result<EzDescriptor, NamingFailure> {
    let high_left = highest_priority_alkene_reference(graph, &bond.atoms[0], &bond.atoms[1])?;
    let high_right = highest_priority_alkene_reference(graph, &bond.atoms[1], &bond.atoms[0])?;
    let (stored_left, stored_right) =
        references_by_bond_end(graph, bond, left_reference, right_reference)?;
    let flip_left = stored_left != high_left;
    let flip_right = stored_right != high_right;
    let relation_for_highest = if flip_left ^ flip_right {
        flip_double_bond_relation(relation)
    } else {
        relation
    };
    Ok(match relation_for_highest {
        DoubleBondRelationV1::Opposite => EzDescriptor::E,
        DoubleBondRelationV1::Together => EzDescriptor::Z,
    })
}

pub(crate) fn p46_chain_stereodescriptors(
    graph: &ChemicalGraphV1,
    chain_locants: &HashMap<&str, usize>,
) -> Result<Vec<(usize, &'static str)>, NamingFailure> {
    // P-46.3.1-.2, PDF pp. 425-426: selection counts Z before R, but the
    // final prefix must retain every assigned E/Z and R/S descriptor.
    // Locants come from the candidate chain under consideration, not atom
    // insertion order.
    let bonds = graph
        .bonds
        .iter()
        .map(|bond| (bond.id.as_str(), bond))
        .collect::<HashMap<_, _>>();
    let mut descriptors = Vec::new();
    for stereo in &graph.stereo {
        match stereo {
            StereoElementV1::DoubleBond {
                bond,
                left_reference,
                right_reference,
                relation,
                ..
            } => {
                let bond = bonds.get(bond.as_str()).ok_or_else(|| {
                    invalid("P-46.3 double-bond stereo references a missing bond")
                })?;
                let (Some(left), Some(right)) = (
                    chain_locants.get(bond.atoms[0].as_str()),
                    chain_locants.get(bond.atoms[1].as_str()),
                ) else {
                    continue;
                };
                let descriptor = match double_bond_descriptor_from_cip(
                    graph,
                    bond,
                    left_reference,
                    right_reference,
                    *relation,
                )? {
                    EzDescriptor::E => "E",
                    EzDescriptor::Z => "Z",
                };
                descriptors.push(((*left).min(*right), descriptor));
            }
            StereoElementV1::Tetrahedral {
                center,
                references,
                parity,
                ..
            } => {
                let Some(locant) = chain_locants.get(center.as_str()) else {
                    continue;
                };
                let descriptor =
                    match tetrahedral_descriptor_from_cip(graph, center, references, *parity)? {
                        RsDescriptor::R => "R",
                        RsDescriptor::S => "S",
                    };
                descriptors.push((*locant, descriptor));
            }
            _ => {}
        }
    }
    descriptors.sort_unstable();
    Ok(descriptors)
}

pub(crate) fn p46_add_attachment_rs_descriptor(
    graph: &mut ChemicalGraphV1,
    center: &str,
    descriptor: char,
) -> Result<(), NamingFailure> {
    // P-46.3.1, PDF pp. 425-426: attachment to the external parent can
    // supply the fourth ligand needed to assign R/S at the substituent's
    // free-valence atom. Build the same CIP-ordered carrier used by the
    // ordinary P-9 parser; do not encode insertion order as configuration.
    let references = tetrahedral_references(graph, center)?;
    let parity = match descriptor {
        'R' => TetrahedralParityV1::Clockwise,
        'S' => TetrahedralParityV1::Anticlockwise,
        _ => return Err(invalid("P-46.3 attachment descriptor must be R or S")),
    };
    graph.stereo.push(StereoElementV1::Tetrahedral {
        id: format!("p46-attachment-{center}-{descriptor}"),
        center: center.into(),
        references,
        parity,
    });
    Ok(())
}

pub(crate) fn p46_rs_descriptor_for_center(
    graph: &ChemicalGraphV1,
    requested_center: &str,
) -> Result<&'static str, NamingFailure> {
    let matches = graph
        .stereo
        .iter()
        .filter_map(|stereo| match stereo {
            StereoElementV1::Tetrahedral {
                center,
                references,
                parity,
                ..
            } if center == requested_center => Some((references, parity)),
            _ => None,
        })
        .collect::<Vec<_>>();
    if matches.len() != 1 {
        return Err(invalid(
            "P-46.3 attached center must have exactly one tetrahedral descriptor",
        ));
    }
    Ok(
        match tetrahedral_descriptor_from_cip(graph, requested_center, matches[0].0, *matches[0].1)?
        {
            RsDescriptor::R => "R",
            RsDescriptor::S => "S",
        },
    )
}

pub(crate) fn p45_prefix_stereodescriptors(
    graph: &ChemicalGraphV1,
    prefix_atom_ids: &std::collections::HashSet<&str>,
) -> Result<Vec<&'static str>, NamingFailure> {
    // P-45.6.2-.3: configuration inside a cited substituent must remain
    // attached to that prefix during same-parent name selection.  Derive the
    // actual descriptors with the public P-9 CIP machinery; stored parity or
    // together/opposite flags are not substitutes for R/S and E/Z.
    let bonds = graph
        .bonds
        .iter()
        .map(|bond| (bond.id.as_str(), bond))
        .collect::<HashMap<_, _>>();
    let mut descriptors = Vec::new();
    for stereo in &graph.stereo {
        match stereo {
            StereoElementV1::Tetrahedral {
                center,
                references,
                parity,
                ..
            } if prefix_atom_ids.contains(center.as_str()) => {
                descriptors.push(
                    match tetrahedral_descriptor_from_cip(graph, center, references, *parity)? {
                        RsDescriptor::R => "R",
                        RsDescriptor::S => "S",
                    },
                );
            }
            StereoElementV1::DoubleBond {
                bond,
                left_reference,
                right_reference,
                relation,
                ..
            } => {
                let bond = bonds.get(bond.as_str()).ok_or_else(|| {
                    invalid("P-45.6 double-bond stereo references a missing bond")
                })?;
                if prefix_atom_ids.contains(bond.atoms[0].as_str())
                    && prefix_atom_ids.contains(bond.atoms[1].as_str())
                {
                    descriptors.push(
                        match double_bond_descriptor_from_cip(
                            graph,
                            bond,
                            left_reference,
                            right_reference,
                            *relation,
                        )? {
                            EzDescriptor::E => "E",
                            EzDescriptor::Z => "Z",
                        },
                    );
                }
            }
            _ => {}
        }
    }
    Ok(descriptors)
}

pub(crate) fn p44_parent_stereogenic_units(
    graph: &ChemicalGraphV1,
    parent_locants: &HashMap<&str, usize>,
) -> Result<Vec<super::preferred::P444StereogenicUnit>, NamingFailure> {
    use super::fundamentals::Locant;
    use super::preferred::{P444StereoDescriptor, P444StereogenicUnit};

    // P-44.4.1.12, PDF pp. 405-407: parent selection uses actual CIP
    // descriptors under each candidate numbering. Stored parity and
    // together/opposite relations are graph serialization data, not the
    // E/Z and R/S descriptors compared by this rule.
    let bonds = graph
        .bonds
        .iter()
        .map(|bond| (bond.id.as_str(), bond))
        .collect::<HashMap<_, _>>();
    let mut units = Vec::new();
    for stereo in &graph.stereo {
        match stereo {
            StereoElementV1::Tetrahedral {
                center,
                references,
                parity,
                ..
            } => {
                let Some(locant) = parent_locants.get(center.as_str()) else {
                    continue;
                };
                let descriptor =
                    match tetrahedral_descriptor_from_cip(graph, center, references, *parity)? {
                        RsDescriptor::R => P444StereoDescriptor::R,
                        RsDescriptor::S => P444StereoDescriptor::S,
                    };
                units.push(P444StereogenicUnit {
                    locant: Locant::Arabic(*locant),
                    descriptor,
                });
            }
            StereoElementV1::DoubleBond {
                bond,
                left_reference,
                right_reference,
                relation,
                ..
            } => {
                let bond = bonds.get(bond.as_str()).ok_or_else(|| {
                    invalid("P-44.4.1.12 double-bond stereo references a missing bond")
                })?;
                let (Some(left), Some(right)) = (
                    parent_locants.get(bond.atoms[0].as_str()),
                    parent_locants.get(bond.atoms[1].as_str()),
                ) else {
                    continue;
                };
                let descriptor = match double_bond_descriptor_from_cip(
                    graph,
                    bond,
                    left_reference,
                    right_reference,
                    *relation,
                )? {
                    EzDescriptor::E => P444StereoDescriptor::E,
                    EzDescriptor::Z => P444StereoDescriptor::Z,
                };
                units.push(P444StereogenicUnit {
                    locant: Locant::Arabic((*left).min(*right)),
                    descriptor,
                });
            }
            _ => {}
        }
    }
    Ok(units)
}

fn references_by_bond_end(
    graph: &ChemicalGraphV1,
    bond: &crate::graph::BondV1,
    first_reference: &str,
    second_reference: &str,
) -> Result<(String, String), NamingFailure> {
    let first_on_left = are_bonded(graph, &bond.atoms[0], first_reference);
    let second_on_left = are_bonded(graph, &bond.atoms[0], second_reference);
    match (first_on_left, second_on_left) {
        (true, false) => Ok((first_reference.into(), second_reference.into())),
        (false, true) => Ok((second_reference.into(), first_reference.into())),
        _ => Err(invalid(
            "double-bond stereo references cannot be assigned to opposite bond ends",
        )),
    }
}

fn flip_double_bond_relation(relation: DoubleBondRelationV1) -> DoubleBondRelationV1 {
    match relation {
        DoubleBondRelationV1::Together => DoubleBondRelationV1::Opposite,
        DoubleBondRelationV1::Opposite => DoubleBondRelationV1::Together,
    }
}

fn cip_ordered_references(
    graph: &ChemicalGraphV1,
    center: &str,
    references: Vec<StereoReferenceV1>,
) -> Result<Vec<StereoReferenceV1>, NamingFailure> {
    if references.len() < 2 {
        return Ok(references);
    }
    let mut ranked = references
        .into_iter()
        .map(|reference| {
            let key = cip_reference_key(graph, center, &reference)?;
            Ok((reference, key))
        })
        .collect::<Result<Vec<_>, NamingFailure>>()?;
    ranked.sort_by(|left, right| right.1.cmp(&left.1));
    for pair in ranked.windows(2) {
        if pair[0].1 == pair[1].1 {
            return Err(unsupported(
                "CIP ligand ranking is tied in the currently implemented sequence-rule subset",
            ));
        }
    }
    Ok(ranked.into_iter().map(|(reference, _)| reference).collect())
}

fn cip_reference_key(
    graph: &ChemicalGraphV1,
    center: &str,
    reference: &StereoReferenceV1,
) -> Result<CipReferenceKey, NamingFailure> {
    match reference {
        StereoReferenceV1::ImplicitHydrogen => Ok(CipReferenceKey {
            levels: vec![vec![CipAtomKey {
                atomic_number: 1,
                mass_number: 1,
            }]],
            stereogenic_sequence: Vec::new(),
        }),
        StereoReferenceV1::Atom(atom) => {
            let mut key = cip_atom_path_key(graph, atom, center)?;
            key.stereogenic_sequence = cip_stereogenic_sequence_key(graph, atom, center)?;
            Ok(key)
        }
    }
}

fn cip_atom_path_key(
    graph: &ChemicalGraphV1,
    atom: &str,
    previous: &str,
) -> Result<CipReferenceKey, NamingFailure> {
    const MAX_CIP_DEPTH: usize = 12;
    let mut levels = Vec::new();
    let mut frontier = vec![(atom.to_owned(), previous.to_owned())];
    // P-92.2.1.1: an implicit H is one edge farther from the root
    // than its carrier, at the same depth as explicit neighbours.
    let mut pending_hydrogens = 0usize;
    for _ in 0..MAX_CIP_DEPTH {
        if frontier.is_empty() && pending_hydrogens == 0 {
            break;
        }
        let mut level = vec![CipAtomKey {atomic_number:1,mass_number:1};pending_hydrogens];
        pending_hydrogens = 0;
        let mut next_frontier = Vec::new();
        for (current, previous) in frontier {
            level.push(cip_atom_key(graph, &current)?);
            for bond in graph
                .bonds
                .iter()
                .filter(|bond| bond.atoms[0] == current || bond.atoms[1] == current)
            {
                let neighbor = if bond.atoms[0] == current {
                    &bond.atoms[1]
                } else {
                    &bond.atoms[0]
                };
                if neighbor == &previous {
                    continue;
                }
                for _ in 0..bond_order_for_cip(bond.kind) {
                    next_frontier.push((neighbor.clone(), current.clone()));
                }
            }
            let implicit_hydrogens = graph
                .atoms
                .iter()
                .find(|atom| atom.id == current)
                .map(|atom| atom.implicit_hydrogens)
                .unwrap_or(0);
            pending_hydrogens += usize::from(implicit_hydrogens);
        }
        level.sort_by(|left, right| right.cmp(left));
        levels.push(level);
        frontier = next_frontier;
    }
    Ok(CipReferenceKey {
        levels,
        stereogenic_sequence: Vec::new(),
    })
}

fn constitutional_alkene_reference(
    graph: &ChemicalGraphV1,
    atom: &str,
    excluded: &str,
) -> Result<String, NamingFailure> {
    let mut ranked = neighbor_ids(graph, atom)?
        .into_iter()
        .filter(|neighbor| neighbor != excluded)
        .map(|neighbor| {
            let key = cip_atom_path_key(graph, &neighbor, atom)?;
            Ok((neighbor, key))
        })
        .collect::<Result<Vec<_>, NamingFailure>>()?;
    ranked.sort_by(|left, right| right.1.cmp(&left.1));
    if ranked.len() != 1
        && ranked
            .first()
            .zip(ranked.get(1))
            .is_some_and(|(left, right)| left.1 == right.1)
    {
        return Err(unsupported(
            "constitutional alkene ligand ranking remains tied",
        ));
    }
    ranked
        .into_iter()
        .next()
        .map(|(atom, _)| atom)
        .ok_or_else(|| unsupported("alkene end lacks an explicit reference"))
}

fn cip_stereogenic_sequence_key(
    graph: &ChemicalGraphV1,
    first_atom: &str,
    excluded_center: &str,
) -> Result<Vec<(std::cmp::Reverse<usize>, u8)>, NamingFailure> {
    // P-46.3.1 depends on the later CIP stereogenic-unit sequence rules:
    // constitutionally identical arms can first differ at a Z versus E
    // double bond. Traverse only the ligand side of the candidate center,
    // and use the stored geometric relation after independently confirming
    // which stored reference belongs to each alkene end. Z (seq-cis) ranks
    // before E (seq-trans) at the first stereogenic difference.
    let mut distances = HashMap::<String, usize>::new();
    let mut queue = std::collections::VecDeque::from([(first_atom.to_owned(), 0usize)]);
    while let Some((atom, distance)) = queue.pop_front() {
        if atom == excluded_center || distances.contains_key(&atom) {
            continue;
        }
        distances.insert(atom.clone(), distance);
        for neighbor in neighbor_ids(graph, &atom)? {
            if neighbor != excluded_center && !distances.contains_key(&neighbor) {
                queue.push_back((neighbor, distance + 1));
            }
        }
    }
    let bonds = graph
        .bonds
        .iter()
        .map(|bond| (bond.id.as_str(), bond))
        .collect::<HashMap<_, _>>();
    let mut key = Vec::new();
    for stereo in &graph.stereo {
        let StereoElementV1::DoubleBond {
            bond,
            left_reference,
            right_reference,
            relation,
            ..
        } = stereo
        else {
            continue;
        };
        let Some(bond) = bonds.get(bond.as_str()) else {
            return Err(invalid(
                "CIP stereogenic sequence references a missing double bond",
            ));
        };
        let (Some(left_distance), Some(right_distance)) =
            (distances.get(&bond.atoms[0]), distances.get(&bond.atoms[1]))
        else {
            continue;
        };
        let high_left = constitutional_alkene_reference(graph, &bond.atoms[0], &bond.atoms[1])?;
        let high_right = constitutional_alkene_reference(graph, &bond.atoms[1], &bond.atoms[0])?;
        let (stored_left, stored_right) =
            references_by_bond_end(graph, bond, left_reference, right_reference)?;
        let flip = (stored_left != high_left) ^ (stored_right != high_right);
        let effective = if flip {
            flip_double_bond_relation(*relation)
        } else {
            *relation
        };
        let rank = match effective {
            DoubleBondRelationV1::Together => 2,
            DoubleBondRelationV1::Opposite => 1,
        };
        key.push((
            std::cmp::Reverse((*left_distance).min(*right_distance)),
            rank,
        ));
    }
    key.sort_unstable_by(|left, right| right.cmp(left));
    Ok(key)
}

fn cip_atom_key(graph: &ChemicalGraphV1, atom_id: &str) -> Result<CipAtomKey, NamingFailure> {
    let atom = graph
        .atoms
        .iter()
        .find(|atom| atom.id == atom_id)
        .ok_or_else(|| invalid("CIP reference points to a missing atom"))?;
    Ok(CipAtomKey {
        atomic_number: atom.atomic_number,
        mass_number: atom.isotope.unwrap_or(u16::from(atom.atomic_number)),
    })
}

fn bond_order_for_cip(kind: BondKind) -> usize {
    match kind {
        BondKind::Single | BondKind::Aromatic | BondKind::Dative => 1,
        BondKind::Double => 2,
        BondKind::Triple => 3,
        BondKind::Quadruple => 4,
    }
}

fn permutation_is_odd(indices: &[usize]) -> bool {
    let mut inversions = 0;
    for left in 0..indices.len() {
        for right in (left + 1)..indices.len() {
            if indices[left] > indices[right] {
                inversions += 1;
            }
        }
    }
    inversions % 2 == 1
}

fn are_bonded(graph: &ChemicalGraphV1, left: &str, right: &str) -> bool {
    graph.bonds.iter().any(|bond| {
        (bond.atoms[0] == left && bond.atoms[1] == right)
            || (bond.atoms[0] == right && bond.atoms[1] == left)
    })
}

fn neighbor_ids(graph: &ChemicalGraphV1, atom: &str) -> Result<Vec<String>, NamingFailure> {
    let mut output = Vec::new();
    for bond in &graph.bonds {
        if bond.atoms[0] == atom {
            output.push(bond.atoms[1].clone());
        } else if bond.atoms[1] == atom {
            output.push(bond.atoms[0].clone());
        }
    }
    Ok(output)
}

fn atom_id_for_carbon_locant(graph: &ChemicalGraphV1, locant: usize) -> Option<String> {
    carbon_locant_map(graph)
        .into_iter()
        .find_map(|(atom, value)| (value == locant).then_some(atom.to_owned()))
}

fn atom_id_for_optional_carbon_locant(
    graph: &ChemicalGraphV1,
    locant: Option<usize>,
) -> Option<String> {
    match locant {
        Some(locant) => atom_id_for_carbon_locant(graph, locant),
        None => {
            let carbon_locants = carbon_locant_map(graph);
            (carbon_locants.len() == 1)
                .then(|| carbon_locants.keys().next().map(|atom| (*atom).to_owned()))
                .flatten()
        }
    }
}

fn should_render_tetrahedral_locant(graph: &ChemicalGraphV1, locant: usize) -> bool {
    if locant != 1 {
        return true;
    }
    graph
        .stereo
        .iter()
        .filter(|stereo| matches!(stereo, StereoElementV1::Tetrahedral { .. }))
        .count()
        > 1
        || carbon_locant_map(graph).len() > 1
}

fn carbon_locant_map(graph: &ChemicalGraphV1) -> HashMap<&str, usize> {
    if halo_chain(graph) {
        let Ok(plan)=halo_parent(graph) else {return HashMap::new()};
        return plan.numbering().iter().filter_map(|n| {
            let super::fundamentals::Locant::Arabic(position)=n.locant else {return None};
            graph.atoms.iter().find(|a|a.id==n.atom).map(|a|(a.id.as_str(),position))
        }).collect();
    }
    let carbon_indices = graph
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| (atom.atomic_number == 6).then_some(index))
        .collect::<Vec<_>>();
    if carbon_indices.is_empty() {
        return HashMap::new();
    }
    let by_id = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let mut carbon_adjacency = HashMap::<usize, Vec<usize>>::new();
    let mut hetero_neighbor_counts = HashMap::<usize, usize>::new();
    for &index in &carbon_indices {
        carbon_adjacency.insert(index, Vec::new());
        hetero_neighbor_counts.insert(index, 0);
    }
    for bond in &graph.bonds {
        let Some(&left) = by_id.get(bond.atoms[0].as_str()) else {
            continue;
        };
        let Some(&right) = by_id.get(bond.atoms[1].as_str()) else {
            continue;
        };
        let left_c = graph.atoms[left].atomic_number == 6;
        let right_c = graph.atoms[right].atomic_number == 6;
        match (left_c, right_c) {
            (true, true) => {
                carbon_adjacency.get_mut(&left).unwrap().push(right);
                carbon_adjacency.get_mut(&right).unwrap().push(left);
            }
            (true, false) => *hetero_neighbor_counts.get_mut(&left).unwrap() += 1,
            (false, true) => *hetero_neighbor_counts.get_mut(&right).unwrap() += 1,
            (false, false) => {}
        }
    }
    if carbon_indices.len() == 1 {
        return HashMap::from([(graph.atoms[carbon_indices[0]].id.as_str(), 1)]);
    }
    if carbon_indices
        .iter()
        .any(|index| carbon_adjacency[index].len() > 2)
    {
        return atom_id_locant_map(graph);
    }
    let endpoints = carbon_indices
        .iter()
        .copied()
        .filter(|index| carbon_adjacency[index].len() <= 1)
        .collect::<Vec<_>>();
    if endpoints.len() != 2 {
        return atom_id_locant_map(graph);
    }
    let left = carbon_path_from(&carbon_adjacency, endpoints[0], carbon_indices.len());
    let right = carbon_path_from(&carbon_adjacency, endpoints[1], carbon_indices.len());
    let order = if path_score(graph, &hetero_neighbor_counts, &left)
        <= path_score(graph, &hetero_neighbor_counts, &right)
    {
        left
    } else {
        right
    };
    order
        .into_iter()
        .enumerate()
        .map(|(index, atom_index)| (graph.atoms[atom_index].id.as_str(), index + 1))
        .collect()
}

fn atom_id_locant_map(graph: &ChemicalGraphV1) -> HashMap<&str, usize> {
    graph
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| {
            if atom.atomic_number != 6 {
                return None;
            }
            let locant = atom
                .id
                .strip_prefix('a')
                .and_then(|tail| tail.parse::<usize>().ok())
                .unwrap_or(index + 1);
            Some((atom.id.as_str(), locant))
        })
        .collect()
}

fn carbon_path_from(
    adjacency: &HashMap<usize, Vec<usize>>,
    start: usize,
    expected_len: usize,
) -> Vec<usize> {
    let mut path = Vec::with_capacity(expected_len);
    let mut previous = None;
    let mut current = start;
    loop {
        path.push(current);
        let next = adjacency[&current]
            .iter()
            .copied()
            .find(|candidate| Some(*candidate) != previous);
        let Some(next) = next else {
            break;
        };
        previous = Some(current);
        current = next;
    }
    path
}

fn path_score(
    graph: &ChemicalGraphV1,
    hetero_neighbor_counts: &HashMap<usize, usize>,
    path: &[usize],
) -> (Vec<usize>, Vec<usize>, Vec<(usize, u8)>) {
    let mut hetero_locants = Vec::new();
    let mut double_locants = Vec::new();
    let mut path_locants = HashMap::new();
    for (index, atom_index) in path.iter().copied().enumerate() {
        let locant = index + 1;
        path_locants.insert(graph.atoms[atom_index].id.as_str(), locant);
        for _ in 0..hetero_neighbor_counts[&atom_index] {
            hetero_locants.push(locant);
        }
        for bond in &graph.bonds {
            if bond.kind != BondKind::Double {
                continue;
            }
            if bond
                .atoms
                .iter()
                .any(|id| id == &graph.atoms[atom_index].id)
            {
                double_locants.push(locant);
            }
        }
    }
    double_locants.sort_unstable();
    double_locants.dedup();
    let bond_by_id = graph
        .bonds
        .iter()
        .map(|bond| (bond.id.as_str(), bond))
        .collect::<HashMap<_, _>>();
    let mut stereo_locants = Vec::new();
    for stereo in &graph.stereo {
        match stereo {
            StereoElementV1::Tetrahedral { center, parity, .. } => {
                if let Some(locant) = path_locants.get(center.as_str()).copied() {
                    let rank = match parity {
                        TetrahedralParityV1::Clockwise => 0,
                        TetrahedralParityV1::Anticlockwise => 1,
                    };
                    stereo_locants.push((locant, rank));
                }
            }
            StereoElementV1::DoubleBond { bond, relation, .. } => {
                let Some(bond) = bond_by_id.get(bond.as_str()) else {
                    continue;
                };
                let Some(left) = path_locants.get(bond.atoms[0].as_str()).copied() else {
                    continue;
                };
                let Some(right) = path_locants.get(bond.atoms[1].as_str()).copied() else {
                    continue;
                };
                let rank = match relation {
                    DoubleBondRelationV1::Together => 0,
                    DoubleBondRelationV1::Opposite => 1,
                };
                stereo_locants.push((left.min(right), rank));
            }
            StereoElementV1::EnhancedGroup { .. }
            | StereoElementV1::Extended { .. }
            | StereoElementV1::Conformation { .. }
            | StereoElementV1::Unspecified { .. } => {}
        }
    }
    stereo_locants.sort_unstable();
    if hetero_locants.is_empty() {
        (double_locants.clone(), double_locants, stereo_locants)
    } else {
        (hetero_locants, double_locants, stereo_locants)
    }
}

fn invalid(message: &str) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-9 stereochemistry nomenclature".into(),
    }
}
