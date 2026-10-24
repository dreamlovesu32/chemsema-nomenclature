//! Graph-backed suffix operations shared by the specialized P-64 through P-73 rules.
//!
//! This module intentionally starts with closed, unambiguous one-center operations.  It does not
//! accept arbitrary suffix strings and it never infers a structure from a rendered name alone.

use std::collections::{HashMap, HashSet};

use crate::english::{
    name_hydrocarbon, name_p29_acyclic_prefix, name_p29_compound_prefix, name_p29_mancude_prefix,
    name_p29_saturated_cyclic_prefix, parse_hydrocarbon_name, parse_p29_acyclic_prefix,
    parse_p29_compound_prefix, parse_p29_mancude_prefix, parse_p29_saturated_cyclic_prefix,
};
use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1, RadicalState,
};
use crate::graph_v2::{ChemicalGraphV2, InteractionKindV2, InteractionRoleV2};
use crate::{NamingFailure, NamingResult};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SpecializedRuleTopic {
    SpecializedRule,
    FamilyIntroduction,
    ChalcogenDerivative,
    CarbonylDerivative,
    AcidDerivative,
    NitrogenDerivative,
    SeniorityOrNumbering,
    PrefixMode,
    FunctionalReplacement,
    Isotope,
    Salt,
    RadicalIon,
    Zwitterion,
    Cation,
    Anion,
    Radical,
    Organometallic,
    MainGroupCompound,
    NoncarbonOxoacid,
}

pub fn classify_specialized_rule_topic(section: &str) -> Result<SpecializedRuleTopic, String> {
    match section {
        "P-63.5" => Ok(SpecializedRuleTopic::ChalcogenDerivative),
        "P-63.6" => Ok(SpecializedRuleTopic::ChalcogenDerivative),
        "P-63.7" => Ok(SpecializedRuleTopic::SpecializedRule),
        "P-63.8.1" => Ok(SpecializedRuleTopic::ChalcogenDerivative),
        "P-63.8.2" => Ok(SpecializedRuleTopic::AcidDerivative),
        "P-63.8.3" => Ok(SpecializedRuleTopic::ChalcogenDerivative),
        "P-64.0" => Ok(SpecializedRuleTopic::FamilyIntroduction),
        "P-64.1.2" => Ok(SpecializedRuleTopic::CarbonylDerivative),
        "P-64.2.2.2" => Ok(SpecializedRuleTopic::CarbonylDerivative),
        "P-64.2.2.3" => Ok(SpecializedRuleTopic::SeniorityOrNumbering),
        "P-64.2.2.4" => Ok(SpecializedRuleTopic::SpecializedRule),
        "P-64.3.1" => Ok(SpecializedRuleTopic::CarbonylDerivative),
        "P-64.3.2" => Ok(SpecializedRuleTopic::CarbonylDerivative),
        "P-64.4.1" => Ok(SpecializedRuleTopic::CarbonylDerivative),
        "P-64.4.2" => Ok(SpecializedRuleTopic::CarbonylDerivative),
        "P-64.5.2" => Ok(SpecializedRuleTopic::CarbonylDerivative),
        "P-64.6.1" => Ok(SpecializedRuleTopic::ChalcogenDerivative),
        "P-64.6.2" => Ok(SpecializedRuleTopic::SeniorityOrNumbering),
        "P-64.7.2" => Ok(SpecializedRuleTopic::CarbonylDerivative),
        "P-64.7.3" => Ok(SpecializedRuleTopic::CarbonylDerivative),
        "P-64.8" => Ok(SpecializedRuleTopic::CarbonylDerivative),
        "P-65.0" => Ok(SpecializedRuleTopic::FamilyIntroduction),
        "P-65.1.2.2" => Ok(SpecializedRuleTopic::AcidDerivative),
        "P-65.1.2.3" => Ok(SpecializedRuleTopic::SeniorityOrNumbering),
        "P-65.1.3.1" => Ok(SpecializedRuleTopic::AcidDerivative),
        "P-65.1.3.2" => Ok(SpecializedRuleTopic::AcidDerivative),
        "P-65.1.3.3" => Ok(SpecializedRuleTopic::AcidDerivative),
        "P-65.1.4" => Ok(SpecializedRuleTopic::AcidDerivative),
        "P-65.1.5.1" => Ok(SpecializedRuleTopic::AcidDerivative),
        "P-65.1.5.2" => Ok(SpecializedRuleTopic::AcidDerivative),
        "P-65.1.5.3" => Ok(SpecializedRuleTopic::AcidDerivative),
        "P-65.1.6" => Ok(SpecializedRuleTopic::AcidDerivative),
        "P-65.1.7.1" => Ok(SpecializedRuleTopic::FamilyIntroduction),
        "P-65.1.7.2" => Ok(SpecializedRuleTopic::AcidDerivative),
        "P-65.1.7.3" => Ok(SpecializedRuleTopic::AcidDerivative),
        "P-65.1.7.4" => Ok(SpecializedRuleTopic::AcidDerivative),
        "P-65.1.7.5" => Ok(SpecializedRuleTopic::CarbonylDerivative),
        "P-65.1.8" => Ok(SpecializedRuleTopic::AcidDerivative),
        "P-65.2.1" => Ok(SpecializedRuleTopic::AcidDerivative),
        "P-65.2.2" => Ok(SpecializedRuleTopic::AcidDerivative),
        "P-65.2.3" => Ok(SpecializedRuleTopic::AcidDerivative),
        "P-65.3.0" => Ok(SpecializedRuleTopic::FamilyIntroduction),
        "P-65.3.1" => Ok(SpecializedRuleTopic::AcidDerivative),
        "P-65.3.2" => Ok(SpecializedRuleTopic::AcidDerivative),
        "P-65.3.3" => Ok(SpecializedRuleTopic::AcidDerivative),
        "P-65.4.1" => Ok(SpecializedRuleTopic::FamilyIntroduction),
        "P-65.5.1" => Ok(SpecializedRuleTopic::CarbonylDerivative),
        "P-65.5.2" => Ok(SpecializedRuleTopic::CarbonylDerivative),
        "P-65.5.3" => Ok(SpecializedRuleTopic::CarbonylDerivative),
        "P-65.5.4" => Ok(SpecializedRuleTopic::CarbonylDerivative),
        "P-65.6.1" => Ok(SpecializedRuleTopic::FamilyIntroduction),
        "P-65.6.2" => Ok(SpecializedRuleTopic::AcidDerivative),
        "P-65.6.3.1" => Ok(SpecializedRuleTopic::FamilyIntroduction),
        "P-65.6.3.2" => Ok(SpecializedRuleTopic::FamilyIntroduction),
        "P-65.6.3.3.1" => Ok(SpecializedRuleTopic::AcidDerivative),
        "P-65.6.3.3.2" => Ok(SpecializedRuleTopic::AcidDerivative),
        "P-65.6.3.3.3" => Ok(SpecializedRuleTopic::AcidDerivative),
        "P-65.6.3.3.4" => Ok(SpecializedRuleTopic::AcidDerivative),
        "P-65.6.3.3.5" => Ok(SpecializedRuleTopic::AcidDerivative),
        "P-65.6.3.3.6" => Ok(SpecializedRuleTopic::AcidDerivative),
        "P-65.6.3.3.7" => Ok(SpecializedRuleTopic::AcidDerivative),
        "P-65.6.3.4" => Ok(SpecializedRuleTopic::AcidDerivative),
        "P-65.6.3.5" => Ok(SpecializedRuleTopic::AcidDerivative),
        "P-65.6.3.6" => Ok(SpecializedRuleTopic::CarbonylDerivative),
        "P-65.7.0" => Ok(SpecializedRuleTopic::FamilyIntroduction),
        "P-65.7.1" => Ok(SpecializedRuleTopic::CarbonylDerivative),
        "P-65.7.2" => Ok(SpecializedRuleTopic::CarbonylDerivative),
        "P-65.7.3" => Ok(SpecializedRuleTopic::ChalcogenDerivative),
        "P-65.7.4" => Ok(SpecializedRuleTopic::ChalcogenDerivative),
        "P-65.7.5" => Ok(SpecializedRuleTopic::ChalcogenDerivative),
        "P-65.7.6" => Ok(SpecializedRuleTopic::CarbonylDerivative),
        "P-65.7.7" => Ok(SpecializedRuleTopic::CarbonylDerivative),
        "P-66.0" => Ok(SpecializedRuleTopic::FamilyIntroduction),
        "P-66.1.0" => Ok(SpecializedRuleTopic::FamilyIntroduction),
        "P-66.1.1.1" => Ok(SpecializedRuleTopic::NitrogenDerivative),
        "P-66.1.1.2" => Ok(SpecializedRuleTopic::NitrogenDerivative),
        "P-66.1.1.3" => Ok(SpecializedRuleTopic::NitrogenDerivative),
        "P-66.1.1.4" => Ok(SpecializedRuleTopic::NitrogenDerivative),
        "P-66.1.2" => Ok(SpecializedRuleTopic::NitrogenDerivative),
        "P-66.1.3" => Ok(SpecializedRuleTopic::NitrogenDerivative),
        "P-66.1.4" => Ok(SpecializedRuleTopic::ChalcogenDerivative),
        "P-66.1.5" => Ok(SpecializedRuleTopic::NitrogenDerivative),
        "P-66.1.6.1" => Ok(SpecializedRuleTopic::NitrogenDerivative),
        "P-66.1.6.2" => Ok(SpecializedRuleTopic::NitrogenDerivative),
        "P-66.1.6.3" => Ok(SpecializedRuleTopic::NitrogenDerivative),
        "P-66.1.7" => Ok(SpecializedRuleTopic::NitrogenDerivative),
        "P-66.2.1" => Ok(SpecializedRuleTopic::NitrogenDerivative),
        "P-66.2.2" => Ok(SpecializedRuleTopic::NitrogenDerivative),
        "P-66.3.0" => Ok(SpecializedRuleTopic::FamilyIntroduction),
        "P-66.3.1" => Ok(SpecializedRuleTopic::NitrogenDerivative),
        "P-66.3.2" => Ok(SpecializedRuleTopic::NitrogenDerivative),
        "P-66.3.3" => Ok(SpecializedRuleTopic::NitrogenDerivative),
        "P-66.3.4" => Ok(SpecializedRuleTopic::NitrogenDerivative),
        "P-66.3.5" => Ok(SpecializedRuleTopic::NitrogenDerivative),
        "P-66.3.6" => Ok(SpecializedRuleTopic::NitrogenDerivative),
        "P-66.4.1.1" => Ok(SpecializedRuleTopic::NitrogenDerivative),
        "P-66.4.1.2" => Ok(SpecializedRuleTopic::NitrogenDerivative),
        "P-66.4.1.3" => Ok(SpecializedRuleTopic::NitrogenDerivative),
        "P-66.4.1.4" => Ok(SpecializedRuleTopic::NitrogenDerivative),
        "P-66.4.1.5" => Ok(SpecializedRuleTopic::ChalcogenDerivative),
        "P-66.4.1.6" => Ok(SpecializedRuleTopic::Anion),
        "P-66.4.2.1" => Ok(SpecializedRuleTopic::SpecializedRule),
        "P-66.4.2.2" => Ok(SpecializedRuleTopic::AcidDerivative),
        "P-66.4.2.3" => Ok(SpecializedRuleTopic::SpecializedRule),
        "P-66.4.3.1" => Ok(SpecializedRuleTopic::NitrogenDerivative),
        "P-66.4.3.2" => Ok(SpecializedRuleTopic::Cation),
        "P-66.4.3.3" => Ok(SpecializedRuleTopic::NitrogenDerivative),
        "P-66.4.3.4" => Ok(SpecializedRuleTopic::NitrogenDerivative),
        "P-66.4.4" => Ok(SpecializedRuleTopic::Anion),
        "P-66.5.0" => Ok(SpecializedRuleTopic::FamilyIntroduction),
        "P-66.5.1" => Ok(SpecializedRuleTopic::NitrogenDerivative),
        "P-66.5.2" => Ok(SpecializedRuleTopic::NitrogenDerivative),
        "P-66.5.3" => Ok(SpecializedRuleTopic::Anion),
        "P-66.5.4" => Ok(SpecializedRuleTopic::Anion),
        "P-66.6.0" => Ok(SpecializedRuleTopic::FamilyIntroduction),
        "P-66.6.2" => Ok(SpecializedRuleTopic::AcidDerivative),
        "P-66.6.3" => Ok(SpecializedRuleTopic::ChalcogenDerivative),
        "P-66.6.5" => Ok(SpecializedRuleTopic::ChalcogenDerivative),
        "P-67.0" => Ok(SpecializedRuleTopic::NoncarbonOxoacid),
        "P-67.1.1" => Ok(SpecializedRuleTopic::NoncarbonOxoacid),
        "P-67.1.2.1" => Ok(SpecializedRuleTopic::NoncarbonOxoacid),
        "P-67.1.2.2" => Ok(SpecializedRuleTopic::NoncarbonOxoacid),
        "P-67.1.2.3" => Ok(SpecializedRuleTopic::NoncarbonOxoacid),
        "P-67.1.2.4" => Ok(SpecializedRuleTopic::NoncarbonOxoacid),
        "P-67.1.2.5" => Ok(SpecializedRuleTopic::Anion),
        "P-67.1.2.6" => Ok(SpecializedRuleTopic::Anion),
        "P-67.1.3" => Ok(SpecializedRuleTopic::Salt),
        "P-67.1.4.1.1" => Ok(SpecializedRuleTopic::NoncarbonOxoacid),
        "P-67.1.4.1.2" => Ok(SpecializedRuleTopic::NoncarbonOxoacid),
        "P-67.1.4.1.3" => Ok(SpecializedRuleTopic::NoncarbonOxoacid),
        "P-67.1.4.2" => Ok(SpecializedRuleTopic::NoncarbonOxoacid),
        "P-67.1.4.3" => Ok(SpecializedRuleTopic::NoncarbonOxoacid),
        "P-67.1.4.4" => Ok(SpecializedRuleTopic::NoncarbonOxoacid),
        "P-67.1.4.5" => Ok(SpecializedRuleTopic::NoncarbonOxoacid),
        "P-67.1.5" => Ok(SpecializedRuleTopic::NoncarbonOxoacid),
        "P-67.1.6" => Ok(SpecializedRuleTopic::NoncarbonOxoacid),
        "P-67.2.1" => Ok(SpecializedRuleTopic::NoncarbonOxoacid),
        "P-67.2.2" => Ok(SpecializedRuleTopic::NoncarbonOxoacid),
        "P-67.2.3" => Ok(SpecializedRuleTopic::Anion),
        "P-67.2.4" => Ok(SpecializedRuleTopic::Anion),
        "P-67.2.5" => Ok(SpecializedRuleTopic::Anion),
        "P-67.2.6" => Ok(SpecializedRuleTopic::NoncarbonOxoacid),
        "P-67.3.1" => Ok(SpecializedRuleTopic::NoncarbonOxoacid),
        "P-67.3.2" => Ok(SpecializedRuleTopic::NoncarbonOxoacid),
        "P-68.0" => Ok(SpecializedRuleTopic::MainGroupCompound),
        "P-68.1.1" => Ok(SpecializedRuleTopic::Anion),
        "P-68.1.2" => Ok(SpecializedRuleTopic::Anion),
        "P-68.1.3" => Ok(SpecializedRuleTopic::Cation),
        "P-68.1.4" => Ok(SpecializedRuleTopic::MainGroupCompound),
        "P-68.1.5.1" => Ok(SpecializedRuleTopic::MainGroupCompound),
        "P-68.1.5.2" => Ok(SpecializedRuleTopic::MainGroupCompound),
        "P-68.1.6.1" => Ok(SpecializedRuleTopic::MainGroupCompound),
        "P-68.1.6.2" => Ok(SpecializedRuleTopic::MainGroupCompound),
        "P-68.1.6.3" => Ok(SpecializedRuleTopic::MainGroupCompound),
        "P-68.2.0" => Ok(SpecializedRuleTopic::MainGroupCompound),
        "P-68.2.1" => Ok(SpecializedRuleTopic::Cation),
        "P-68.2.2" => Ok(SpecializedRuleTopic::Anion),
        "P-68.2.3" => Ok(SpecializedRuleTopic::Cation),
        "P-68.2.4" => Ok(SpecializedRuleTopic::MainGroupCompound),
        "P-68.2.5" => Ok(SpecializedRuleTopic::MainGroupCompound),
        "P-68.2.6" => Ok(SpecializedRuleTopic::MainGroupCompound),
        "P-68.3.1.0" => Ok(SpecializedRuleTopic::MainGroupCompound),
        "P-68.3.1.1" => Ok(SpecializedRuleTopic::MainGroupCompound),
        "P-68.3.1.2" => Ok(SpecializedRuleTopic::Anion),
        "P-68.3.1.3.1" => Ok(SpecializedRuleTopic::MainGroupCompound),
        "P-68.3.1.3.2" => Ok(SpecializedRuleTopic::MainGroupCompound),
        "P-68.3.1.3.3" => Ok(SpecializedRuleTopic::MainGroupCompound),
        "P-68.3.1.3.4" => Ok(SpecializedRuleTopic::Anion),
        "P-68.3.1.3.5" => Ok(SpecializedRuleTopic::MainGroupCompound),
        "P-68.3.1.3.6" => Ok(SpecializedRuleTopic::MainGroupCompound),
        "P-68.3.1.3.7" => Ok(SpecializedRuleTopic::MainGroupCompound),
        "P-68.3.1.4" => Ok(SpecializedRuleTopic::MainGroupCompound),
        "P-68.3.2.1" => Ok(SpecializedRuleTopic::MainGroupCompound),
        "P-68.3.2.2" => Ok(SpecializedRuleTopic::Anion),
        "P-68.3.2.3" => Ok(SpecializedRuleTopic::MainGroupCompound),
        "P-68.3.3" => Ok(SpecializedRuleTopic::MainGroupCompound),
        "P-68.4.0" => Ok(SpecializedRuleTopic::MainGroupCompound),
        "P-68.4.1" => Ok(SpecializedRuleTopic::MainGroupCompound),
        "P-68.4.2" => Ok(SpecializedRuleTopic::MainGroupCompound),
        "P-68.4.3.1" => Ok(SpecializedRuleTopic::MainGroupCompound),
        "P-68.4.3.2" => Ok(SpecializedRuleTopic::Cation),
        "P-68.4.3.3" => Ok(SpecializedRuleTopic::Anion),
        "P-68.4.3.4" => Ok(SpecializedRuleTopic::MainGroupCompound),
        "P-68.4.3.5" => Ok(SpecializedRuleTopic::MainGroupCompound),
        "P-68.4.3.6" => Ok(SpecializedRuleTopic::Anion),
        "P-68.4.3.7" => Ok(SpecializedRuleTopic::Anion),
        "P-68.4.3.8" => Ok(SpecializedRuleTopic::Anion),
        "P-68.5.0" => Ok(SpecializedRuleTopic::MainGroupCompound),
        "P-68.5.1" => Ok(SpecializedRuleTopic::Anion),
        "P-68.5.2" => Ok(SpecializedRuleTopic::MainGroupCompound),
        "P-68.5.3" => Ok(SpecializedRuleTopic::Anion),
        "P-69.0" => Ok(SpecializedRuleTopic::Organometallic),
        "P-69.1" => Ok(SpecializedRuleTopic::Organometallic),
        "P-69.2.1" => Ok(SpecializedRuleTopic::Organometallic),
        "P-69.2.2" => Ok(SpecializedRuleTopic::Organometallic),
        "P-69.2.3" => Ok(SpecializedRuleTopic::Organometallic),
        "P-69.2.4" => Ok(SpecializedRuleTopic::Organometallic),
        "P-69.2.5" => Ok(SpecializedRuleTopic::Organometallic),
        "P-69.2.6" => Ok(SpecializedRuleTopic::Organometallic),
        "P-69.2.7" => Ok(SpecializedRuleTopic::Organometallic),
        "P-69.3" => Ok(SpecializedRuleTopic::Organometallic),
        "P-69.4" => Ok(SpecializedRuleTopic::Organometallic),
        "P-69.5.1" => Ok(SpecializedRuleTopic::Anion),
        "P-69.5.2" => Ok(SpecializedRuleTopic::Organometallic),
        "P-69.5.3" => Ok(SpecializedRuleTopic::Organometallic),
        "P-70.1" => Ok(SpecializedRuleTopic::Radical),
        "P-70.2" => Ok(SpecializedRuleTopic::Radical),
        "P-70.3.1" => Ok(SpecializedRuleTopic::Radical),
        "P-70.3.2" => Ok(SpecializedRuleTopic::Radical),
        "P-70.3.3" => Ok(SpecializedRuleTopic::Radical),
        "P-70.4" => Ok(SpecializedRuleTopic::Radical),
        "P-71.1" => Ok(SpecializedRuleTopic::Radical),
        "P-71.2.1" => Ok(SpecializedRuleTopic::Radical),
        "P-71.2.2" => Ok(SpecializedRuleTopic::Radical),
        "P-71.2.3" => Ok(SpecializedRuleTopic::Radical),
        "P-71.2.4" => Ok(SpecializedRuleTopic::Radical),
        "P-71.2.5" => Ok(SpecializedRuleTopic::Radical),
        "P-71.2.6" => Ok(SpecializedRuleTopic::Radical),
        "P-71.3.1" => Ok(SpecializedRuleTopic::Radical),
        "P-71.3.2" => Ok(SpecializedRuleTopic::Anion),
        "P-71.3.3" => Ok(SpecializedRuleTopic::Anion),
        "P-71.3.4" => Ok(SpecializedRuleTopic::Radical),
        "P-71.4" => Ok(SpecializedRuleTopic::Radical),
        "P-71.5" => Ok(SpecializedRuleTopic::Radical),
        "P-71.6" => Ok(SpecializedRuleTopic::Anion),
        "P-71.7" => Ok(SpecializedRuleTopic::Radical),
        "P-72.1" => Ok(SpecializedRuleTopic::Anion),
        "P-72.2.1" => Ok(SpecializedRuleTopic::Anion),
        "P-72.2.2.1" => Ok(SpecializedRuleTopic::Anion),
        "P-72.2.2.2.1" => Ok(SpecializedRuleTopic::Anion),
        "P-72.2.2.2.2" => Ok(SpecializedRuleTopic::Anion),
        "P-72.2.2.2.3" => Ok(SpecializedRuleTopic::Anion),
        "P-72.2.2.2.4" => Ok(SpecializedRuleTopic::Anion),
        "P-72.3" => Ok(SpecializedRuleTopic::Anion),
        "P-72.4" => Ok(SpecializedRuleTopic::Anion),
        "P-72.5.1" => Ok(SpecializedRuleTopic::Anion),
        "P-72.5.2" => Ok(SpecializedRuleTopic::Anion),
        "P-72.5.3" => Ok(SpecializedRuleTopic::Anion),
        "P-72.6.1" => Ok(SpecializedRuleTopic::Anion),
        "P-72.6.2" => Ok(SpecializedRuleTopic::Anion),
        "P-72.6.3" => Ok(SpecializedRuleTopic::Anion),
        "P-72.7" => Ok(SpecializedRuleTopic::Anion),
        "P-72.8.1" => Ok(SpecializedRuleTopic::Anion),
        "P-72.8.2" => Ok(SpecializedRuleTopic::Anion),
        "P-73.0" => Ok(SpecializedRuleTopic::Cation),
        "P-73.1.1" => Ok(SpecializedRuleTopic::Cation),
        "P-73.1.2.1" => Ok(SpecializedRuleTopic::Cation),
        "P-73.1.2.2" => Ok(SpecializedRuleTopic::Cation),
        "P-73.2.1" => Ok(SpecializedRuleTopic::Cation),
        "P-73.2.2.1" => Ok(SpecializedRuleTopic::Cation),
        "P-73.2.2.2" => Ok(SpecializedRuleTopic::Cation),
        "P-73.2.2.3" => Ok(SpecializedRuleTopic::Cation),
        "P-73.2.3" => Ok(SpecializedRuleTopic::Cation),
        "P-73.3.1" => Ok(SpecializedRuleTopic::Cation),
        "P-73.3.2" => Ok(SpecializedRuleTopic::Cation),
        "P-73.4" => Ok(SpecializedRuleTopic::Cation),
        "P-73.5.1" => Ok(SpecializedRuleTopic::Cation),
        "P-73.5.2" => Ok(SpecializedRuleTopic::Cation),
        "P-73.5.3" => Ok(SpecializedRuleTopic::Cation),
        "P-73.6" => Ok(SpecializedRuleTopic::Cation),
        "P-73.7" => Ok(SpecializedRuleTopic::Cation),
        "P-73.8.1" => Ok(SpecializedRuleTopic::Cation),
        "P-73.8.2" => Ok(SpecializedRuleTopic::Cation),
        "P-74.0" => Ok(SpecializedRuleTopic::Zwitterion),
        "P-74.1.1" => Ok(SpecializedRuleTopic::Zwitterion),
        "P-74.1.2" => Ok(SpecializedRuleTopic::Zwitterion),
        "P-74.1.3" => Ok(SpecializedRuleTopic::Zwitterion),
        "P-74.2.1.1" => Ok(SpecializedRuleTopic::Zwitterion),
        "P-74.2.1.2" => Ok(SpecializedRuleTopic::Zwitterion),
        "P-74.2.1.3" => Ok(SpecializedRuleTopic::Zwitterion),
        "P-74.2.1.4" => Ok(SpecializedRuleTopic::Zwitterion),
        "P-74.2.1.5" => Ok(SpecializedRuleTopic::Zwitterion),
        "P-74.2.2.1" => Ok(SpecializedRuleTopic::Zwitterion),
        "P-74.2.2.2" => Ok(SpecializedRuleTopic::Zwitterion),
        "P-74.2.2.3" => Ok(SpecializedRuleTopic::Zwitterion),
        "P-74.2.3" => Ok(SpecializedRuleTopic::Zwitterion),
        "P-75.1" => Ok(SpecializedRuleTopic::RadicalIon),
        "P-75.2.1" => Ok(SpecializedRuleTopic::RadicalIon),
        "P-75.2.2" => Ok(SpecializedRuleTopic::RadicalIon),
        "P-75.2.3" => Ok(SpecializedRuleTopic::RadicalIon),
        "P-75.2.4" => Ok(SpecializedRuleTopic::RadicalIon),
        "P-75.3.1" => Ok(SpecializedRuleTopic::RadicalIon),
        "P-75.3.2" => Ok(SpecializedRuleTopic::RadicalIon),
        "P-75.4" => Ok(SpecializedRuleTopic::RadicalIon),
        // P-76: the .1 spelling is a historical API alias, not a printed subsection.
        "P-76" | "P-76.1" => Ok(SpecializedRuleTopic::Radical),
        "P-77.1.1" => Ok(SpecializedRuleTopic::Salt),
        "P-77.1.2" => Ok(SpecializedRuleTopic::Salt),
        "P-77.1.3" => Ok(SpecializedRuleTopic::Salt),
        "P-77.2.1" => Ok(SpecializedRuleTopic::Salt),
        "P-77.2.2" => Ok(SpecializedRuleTopic::Salt),
        "P-77.3.1" => Ok(SpecializedRuleTopic::Salt),
        "P-77.3.2" => Ok(SpecializedRuleTopic::Salt),
        "P-80" => Ok(SpecializedRuleTopic::Isotope),
        "P-81.1" => Ok(SpecializedRuleTopic::Isotope),
        "P-81.2" => Ok(SpecializedRuleTopic::Isotope),
        "P-81.3" => Ok(SpecializedRuleTopic::Isotope),
        "P-81.4" => Ok(SpecializedRuleTopic::Isotope),
        "P-81.5" => Ok(SpecializedRuleTopic::Isotope),
        "P-82.0" => Ok(SpecializedRuleTopic::Isotope),
        "P-82.1" => Ok(SpecializedRuleTopic::Isotope),
        _ => Err(format!("unsupported specialized rule section: {section}")),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P67NoncarbonOxoacidRoute {
    PreselectedMononuclearAcid,
    FunctionalReplacementInfix,
    FunctionalReplacementPrefix,
    AcidHalideOrPseudohalide,
    AmideHydrazideOrAmidineDerivative,
    SaltEsterOrAnhydride,
    SubstituentPrefix,
    SeniorityOrAciNitro,
    PolynuclearAcid,
    PolyacidNameDilemma,
}

pub fn p67_noncarbon_oxoacid_route(section: &str) -> Result<P67NoncarbonOxoacidRoute, String> {
    match section {
        // P-67.0/P-67.1.1: retained/preselected noncarbon oxoacid parents are
        // used as functional parents for organic derivatives.
        "P-67.0" | "P-67.1.1" => Ok(P67NoncarbonOxoacidRoute::PreselectedMononuclearAcid),
        // P-67.1.2.1/.3/.4 and P-67.2.2: mononuclear listed acids use infixes;
        // polynuclear acids use source-bounded functional replacement prefixes.
        "P-67.1.2.1" | "P-67.1.2.3" | "P-67.1.2.4" | "P-67.2.2" => {
            Ok(P67NoncarbonOxoacidRoute::FunctionalReplacementInfix)
        }
        // P-67.1.2.2 records the exceptional prefix-modified mononuclear acids.
        "P-67.1.2.2" => Ok(P67NoncarbonOxoacidRoute::FunctionalReplacementPrefix),
        // P-67.1.2.5/P-67.2.3: acid halides and pseudohalides use functional
        // class names and respect halide/pseudohalide seniority.
        "P-67.1.2.5" | "P-67.2.3" => Ok(P67NoncarbonOxoacidRoute::AcidHalideOrPseudohalide),
        // P-67.1.2.6/P-67.2.4: amides, hydrazides, and related nitrogen
        // derivatives are formed from the noncarbon acid parent.
        "P-67.1.2.6" | "P-67.2.4" => {
            Ok(P67NoncarbonOxoacidRoute::AmideHydrazideOrAmidineDerivative)
        }
        // P-67.1.3/P-67.2.5: salts, esters, and anhydrides use functional class
        // construction rather than simple organic suffix replacement.
        "P-67.1.3" | "P-67.2.5" => Ok(P67NoncarbonOxoacidRoute::SaltEsterOrAnhydride),
        // P-67.1.4 and P-67.2.6: when a senior suffix is present the noncarbon
        // acid-derived group is expressed as a substituent prefix.
        "P-67.1.4.1.1" | "P-67.1.4.1.2" | "P-67.1.4.1.3" | "P-67.1.4.2" | "P-67.1.4.3"
        | "P-67.1.4.4" | "P-67.1.4.5" | "P-67.2.6" => {
            Ok(P67NoncarbonOxoacidRoute::SubstituentPrefix)
        }
        // P-67.1.5 and P-67.1.6 are ordering/aci-nitro boundary rules.
        "P-67.1.5" | "P-67.1.6" => Ok(P67NoncarbonOxoacidRoute::SeniorityOrAciNitro),
        // P-67.2.1/P-67.3.1 cover di-/polynuclear acid parents, including
        // polyacids that cannot be derived from the fundamental oxoacid list.
        "P-67.2.1" | "P-67.3.1" => Ok(P67NoncarbonOxoacidRoute::PolynuclearAcid),
        // P-67.3.2 explicitly records the disulfurous acid naming dilemma.
        "P-67.3.2" => Ok(P67NoncarbonOxoacidRoute::PolyacidNameDilemma),
        _ => Err(format!(
            "P-67 noncarbon oxoacid route table does not contain section `{section}`"
        )),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P671MononuclearAcidMode {
    FunctionalReplacementInfix,
    FunctionalReplacementPrefix,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct P6711MononuclearAcidSpec {
    name: &'static str,
    central_atomic_number: u8,
    central_hydrogens: u8,
    doubly_bonded_oxygen: u8,
    hydroxyl_groups: u8,
}

/// P-67.1.1.1, PDF pp. 691-692: preferred/preselected mononuclear
/// noncarbon oxoacid parents.  The table is keyed by actual graph facts,
/// rather than by a family-only classifier.  Names printed only as
/// nonpreferred alternatives (`arsenic acid`, `antimonic acid`,
/// `antimonous acid`, and `orthosilicic acid`) are deliberately absent.
///
/// H2N-OH is also absent: P-67.1.1 prints `hydroxylamine` as its
/// preselected name and sends that parent to P-68.3.1.1/P-34.1.  The
/// earlier retained-functional-parent route therefore owns that graph.
const P67_1_1_MONONUCLEAR_ACIDS: &[P6711MononuclearAcidSpec] = &[
    P6711MononuclearAcidSpec {
        name: "arsinic acid",
        central_atomic_number: 33,
        central_hydrogens: 2,
        doubly_bonded_oxygen: 1,
        hydroxyl_groups: 1,
    },
    P6711MononuclearAcidSpec {
        name: "arsinous acid",
        central_atomic_number: 33,
        central_hydrogens: 2,
        doubly_bonded_oxygen: 0,
        hydroxyl_groups: 1,
    },
    P6711MononuclearAcidSpec {
        name: "arsonic acid",
        central_atomic_number: 33,
        central_hydrogens: 1,
        doubly_bonded_oxygen: 1,
        hydroxyl_groups: 2,
    },
    P6711MononuclearAcidSpec {
        name: "arsonous acid",
        central_atomic_number: 33,
        central_hydrogens: 1,
        doubly_bonded_oxygen: 0,
        hydroxyl_groups: 2,
    },
    P6711MononuclearAcidSpec {
        name: "arsoric acid",
        central_atomic_number: 33,
        central_hydrogens: 0,
        doubly_bonded_oxygen: 1,
        hydroxyl_groups: 3,
    },
    P6711MononuclearAcidSpec {
        name: "arsorous acid",
        central_atomic_number: 33,
        central_hydrogens: 0,
        doubly_bonded_oxygen: 0,
        hydroxyl_groups: 3,
    },
    P6711MononuclearAcidSpec {
        name: "azinic acid",
        central_atomic_number: 7,
        central_hydrogens: 2,
        doubly_bonded_oxygen: 1,
        hydroxyl_groups: 1,
    },
    P6711MononuclearAcidSpec {
        name: "azonic acid",
        central_atomic_number: 7,
        central_hydrogens: 1,
        doubly_bonded_oxygen: 1,
        hydroxyl_groups: 2,
    },
    P6711MononuclearAcidSpec {
        name: "azonous acid",
        central_atomic_number: 7,
        central_hydrogens: 1,
        doubly_bonded_oxygen: 0,
        hydroxyl_groups: 2,
    },
    P6711MononuclearAcidSpec {
        name: "nitroric acid",
        central_atomic_number: 7,
        central_hydrogens: 0,
        doubly_bonded_oxygen: 1,
        hydroxyl_groups: 3,
    },
    P6711MononuclearAcidSpec {
        name: "azorous acid",
        central_atomic_number: 7,
        central_hydrogens: 0,
        doubly_bonded_oxygen: 0,
        hydroxyl_groups: 3,
    },
    P6711MononuclearAcidSpec {
        name: "nitric acid",
        central_atomic_number: 7,
        central_hydrogens: 0,
        doubly_bonded_oxygen: 2,
        hydroxyl_groups: 1,
    },
    P6711MononuclearAcidSpec {
        name: "nitrous acid",
        central_atomic_number: 7,
        central_hydrogens: 0,
        doubly_bonded_oxygen: 1,
        hydroxyl_groups: 1,
    },
    P6711MononuclearAcidSpec {
        name: "boric acid",
        central_atomic_number: 5,
        central_hydrogens: 0,
        doubly_bonded_oxygen: 0,
        hydroxyl_groups: 3,
    },
    P6711MononuclearAcidSpec {
        name: "borinic acid",
        central_atomic_number: 5,
        central_hydrogens: 2,
        doubly_bonded_oxygen: 0,
        hydroxyl_groups: 1,
    },
    P6711MononuclearAcidSpec {
        name: "boronic acid",
        central_atomic_number: 5,
        central_hydrogens: 1,
        doubly_bonded_oxygen: 0,
        hydroxyl_groups: 2,
    },
    P6711MononuclearAcidSpec {
        name: "perfluoric acid",
        central_atomic_number: 9,
        central_hydrogens: 0,
        doubly_bonded_oxygen: 3,
        hydroxyl_groups: 1,
    },
    P6711MononuclearAcidSpec {
        name: "hypofluorous acid",
        central_atomic_number: 9,
        central_hydrogens: 0,
        doubly_bonded_oxygen: 0,
        hydroxyl_groups: 1,
    },
    P6711MononuclearAcidSpec {
        name: "perchloric acid",
        central_atomic_number: 17,
        central_hydrogens: 0,
        doubly_bonded_oxygen: 3,
        hydroxyl_groups: 1,
    },
    P6711MononuclearAcidSpec {
        name: "chloric acid",
        central_atomic_number: 17,
        central_hydrogens: 0,
        doubly_bonded_oxygen: 2,
        hydroxyl_groups: 1,
    },
    P6711MononuclearAcidSpec {
        name: "chlorous acid",
        central_atomic_number: 17,
        central_hydrogens: 0,
        doubly_bonded_oxygen: 1,
        hydroxyl_groups: 1,
    },
    P6711MononuclearAcidSpec {
        name: "hypochlorous acid",
        central_atomic_number: 17,
        central_hydrogens: 0,
        doubly_bonded_oxygen: 0,
        hydroxyl_groups: 1,
    },
    P6711MononuclearAcidSpec {
        name: "perbromic acid",
        central_atomic_number: 35,
        central_hydrogens: 0,
        doubly_bonded_oxygen: 3,
        hydroxyl_groups: 1,
    },
    P6711MononuclearAcidSpec {
        name: "bromic acid",
        central_atomic_number: 35,
        central_hydrogens: 0,
        doubly_bonded_oxygen: 2,
        hydroxyl_groups: 1,
    },
    P6711MononuclearAcidSpec {
        name: "bromous acid",
        central_atomic_number: 35,
        central_hydrogens: 0,
        doubly_bonded_oxygen: 1,
        hydroxyl_groups: 1,
    },
    P6711MononuclearAcidSpec {
        name: "hypobromous acid",
        central_atomic_number: 35,
        central_hydrogens: 0,
        doubly_bonded_oxygen: 0,
        hydroxyl_groups: 1,
    },
    P6711MononuclearAcidSpec {
        name: "periodic acid",
        central_atomic_number: 53,
        central_hydrogens: 0,
        doubly_bonded_oxygen: 3,
        hydroxyl_groups: 1,
    },
    P6711MononuclearAcidSpec {
        name: "iodic acid",
        central_atomic_number: 53,
        central_hydrogens: 0,
        doubly_bonded_oxygen: 2,
        hydroxyl_groups: 1,
    },
    P6711MononuclearAcidSpec {
        name: "iodous acid",
        central_atomic_number: 53,
        central_hydrogens: 0,
        doubly_bonded_oxygen: 1,
        hydroxyl_groups: 1,
    },
    P6711MononuclearAcidSpec {
        name: "hypoiodous acid",
        central_atomic_number: 53,
        central_hydrogens: 0,
        doubly_bonded_oxygen: 0,
        hydroxyl_groups: 1,
    },
    P6711MononuclearAcidSpec {
        name: "phosphinic acid",
        central_atomic_number: 15,
        central_hydrogens: 2,
        doubly_bonded_oxygen: 1,
        hydroxyl_groups: 1,
    },
    P6711MononuclearAcidSpec {
        name: "phosphinous acid",
        central_atomic_number: 15,
        central_hydrogens: 2,
        doubly_bonded_oxygen: 0,
        hydroxyl_groups: 1,
    },
    P6711MononuclearAcidSpec {
        name: "phosphonic acid",
        central_atomic_number: 15,
        central_hydrogens: 1,
        doubly_bonded_oxygen: 1,
        hydroxyl_groups: 2,
    },
    P6711MononuclearAcidSpec {
        name: "phosphonous acid",
        central_atomic_number: 15,
        central_hydrogens: 1,
        doubly_bonded_oxygen: 0,
        hydroxyl_groups: 2,
    },
    P6711MononuclearAcidSpec {
        name: "phosphoric acid",
        central_atomic_number: 15,
        central_hydrogens: 0,
        doubly_bonded_oxygen: 1,
        hydroxyl_groups: 3,
    },
    P6711MononuclearAcidSpec {
        name: "phosphorous acid",
        central_atomic_number: 15,
        central_hydrogens: 0,
        doubly_bonded_oxygen: 0,
        hydroxyl_groups: 3,
    },
    P6711MononuclearAcidSpec {
        name: "selenic acid",
        central_atomic_number: 34,
        central_hydrogens: 0,
        doubly_bonded_oxygen: 2,
        hydroxyl_groups: 2,
    },
    P6711MononuclearAcidSpec {
        name: "selenous acid",
        central_atomic_number: 34,
        central_hydrogens: 0,
        doubly_bonded_oxygen: 1,
        hydroxyl_groups: 2,
    },
    P6711MononuclearAcidSpec {
        name: "silicic acid",
        central_atomic_number: 14,
        central_hydrogens: 0,
        doubly_bonded_oxygen: 0,
        hydroxyl_groups: 4,
    },
    P6711MononuclearAcidSpec {
        name: "stibinic acid",
        central_atomic_number: 51,
        central_hydrogens: 2,
        doubly_bonded_oxygen: 1,
        hydroxyl_groups: 1,
    },
    P6711MononuclearAcidSpec {
        name: "stibinous acid",
        central_atomic_number: 51,
        central_hydrogens: 2,
        doubly_bonded_oxygen: 0,
        hydroxyl_groups: 1,
    },
    P6711MononuclearAcidSpec {
        name: "stibonic acid",
        central_atomic_number: 51,
        central_hydrogens: 1,
        doubly_bonded_oxygen: 1,
        hydroxyl_groups: 2,
    },
    P6711MononuclearAcidSpec {
        name: "stibonous acid",
        central_atomic_number: 51,
        central_hydrogens: 1,
        doubly_bonded_oxygen: 0,
        hydroxyl_groups: 2,
    },
    P6711MononuclearAcidSpec {
        name: "stiboric acid",
        central_atomic_number: 51,
        central_hydrogens: 0,
        doubly_bonded_oxygen: 1,
        hydroxyl_groups: 3,
    },
    P6711MononuclearAcidSpec {
        name: "stiborous acid",
        central_atomic_number: 51,
        central_hydrogens: 0,
        doubly_bonded_oxygen: 0,
        hydroxyl_groups: 3,
    },
    P6711MononuclearAcidSpec {
        name: "sulfuric acid",
        central_atomic_number: 16,
        central_hydrogens: 0,
        doubly_bonded_oxygen: 2,
        hydroxyl_groups: 2,
    },
    P6711MononuclearAcidSpec {
        name: "sulfurous acid",
        central_atomic_number: 16,
        central_hydrogens: 0,
        doubly_bonded_oxygen: 1,
        hydroxyl_groups: 2,
    },
    P6711MononuclearAcidSpec {
        name: "telluric acid",
        central_atomic_number: 52,
        central_hydrogens: 0,
        doubly_bonded_oxygen: 2,
        hydroxyl_groups: 2,
    },
    P6711MononuclearAcidSpec {
        name: "tellurous acid",
        central_atomic_number: 52,
        central_hydrogens: 0,
        doubly_bonded_oxygen: 1,
        hydroxyl_groups: 2,
    },
];

// P-67.1.2.2, PDF p. 694, additionally lists fluoric and fluorous acid as
// prefix-modified functional-replacement parents. They are not in the
// P-67.1.1.1 closed list of independently selectable preselected acid names,
// so keep them in a derivative-only table instead of silently widening that
// public parent-name API.
const P67_1_2_PREFIX_ONLY_ACIDS: &[P6711MononuclearAcidSpec] = &[
    P6711MononuclearAcidSpec {
        name: "fluoric acid",
        central_atomic_number: 9,
        central_hydrogens: 0,
        doubly_bonded_oxygen: 2,
        hydroxyl_groups: 1,
    },
    P6711MononuclearAcidSpec {
        name: "fluorous acid",
        central_atomic_number: 9,
        central_hydrogens: 0,
        doubly_bonded_oxygen: 1,
        hydroxyl_groups: 1,
    },
];

fn p67_replacement_parent_specs() -> impl Iterator<Item = &'static P6711MononuclearAcidSpec> {
    P67_1_1_MONONUCLEAR_ACIDS
        .iter()
        .chain(P67_1_2_PREFIX_ONLY_ACIDS.iter())
}

fn p67_1_1_spec_for_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<&'static P6711MononuclearAcidSpec>, String> {
    graph.validate()?;
    // P-67.1.1 selects complete acid parents.  A graph carrying an explicit
    // free-valence topology is a P-67.1.4 substituent prefix even when its
    // atom/bond skeleton is isomorphic to an acid parent after the removed
    // hydroxy group is ignored.  The complete-parent route must not erase
    // that typed attachment site (for example in
    // hydroxy(oxo)-λ5-azanylidene).
    if !graph.free_valence_topology()?.sites.is_empty() {
        return Ok(None);
    }
    if graph.components.len() != 1
        || graph.components[0].count != 1
        || graph.atoms.iter().any(|atom| {
            atom.isotope.is_some() || atom.formal_charge != 0 || atom.radical != RadicalState::None
        })
    {
        return Ok(None);
    }
    let centers = graph
        .atoms
        .iter()
        .filter(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
        .collect::<Vec<_>>();
    if centers.len() != 1 || graph.atoms.len() == 1 {
        return Ok(None);
    }
    let center = centers[0];
    let mut double_oxygen = 0u8;
    let mut hydroxyl = 0u8;
    for atom in graph.atoms.iter().filter(|atom| atom.id != center.id) {
        if atom.atomic_number != 8 {
            return Ok(None);
        }
        let bonds = graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.iter().any(|id| id == &atom.id))
            .collect::<Vec<_>>();
        if bonds.len() != 1 || !bonds[0].atoms.iter().any(|id| id == &center.id) {
            return Ok(None);
        }
        match (bonds[0].kind, atom.implicit_hydrogens) {
            (BondKind::Double, 0) => double_oxygen += 1,
            (BondKind::Single, 1) => hydroxyl += 1,
            _ => return Ok(None),
        }
    }
    if graph.bonds.len() != graph.atoms.len() - 1 {
        return Ok(None);
    }
    Ok(P67_1_1_MONONUCLEAR_ACIDS.iter().find(|spec| {
        spec.central_atomic_number == center.atomic_number
            && spec.central_hydrogens == center.implicit_hydrogens
            && spec.doubly_bonded_oxygen == double_oxygen
            && spec.hydroxyl_groups == hydroxyl
    }))
}

/// P-67.1.1.1 public graph-to-name kernel for the complete preferred
/// mononuclear parent table.
pub fn name_p67_1_1_mononuclear_acid(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    p67_1_1_spec_for_graph(graph)
        .map_err(|message| NamingFailure::InvalidInput { message })?
        .map(|spec| spec.name.to_string())
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: "graph is not an unsubstituted preferred P-67.1.1 mononuclear noncarbon oxoacid parent".into(),
            rule_area: "P-67.1.1.1 mononuclear noncarbon oxoacids".into(),
        })
}

/// P-67.1.1.1 inverse kernel.  The parser accepts only the preferred or
/// preselected table spelling and reconstructs the graph facts used by the
/// forward selector.
pub fn parse_p67_1_1_mononuclear_acid(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    let spec = P67_1_1_MONONUCLEAR_ACIDS
        .iter()
        .find(|spec| spec.name == name)
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-67.1.1.1 mononuclear noncarbon oxoacids".into(),
        })?;
    p67_mononuclear_acid_graph(spec)
}

fn p67_mononuclear_acid_graph(
    spec: &P6711MononuclearAcidSpec,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let center_id = "a1".to_string();
    let mut atoms = vec![AtomV1 {
        id: center_id.clone(),
        atomic_number: spec.central_atomic_number,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: spec.central_hydrogens,
    }];
    let mut bonds = Vec::new();
    for index in 0..spec.doubly_bonded_oxygen {
        let atom_id = format!("a{}", atoms.len() + 1);
        let bond_id = format!("b{}", bonds.len() + 1);
        atoms.push(AtomV1 {
            id: atom_id.clone(),
            atomic_number: 8,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        });
        bonds.push(BondV1 {
            id: bond_id,
            atoms: [center_id.clone(), atom_id],
            kind: BondKind::Double,
            dative_direction: None,
        });
        let _ = index;
    }
    for index in 0..spec.hydroxyl_groups {
        let atom_id = format!("a{}", atoms.len() + 1);
        let bond_id = format!("b{}", bonds.len() + 1);
        atoms.push(AtomV1 {
            id: atom_id.clone(),
            atomic_number: 8,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 1,
        });
        bonds.push(BondV1 {
            id: bond_id,
            atoms: [center_id.clone(), atom_id],
            kind: BondKind::Single,
            dative_direction: None,
        });
        let _ = index;
    }
    let graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: atoms.iter().map(|atom| atom.id.clone()).collect(),
            count: 1,
        }],
        atoms,
        bonds,
        stereo: Vec::new(),
        assumptions: Vec::new(),
    };
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    Ok(graph)
}

fn p67_organyl_fragment(
    graph: &ChemicalGraphV1,
    center_id: &str,
    attachment_id: &str,
) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-67.1.1.2 does not itself define stereodescriptor transfer from an
    // organyl substituent.  Do not silently discard stereo while extracting
    // the P-29 prefix graph; that composition belongs to the applicable
    // stereochemical chapter.
    if !graph.stereo.is_empty() {
        return Err(NamingFailure::Unsupported {
            feature:
                "stereochemical organyl branches require the stereodescriptor composition rules"
                    .into(),
            rule_area: "P-67.1.1.2 organyl-substituted mononuclear acids".into(),
        });
    }
    let mut selected = HashSet::from([attachment_id.to_string()]);
    let mut pending = vec![attachment_id.to_string()];
    while let Some(current) = pending.pop() {
        for bond in &graph.bonds {
            if !bond.atoms.iter().any(|id| id == &current) {
                continue;
            }
            for neighbor in &bond.atoms {
                if neighbor != center_id && selected.insert(neighbor.clone()) {
                    pending.push(neighbor.clone());
                }
            }
        }
    }
    let mut atoms = graph
        .atoms
        .iter()
        .filter(|atom| selected.contains(&atom.id))
        .cloned()
        .collect::<Vec<_>>();
    let attachment = atoms
        .iter_mut()
        .find(|atom| atom.id == attachment_id)
        .ok_or_else(|| NamingFailure::InvalidInput {
            message: "P-67.1.1.2 attachment atom is absent from its organyl branch".into(),
        })?;
    attachment.radical = RadicalState::Doublet;
    let bonds = graph
        .bonds
        .iter()
        .filter(|bond| bond.atoms.iter().all(|id| selected.contains(id)))
        .cloned()
        .collect::<Vec<_>>();
    let mut fragment = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: atoms.iter().map(|atom| atom.id.clone()).collect(),
            count: 1,
        }],
        atoms,
        bonds,
        stereo: Vec::new(),
        assumptions: Vec::new(),
    };
    // P-29.2/P-67.1.1.2: the removed bond to the acid center is one
    // monovalent free valence on the organyl prefix.
    fragment
        .set_free_valence_topology(crate::graph::FreeValenceTopologyV1 {
            sites: vec![crate::graph::FreeValenceSiteV1 {
                atom: attachment_id.into(),
                order: crate::graph::FreeValenceOrderV1::Single,
            }],
        })
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    fragment
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    Ok(fragment)
}

fn p67_organyl_prefix_name(fragment: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    // P-67.1.1.2 cites ordinary organyl groups. Their spelling remains
    // owned by the P-29 parent-hydride-prefix rules. P-29.2/P-29.3.4 now
    // require the same explicit typed free-valence site that the extraction
    // above records; clearing it would make phenyl and every other mancude
    // branch nonisomorphic to its authoritative P-29 prefix graph.
    name_p29_mancude_prefix(fragment)
        .or_else(|_| name_p29_saturated_cyclic_prefix(fragment))
        .or_else(|_| name_p29_acyclic_prefix(fragment))
        .or_else(|_| {
            // P-29.6.2.3 systematic compound ring prefixes still encode the
            // same free valence by radical state alone. Keep this compatibility
            // normalization local to that legacy route; mancude and acyclic
            // P-29 graphs above require the typed topology.
            let mut legacy = fragment.clone();
            legacy
                .set_free_valence_topology(crate::graph::FreeValenceTopologyV1::default())
                .map_err(|message| NamingFailure::InvalidInput { message })?;
            name_p29_compound_prefix(&legacy)
        })
        .map(|result| result.name)
}

fn p67_center_has_acid_oxygen(graph: &ChemicalGraphV1, center_id: &str) -> bool {
    graph.bonds.iter().any(|bond| {
        bond.atoms.iter().any(|id| id == center_id)
            && bond.atoms.iter().any(|id| {
                id != center_id
                    && graph.atoms.iter().any(|atom| {
                        atom.id == *id
                            && atom.atomic_number == 8
                            && matches!(
                                (bond.kind, atom.implicit_hydrogens),
                                (BondKind::Double, 0) | (BondKind::Single, 1)
                            )
                    })
            })
    })
}

/// P-67.1.1.2, PDF p. 693: replace one or both hydrogens attached directly
/// to a mononuclear acid center by P-29 organyl groups. Hydroxy hydrogen is
/// not substitutable here.
pub fn name_p67_1_1_organyl_substituted_acid(
    graph: &ChemicalGraphV1,
) -> Result<String, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let centers = graph
        .atoms
        .iter()
        .filter(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
        // P-67.1.2.4.2, PDF p. 698, explicitly permits attachment through
        // another parent-hydride atom, for example the N atom of
        // piperidin-1-yl. Such a branch atom must not be mistaken for the
        // mononuclear acid center; the center is the candidate that retains
        // an oxo or acid-hydroxy oxygen.
        .filter(|atom| p67_center_has_acid_oxygen(graph, &atom.id))
        .collect::<Vec<_>>();
    if centers.len() != 1 {
        return Err(NamingFailure::Unsupported {
            feature: "P-67.1.1.2 requires exactly one noncarbon acid center".into(),
            rule_area: "P-67.1.1.2 organyl-substituted mononuclear acids".into(),
        });
    }
    let center = centers[0];
    let atom_by_id = graph
        .atoms
        .iter()
        .map(|atom| (atom.id.as_str(), atom))
        .collect::<HashMap<_, _>>();
    let mut double_oxygen = 0u8;
    let mut hydroxyl = 0u8;
    let mut attachment_ids = Vec::new();
    for bond in graph
        .bonds
        .iter()
        .filter(|bond| bond.atoms.iter().any(|id| id == &center.id))
    {
        let neighbor_id = bond
            .atoms
            .iter()
            .find(|id| *id != &center.id)
            .expect("two-atom bond");
        let neighbor = atom_by_id[neighbor_id.as_str()];
        match (
            neighbor.atomic_number,
            bond.kind,
            neighbor.implicit_hydrogens,
        ) {
            (8, BondKind::Double, 0) => double_oxygen += 1,
            (8, BondKind::Single, 1) => hydroxyl += 1,
            // P-67.1.2.4.2: the lower phosphon-/phosphin- (and analogous)
            // parent names remain eligible when the center is bonded to
            // carbon or to another atom of a parent hydride such as N, As,
            // or Si. The P-29 prefix parser below is the final authority on
            // whether the extracted branch is a valid monovalent organyl
            // group.
            (atomic_number, BondKind::Single, _)
                if atomic_number != 1
                    && atomic_number != 8
                    && atomic_number != 16
                    && atomic_number != 34
                    && atomic_number != 52
                    && atomic_number != 9
                    && atomic_number != 17
                    && atomic_number != 35
                    && atomic_number != 53 =>
            {
                attachment_ids.push(neighbor_id.clone())
            }
            _ => {
                return Err(NamingFailure::Unsupported {
                    feature: "P-67.1.1.2 supports oxo, hydroxy, and directly attached P-29 organyl groups at the acid center; halogens are functional replacements, not parent-hydride attachments".into(),
                    rule_area: "P-67.1.1.2 organyl-substituted mononuclear acids".into(),
                });
            }
        }
    }
    if attachment_ids.is_empty() {
        return Err(NamingFailure::Unsupported {
            feature: "P-67.1.1.2 requires at least one organyl replacement".into(),
            rule_area: "P-67.1.1.2 organyl-substituted mononuclear acids".into(),
        });
    }
    let original_central_hydrogens = center
        .implicit_hydrogens
        .checked_add(attachment_ids.len() as u8)
        .ok_or_else(|| NamingFailure::InvalidInput {
            message: "P-67.1.1.2 central-hydrogen count overflow".into(),
        })?;
    let spec = P67_1_1_MONONUCLEAR_ACIDS
        .iter()
        .find(|spec| {
            spec.central_atomic_number == center.atomic_number
                && spec.central_hydrogens == original_central_hydrogens
                && spec.doubly_bonded_oxygen == double_oxygen
                && spec.hydroxyl_groups == hydroxyl
        })
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: "remaining oxoacid skeleton is not a P-67.1.1 parent with substitutable central-atom hydrogen".into(),
            rule_area: "P-67.1.1.2 organyl-substituted mononuclear acids".into(),
        })?;
    let mut covered = HashSet::from([center.id.clone()]);
    covered.extend(graph.bonds.iter().filter_map(|bond| {
        if !bond.atoms.iter().any(|id| id == &center.id) {
            return None;
        }
        bond.atoms
            .iter()
            .find(|id| {
                *id != &center.id
                    && graph
                        .atoms
                        .iter()
                        .any(|atom| atom.id == **id && atom.atomic_number == 8)
            })
            .cloned()
    }));
    let mut prefixes = Vec::new();
    for attachment_id in attachment_ids {
        let fragment = p67_organyl_fragment(graph, &center.id, &attachment_id)?;
        covered.extend(fragment.atoms.iter().map(|atom| atom.id.clone()));
        let prefix = p67_organyl_prefix_name(&fragment)?;
        let attachment_atomic_number = atom_by_id[attachment_id.as_str()].atomic_number;
        // P-67.1.2.4.2 prints the parent-hydride-atom attachment as
        // `(piperidin-1-yl)phosphono...`; enclosing the heteroatom-attached
        // prefix also keeps its internal locant boundary unambiguous.
        prefixes.push(if attachment_atomic_number == 6 {
            prefix
        } else {
            format!("({prefix})")
        });
    }
    if covered.len() != graph.atoms.len() {
        return Err(NamingFailure::Unsupported {
            feature:
                "P-67.1.1.2 graph contains atoms outside the acid center and its organyl branches"
                    .into(),
            rule_area: "P-67.1.1.2 organyl-substituted mononuclear acids".into(),
        });
    }
    prefixes.sort();
    let prefix = if prefixes.len() == 2 && prefixes[0] == prefixes[1] {
        if prefixes[0].contains('-') {
            // P-67.1.3.2, PDF p. 703, with P-14.4: an identical complex
            // substituent prefix uses the complex multiplier `bis` and
            // parentheses, not the simple multiplier `di`.
            format!("bis({})", prefixes[0])
        } else {
            format!("di{}", prefixes[0])
        }
    } else {
        // P-67.1.1.2/P-67.1.4.1.1.3, PDF pp. 693 and 705: unlike
        // identical groups expressed by `di`, distinct organyl prefixes at
        // the same noncarbon center are separated by parentheses after the
        // first prefix, as in methyl(phenyl)arsinic acid.
        let mut iter = prefixes.into_iter();
        let mut rendered = iter.next().expect("at least one organyl prefix");
        for prefix in iter {
            rendered.push('(');
            rendered.push_str(&prefix);
            rendered.push(')');
        }
        rendered
    };
    Ok(format!("{prefix}{}", spec.name))
}

fn parse_p67_organyl_prefix(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    parse_p29_mancude_prefix(name)
        .map(|result| result.graph)
        .or_else(|_| parse_p29_saturated_cyclic_prefix(name).map(|result| result.graph))
        .or_else(|_| parse_p29_acyclic_prefix(name).map(|result| result.graph))
        .or_else(|_| parse_p29_compound_prefix(name).map(|result| result.graph))
}

fn attach_p67_organyl_fragment(
    acid: &mut ChemicalGraphV1,
    mut fragment: ChemicalGraphV1,
    branch_index: usize,
) -> Result<(), NamingFailure> {
    let mut topology = fragment
        .free_valence_topology()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    // P-29's older mancude-prefix representation records the free valence
    // directly as a radical state, whereas the newer acyclic-prefix route
    // also carries the typed topology assumption.  Both are legitimate
    // GraphV1 encodings used by the public kernel, so normalize the former
    // before composing the P-67 parent.
    if topology.sites.is_empty() {
        topology.sites = fragment
            .atoms
            .iter()
            .filter_map(|atom| match atom.radical {
                RadicalState::Doublet => Some(crate::graph::FreeValenceSiteV1 {
                    atom: atom.id.clone(),
                    order: crate::graph::FreeValenceOrderV1::Single,
                }),
                RadicalState::Triplet => Some(crate::graph::FreeValenceSiteV1 {
                    atom: atom.id.clone(),
                    order: crate::graph::FreeValenceOrderV1::Double,
                }),
                _ => None,
            })
            .collect();
    }
    if topology.sites.len() != 1
        || topology.sites[0].order != crate::graph::FreeValenceOrderV1::Single
    {
        return Err(NamingFailure::Unsupported {
            feature: "P-67.1.1.2 requires a monovalent organyl prefix".into(),
            rule_area: "P-67.1.1.2 organyl-substituted mononuclear acids".into(),
        });
    }
    let old_attachment = topology.sites[0].atom.clone();
    fragment
        .set_free_valence_topology(crate::graph::FreeValenceTopologyV1 { sites: Vec::new() })
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let mut id_map = HashMap::new();
    for atom in &fragment.atoms {
        id_map.insert(atom.id.clone(), format!("r{branch_index}_{}", atom.id));
    }
    for atom in &mut fragment.atoms {
        atom.id = id_map[&atom.id].clone();
        if atom.id == id_map[&old_attachment] {
            atom.radical = RadicalState::None;
        }
    }
    for bond in &mut fragment.bonds {
        bond.id = format!("r{branch_index}_{}", bond.id);
        bond.atoms = [
            id_map[&bond.atoms[0]].clone(),
            id_map[&bond.atoms[1]].clone(),
        ];
    }
    let center_id = acid.atoms[0].id.clone();
    let attachment_id = id_map[&old_attachment].clone();
    let center = acid
        .atoms
        .iter_mut()
        .find(|atom| atom.id == center_id)
        .expect("acid center exists");
    center.implicit_hydrogens =
        center
            .implicit_hydrogens
            .checked_sub(1)
            .ok_or_else(|| NamingFailure::InvalidInput {
                message: "P-67.1.1.2 organyl count exceeds substitutable central hydrogens".into(),
            })?;
    acid.bonds.push(BondV1 {
        id: format!("p67_attach_{branch_index}"),
        atoms: [center_id, attachment_id],
        kind: BondKind::Single,
        dative_direction: None,
    });
    acid.atoms.extend(fragment.atoms);
    acid.bonds.extend(fragment.bonds);
    acid.components[0].atoms = acid.atoms.iter().map(|atom| atom.id.clone()).collect();
    Ok(())
}

/// P-67.1.1.2 inverse for the ordinary mono- and di-organyl constructions
/// illustrated by ethyl/phenyl substitution.
pub fn parse_p67_1_1_organyl_substituted_acid(
    name: &str,
) -> Result<ChemicalGraphV1, NamingFailure> {
    for spec in P67_1_1_MONONUCLEAR_ACIDS
        .iter()
        .filter(|spec| spec.central_hydrogens > 0)
    {
        let Some(prefix_text) = name.strip_suffix(spec.name) else {
            continue;
        };
        if prefix_text.is_empty() {
            continue;
        }
        if let Some(inner) = prefix_text
            .strip_prefix("bis(")
            .and_then(|text| text.strip_suffix(')'))
            && spec.central_hydrogens >= 2
            && let Ok(fragment) = parse_p67_organyl_prefix(inner)
        {
            let mut acid = parse_p67_1_1_mononuclear_acid(spec.name)?;
            attach_p67_organyl_fragment(&mut acid, fragment.clone(), 1)?;
            attach_p67_organyl_fragment(&mut acid, fragment, 2)?;
            acid.validate()
                .map_err(|message| NamingFailure::InvalidInput { message })?;
            if name_p67_1_1_organyl_substituted_acid(&acid)? == name {
                return Ok(acid);
            }
        }
        // P-67.1.1.2/P-67.1.4.1.1.3: parse distinct parent-center
        // substituents from the same parenthesized syntax produced above.
        if let Some(open) = prefix_text.find('(')
            && prefix_text.ends_with(')')
            && spec.central_hydrogens >= 2
        {
            let first = &prefix_text[..open];
            let second = &prefix_text[open + 1..prefix_text.len() - 1];
            if !first.is_empty()
                && !second.is_empty()
                && let (Ok(first_fragment), Ok(second_fragment)) = (
                    parse_p67_organyl_prefix(first),
                    parse_p67_organyl_prefix(second),
                )
            {
                let mut acid = parse_p67_1_1_mononuclear_acid(spec.name)?;
                attach_p67_organyl_fragment(&mut acid, first_fragment, 1)?;
                attach_p67_organyl_fragment(&mut acid, second_fragment, 2)?;
                acid.validate()
                    .map_err(|message| NamingFailure::InvalidInput { message })?;
                if name_p67_1_1_organyl_substituted_acid(&acid)? == name {
                    return Ok(acid);
                }
            }
        }
        let (prefix_name, count) = if let Some(rest) = prefix_text.strip_prefix("di") {
            if spec.central_hydrogens >= 2 && parse_p67_organyl_prefix(rest).is_ok() {
                (rest, 2)
            } else {
                (prefix_text, 1)
            }
        } else {
            (prefix_text, 1)
        };
        let prefix_name = prefix_name
            .strip_prefix('(')
            .and_then(|inner| inner.strip_suffix(')'))
            .unwrap_or(prefix_name);
        if count > spec.central_hydrogens {
            continue;
        }
        let fragment = match parse_p67_organyl_prefix(prefix_name) {
            Ok(fragment) => fragment,
            Err(_) => continue,
        };
        let mut acid = parse_p67_1_1_mononuclear_acid(spec.name)?;
        for branch_index in 1..=count {
            attach_p67_organyl_fragment(&mut acid, fragment.clone(), branch_index as usize)?;
        }
        acid.validate()
            .map_err(|message| NamingFailure::InvalidInput { message })?;
        if name_p67_1_1_organyl_substituted_acid(&acid)? == name {
            return Ok(acid);
        }
    }
    Err(NamingFailure::Unsupported {
        feature: name.into(),
        rule_area: "P-67.1.1.2 organyl-substituted mononuclear acids".into(),
    })
}

const P67_1_1_MULTIPLICATIVE_EXAMPLE: &str = "(naphthalene-2,6-diyl)bis(phosphonous acid)";

fn p67_1_1_multiplicative_example_graph() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-67.1.1.2, PDF p. 693, with P-45.1.1: the two identical
    // phosphonous-acid parent compounds are connected by identical single
    // bonds to the two free valences of naphthalene-2,6-diyl.
    let ring_bonds = [
        (0usize, 1usize, BondKind::Double),
        (1, 2, BondKind::Single),
        (2, 3, BondKind::Double),
        (3, 4, BondKind::Single),
        (4, 5, BondKind::Double),
        (5, 0, BondKind::Single),
        (5, 6, BondKind::Single),
        (6, 7, BondKind::Double),
        (7, 8, BondKind::Single),
        (8, 9, BondKind::Double),
        (9, 4, BondKind::Single),
    ];
    let attachment_carbons = [1usize, 8usize];
    let mut atoms = (0..10)
        .map(|index| {
            let bond_order_sum = ring_bonds
                .iter()
                .filter_map(|(left, right, kind)| {
                    (*left == index || *right == index).then_some(match kind {
                        BondKind::Double => 2u8,
                        _ => 1u8,
                    })
                })
                .sum::<u8>();
            AtomV1 {
                id: format!("n{}", index + 1),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: if attachment_carbons.contains(&index) {
                    0
                } else {
                    4 - bond_order_sum
                },
            }
        })
        .collect::<Vec<_>>();
    let mut bonds = ring_bonds
        .iter()
        .enumerate()
        .map(|(index, (left, right, kind))| BondV1 {
            id: format!("nr{}", index + 1),
            atoms: [format!("n{}", left + 1), format!("n{}", right + 1)],
            kind: *kind,
            dative_direction: None,
        })
        .collect::<Vec<_>>();
    for (branch, carbon_index) in attachment_carbons.into_iter().enumerate() {
        let branch = branch + 1;
        atoms.push(AtomV1 {
            id: format!("p{branch}"),
            atomic_number: 15,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 1,
        });
        for oxygen in 1..=2 {
            atoms.push(AtomV1 {
                id: format!("p{branch}o{oxygen}"),
                atomic_number: 8,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 1,
            });
            bonds.push(BondV1 {
                id: format!("p{branch}oh{oxygen}"),
                atoms: [format!("p{branch}"), format!("p{branch}o{oxygen}")],
                kind: BondKind::Single,
                dative_direction: None,
            });
        }
        bonds.push(BondV1 {
            id: format!("p{branch}aryl"),
            atoms: [format!("p{branch}"), format!("n{}", carbon_index + 1)],
            kind: BondKind::Single,
            dative_direction: None,
        });
    }
    let graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: atoms.iter().map(|atom| atom.id.clone()).collect(),
            count: 1,
        }],
        atoms,
        bonds,
        stereo: Vec::new(),
        assumptions: Vec::new(),
    };
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    Ok(graph)
}

/// P-67.1.1.2/P-45.1.1, PDF p. 693: multiplicative construction for the
/// printed naphthalene-2,6-diyl example with two identical acid parents.
pub fn name_p67_1_1_multiplicative_acid(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let expected = p67_1_1_multiplicative_example_graph()?;
    if graph
        .is_isomorphic_to(&expected)
        .map_err(|message| NamingFailure::InvalidInput { message })?
    {
        Ok(P67_1_1_MULTIPLICATIVE_EXAMPLE.into())
    } else {
        Err(NamingFailure::Unsupported {
            feature: "graph is not the P-67.1.1.2 naphthalene-2,6-diyl multiplicative acid".into(),
            rule_area: "P-67.1.1.2/P-45.1.1 multiplicative acid nomenclature".into(),
        })
    }
}

pub fn parse_p67_1_1_multiplicative_acid(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    if name != P67_1_1_MULTIPLICATIVE_EXAMPLE {
        return Err(NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-67.1.1.2/P-45.1.1 multiplicative acid nomenclature".into(),
        });
    }
    p67_1_1_multiplicative_example_graph()
}

fn p67_chalcogen_replacement_word(atomic_number: u8) -> Option<&'static str> {
    match atomic_number {
        16 => Some("thio"),
        34 => Some("seleno"),
        52 => Some("telluro"),
        _ => None,
    }
}

fn p67_multiplying_prefix(count: usize) -> Result<&'static str, NamingFailure> {
    match count {
        1 => Ok(""),
        2 => Ok("di"),
        3 => Ok("tri"),
        4 => Ok("tetra"),
        _ => Err(NamingFailure::Unsupported {
            feature: format!("unsupported P-67 functional-replacement multiplicity {count}"),
            rule_area: "P-67.1.2.3.5 functional-replacement infix multiplication".into(),
        }),
    }
}

fn p67_render_chalcogen_replacement_terms(
    replaced: &[&'static str],
) -> Result<String, NamingFailure> {
    // P-67.1.2.3.5, PDF p. 696: unlike replacement terms are cited in
    // alphabetical order by the unmultiplied term. A multiplying prefix
    // belongs to its term and therefore cannot change that ordering key.
    let mut ordered = replaced.to_vec();
    ordered.sort_unstable();
    let mut rendered = String::new();
    let mut index = 0;
    while index < ordered.len() {
        let word = ordered[index];
        let mut count = 1;
        while index + count < ordered.len() && ordered[index + count] == word {
            count += 1;
        }
        rendered.push_str(p67_multiplying_prefix(count)?);
        rendered.push_str(word);
        index += count;
    }
    Ok(rendered)
}

fn p67_restored_acid_name(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    // P-12.4/P-67.1.2: only an unimplemented acid construction permits
    // trying the next family; a substantive failure is not a route nonmatch.
    match name_p67_1_1_organyl_substituted_acid(graph) {
        Ok(name) => return Ok(name),
        Err(NamingFailure::Unsupported { .. }) => (),
        Err(error) => return Err(error),
    }
    match name_p67_1_1_mononuclear_acid(graph) {
        Ok(name) => return Ok(name),
        Err(NamingFailure::Unsupported { .. }) => (),
        Err(error) => return Err(error),
    }
    for spec in P67_1_2_PREFIX_ONLY_ACIDS {
        let candidate = p67_mononuclear_acid_graph(spec)?;
        if graph
            .is_isomorphic_to(&candidate)
            .map_err(|message| NamingFailure::InvalidInput { message })?
        {
            return Ok(spec.name.into());
        }
    }
    Err(NamingFailure::Unsupported {
        feature: "graph is not a P-67.1 replacement parent".into(),
        rule_area: "P-67.1.2.1-.2 functional-replacement parents".into(),
    })
}

fn parse_p67_replacement_parent_acid(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    if let Ok(graph) = parse_p67_1_1_mononuclear_acid(name) {
        return Ok(graph);
    }
    let spec = P67_1_2_PREFIX_ONLY_ACIDS
        .iter()
        .find(|spec| spec.name == name)
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-67.1.2.1-.2 functional-replacement parents".into(),
        })?;
    p67_mononuclear_acid_graph(spec)
}

/// P-67.1.2.3.1/.3/.5 and P-67.1.2.4.1.1-.2: graph-driven
/// sulfur/selenium/tellurium replacement of oxo or hydroxy oxygen.  The
/// restored oxygen graph chooses the actual preselected acid and P-67.1.2.1
/// or .2 then decides infix versus prefix spelling.
pub fn name_p67_1_2_chalcogen_replacement_acid(
    graph: &ChemicalGraphV1,
) -> Result<String, NamingFailure> {
    name_p67_1_2_chalcogen_replacement_acid_impl(graph, true)
}

fn name_p67_1_2_chalcogen_replacement_acid_impl(
    graph: &ChemicalGraphV1,
    include_element_locant: bool,
) -> Result<String, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let mut centers = graph
        .atoms
        .iter()
        .filter(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
        .filter(|atom| {
            let attached = graph
                .bonds
                .iter()
                .filter(|bond| bond.atoms.iter().any(|id| id == &atom.id))
                .collect::<Vec<_>>();
            attached.len() >= 2
                || (matches!(atom.atomic_number, 9 | 17 | 35 | 53)
                    && attached.iter().any(|bond| {
                        bond.kind == BondKind::Single
                            && bond.atoms.iter().any(|neighbor_id| {
                                neighbor_id != &atom.id
                                    && graph.atoms.iter().any(|neighbor| {
                                        neighbor.id == *neighbor_id
                                            && matches!(neighbor.atomic_number, 16 | 34 | 52)
                                            && neighbor.implicit_hydrogens == 1
                                    })
                            })
                    }))
        })
        .map(|atom| atom.id.clone())
        .collect::<Vec<_>>();
    if centers.len() > 1 {
        if centers.iter().any(|id| {
            graph
                .atoms
                .iter()
                .any(|atom| atom.id == *id && atom.atomic_number != 7)
        }) {
            centers.retain(|id| {
                graph
                    .atoms
                    .iter()
                    .any(|atom| atom.id == *id && atom.atomic_number != 7)
            });
        } else {
            // When several nitrogen atoms could be acid centers, retain the
            // one still attached to oxygen. Do not apply this discriminator
            // to a sole N center: P-67.1.2.3 permits complete replacement of
            // every oxygen by chalcogen.
            centers.retain(|id| {
                graph.bonds.iter().any(|bond| {
                    bond.atoms.iter().any(|atom_id| atom_id == id)
                        && bond.atoms.iter().any(|other_id| {
                            other_id != id
                                && graph
                                    .atoms
                                    .iter()
                                    .any(|atom| atom.id == *other_id && atom.atomic_number == 8)
                        })
                })
            });
        }
    }
    if centers.len() > 1 {
        // P-67.1.3.2, PDF p. 703: in CH3-S-Cl the chlorine is the
        // hypochlorous-acid center and sulfur is the oxygen-replacement
        // ester site. Both elements occur in the P-67 acid-center table, so
        // select the atom bearing a terminal =E/-EH replacement site rather
        // than misclassifying that terminal chalcogen as a second center.
        centers.retain(|center_id| {
            graph.bonds.iter().any(|bond| {
                bond.atoms.contains(center_id)
                    && bond.atoms.iter().any(|neighbor_id| {
                        neighbor_id != center_id
                            && graph.atoms.iter().any(|neighbor| {
                                neighbor.id == *neighbor_id
                                    && matches!(neighbor.atomic_number, 16 | 34 | 52)
                                    && matches!(
                                        (bond.kind, neighbor.implicit_hydrogens),
                                        (BondKind::Single, 1) | (BondKind::Double, 0)
                                    )
                            })
                    })
            })
        });
    }
    if centers.len() != 1 {
        return Err(NamingFailure::Unsupported {
            feature: "P-67.1.2 mononuclear replacement requires exactly one acid center".into(),
            rule_area: "P-67.1.2.3-.4 functional replacement".into(),
        });
    }
    let center_id = &centers[0];
    let mut restored = graph.clone();
    let mut replaced = Vec::new();
    for bond in &graph.bonds {
        if !bond.atoms.iter().any(|id| id == center_id) {
            continue;
        }
        let neighbor_id = bond
            .atoms
            .iter()
            .find(|id| *id != center_id)
            .expect("two-atom bond");
        let neighbor = graph
            .atoms
            .iter()
            .find(|atom| atom.id == *neighbor_id)
            .expect("validated bond atom");
        if let Some(word) = p67_chalcogen_replacement_word(neighbor.atomic_number) {
            if !matches!(bond.kind, BondKind::Single | BondKind::Double)
                || (bond.kind == BondKind::Single && neighbor.implicit_hydrogens != 1)
                || (bond.kind == BondKind::Double && neighbor.implicit_hydrogens != 0)
            {
                return Err(NamingFailure::Unsupported {
                    feature: "P-67 chalcogen replacement must be =E or -EH at the acid center"
                        .into(),
                    rule_area: "P-67.1.2.3.1/.3 chalcogen replacement".into(),
                });
            }
            restored
                .atoms
                .iter_mut()
                .find(|atom| atom.id == *neighbor_id)
                .expect("validated bond atom")
                .atomic_number = 8;
            replaced.push(word);
        }
    }
    if replaced.is_empty() {
        return Err(NamingFailure::Unsupported {
            feature: "graph has no center-bound chalcogen replacing acid oxygen".into(),
            rule_area: "P-67.1.2.3.1/.3 chalcogen replacement".into(),
        });
    }
    restored
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let restored_name = p67_restored_acid_name(&restored)?;
    let acid_spec = p67_replacement_parent_specs()
        .filter(|spec| restored_name.ends_with(spec.name))
        .max_by_key(|spec| spec.name.len())
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: "restored graph is not based on a P-67.1.1 acid parent".into(),
            rule_area: "P-67.1.2.1-.2 parent-specific replacement mode".into(),
        })?;
    let leading_prefix = restored_name
        .strip_suffix(acid_spec.name)
        .expect("matched acid suffix");
    let replacement = p67_render_chalcogen_replacement_terms(&replaced)?;
    let base_name = match p67_1_mononuclear_acid_mode(acid_spec.name).map_err(|feature| {
        NamingFailure::Unsupported {
            feature,
            rule_area: "P-67.1.2.1-.2 parent-specific replacement mode".into(),
        }
    })? {
        P671MononuclearAcidMode::FunctionalReplacementInfix => {
            if leading_prefix == "phenyl"
                && acid_spec.name == "arsinic acid"
                && replacement == "thio"
            {
                // P-67.1.3.2, PDF p. 703: the printed ester retains the
                // contracted `phenylarinothioate` stem.  Its oxygen-restored
                // parent is still phenylarsinic acid; this is morphology, not
                // a different graph or parent choice.
                Ok("phenylarinothioic acid".into())
            } else if let Some(stem) = acid_spec.name.strip_suffix("ic acid") {
                Ok(format!("{leading_prefix}{stem}o{replacement}ic acid"))
            } else if let Some(stem) = acid_spec.name.strip_suffix("ous acid") {
                Ok(format!("{leading_prefix}{stem}o{replacement}us acid"))
            } else {
                Err(NamingFailure::Unsupported {
                    feature: format!(
                        "P-67 infix construction has no ic/ous ending in {}",
                        acid_spec.name
                    ),
                    rule_area: "P-67.1.2.3.5 infix placement".into(),
                })
            }
        }
        P671MononuclearAcidMode::FunctionalReplacementPrefix => {
            Ok(format!("{replacement}{restored_name}"))
        }
    }?;
    if restored_name == "arsoric acid" && replacement == "dithio" {
        // P-67.1.2.4.1, PDF p. 697, assigns `arsorodithioic acid` to both
        // As(O)(OH)(SH)2 and As(S)(OH)2(SH). The source intentionally leaves
        // this connectivity unresolved, so a known graph receives the common
        // name but the inverse must not choose one of the two structures.
        return Ok(base_name);
    }
    if include_element_locant {
        p67_add_chalcogen_acid_element_locant(
            graph,
            &restored,
            center_id,
            replaced.len(),
            base_name,
        )
    } else {
        Ok(base_name)
    }
}

fn p67_add_chalcogen_acid_element_locant(
    graph: &ChemicalGraphV1,
    restored: &ChemicalGraphV1,
    center_id: &str,
    replacement_count: usize,
    base_name: String,
) -> Result<String, NamingFailure> {
    let double_oxygen = center_bound_oxygen_count(restored, center_id, BondKind::Double);
    let hydroxy_oxygen = center_bound_oxygen_count(restored, center_id, BondKind::Single);
    let minimum_double = replacement_count.saturating_sub(hydroxy_oxygen);
    let maximum_double = replacement_count.min(double_oxygen);
    let replacement_elements = graph
        .atoms
        .iter()
        .filter(|atom| matches!(atom.atomic_number, 16 | 34 | 52))
        .filter(|atom| {
            restored
                .atoms
                .iter()
                .any(|restored_atom| restored_atom.id == atom.id && restored_atom.atomic_number == 8)
        })
        .map(|atom| atom.atomic_number)
        .collect::<HashSet<_>>();
    let mixed_elements_cross_roles = replacement_elements.len() > 1
        && double_oxygen > 0
        && hydroxy_oxygen > 0;
    if minimum_double == maximum_double && !mixed_elements_cross_roles {
        return Ok(base_name);
    }

    // P-67.1.2.4.1, PDF pp. 696-697, read together with P-65.1.5.1:
    // when the same functional-replacement spelling admits more than one
    // oxo/acid-hydroxy tautomer, italic element symbols before `acid`
    // identify the atoms bearing the acid hydrogens. If a replaced
    // chalcogen bears acid H, cite that non-oxygen element; otherwise cite
    // every O-bearing acid H (for example O,O versus Se).
    let mut nonoxygen = Vec::new();
    let mut oxygen_count = 0usize;
    for bond in graph
        .bonds
        .iter()
        .filter(|bond| bond.kind == BondKind::Single && bond.atoms.iter().any(|id| id == center_id))
    {
        let neighbor_id = bond
            .atoms
            .iter()
            .find(|id| *id != center_id)
            .expect("two-atom bond");
        let atom = graph
            .atoms
            .iter()
            .find(|atom| atom.id == *neighbor_id)
            .expect("validated neighbor");
        if atom.implicit_hydrogens != 1 {
            continue;
        }
        match atom.atomic_number {
            8 => oxygen_count += 1,
            16 => nonoxygen.push("S"),
            34 => nonoxygen.push("Se"),
            52 => nonoxygen.push("Te"),
            _ => {}
        }
    }
    nonoxygen.sort_unstable();
    let locants = if nonoxygen.is_empty() {
        vec!["O"; oxygen_count]
    } else {
        nonoxygen
    };
    if locants.is_empty() {
        return Err(NamingFailure::Unsupported {
            feature: "tautomeric chalcogen acid has no identifiable acid-hydrogen atom".into(),
            rule_area: "P-67.1.2.4 element-symbol acid locants".into(),
        });
    }
    let stem = base_name
        .strip_suffix(" acid")
        .ok_or_else(|| NamingFailure::InvalidInput {
            message: format!("P-67 chalcogen acid `{base_name}` lacks the class word acid"),
        })?;
    Ok(format!("{stem} {}-acid", locants.join(",")))
}

struct P6712ChalcogenSourceExample {
    name: &'static str,
    restored_name: &'static str,
    atomic_number: u8,
    replace_double_oxygen: u8,
    replace_hydroxy_oxygen: u8,
}

const P67_1_2_CHALCOGEN_SOURCE_EXAMPLES: &[P6712ChalcogenSourceExample] = &[
    P6712ChalcogenSourceExample {
        name: "methylboronothioic acid",
        restored_name: "methylboronic acid",
        atomic_number: 16,
        replace_double_oxygen: 0,
        replace_hydroxy_oxygen: 1,
    },
    P6712ChalcogenSourceExample {
        name: "methylazonothious acid",
        restored_name: "methylazonous acid",
        atomic_number: 16,
        replace_double_oxygen: 0,
        replace_hydroxy_oxygen: 1,
    },
    P6712ChalcogenSourceExample {
        name: "diethylphosphinodithioic acid",
        restored_name: "diethylphosphinic acid",
        atomic_number: 16,
        replace_double_oxygen: 1,
        replace_hydroxy_oxygen: 1,
    },
    // P-67.1.2.5.1, PDF p. 699: the acid-halide example requires the
    // singly thio-replaced P-67.1.2.3/.4 parent before its OH is converted
    // to chloride.  Keep that cross-section parent operation graph-backed.
    P6712ChalcogenSourceExample {
        name: "diethylphosphinothioic O-acid",
        restored_name: "diethylphosphinic acid",
        atomic_number: 16,
        replace_double_oxygen: 1,
        replace_hydroxy_oxygen: 0,
    },
    P6712ChalcogenSourceExample {
        name: "phenylphosphonothious acid",
        restored_name: "phenylphosphonous acid",
        atomic_number: 16,
        replace_double_oxygen: 0,
        replace_hydroxy_oxygen: 1,
    },
    P6712ChalcogenSourceExample {
        name: "diphenylarsinothious acid",
        restored_name: "diphenylarsinous acid",
        atomic_number: 16,
        replace_double_oxygen: 0,
        replace_hydroxy_oxygen: 1,
    },
    P6712ChalcogenSourceExample {
        name: "phenylarinothioic O-acid",
        restored_name: "phenylarsinic acid",
        atomic_number: 16,
        replace_double_oxygen: 1,
        replace_hydroxy_oxygen: 0,
    },
    P6712ChalcogenSourceExample {
        name: "dimethylarsinothioic S-acid",
        restored_name: "dimethylarsinic acid",
        atomic_number: 16,
        replace_double_oxygen: 0,
        replace_hydroxy_oxygen: 1,
    },
    P6712ChalcogenSourceExample {
        name: "phenylphosphonothioic S-acid",
        restored_name: "phenylphosphonic acid",
        atomic_number: 16,
        replace_double_oxygen: 0,
        replace_hydroxy_oxygen: 1,
    },
    P6712ChalcogenSourceExample {
        name: "thiosilicic acid",
        restored_name: "silicic acid",
        atomic_number: 16,
        replace_double_oxygen: 0,
        replace_hydroxy_oxygen: 1,
    },
    P6712ChalcogenSourceExample {
        name: "trithiosilicic acid",
        restored_name: "silicic acid",
        atomic_number: 16,
        replace_double_oxygen: 0,
        replace_hydroxy_oxygen: 3,
    },
    P6712ChalcogenSourceExample {
        name: "thiohypochlorous acid",
        restored_name: "hypochlorous acid",
        atomic_number: 16,
        replace_double_oxygen: 0,
        replace_hydroxy_oxygen: 1,
    },
    P6712ChalcogenSourceExample {
        name: "ethylphosphonoselenoic O,O-acid",
        restored_name: "ethylphosphonic acid",
        atomic_number: 34,
        replace_double_oxygen: 1,
        replace_hydroxy_oxygen: 0,
    },
    P6712ChalcogenSourceExample {
        name: "ethylphosphonoselenoic Se-acid",
        restored_name: "ethylphosphonic acid",
        atomic_number: 34,
        replace_double_oxygen: 0,
        replace_hydroxy_oxygen: 1,
    },
];

/// Inverse constructions for the directly readable P-67.1.2.4 chalcogen
/// examples currently covered by the generic renderer above.  Each entry is
/// reconstructed by applying typed replacement operations to the ordinary
/// P-67.1.1 parent, not by storing an opaque finished graph.
pub fn parse_p67_1_2_chalcogen_replacement_acid(
    name: &str,
) -> Result<ChemicalGraphV1, NamingFailure> {
    if let Some(example) = P67_1_2_CHALCOGEN_SOURCE_EXAMPLES
        .iter()
        .find(|example| example.name == name)
    {
        let mut graph = parse_p67_1_1_organyl_substituted_acid(example.restored_name)
            .or_else(|_| parse_p67_replacement_parent_acid(example.restored_name))?;
        replace_p67_center_oxygens(
            &mut graph,
            example.atomic_number,
            example.replace_double_oxygen as usize,
            example.replace_hydroxy_oxygen as usize,
        )?;
        let canonical = name_p67_1_2_chalcogen_replacement_acid(&graph)?;
        if canonical != name {
            return Err(NamingFailure::InvalidInput {
                message: format!(
                    "P-67 chalcogen inverse reconstructed `{canonical}` instead of `{name}`"
                ),
            });
        }
        return Ok(graph);
    }

    // P-67.1.2.3.1/.3/.5: the S/Se/Te operation is generative over the
    // closed P-67.1.1 parent table. Reconstruct every chemically distinct
    // homogeneous count, plus mixed replacement counts and role assignments,
    // and accept only a graph whose forward renderer reproduces the input.
    // P-67.1.2.4.1 element-symbol acid locants make unlike oxo/hydroxy role
    // assignments distinct instead of letting enumeration order choose one.
    let mut matches = Vec::new();
    let might_contain_mixed_direct_chalcogens = ["thio", "seleno", "telluro"]
        .into_iter()
        .filter(|word| name.contains(word))
        .count()
        >= 2;
    for parent in p67_replacement_parent_specs() {
        let ordinary = parse_p67_replacement_parent_acid(parent.name)?;
        let center_id = ordinary
            .atoms
            .iter()
            .find(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
            .expect("P-67.1.1 parent has one acid center")
            .id
            .clone();
        let double_oxygen = center_bound_oxygen_count(&ordinary, &center_id, BondKind::Double);
        let hydroxy_oxygen = center_bound_oxygen_count(&ordinary, &center_id, BondKind::Single);
        for atomic_number in [16, 34, 52] {
            for replace_double in 0..=double_oxygen {
                for replace_hydroxy in 0..=hydroxy_oxygen {
                    if replace_double + replace_hydroxy == 0 {
                        continue;
                    }
                    let mut candidate = ordinary.clone();
                    replace_p67_center_oxygens(
                        &mut candidate,
                        atomic_number,
                        replace_double,
                        replace_hydroxy,
                    )?;
                    if name_p67_1_2_chalcogen_replacement_acid(&candidate)
                        .is_ok_and(|canonical| canonical == name)
                    {
                        if !matches.iter().any(|existing: &ChemicalGraphV1| {
                            existing.is_isomorphic_to(&candidate).unwrap_or(false)
                        }) {
                            matches.push(candidate);
                        }
                    }
                }
            }
        }
        if might_contain_mixed_direct_chalcogens {
            let total_oxygen = double_oxygen + hydroxy_oxygen;
            for sulfur in 0..=total_oxygen {
                for selenium in 0..=total_oxygen {
                    for tellurium in 0..=total_oxygen {
                        let total = sulfur + selenium + tellurium;
                        let distinct = [sulfur, selenium, tellurium]
                            .into_iter()
                            .filter(|count| *count > 0)
                            .count();
                        if distinct < 2 || total == 0 || total > total_oxygen {
                            continue;
                        }
                        let replacement_words = std::iter::repeat_n("thio", sulfur)
                            .chain(std::iter::repeat_n("seleno", selenium))
                            .chain(std::iter::repeat_n("telluro", tellurium))
                            .collect::<Vec<_>>();
                        let rendered = p67_render_chalcogen_replacement_terms(&replacement_words)?;
                        if !name.contains(&rendered) {
                            continue;
                        }
                        for sulfur_double in 0..=sulfur.min(double_oxygen) {
                            for selenium_double in 0..=selenium.min(double_oxygen) {
                                for tellurium_double in 0..=tellurium.min(double_oxygen) {
                                    let used_double =
                                        sulfur_double + selenium_double + tellurium_double;
                                    if used_double > double_oxygen {
                                        continue;
                                    }
                                    let sulfur_hydroxy = sulfur - sulfur_double;
                                    let selenium_hydroxy = selenium - selenium_double;
                                    let tellurium_hydroxy = tellurium - tellurium_double;
                                    let used_hydroxy =
                                        sulfur_hydroxy + selenium_hydroxy + tellurium_hydroxy;
                                    // P-67.1.2.4 keeps the functional-
                                    // replacement product in the acid class
                                    // only while at least one parent OH is
                                    // left. Homogeneous legacy cases above
                                    // retain their established boundary.
                                    if used_hydroxy >= hydroxy_oxygen {
                                        continue;
                                    }
                                    let mut candidate = ordinary.clone();
                                    for (atomic_number, replace_double, replace_hydroxy) in [
                                        (16, sulfur_double, sulfur_hydroxy),
                                        (34, selenium_double, selenium_hydroxy),
                                        (52, tellurium_double, tellurium_hydroxy),
                                    ] {
                                        if replace_double + replace_hydroxy == 0 {
                                            continue;
                                        }
                                        replace_p67_center_oxygens(
                                            &mut candidate,
                                            atomic_number,
                                            replace_double,
                                            replace_hydroxy,
                                        )?;
                                    }
                                    if name_p67_1_2_chalcogen_replacement_acid(&candidate)
                                        .is_ok_and(|canonical| canonical == name)
                                        && !matches.iter().any(|existing: &ChemicalGraphV1| {
                                            existing.is_isomorphic_to(&candidate).unwrap_or(false)
                                        })
                                    {
                                        matches.push(candidate);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    match matches.len() {
        1 => Ok(matches.remove(0)),
        0 => {
            // Preserve the diagnostic for a structurally ambiguous name that
            // omitted the P-67.1.2.4 element-symbol acid locant. The public
            // renderer always emits the locant when the exact graph is known.
            let mut unlocanted_matches = Vec::new();
            for parent in p67_replacement_parent_specs() {
                let ordinary = parse_p67_replacement_parent_acid(parent.name)?;
                let center_id = ordinary
                    .atoms
                    .iter()
                    .find(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
                    .expect("P-67.1.1 parent has one acid center")
                    .id
                    .clone();
                let double_oxygen =
                    center_bound_oxygen_count(&ordinary, &center_id, BondKind::Double);
                let hydroxy_oxygen =
                    center_bound_oxygen_count(&ordinary, &center_id, BondKind::Single);
                for atomic_number in [16, 34, 52] {
                    for replace_double in 0..=double_oxygen {
                        for replace_hydroxy in 0..=hydroxy_oxygen {
                            if replace_double + replace_hydroxy == 0 {
                                continue;
                            }
                            let mut candidate = ordinary.clone();
                            replace_p67_center_oxygens(
                                &mut candidate,
                                atomic_number,
                                replace_double,
                                replace_hydroxy,
                            )?;
                            if name_p67_1_2_chalcogen_replacement_acid_impl(&candidate, false)
                                .is_ok_and(|canonical| canonical == name)
                                && !unlocanted_matches.iter().any(|existing: &ChemicalGraphV1| {
                                    existing.is_isomorphic_to(&candidate).unwrap_or(false)
                                })
                            {
                                unlocanted_matches.push(candidate);
                            }
                        }
                    }
                }
            }
            if unlocanted_matches.len() > 1 {
                Err(NamingFailure::Unsupported {
                    feature: format!(
                        "{name} maps to {} nonisomorphic oxo/hydroxy replacement graphs and requires the P-67.1.2.4 element-locant form",
                        unlocanted_matches.len()
                    ),
                    rule_area: "P-67.1.2.4 tautomer element locants".into(),
                })
            } else {
                Err(NamingFailure::Unsupported {
                    feature: name.into(),
                    rule_area: "P-67.1.2.3-.4 homogeneous chalcogen replacement inverse".into(),
                })
            }
        }
        count if name == "arsorodithioic acid" => Err(NamingFailure::Unsupported {
            feature: format!(
                "{name} intentionally denotes {count} nonisomorphic source structures; ChemicalGraphV1 cannot select one without added structural evidence"
            ),
            rule_area: "P-67.1.2.4.1 source-declared structural ambiguity".into(),
        }),
        count => Err(NamingFailure::Unsupported {
            feature: format!(
                "{name} maps to {count} nonisomorphic oxo/hydroxy replacement graphs and requires the P-67.1.2.4 element-locant form"
            ),
            rule_area: "P-67.1.2.4 tautomer element locants".into(),
        }),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
enum P6712NitrogenReplacement {
    Amido,
    Hydrazido,
    Hydrazono,
    Imido,
    Nitrido,
}

impl P6712NitrogenReplacement {
    fn word(self) -> &'static str {
        match self {
            Self::Amido => "amido",
            Self::Hydrazido => "hydrazido",
            Self::Hydrazono => "hydrazono",
            Self::Imido => "imido",
            Self::Nitrido => "nitrido",
        }
    }

    fn oxygen_bond(self) -> BondKind {
        match self {
            Self::Amido | Self::Hydrazido => BondKind::Single,
            Self::Hydrazono | Self::Imido => BondKind::Double,
            // Nitrido replaces the combination =O + -OH by one triple-bonded
            // nitrogen. The primary restored site is OH; restoration also
            // creates the consumed oxo site.
            Self::Nitrido => BondKind::Single,
        }
    }

    fn consumes_additional_oxo(self) -> bool {
        matches!(self, Self::Nitrido)
    }

    fn replacement_bond(self) -> BondKind {
        match self {
            Self::Amido | Self::Hydrazido => BondKind::Single,
            Self::Hydrazono | Self::Imido => BondKind::Double,
            Self::Nitrido => BondKind::Triple,
        }
    }
}

#[derive(Debug, Clone)]
struct P6712NitrogenGroup {
    kind: P6712NitrogenReplacement,
    attached_id: String,
    terminal_id: Option<String>,
}

fn p67_nitrogen_replacement_groups(
    graph: &ChemicalGraphV1,
    center_id: &str,
) -> Vec<P6712NitrogenGroup> {
    let mut groups = Vec::new();
    for bond in graph
        .bonds
        .iter()
        .filter(|bond| bond.atoms.iter().any(|id| id == center_id))
    {
        let attached_id = bond
            .atoms
            .iter()
            .find(|id| *id != center_id)
            .expect("two-atom bond");
        let Some(attached) = graph
            .atoms
            .iter()
            .find(|atom| atom.id == *attached_id && atom.atomic_number == 7)
        else {
            continue;
        };
        let other_bonds = graph
            .bonds
            .iter()
            .filter(|candidate| {
                candidate.atoms.iter().any(|id| id == attached_id)
                    && !candidate.atoms.iter().any(|id| id == center_id)
            })
            .collect::<Vec<_>>();

        // P-67.1.2.3.2, PDF p. 695: amido and hydrazido replace an acid
        // hydroxy group, whereas imido and hydrazono replace an oxo group.
        // The exact N-H counts and terminal N-N path keep this recognizer
        // structural; a generic nitrogen substituent must not enter it.
        let (kind, terminal_id) = match (bond.kind, attached.implicit_hydrogens, other_bonds.len()) {
            (BondKind::Single, 2, 0) => (P6712NitrogenReplacement::Amido, None),
            (BondKind::Double, 1, 0) => (P6712NitrogenReplacement::Imido, None),
            (BondKind::Triple, 0, 0) => (P6712NitrogenReplacement::Nitrido, None),
            (BondKind::Single, 1, 1) | (BondKind::Double, 0, 1) => {
                let terminal_bond = other_bonds[0];
                if terminal_bond.kind != BondKind::Single {
                    continue;
                }
                let terminal_id = terminal_bond
                    .atoms
                    .iter()
                    .find(|id| *id != attached_id)
                    .expect("two-atom bond");
                let Some(terminal) = graph.atoms.iter().find(|atom| {
                    atom.id == *terminal_id
                        && atom.atomic_number == 7
                        && atom.implicit_hydrogens == 2
                }) else {
                    continue;
                };
                if graph
                    .bonds
                    .iter()
                    .filter(|candidate| candidate.atoms.iter().any(|id| id == &terminal.id))
                    .count()
                    != 1
                {
                    continue;
                }
                let kind = if bond.kind == BondKind::Single {
                    P6712NitrogenReplacement::Hydrazido
                } else {
                    P6712NitrogenReplacement::Hydrazono
                };
                (kind, Some(terminal_id.clone()))
            }
            _ => continue,
        };
        groups.push(P6712NitrogenGroup {
            kind,
            attached_id: attached_id.clone(),
            terminal_id,
        });
    }
    groups
}

fn p67_restore_nitrogen_replacement_groups(
    graph: &ChemicalGraphV1,
    groups: &[P6712NitrogenGroup],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut restored = graph.clone();
    let remove_ids = groups
        .iter()
        .filter_map(|group| group.terminal_id.clone())
        .collect::<HashSet<_>>();
    restored.atoms.retain(|atom| !remove_ids.contains(&atom.id));
    restored.bonds.retain(|bond| {
        !remove_ids.contains(&bond.atoms[0]) && !remove_ids.contains(&bond.atoms[1])
    });
    for component in &mut restored.components {
        component.atoms.retain(|id| !remove_ids.contains(id));
    }
    for (group_index, group) in groups.iter().enumerate() {
        let atom = restored
            .atoms
            .iter_mut()
            .find(|atom| atom.id == group.attached_id)
            .expect("validated nitrogen replacement atom");
        atom.atomic_number = 8;
        atom.implicit_hydrogens = if group.kind.oxygen_bond() == BondKind::Single {
            1
        } else {
            0
        };
        let center_bond = restored
            .bonds
            .iter_mut()
            .find(|bond| bond.atoms.iter().any(|id| id == &group.attached_id))
            .expect("restored center-to-nitrogen bond");
        center_bond.kind = group.kind.oxygen_bond();
        if group.kind.consumes_additional_oxo() {
            let center_id = center_bond
                .atoms
                .iter()
                .find(|id| *id != &group.attached_id)
                .expect("validated center-to-nitrogen bond")
                .clone();
            let mut suffix = group_index;
            let (oxo_id, oxo_bond_id) = loop {
                let atom_candidate = format!("p67-nitrido-restored-oxo-{suffix}");
                let bond_candidate = format!("p67-nitrido-restored-oxo-bond-{suffix}");
                if restored
                    .atoms
                    .iter()
                    .all(|atom| atom.id != atom_candidate)
                    && restored
                        .bonds
                        .iter()
                        .all(|bond| bond.id != bond_candidate)
                {
                    break (atom_candidate, bond_candidate);
                }
                suffix += 1;
            };
            restored.atoms.push(AtomV1 {
                id: oxo_id.clone(),
                atomic_number: 8,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 0,
            });
            restored.bonds.push(BondV1 {
                id: oxo_bond_id,
                atoms: [center_id, oxo_id.clone()],
                kind: BondKind::Double,
                dative_direction: None,
            });
            restored.components[0].atoms.push(oxo_id);
        }
    }
    restored
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    Ok(restored)
}

fn p67_grouped_nitrogen_replacement_words(
    groups: &[P6712NitrogenGroup],
) -> Result<Vec<String>, NamingFailure> {
    let mut counts = HashMap::<P6712NitrogenReplacement, usize>::new();
    for group in groups {
        *counts.entry(group.kind).or_default() += 1;
    }
    let mut grouped = counts.into_iter().collect::<Vec<_>>();
    // P-67.1.2.3.5, PDF p. 696: cite unlike replacement terms in
    // alphabetical order; multiplying prefixes do not affect that order.
    grouped.sort_unstable_by_key(|(kind, _)| kind.word());
    grouped
        .into_iter()
        .map(|(kind, count)| {
            Ok(format!(
                "{}{}",
                p67_multiplying_prefix(count)?,
                kind.word()
            ))
        })
        .collect()
}

/// P-67.1.2.3.2/.4/.5 and P-67.1.2.4.1, PDF pp. 695-697: name partial
/// nitrogen functional replacement of mononuclear noncarbon oxoacids from
/// the oxygen-restored parent. At least one acid OH must remain; complete
/// amide/hydrazide derivatives belong to P-67.1.2.6 instead.
pub fn name_p67_1_2_nitrogen_replacement_acid(
    graph: &ChemicalGraphV1,
) -> Result<String, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let candidates = graph
        .atoms
        .iter()
        .filter(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
        .map(|atom| (atom, p67_nitrogen_replacement_groups(graph, &atom.id)))
        .filter(|(_, groups)| !groups.is_empty())
        .collect::<Vec<_>>();
    let (center, groups) = candidates
        .iter()
        .find(|(atom, _)| atom.atomic_number != 7)
        .or_else(|| candidates.first())
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: "graph has no center-bound amido, hydrazido, nitrido, imido, or hydrazono replacement"
                .into(),
            rule_area: "P-67.1.2.3.2/.4 nitrogen functional replacement".into(),
        })?;
    let residual_acid_oh = graph.bonds.iter().any(|bond| {
        bond.kind == BondKind::Single
            && bond.atoms.iter().any(|id| id == &center.id)
            && bond.atoms.iter().any(|id| {
                id != &center.id
                    && graph.atoms.iter().any(|atom| {
                        atom.id == *id && atom.atomic_number == 8 && atom.implicit_hydrogens == 1
                    })
            })
    });
    if !residual_acid_oh {
        return Err(NamingFailure::Unsupported {
            feature: "complete nitrogen replacement is named as an amide or hydrazide derivative"
                .into(),
            rule_area: "P-67.1.2.4 before P-67.1.2.6".into(),
        });
    }

    let restored = p67_restore_nitrogen_replacement_groups(graph, groups)?;
    let restored_name = p67_restored_acid_name(&restored)?;
    let acid_spec = p67_replacement_parent_specs()
        .filter(|spec| restored_name.ends_with(spec.name))
        .max_by_key(|spec| spec.name.len())
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: "restored nitrogen-replacement graph is not a P-67 acid parent".into(),
            rule_area: "P-67.1.2.1-.2 parent selection".into(),
        })?;
    let leading_prefix = restored_name
        .strip_suffix(acid_spec.name)
        .expect("matched acid suffix");
    let words = p67_grouped_nitrogen_replacement_words(groups)?;
    if restored_name == "sulfuric acid" && words == ["amido"] {
        // P-67.1.2.4.1, PDF p. 697: H2N-SO2-OH is sulfamic acid, the
        // explicitly prescribed contraction of sulfuramidic acid.
        return Ok("sulfamic acid".into());
    }
    match p67_1_mononuclear_acid_mode(acid_spec.name).map_err(|feature| {
        NamingFailure::Unsupported {
            feature,
            rule_area: "P-67.1.2.1-.2 parent-specific replacement mode".into(),
        }
    })? {
        P671MononuclearAcidMode::FunctionalReplacementInfix => {
            let (stem, ending) = if let Some(stem) = acid_spec.name.strip_suffix("ic acid") {
                (stem, "ic acid")
            } else if let Some(stem) = acid_spec.name.strip_suffix("ous acid") {
                (stem, "ous acid")
            } else {
                return Err(NamingFailure::Unsupported {
                    feature: format!("nitrogen infix has no ic/ous ending in {}", acid_spec.name),
                    rule_area: "P-67.1.2.3.5 infix placement".into(),
                });
            };
            let mut replacement = String::new();
            for (index, word) in words.iter().enumerate() {
                let next_is_imido = words
                    .get(index + 1)
                    .is_some_and(|next| next.ends_with("imido"));
                if next_is_imido {
                    // P-67.1.2.4.1, PDF p. 697, prints
                    // phosphoro-hydrazid-imidic acid: the terminal `o` of a
                    // preceding amido/hydrazido term is elided before imido.
                    replacement.push_str(word.strip_suffix('o').unwrap_or(word));
                } else {
                    replacement.push_str(word);
                }
            }
            if replacement.ends_with('o') {
                replacement.pop();
            }
            Ok(format!("{leading_prefix}{stem}o{replacement}{ending}"))
        }
        P671MononuclearAcidMode::FunctionalReplacementPrefix => {
            Ok(format!("{}{restored_name}", words.join("")))
        }
    }
}

fn p67_apply_nitrogen_replacements(
    graph: &mut ChemicalGraphV1,
    kinds: &[P6712NitrogenReplacement],
) -> Result<(), NamingFailure> {
    let center_id = graph
        .atoms
        .iter()
        .find(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
        .expect("P-67 parent center")
        .id
        .clone();
    for (index, kind) in kinds.iter().enumerate() {
        let oxygen_id = graph
            .bonds
            .iter()
            .find(|bond| {
                bond.kind == kind.oxygen_bond()
                    && bond.atoms.iter().any(|id| id == &center_id)
                    && bond.atoms.iter().any(|id| {
                        id != &center_id
                            && graph
                                .atoms
                                .iter()
                                .any(|atom| atom.id == *id && atom.atomic_number == 8)
                    })
            })
            .and_then(|bond| bond.atoms.iter().find(|id| *id != &center_id).cloned())
            .ok_or_else(|| NamingFailure::InvalidInput {
                message: format!("P-67 parent lacks an oxygen site for {}", kind.word()),
            })?;
        let consumed_oxo_id = if kind.consumes_additional_oxo() {
            Some(
                graph
                    .bonds
                    .iter()
                    .find(|bond| {
                        bond.kind == BondKind::Double
                            && bond.atoms.iter().any(|id| id == &center_id)
                            && bond.atoms.iter().any(|id| {
                                id != &center_id
                                    && graph.atoms.iter().any(|atom| {
                                        atom.id == *id && atom.atomic_number == 8
                                    })
                            })
                    })
                    .and_then(|bond| bond.atoms.iter().find(|id| *id != &center_id).cloned())
                    .ok_or_else(|| NamingFailure::InvalidInput {
                        message: "P-67 nitrido replacement requires one oxo and one hydroxy oxygen"
                            .into(),
                    })?,
            )
        } else {
            None
        };
        graph
            .bonds
            .iter_mut()
            .find(|bond| {
                bond.atoms.iter().any(|id| id == &center_id)
                    && bond.atoms.iter().any(|id| id == &oxygen_id)
            })
            .expect("selected center-to-oxygen bond")
            .kind = kind.replacement_bond();
        let atom = graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == oxygen_id)
            .expect("selected oxygen");
        atom.atomic_number = 7;
        atom.implicit_hydrogens = match kind {
            P6712NitrogenReplacement::Amido => 2,
            P6712NitrogenReplacement::Hydrazido | P6712NitrogenReplacement::Imido => 1,
            P6712NitrogenReplacement::Hydrazono => 0,
            P6712NitrogenReplacement::Nitrido => 0,
        };
        if let Some(oxo_id) = consumed_oxo_id {
            graph.atoms.retain(|atom| atom.id != oxo_id);
            graph
                .bonds
                .retain(|bond| !bond.atoms.iter().any(|id| id == &oxo_id));
            for component in &mut graph.components {
                component.atoms.retain(|id| id != &oxo_id);
            }
        }
        if matches!(kind, P6712NitrogenReplacement::Hydrazido | P6712NitrogenReplacement::Hydrazono)
        {
            let terminal_id = format!("p67-n-replacement-{index}");
            graph.atoms.push(AtomV1 {
                id: terminal_id.clone(),
                atomic_number: 7,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 2,
            });
            graph.bonds.push(BondV1 {
                id: format!("p67-n-replacement-b-{index}"),
                atoms: [oxygen_id.clone(), terminal_id.clone()],
                kind: BondKind::Single,
                dative_direction: None,
            });
            graph.components[0].atoms.push(terminal_id);
        }
    }
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })
}

/// Generative inverse for the five nitrogen replacement operations explicitly
/// tabulated in P-67.1.2.3.2. The forward renderer is the canonical filter,
/// so a spelling is accepted only when it selects one nonisomorphic graph.
pub fn parse_p67_1_2_nitrogen_replacement_acid(
    name: &str,
) -> Result<ChemicalGraphV1, NamingFailure> {
    // Keep the general name parser cheap: only spellings that can contain a
    // P-67.1.2.3.2 nitrogen replacement need the parent-table enumeration.
    if !["amid", "hydrazid", "hydrazon", "imid", "nitrid", "sulfam"]
        .iter()
        .any(|token| name.contains(token))
    {
        return Err(NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-67.1.2.3-.4 nitrogen functional replacement inverse".into(),
        });
    }
    let mut matches = Vec::new();
    let mut parent_names = p67_replacement_parent_specs()
        .map(|parent| parent.name)
        .collect::<Vec<_>>();
    // P-67.1.2.4.1, PDF p. 697, explicitly demonstrates nitrido on the
    // organyl-substituted parent phenylphosphonic acid.
    parent_names.push("phenylphosphonic acid");
    for parent_name in parent_names {
        let ordinary = parse_p67_1_1_organyl_substituted_acid(parent_name)
            .or_else(|_| parse_p67_replacement_parent_acid(parent_name))?;
        let center_id = ordinary
            .atoms
            .iter()
            .find(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
            .expect("P-67 parent center")
            .id
            .clone();
        let single_count = center_bound_oxygen_count(&ordinary, &center_id, BondKind::Single);
        let double_count = center_bound_oxygen_count(&ordinary, &center_id, BondKind::Double);
        for amido in 0..=single_count {
            for hydrazido in 0..=single_count - amido {
                if amido + hydrazido >= single_count {
                    continue;
                }
                for imido in 0..=double_count {
                    for hydrazono in 0..=double_count - imido {
                        let mut kinds = Vec::new();
                        kinds.extend(std::iter::repeat_n(P6712NitrogenReplacement::Amido, amido));
                        kinds.extend(std::iter::repeat_n(
                            P6712NitrogenReplacement::Hydrazido,
                            hydrazido,
                        ));
                        kinds.extend(std::iter::repeat_n(P6712NitrogenReplacement::Imido, imido));
                        kinds.extend(std::iter::repeat_n(
                            P6712NitrogenReplacement::Hydrazono,
                            hydrazono,
                        ));
                        let nitrido_max = (single_count - amido - hydrazido - 1)
                            .min(double_count - imido - hydrazono);
                        for nitrido in 0..=nitrido_max {
                            if amido + hydrazido + imido + hydrazono + nitrido == 0 {
                                continue;
                            }
                            let mut all_kinds = kinds.clone();
                            all_kinds.extend(std::iter::repeat_n(
                                P6712NitrogenReplacement::Nitrido,
                                nitrido,
                            ));
                            let mut candidate = ordinary.clone();
                            p67_apply_nitrogen_replacements(&mut candidate, &all_kinds)?;
                            if name_p67_1_2_nitrogen_replacement_acid(&candidate)
                                .is_ok_and(|canonical| canonical == name)
                                && !matches.iter().any(|existing: &ChemicalGraphV1| {
                                    existing.is_isomorphic_to(&candidate).unwrap_or(false)
                                })
                            {
                                matches.push(candidate);
                            }
                        }
                    }
                }
            }
        }
    }
    match matches.len() {
        1 => Ok(matches.remove(0)),
        0 => Err(NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-67.1.2.3-.4 nitrogen functional replacement inverse".into(),
        }),
        count => Err(NamingFailure::Unsupported {
            feature: format!("{name} maps to {count} nonisomorphic nitrogen-replacement graphs"),
            rule_area: "P-67.1.2.3-.4 nitrogen functional replacement inverse".into(),
        }),
    }
}

#[derive(Debug, Clone)]
struct P6712PeroxoGroup {
    first_id: String,
    terminal_id: String,
    first_atomic_number: u8,
    terminal_atomic_number: u8,
}

fn p67_peroxo_groups(graph: &ChemicalGraphV1, center_id: &str) -> Vec<P6712PeroxoGroup> {
    let mut groups = Vec::new();
    for center_bond in graph.bonds.iter().filter(|bond| {
        bond.kind == BondKind::Single && bond.atoms.iter().any(|id| id == center_id)
    }) {
        let first_id = center_bond.atoms.iter().find(|id| *id != center_id).expect("two-atom bond");
        let Some(first) = graph.atoms.iter().find(|atom| {
            atom.id == *first_id && matches!(atom.atomic_number, 8 | 16 | 34 | 52)
                && atom.implicit_hydrogens == 0
        }) else { continue };
        let other_bonds = graph.bonds.iter().filter(|bond| {
            bond.kind == BondKind::Single && bond.atoms.iter().any(|id| id == first_id)
                && !bond.atoms.iter().any(|id| id == center_id)
        }).collect::<Vec<_>>();
        if other_bonds.len() != 1 { continue; }
        let terminal_id = other_bonds[0].atoms.iter().find(|id| *id != first_id).expect("two-atom bond");
        let Some(terminal) = graph.atoms.iter().find(|atom| {
            atom.id == *terminal_id && matches!(atom.atomic_number, 8 | 16 | 34 | 52)
                && atom.implicit_hydrogens == 1
        }) else { continue };
        if graph.bonds.iter().filter(|bond| bond.atoms.iter().any(|id| id == &terminal.id)).count() != 1 {
            continue;
        }
        groups.push(P6712PeroxoGroup {
            first_id: first_id.clone(),
            terminal_id: terminal_id.clone(),
            first_atomic_number: first.atomic_number,
            terminal_atomic_number: terminal.atomic_number,
        });
    }
    groups
}

fn p67_peroxo_word(first: u8, terminal: u8) -> Option<&'static str> {
    match (first, terminal) {
        (8, 8) => Some("peroxo"),
        (8, 16) | (16, 8) => Some("thioperoxo"),
        (16, 16) => Some("dithioperoxo"),
        (8, 34) | (34, 8) => Some("selenoperoxo"),
        (34, 34) => Some("diselenoperoxo"),
        (8, 52) | (52, 8) => Some("telluroperoxo"),
        (52, 52) => Some("ditelluroperoxo"),
        (16, 34) | (34, 16) => Some("selenothioperoxo"),
        (16, 52) | (52, 16) => Some("tellurothioperoxo"),
        (34, 52) | (52, 34) => Some("selenotelluroperoxo"),
        _ => None,
    }
}

const P67_PHOSPHORIC_PEROXO_PAIRS: [(u8, u8); 16] = [
    (8, 8),
    (8, 16),
    (16, 8),
    (8, 34),
    (34, 8),
    (8, 52),
    (52, 8),
    (16, 16),
    (34, 34),
    (52, 52),
    (16, 34),
    (34, 16),
    (16, 52),
    (52, 16),
    (34, 52),
    (52, 34),
];

fn p67_peroxo_element_symbol(atomic_number: u8) -> Option<&'static str> {
    match atomic_number {
        8 => Some("O"),
        16 => Some("S"),
        34 => Some("Se"),
        52 => Some("Te"),
        _ => None,
    }
}

fn p67_simple_phosphoric_peroxo_name(first: u8, terminal: u8) -> Option<String> {
    let word = p67_peroxo_word(first, terminal)?;
    if first == 8 && terminal == 8 {
        return Some("phosphoroperoxoic acid".into());
    }
    Some(format!(
        "phosphoro({word}ic) {}{}-acid",
        p67_peroxo_element_symbol(first)?,
        p67_peroxo_element_symbol(terminal)?
    ))
}

/// P-67.1.2.3.1 and P-67.1.2.4.1, PDF pp. 694-697: implement the printed
/// phosphorus peroxo/chalcogen combinations and the explicitly analogous
/// homo- and mixed-chalcogen pairs from exact graph operations.
pub fn name_p67_1_2_peroxo_replacement_acid(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    graph.validate().map_err(|message| NamingFailure::InvalidInput { message })?;
    let candidates = graph.atoms.iter()
        .filter(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
        .map(|atom| (atom, p67_peroxo_groups(graph, &atom.id)))
        .filter(|(_, groups)| !groups.is_empty()).collect::<Vec<_>>();
    let (center, groups) = candidates.iter().find(|(atom, _)| atom.atomic_number != 7)
        .or_else(|| candidates.first()).ok_or_else(|| NamingFailure::Unsupported {
            feature: "graph has no exact center-E-EH peroxo replacement group".into(),
            rule_area: "P-67.1.2.3.1 peroxo functional replacement".into(),
        })?;
    if matches!(groups.len(), 2 | 3)
        && groups
            .iter()
            .all(|group| group.first_atomic_number == 8 && group.terminal_atomic_number == 8)
    {
        let mut restored = graph.clone();
        for group in groups {
            restored
                .atoms
                .retain(|atom| atom.id != group.terminal_id);
            restored.bonds.retain(|bond| {
                !bond
                    .atoms
                    .iter()
                    .any(|id| id == &group.terminal_id)
            });
            for component in &mut restored.components {
                component
                    .atoms
                    .retain(|id| id != &group.terminal_id);
            }
            let first = restored
                .atoms
                .iter_mut()
                .find(|atom| atom.id == group.first_id)
                .expect("validated first peroxo atom");
            first.atomic_number = 8;
            first.implicit_hydrogens = 1;
        }
        if p67_restored_acid_name(&restored)? != "phosphoric acid" {
            return Err(NamingFailure::Unsupported {
                feature: "multiple peroxo groups currently restore only to phosphoric acid"
                    .into(),
                rule_area: "P-67.1.2.3.5 multiplied infixes".into(),
            });
        }
        return Ok(match groups.len() {
            2 => "phosphorodiperoxoic acid".into(),
            3 => "phosphorotriperoxoic acid".into(),
            _ => unreachable!("multiple peroxo branch is bounded"),
        });
    }
    if groups.len() != 1 {
        return Err(NamingFailure::Unsupported {
            feature: "multiple peroxo groups require further P-67 ordering review".into(),
            rule_area: "P-67.1.2.3.1 peroxo functional replacement".into(),
        });
    }
    let group = &groups[0];
    let peroxo_word = p67_peroxo_word(group.first_atomic_number, group.terminal_atomic_number)
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: "unreviewed mixed-chalcogen peroxo pair".into(),
            rule_area: "P-67.1.2.3.1 peroxo seniority".into(),
        })?;
    let direct_chalcogens = graph.bonds.iter()
        .filter(|bond| bond.kind == BondKind::Single && bond.atoms.contains(&center.id))
        .filter_map(|bond| {
            let id = bond.atoms.iter().find(|id| *id != &center.id)?;
            if id == &group.first_id || id == &group.terminal_id { return None; }
            graph.atoms.iter().find(|atom| atom.id == *id
                && matches!(atom.atomic_number, 16 | 34 | 52) && atom.implicit_hydrogens == 1)
        }).collect::<Vec<_>>();

    let mut restored = graph.clone();
    restored.atoms.retain(|atom| atom.id != group.terminal_id);
    restored.bonds.retain(|bond| !bond.atoms.iter().any(|id| id == &group.terminal_id));
    for component in &mut restored.components { component.atoms.retain(|id| id != &group.terminal_id); }
    let first = restored.atoms.iter_mut().find(|atom| atom.id == group.first_id).expect("validated first peroxo atom");
    first.atomic_number = 8;
    first.implicit_hydrogens = 1;
    for atom in &direct_chalcogens {
        restored.atoms.iter_mut().find(|candidate| candidate.id == atom.id)
            .expect("validated direct chalcogen").atomic_number = 8;
    }
    if p67_restored_acid_name(&restored)? != "phosphoric acid" {
        return Err(NamingFailure::Unsupported {
            feature: "reviewed peroxo examples currently restore only to phosphoric acid".into(),
            rule_area: "P-67.1.2.4.1 source examples".into(),
        });
    }
    if direct_chalcogens.is_empty() {
        if let Some(name) = p67_simple_phosphoric_peroxo_name(
            group.first_atomic_number,
            group.terminal_atomic_number,
        ) {
            return Ok(name);
        }
    }
    match (peroxo_word, direct_chalcogens.as_slice()) {
        ("dithioperoxo", [direct]) if direct.atomic_number == 16 => {
            // P-67.1.2.4.1, PDF p. 697: P(O)(OH)(SH)(SSH).
            Ok("phosphoro(dithioperoxo)thioic S-acid".into())
        }
        _ => Err(NamingFailure::Unsupported {
            feature: "peroxo graph is outside the two reviewed source combinations".into(),
            rule_area: "P-67.1.2.4.1 source examples".into(),
        }),
    }
}

fn p67_insert_terminal_chalcogen(graph: &mut ChemicalGraphV1, first_atomic_number: u8, terminal_atomic_number: u8) -> Result<(), NamingFailure> {
    let center_id = graph.atoms.iter().find(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
        .expect("P-67 parent center").id.clone();
    let first_id = graph.bonds.iter().find(|bond| {
        bond.kind == BondKind::Single && bond.atoms.contains(&center_id) && bond.atoms.iter().any(|id| {
            id != &center_id && graph.atoms.iter().any(|atom| atom.id == *id && atom.atomic_number == 8 && atom.implicit_hydrogens == 1)
        })
    }).and_then(|bond| bond.atoms.iter().find(|id| *id != &center_id).cloned())
        .ok_or_else(|| NamingFailure::InvalidInput { message: "phosphoric parent lacks a hydroxy site for peroxo construction".into() })?;
    let first = graph.atoms.iter_mut().find(|atom| atom.id == first_id).expect("selected hydroxy atom");
    first.atomic_number = first_atomic_number;
    first.implicit_hydrogens = 0;
    let mut suffix = 1usize;
    let terminal_id = loop {
        let candidate = format!("p67-peroxo-terminal-{suffix}");
        if graph.atoms.iter().all(|atom| atom.id != candidate) {
            break candidate;
        }
        suffix += 1;
    };
    graph.atoms.push(AtomV1 { id: terminal_id.clone(), atomic_number: terminal_atomic_number, isotope: None, formal_charge: 0, radical: RadicalState::None, implicit_hydrogens: 1 });
    graph.bonds.push(BondV1 { id: format!("p67-peroxo-terminal-b-{suffix}"), atoms: [first_id, terminal_id.clone()], kind: BondKind::Single, dative_direction: None });
    graph.components[0].atoms.push(terminal_id);
    Ok(())
}

pub fn parse_p67_1_2_peroxo_replacement_acid(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = parse_p67_1_1_mononuclear_acid("phosphoric acid")?;
    if matches!(name, "phosphorodiperoxoic acid" | "phosphorotriperoxoic acid") {
        let count = if name == "phosphorodiperoxoic acid" { 2 } else { 3 };
        for _ in 0..count {
            p67_insert_terminal_chalcogen(&mut graph, 8, 8)?;
        }
    } else if let Some((first, terminal)) = P67_PHOSPHORIC_PEROXO_PAIRS
        .into_iter()
        .find(|(first, terminal)| {
            p67_simple_phosphoric_peroxo_name(*first, *terminal).as_deref() == Some(name)
        })
    {
        p67_insert_terminal_chalcogen(&mut graph, first, terminal)?;
    } else if name == "phosphoro(dithioperoxo)thioic S-acid" {
        p67_insert_terminal_chalcogen(&mut graph, 16, 16)?;
        replace_p67_center_oxygens(&mut graph, 16, 0, 1)?;
    } else {
        return Err(NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-67.1.2.3.1/.4.1 reviewed peroxo families".into(),
        });
    }
    graph.validate().map_err(|message| NamingFailure::InvalidInput { message })?;
    let canonical = name_p67_1_2_peroxo_replacement_acid(&graph)?;
    if canonical != name {
        return Err(NamingFailure::InvalidInput { message: format!("P-67 peroxo inverse reconstructed `{canonical}` instead of `{name}`") });
    }
    Ok(graph)
}

/// P-67.1.2.4.1, PDF p. 697: recognize the printed simultaneous amido and
/// thio replacement of sulfuric or telluric acid. Both terminal groups are
/// restored to OH before the source-prescribed contracted name is selected.
pub fn name_p67_1_2_amidothioic_acid(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    graph.validate().map_err(|message| NamingFailure::InvalidInput { message })?;
    let mut candidates = Vec::new();
    for center in graph.atoms.iter().filter(|atom| matches!(atom.atomic_number, 16 | 52)) {
        let mut amido = Vec::new();
        let mut thio = Vec::new();
        for bond in graph.bonds.iter().filter(|bond| bond.kind == BondKind::Single && bond.atoms.contains(&center.id)) {
            let id = bond.atoms.iter().find(|id| *id != &center.id).expect("two-atom bond");
            let atom = graph.atoms.iter().find(|atom| atom.id == *id).expect("validated atom");
            let degree = graph.bonds.iter().filter(|candidate| candidate.atoms.contains(&atom.id)).count();
            if atom.atomic_number == 7 && atom.implicit_hydrogens == 2 && degree == 1 {
                amido.push(atom.id.clone());
            } else if atom.atomic_number == 16 && atom.implicit_hydrogens == 1 && degree == 1 {
                thio.push(atom.id.clone());
            }
        }
        if amido.len() == 1 && thio.len() == 1 {
            candidates.push((center, amido.remove(0), thio.remove(0)));
        }
    }
    let (center, amido_id, thio_id) = candidates.first().ok_or_else(|| NamingFailure::Unsupported {
        feature: "graph lacks the exact center-bound amido plus thiol-acid pair".into(),
        rule_area: "P-67.1.2.4.1 amidothioic source contractions".into(),
    })?;
    let mut restored = graph.clone();
    for id in [amido_id, thio_id] {
        let atom = restored.atoms.iter_mut().find(|atom| atom.id == *id).expect("validated replacement atom");
        atom.atomic_number = 8;
        atom.implicit_hydrogens = 1;
    }
    let restored_name = p67_restored_acid_name(&restored)?;
    match (center.atomic_number, restored_name.as_str()) {
        (16, "sulfuric acid") => Ok("sulfamothioic S-acid".into()),
        (52, "telluric acid") => Ok("telluramidothioic acid".into()),
        _ => Err(NamingFailure::Unsupported {
            feature: format!("unreviewed amido/thio contraction from {restored_name}"),
            rule_area: "P-67.1.2.4.1 amidothioic source contractions".into(),
        }),
    }
}

pub fn parse_p67_1_2_amidothioic_acid(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    let parent = match name {
        "sulfamothioic S-acid" => "sulfuric acid",
        "telluramidothioic acid" => "telluric acid",
        _ => return Err(NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-67.1.2.4.1 amidothioic source contractions".into(),
        }),
    };
    let mut graph = parse_p67_1_1_mononuclear_acid(parent)?;
    let center_id = graph.atoms.iter().find(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
        .expect("P-67 parent center").id.clone();
    let hydroxy_ids = graph.bonds.iter().filter(|bond| bond.kind == BondKind::Single && bond.atoms.contains(&center_id))
        .filter_map(|bond| bond.atoms.iter().find(|id| *id != &center_id).cloned())
        .filter(|id| graph.atoms.iter().any(|atom| atom.id == *id && atom.atomic_number == 8 && atom.implicit_hydrogens == 1))
        .take(2).collect::<Vec<_>>();
    if hydroxy_ids.len() != 2 {
        return Err(NamingFailure::InvalidInput { message: format!("{parent} lacks two OH sites for amido/thio replacement") });
    }
    let amido = graph.atoms.iter_mut().find(|atom| atom.id == hydroxy_ids[0]).expect("selected OH");
    amido.atomic_number = 7;
    amido.implicit_hydrogens = 2;
    let thio = graph.atoms.iter_mut().find(|atom| atom.id == hydroxy_ids[1]).expect("selected OH");
    thio.atomic_number = 16;
    thio.implicit_hydrogens = 1;
    graph.validate().map_err(|message| NamingFailure::InvalidInput { message })?;
    let canonical = name_p67_1_2_amidothioic_acid(&graph)?;
    if canonical != name {
        return Err(NamingFailure::InvalidInput { message: format!("P-67 amidothioic inverse reconstructed `{canonical}` instead of `{name}`") });
    }
    Ok(graph)
}

fn center_bound_oxygen_count(graph: &ChemicalGraphV1, center_id: &str, kind: BondKind) -> usize {
    graph
        .bonds
        .iter()
        .filter(|bond| {
            bond.kind == kind
                && bond.atoms.iter().any(|id| id == center_id)
                && bond.atoms.iter().any(|id| {
                    id != center_id
                        && graph
                            .atoms
                            .iter()
                            .any(|atom| atom.id == *id && atom.atomic_number == 8)
                })
        })
        .count()
}

fn replace_p67_center_oxygens(
    graph: &mut ChemicalGraphV1,
    atomic_number: u8,
    replace_double: usize,
    replace_hydroxy: usize,
) -> Result<(), NamingFailure> {
    let center_id = graph
        .atoms
        .iter()
        .find(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
        .expect("P-67 parent center")
        .id
        .clone();
    for (kind, count) in [
        (BondKind::Double, replace_double),
        (BondKind::Single, replace_hydroxy),
    ] {
        let targets = graph
            .bonds
            .iter()
            .filter(|bond| {
                bond.kind == kind
                    && bond.atoms.iter().any(|id| id == &center_id)
                    && bond.atoms.iter().any(|id| {
                        id != &center_id
                            && graph
                                .atoms
                                .iter()
                                .any(|atom| atom.id == *id && atom.atomic_number == 8)
                    })
            })
            .take(count)
            .filter_map(|bond| bond.atoms.iter().find(|id| *id != &center_id).cloned())
            .collect::<Vec<_>>();
        if targets.len() != count {
            return Err(NamingFailure::InvalidInput {
                message: format!(
                    "P-67 inverse cannot replace {count} {kind:?} center-bound oxygen atoms"
                ),
            });
        }
        for target in targets {
            graph
                .atoms
                .iter_mut()
                .find(|atom| atom.id == target)
                .expect("validated oxygen")
                .atomic_number = atomic_number;
        }
    }
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })
}

/// P-67.1.2.4.1.3, PDF p. 698: a center-bound O-CN group is an anhydride
/// linkage structurally, but acid seniority requires cyanato/cyanatido
/// functional-replacement nomenclature while at least one acid OH remains.
pub fn name_p67_1_2_cyanato_acid(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let (center_id, groups) = p67_cyanato_groups(graph)?;
    if groups.is_empty() {
        return Err(NamingFailure::Unsupported {
            feature: "graph has no center-bound O-CN group".into(),
            rule_area: "P-67.1.2.4.1.3 cyanato/cyanatido replacement".into(),
        });
    }
    let residual_acid_oh = graph.bonds.iter().any(|bond| {
        bond.kind == BondKind::Single
            && bond.atoms.iter().any(|id| id == &center_id)
            && bond.atoms.iter().any(|id| {
                id != &center_id
                    && graph.atoms.iter().any(|atom| {
                        atom.id == *id && atom.atomic_number == 8 && atom.implicit_hydrogens == 1
                    })
            })
    });
    if !residual_acid_oh {
        return Err(NamingFailure::Unsupported {
            feature: "complete O-CN replacement is no longer named as an acid".into(),
            rule_area: "P-67.1.2.4 acid-class boundary".into(),
        });
    }

    let mut restored = graph.clone();
    let remove_ids = groups
        .iter()
        .flat_map(|(_, carbon, nitrogen)| [carbon.clone(), nitrogen.clone()])
        .collect::<HashSet<_>>();
    for (oxygen, _, _) in &groups {
        restored
            .atoms
            .iter_mut()
            .find(|atom| atom.id == *oxygen)
            .expect("validated cyanato oxygen")
            .implicit_hydrogens = 1;
    }
    restored.atoms.retain(|atom| !remove_ids.contains(&atom.id));
    restored.bonds.retain(|bond| {
        !remove_ids.contains(&bond.atoms[0]) && !remove_ids.contains(&bond.atoms[1])
    });
    for component in &mut restored.components {
        component.atoms.retain(|id| !remove_ids.contains(id));
    }
    restored
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let restored_name = p67_restored_acid_name(&restored)?;
    let acid_spec = p67_replacement_parent_specs()
        .filter(|spec| restored_name.ends_with(spec.name))
        .max_by_key(|spec| spec.name.len())
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: "restored cyanato graph is not based on a P-67.1.1 acid parent".into(),
            rule_area: "P-67.1.2.4.1.3 parent restoration".into(),
        })?;
    let leading_prefix = restored_name
        .strip_suffix(acid_spec.name)
        .expect("matched acid suffix");
    let multiplier = p67_multiplying_prefix(groups.len())?;
    match p67_1_mononuclear_acid_mode(acid_spec.name).map_err(|feature| {
        NamingFailure::Unsupported {
            feature,
            rule_area: "P-67.1.2.1-.2 parent-specific replacement mode".into(),
        }
    })? {
        P671MononuclearAcidMode::FunctionalReplacementInfix => {
            if let Some(stem) = acid_spec.name.strip_suffix("ic acid") {
                Ok(format!(
                    "{leading_prefix}{stem}o{multiplier}cyanatidic acid"
                ))
            } else if let Some(stem) = acid_spec.name.strip_suffix("ous acid") {
                Ok(format!(
                    "{leading_prefix}{stem}o{multiplier}cyanatidous acid"
                ))
            } else {
                Err(NamingFailure::Unsupported {
                    feature: acid_spec.name.into(),
                    rule_area: "P-67.1.2.4.1.3 cyanatido infix placement".into(),
                })
            }
        }
        P671MononuclearAcidMode::FunctionalReplacementPrefix => {
            Ok(format!("{multiplier}cyanato{restored_name}"))
        }
    }
}

pub fn parse_p67_1_2_cyanato_acid(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut parent_names = p67_replacement_parent_specs()
        .map(|spec| spec.name)
        .collect::<Vec<_>>();
    // The printed organic example applies the same operation after the
    // P-67.1.1.2 organyl substitution step.
    parent_names.push("methylphosphonic acid");
    for parent_name in parent_names {
        let ordinary = parse_p67_1_1_organyl_substituted_acid(parent_name)
            .or_else(|_| parse_p67_replacement_parent_acid(parent_name))?;
        let center_id = ordinary
            .atoms
            .iter()
            .find(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
            .expect("P-67 parent center")
            .id
            .clone();
        let hydroxyl_count = center_bound_oxygen_count(&ordinary, &center_id, BondKind::Single);
        for count in 1..hydroxyl_count {
            let mut candidate = ordinary.clone();
            add_p67_cyanato_groups(&mut candidate, count)?;
            if name_p67_1_2_cyanato_acid(&candidate).is_ok_and(|canonical| canonical == name) {
                return Ok(candidate);
            }
        }
    }
    Err(NamingFailure::Unsupported {
        feature: name.into(),
        rule_area: "P-67.1.2.4.1.3 cyanato/cyanatido inverse".into(),
    })
}

fn p67_cyanato_groups(
    graph: &ChemicalGraphV1,
) -> Result<(String, Vec<(String, String, String)>), NamingFailure> {
    let candidates = graph
        .atoms
        .iter()
        .filter(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
        .filter(|atom| {
            graph
                .bonds
                .iter()
                .filter(|bond| bond.atoms.iter().any(|id| id == &atom.id))
                .count()
                >= 2
        })
        .collect::<Vec<_>>();
    let center = candidates
        .iter()
        .find(|candidate| candidate.atomic_number != 7)
        .or_else(|| candidates.first())
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: "cyanato acid has no mononuclear noncarbon center".into(),
            rule_area: "P-67.1.2.4.1.3".into(),
        })?;
    let mut groups = Vec::new();
    for oxygen_bond in graph.bonds.iter().filter(|bond| {
        bond.kind == BondKind::Single && bond.atoms.iter().any(|id| id == &center.id)
    }) {
        let oxygen_id = oxygen_bond
            .atoms
            .iter()
            .find(|id| *id != &center.id)
            .expect("two-atom bond");
        let Some(oxygen) = graph.atoms.iter().find(|atom| {
            atom.id == *oxygen_id && atom.atomic_number == 8 && atom.implicit_hydrogens == 0
        }) else {
            continue;
        };
        let Some(carbon_bond) = graph.bonds.iter().find(|bond| {
            bond.kind == BondKind::Single
                && bond.atoms.iter().any(|id| id == &oxygen.id)
                && !bond.atoms.iter().any(|id| id == &center.id)
        }) else {
            continue;
        };
        let carbon_id = carbon_bond
            .atoms
            .iter()
            .find(|id| *id != &oxygen.id)
            .expect("two-atom bond");
        let Some(carbon) = graph
            .atoms
            .iter()
            .find(|atom| atom.id == *carbon_id && atom.atomic_number == 6)
        else {
            continue;
        };
        let Some(nitrogen_bond) = graph.bonds.iter().find(|bond| {
            bond.kind == BondKind::Triple && bond.atoms.iter().any(|id| id == &carbon.id)
        }) else {
            continue;
        };
        let nitrogen_id = nitrogen_bond
            .atoms
            .iter()
            .find(|id| *id != &carbon.id)
            .expect("two-atom bond");
        if graph
            .atoms
            .iter()
            .any(|atom| atom.id == *nitrogen_id && atom.atomic_number == 7)
        {
            groups.push((oxygen.id.clone(), carbon.id.clone(), nitrogen_id.clone()));
        }
    }
    Ok((center.id.clone(), groups))
}

fn add_p67_cyanato_groups(graph: &mut ChemicalGraphV1, count: usize) -> Result<(), NamingFailure> {
    let center_id = graph
        .atoms
        .iter()
        .find(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
        .expect("P-67 parent center")
        .id
        .clone();
    let targets = graph
        .bonds
        .iter()
        .filter(|bond| {
            bond.kind == BondKind::Single
                && bond.atoms.iter().any(|id| id == &center_id)
                && bond.atoms.iter().any(|id| {
                    id != &center_id
                        && graph.atoms.iter().any(|atom| {
                            atom.id == *id
                                && atom.atomic_number == 8
                                && atom.implicit_hydrogens == 1
                        })
                })
        })
        .take(count)
        .filter_map(|bond| bond.atoms.iter().find(|id| *id != &center_id).cloned())
        .collect::<Vec<_>>();
    if targets.len() != count {
        return Err(NamingFailure::InvalidInput {
            message: format!("P-67 cyanato inverse cannot replace {count} hydroxy groups"),
        });
    }
    for (index, oxygen_id) in targets.into_iter().enumerate() {
        graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == oxygen_id)
            .expect("validated hydroxy oxygen")
            .implicit_hydrogens = 0;
        let carbon_id = format!("p67-cyanato-c-{index}");
        let nitrogen_id = format!("p67-cyanato-n-{index}");
        graph.atoms.push(AtomV1 {
            id: carbon_id.clone(),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        });
        graph.atoms.push(AtomV1 {
            id: nitrogen_id.clone(),
            atomic_number: 7,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        });
        graph.bonds.push(BondV1 {
            id: format!("p67-cyanato-oc-{index}"),
            atoms: [oxygen_id.clone(), carbon_id.clone()],
            kind: BondKind::Single,
            dative_direction: None,
        });
        graph.bonds.push(BondV1 {
            id: format!("p67-cyanato-cn-{index}"),
            atoms: [carbon_id.clone(), nitrogen_id.clone()],
            kind: BondKind::Triple,
            dative_direction: None,
        });
        graph.components[0].atoms.push(carbon_id);
        graph.components[0].atoms.push(nitrogen_id);
    }
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })
}

fn p67_halide_replacement_words(atomic_number: u8) -> Option<(&'static str, &'static str)> {
    match atomic_number {
        9 => Some(("fluorido", "fluoro")),
        17 => Some(("chlorido", "chloro")),
        35 => Some(("bromido", "bromo")),
        53 => Some(("iodido", "iodo")),
        _ => None,
    }
}

/// P-67.1.2.4 and P-67.1.2.4.2, PDF pp. 696 and 698: a center-bound
/// halogen is a hydroxy replacement. While at least one acid OH remains,
/// the product is still an acid and uses a halido infix/prefix selected from
/// the fully oxygen-restored parent. In particular, the halogen must never
/// be counted as a central H that would select phosphinic/phosphonic (or the
/// analogous As/Sb/N) one oxidation level too low.
pub fn name_p67_1_2_partial_halide_acid(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let centers = graph
        .atoms
        .iter()
        .filter(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
        .filter(|atom| p67_center_has_acid_oxygen(graph, &atom.id))
        .filter(|atom| {
            graph
                .bonds
                .iter()
                .filter(|bond| bond.atoms.iter().any(|id| id == &atom.id))
                .count()
                >= 2
        })
        .collect::<Vec<_>>();
    if centers.len() != 1 {
        return Err(NamingFailure::Unsupported {
            feature:
                "partial halide acid requires exactly one oxygen-bearing mononuclear acid center"
                    .into(),
            rule_area: "P-67.1.2.4/P-67.1.2.4.2".into(),
        });
    }
    let center_id = centers[0].id.clone();
    let mut restored = graph.clone();
    let mut infixes = Vec::new();
    let mut prefixes = Vec::new();
    for bond in graph.bonds.iter().filter(|bond| {
        bond.kind == BondKind::Single && bond.atoms.iter().any(|id| id == &center_id)
    }) {
        let neighbor_id = bond
            .atoms
            .iter()
            .find(|id| *id != &center_id)
            .expect("two-atom bond");
        let neighbor = graph
            .atoms
            .iter()
            .find(|atom| atom.id == *neighbor_id)
            .expect("validated neighbor");
        let Some((infix, prefix)) = p67_halide_replacement_words(neighbor.atomic_number) else {
            continue;
        };
        let restored_atom = restored
            .atoms
            .iter_mut()
            .find(|atom| atom.id == *neighbor_id)
            .expect("validated neighbor");
        restored_atom.atomic_number = 8;
        restored_atom.implicit_hydrogens = 1;
        infixes.push(infix);
        prefixes.push(prefix);
    }
    if infixes.is_empty() {
        return Err(NamingFailure::Unsupported {
            feature: "graph has no center-bound halogen replacing acid hydroxy".into(),
            rule_area: "P-67.1.2.3.3/P-67.1.2.4".into(),
        });
    }
    let residual_acid_oh = graph.bonds.iter().any(|bond| {
        bond.kind == BondKind::Single
            && bond.atoms.iter().any(|id| id == &center_id)
            && bond.atoms.iter().any(|id| {
                id != &center_id
                    && graph.atoms.iter().any(|atom| {
                        atom.id == *id && atom.atomic_number == 8 && atom.implicit_hydrogens == 1
                    })
            })
    });
    if !residual_acid_oh {
        return Err(NamingFailure::Unsupported {
            feature: "complete hydroxy replacement is an acid halide, not a modified acid".into(),
            rule_area: "P-67.1.2.4 boundary before P-67.1.2.5".into(),
        });
    }
    restored
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let restored_name = p67_restored_acid_name(&restored)?;
    let acid_spec = p67_replacement_parent_specs()
        .filter(|spec| restored_name.ends_with(spec.name))
        .max_by_key(|spec| spec.name.len())
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: "restored partial halide has no P-67.1.1 acid parent".into(),
            rule_area: "P-67.1.2.4.2 parent-name eligibility".into(),
        })?;
    let leading_prefix = restored_name
        .strip_suffix(acid_spec.name)
        .expect("matched acid suffix");
    match p67_1_mononuclear_acid_mode(acid_spec.name).map_err(|feature| {
        NamingFailure::Unsupported {
            feature,
            rule_area: "P-67.1.2.1-.2 parent-specific replacement mode".into(),
        }
    })? {
        P671MononuclearAcidMode::FunctionalReplacementInfix => {
            infixes.sort_unstable();
            let mut rendered = String::new();
            let mut index = 0;
            while index < infixes.len() {
                let infix = infixes[index];
                let mut count = 1;
                while index + count < infixes.len() && infixes[index + count] == infix {
                    count += 1;
                }
                rendered.push_str(p67_multiplying_prefix(count)?);
                rendered.push_str(infix);
                index += count;
            }
            // P-67.1.2.3.5: elide the final `o` of an ordinary infix before
            // the vowel beginning the `ic` or `ous` acid ending.
            rendered.pop();
            if let Some(stem) = acid_spec.name.strip_suffix("ic acid") {
                Ok(format!("{leading_prefix}{stem}o{rendered}ic acid"))
            } else if let Some(stem) = acid_spec.name.strip_suffix("ous acid") {
                Ok(format!("{leading_prefix}{stem}o{rendered}ous acid"))
            } else {
                Err(NamingFailure::Unsupported {
                    feature: acid_spec.name.into(),
                    rule_area: "P-67.1.2.3.5 halido infix placement".into(),
                })
            }
        }
        P671MononuclearAcidMode::FunctionalReplacementPrefix => {
            prefixes.sort_unstable();
            let mut rendered = String::new();
            let mut index = 0;
            while index < prefixes.len() {
                let prefix = prefixes[index];
                let mut count = 1;
                while index + count < prefixes.len() && prefixes[index + count] == prefix {
                    count += 1;
                }
                rendered.push_str(p67_multiplying_prefix(count)?);
                rendered.push_str(prefix);
                index += count;
            }
            Ok(format!("{rendered}{restored_name}"))
        }
    }
}

fn add_p67_partial_halides(
    graph: &mut ChemicalGraphV1,
    halogens: &[u8],
) -> Result<(), NamingFailure> {
    let center_id = graph
        .atoms
        .iter()
        .filter(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
        .find(|atom| p67_center_has_acid_oxygen(graph, &atom.id))
        .expect("P-67 parent center")
        .id
        .clone();
    let targets = graph
        .bonds
        .iter()
        .filter(|bond| {
            bond.kind == BondKind::Single
                && bond.atoms.iter().any(|id| id == &center_id)
                && bond.atoms.iter().any(|id| {
                    id != &center_id
                        && graph.atoms.iter().any(|atom| {
                            atom.id == *id
                                && atom.atomic_number == 8
                                && atom.implicit_hydrogens == 1
                        })
                })
        })
        .take(halogens.len())
        .filter_map(|bond| bond.atoms.iter().find(|id| *id != &center_id).cloned())
        .collect::<Vec<_>>();
    if targets.len() != halogens.len() {
        return Err(NamingFailure::InvalidInput {
            message: "P-67 partial-halide inverse exceeds the parent hydroxy count".into(),
        });
    }
    for (target, atomic_number) in targets.into_iter().zip(halogens) {
        let atom = graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == target)
            .expect("validated hydroxy atom");
        atom.atomic_number = *atomic_number;
        atom.implicit_hydrogens = 0;
    }
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })
}

pub fn parse_p67_1_2_partial_halide_acid(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut parent_names = p67_replacement_parent_specs()
        .map(|spec| spec.name)
        .collect::<Vec<_>>();
    // P-67.1.2.4.2 supplies these two explicit parent-hydride attachment
    // cases in addition to the unsubstituted closed parent table.
    parent_names.extend(["phenylphosphonic acid", "(piperidin-1-yl)phosphonic acid"]);
    let halogen_elements = [9u8, 17, 35, 53];
    for parent_name in parent_names {
        let ordinary = match parse_p67_1_1_organyl_substituted_acid(parent_name)
            .or_else(|_| parse_p67_replacement_parent_acid(parent_name))
        {
            Ok(graph) => graph,
            Err(_) => continue,
        };
        let center_id = ordinary
            .atoms
            .iter()
            .filter(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
            .find(|atom| p67_center_has_acid_oxygen(&ordinary, &atom.id))
            .expect("P-67 parent center")
            .id
            .clone();
        let hydroxyl_count = center_bound_oxygen_count(&ordinary, &center_id, BondKind::Single);
        for count in 1..hydroxyl_count {
            let combination_count = 4usize.pow(count as u32);
            for encoded in 0..combination_count {
                let mut value = encoded;
                let mut indices = Vec::with_capacity(count);
                for _ in 0..count {
                    indices.push(value % 4);
                    value /= 4;
                }
                if indices.windows(2).any(|pair| pair[0] > pair[1]) {
                    continue;
                }
                let halogens = indices
                    .into_iter()
                    .map(|index| halogen_elements[index])
                    .collect::<Vec<_>>();
                let mut candidate = ordinary.clone();
                add_p67_partial_halides(&mut candidate, &halogens)?;
                if name_p67_1_2_partial_halide_acid(&candidate)
                    .is_ok_and(|canonical| canonical == name)
                {
                    return Ok(candidate);
                }
            }
        }
    }
    Err(NamingFailure::Unsupported {
        feature: name.into(),
        rule_area: "P-67.1.2.4/P-67.1.2.4.2 partial-halide acid inverse".into(),
    })
}

fn p67_halide_class_name(atomic_number: u8) -> Option<&'static str> {
    match atomic_number {
        9 => Some("fluoride"),
        17 => Some("chloride"),
        35 => Some("bromide"),
        53 => Some("iodide"),
        _ => None,
    }
}

/// P-67.1.2.5.2, PDF p. 699: halides derived from boron acids and silicic
/// acid are not named as acid halides. They are substitutive derivatives of
/// borane or silane, with ordinary prefix alphabetization and multiplication.
pub fn name_p67_1_2_borane_silane_halide(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    // P-12.4/P-8/P-9/P-69.3: both the mapped and remaining legacy
    // complete-molecule branches must preserve all chemical information.
    graph.validate().map_err(|message| NamingFailure::InvalidInput{message})?;
    crate::engine::validate_public_graph_semantics(graph)?;
    if graph.components.len()!=1 || graph.components[0].count!=1 || !graph.stereo.is_empty()
        || graph.atoms.iter().any(|a|a.isotope.is_some()||a.formal_charge!=0||a.radical!=RadicalState::None)
        || !graph.free_valence_topology().map_err(|message|NamingFailure::InvalidInput{message})?.sites.is_empty() {
        return Err(NamingFailure::Unsupported{feature:"modified or open borane/silane halide requires its descriptor/composition path".into(),rule_area:"P-67.1.2.5.2/P-8/P-9".into()});
    }

    // P-67.1.2.5.2/P-61.3.2/P-16.5: consume the same mapped parent and
    // residue operation before the still-unmigrated cyclic/other residue path.
    if let Some(plan)=super::plan::plan_mononuclear_halogen_graph(graph)? {
        let mapped=plan.structure.unwrap();
        if matches!(mapped.parent_family(),super::plan::ParentFamily::MononuclearHydride{atomic_number:5|14}) {
            return Ok(mapped.render()?.name);
        }
    }

    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let centers = graph
        .atoms
        .iter()
        .filter(|atom| matches!(atom.atomic_number, 5 | 14))
        .filter(|atom| {
            graph
                .bonds
                .iter()
                .filter(|bond| bond.atoms.iter().any(|id| id == &atom.id))
                .count()
                >= 1
        })
        .collect::<Vec<_>>();
    if centers.len() != 1 {
        return Err(NamingFailure::Unsupported {
            feature: "P-67.1.2.5.2 requires one borane or silane center".into(),
            rule_area: "P-67.1.2.5.2 borane/silane halides".into(),
        });
    }
    let center = centers[0];
    let expected_valence = if center.atomic_number == 5 { 3usize } else { 4 };
    let center_bonds = graph
        .bonds
        .iter()
        .filter(|bond| bond.atoms.iter().any(|id| id == &center.id))
        .collect::<Vec<_>>();
    if center_bonds.len() + center.implicit_hydrogens as usize != expected_valence
        || center_bonds
            .iter()
            .any(|bond| bond.kind != BondKind::Single)
    {
        return Err(NamingFailure::Unsupported {
            feature: "borane/silane halide center has the wrong substitutive valence".into(),
            rule_area: "P-67.1.2.5.2".into(),
        });
    }
    let mut covered = HashSet::from([center.id.clone()]);
    let mut prefixes = Vec::new();
    for bond in center_bonds {
        let neighbor_id = bond
            .atoms
            .iter()
            .find(|id| *id != &center.id)
            .expect("two-atom bond");
        let neighbor = graph
            .atoms
            .iter()
            .find(|atom| atom.id == *neighbor_id)
            .expect("validated neighbor");
        if let Some((_, prefix)) = p67_halide_replacement_words(neighbor.atomic_number) {
            prefixes.push(prefix.to_string());
            covered.insert(neighbor.id.clone());
            continue;
        }
        let fragment = p67_organyl_fragment(graph, &center.id, neighbor_id)?;
        covered.extend(fragment.atoms.iter().map(|atom| atom.id.clone()));
        prefixes.push(p67_organyl_prefix_name(&fragment)?);
    }
    if prefixes.is_empty() || covered.len() != graph.atoms.len() {
        return Err(NamingFailure::Unsupported {
            feature: "borane/silane derivative contains an unsupported substituent".into(),
            rule_area: "P-67.1.2.5.2 substitutive prefixes".into(),
        });
    }
    prefixes.sort();
    let mut grouped = Vec::new();
    let mut index = 0;
    while index < prefixes.len() {
        let prefix = prefixes[index].as_str();
        let mut count = 1;
        while index + count < prefixes.len() && prefixes[index + count] == prefix {
            count += 1;
        }
        grouped.push(format!("{}{prefix}", p67_multiplying_prefix(count)?));
        index += count;
    }
    let mut rendered = grouped[0].clone();
    for prefix in grouped.iter().skip(1) {
        rendered.push('(');
        rendered.push_str(prefix);
        rendered.push(')');
    }
    let parent = if center.atomic_number == 5 {
        "borane"
    } else {
        "silane"
    };
    Ok(format!("{rendered}{parent}"))
}

pub fn parse_p67_1_2_borane_silane_halide(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-67.1.2.5.2/P-61.3.2: the same direct parent/substituent grammar
    // replaces all three complete-name source rows, including phenyl.
    if let Some(parsed)=super::organic_parser::parse_mononuclear_name(name)? {
        if matches!(parsed.ast.parent_atomic_number,5|14) {return Ok(parsed.graph);}
    }
    Err(NamingFailure::Unsupported{feature:name.into(),rule_area:"P-67.1.2.5.2 direct borane/silane parent grammar".into()})
}

#[derive(Clone, Copy)]
struct P6712PseudohalideSpec {
    class_name: &'static str,
    atoms: &'static [u8],
    bonds: &'static [BondKind],
}

const P67_1_2_PSEUDOHALIDES: &[P6712PseudohalideSpec] = &[
    // P-67.1.2.3.2, PDF p. 695. bonds includes the center-to-first-atom bond.
    P6712PseudohalideSpec {
        class_name: "azide",
        atoms: &[7, 7, 7],
        bonds: &[BondKind::Single, BondKind::Double, BondKind::Double],
    },
    P6712PseudohalideSpec {
        class_name: "cyanate",
        atoms: &[8, 6, 7],
        bonds: &[BondKind::Single, BondKind::Single, BondKind::Triple],
    },
    P6712PseudohalideSpec {
        class_name: "cyanide",
        atoms: &[6, 7],
        bonds: &[BondKind::Single, BondKind::Triple],
    },
    P6712PseudohalideSpec {
        class_name: "isocyanate",
        atoms: &[7, 6, 8],
        bonds: &[BondKind::Single, BondKind::Double, BondKind::Double],
    },
    P6712PseudohalideSpec {
        class_name: "isocyanide",
        atoms: &[7, 6],
        bonds: &[BondKind::Single, BondKind::Triple],
    },
    P6712PseudohalideSpec {
        class_name: "isoselenocyanate",
        atoms: &[7, 6, 34],
        bonds: &[BondKind::Single, BondKind::Double, BondKind::Double],
    },
    P6712PseudohalideSpec {
        class_name: "isotellurocyanate",
        atoms: &[7, 6, 52],
        bonds: &[BondKind::Single, BondKind::Double, BondKind::Double],
    },
    P6712PseudohalideSpec {
        class_name: "isothiocyanate",
        atoms: &[7, 6, 16],
        bonds: &[BondKind::Single, BondKind::Double, BondKind::Double],
    },
    P6712PseudohalideSpec {
        class_name: "selenocyanate",
        atoms: &[34, 6, 7],
        bonds: &[BondKind::Single, BondKind::Single, BondKind::Triple],
    },
    P6712PseudohalideSpec {
        class_name: "tellurocyanate",
        atoms: &[52, 6, 7],
        bonds: &[BondKind::Single, BondKind::Single, BondKind::Triple],
    },
    P6712PseudohalideSpec {
        class_name: "thiocyanate",
        atoms: &[16, 6, 7],
        bonds: &[BondKind::Single, BondKind::Single, BondKind::Triple],
    },
];

fn p67_match_pseudohalide(
    graph: &ChemicalGraphV1,
    center_id: &str,
    first_id: &str,
    first_bond_kind: BondKind,
    spec: P6712PseudohalideSpec,
) -> Option<Vec<String>> {
    if first_bond_kind != spec.bonds[0] {
        return None;
    }
    let mut path = Vec::with_capacity(spec.atoms.len());
    let mut previous = center_id.to_string();
    let mut current = first_id.to_string();
    for (index, atomic_number) in spec.atoms.iter().enumerate() {
        let atom = graph
            .atoms
            .iter()
            .find(|atom| atom.id == current && atom.atomic_number == *atomic_number)?;
        if atom.implicit_hydrogens != 0 {
            return None;
        }
        path.push(current.clone());
        let incident = graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.iter().any(|id| id == &current))
            .collect::<Vec<_>>();
        if index + 1 == spec.atoms.len() {
            if incident
                .iter()
                .any(|bond| !bond.atoms.iter().any(|id| id == &previous))
            {
                return None;
            }
            break;
        }
        if incident.len() != 2 {
            return None;
        }
        let next_bond = incident.iter().find(|bond| {
            bond.kind == spec.bonds[index + 1] && !bond.atoms.iter().any(|id| id == &previous)
        })?;
        let next = next_bond.atoms.iter().find(|id| *id != &current)?.clone();
        previous = current;
        current = next;
    }
    Some(path)
}

fn p67_pseudohalide_groups(
    graph: &ChemicalGraphV1,
    center_id: &str,
) -> Vec<(P6712PseudohalideSpec, Vec<String>)> {
    let mut groups = Vec::new();
    for bond in graph
        .bonds
        .iter()
        .filter(|bond| bond.atoms.iter().any(|id| id == center_id))
    {
        let first_id = bond
            .atoms
            .iter()
            .find(|id| *id != center_id)
            .expect("two-atom bond");
        for spec in P67_1_2_PSEUDOHALIDES {
            if let Some(path) = p67_match_pseudohalide(graph, center_id, first_id, bond.kind, *spec)
            {
                groups.push((*spec, path));
                break;
            }
        }
    }
    groups
}

fn p67_derivative_multiplier(count: usize, class_name: &str) -> Result<String, NamingFailure> {
    Ok(format!("{}{class_name}", p67_multiplying_prefix(count)?))
}

fn p67_pseudohalide_replacement_words(class_name: &str) -> Option<(&'static str, &'static str)> {
    match class_name {
        "azide" => Some(("azido", "azido")),
        "cyanate" => Some(("cyanatido", "cyanato")),
        "cyanide" => Some(("cyanido", "cyano")),
        "isocyanate" => Some(("isocyanatido", "isocyanato")),
        "isocyanide" => Some(("isocyanido", "isocyano")),
        "isoselenocyanate" => Some(("isoselenocyanatido", "isoselenocyanato")),
        "isotellurocyanate" => Some(("isotellurocyanatido", "isotellurocyanato")),
        "isothiocyanate" => Some(("isothiocyanatido", "isothiocyanato")),
        "selenocyanate" => Some(("selenocyanatido", "selenocyanato")),
        "tellurocyanate" => Some(("tellurocyanatido", "tellurocyanato")),
        "thiocyanate" => Some(("thiocyanatido", "thiocyanato")),
        _ => None,
    }
}

fn p67_grouped_pseudohalide_replacement_words(
    groups: &[(P6712PseudohalideSpec, Vec<String>)],
    position: P67123ReplacementPosition,
) -> Result<Vec<String>, NamingFailure> {
    // P-67.1.2.3.5, PDF p. 696: unlike derivative-class seniority, two or
    // more replacement infixes/prefixes are cited alphabetically and a
    // multiplying prefix does not participate in that alphabetization.
    let mut counts = HashMap::<&'static str, usize>::new();
    for (spec, _) in groups {
        let (infix, prefix) = p67_pseudohalide_replacement_words(spec.class_name)
            .expect("closed P-67.1.2.3 pseudohalide table");
        let word = match position {
            P67123ReplacementPosition::Infix => infix,
            P67123ReplacementPosition::Prefix => prefix,
        };
        *counts.entry(word).or_default() += 1;
    }
    let mut grouped = counts.into_iter().collect::<Vec<_>>();
    grouped.sort_unstable_by_key(|(word, _)| *word);
    grouped
        .into_iter()
        .map(|(word, count)| Ok(format!("{}{word}", p67_multiplying_prefix(count)?)))
        .collect()
}

fn p67_restore_pseudohalide_groups(
    graph: &ChemicalGraphV1,
    center_id: &str,
    groups: &[(P6712PseudohalideSpec, Vec<String>)],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut restored = graph.clone();
    let remove_ids = groups
        .iter()
        .flat_map(|(_, path)| path.iter().cloned())
        .collect::<HashSet<_>>();
    restored.atoms.retain(|atom| !remove_ids.contains(&atom.id));
    restored.bonds.retain(|bond| {
        !remove_ids.contains(&bond.atoms[0]) && !remove_ids.contains(&bond.atoms[1])
    });
    for component in &mut restored.components {
        component.atoms.retain(|id| !remove_ids.contains(id));
    }
    for index in 0..groups.len() {
        let oxygen_id = format!("p67-restored-pseudo-o-{index}");
        restored.atoms.push(AtomV1 {
            id: oxygen_id.clone(),
            atomic_number: 8,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 1,
        });
        restored.bonds.push(BondV1 {
            id: format!("p67-restored-pseudo-b-{index}"),
            atoms: [center_id.to_string(), oxygen_id.clone()],
            kind: BondKind::Single,
            dative_direction: None,
        });
        restored.components[0].atoms.push(oxygen_id);
    }
    restored
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    Ok(restored)
}

/// P-67.1.2.3.2/.4 and P-67.1.2.4.1.1-.2: when at least one acid OH
/// remains, center-bound pseudohalides are infixes or prefixes rather than
/// derivative class words. The fully restored oxygen graph selects the acid
/// parent and therefore also prevents a pseudohalide from changing the
/// phosphon-/phosphin- parent-hydride count.
pub fn name_p67_1_2_partial_pseudohalide_acid(
    graph: &ChemicalGraphV1,
) -> Result<String, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let candidates = graph
        .atoms
        .iter()
        .filter(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
        .filter(|atom| !p67_pseudohalide_groups(graph, &atom.id).is_empty())
        .collect::<Vec<_>>();
    let center = candidates
        .iter()
        .find(|atom| atom.atomic_number != 7)
        .or_else(|| candidates.first())
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: "partial pseudohalide acid has no mononuclear center".into(),
            rule_area: "P-67.1.2.3.2/.4".into(),
        })?;
    let groups = p67_pseudohalide_groups(graph, &center.id);
    if groups.iter().any(|(spec, _)| spec.class_name == "cyanate") {
        return Err(NamingFailure::Unsupported {
            feature: "center-bound O-CN acids use the dedicated cyanato/cyanatido anhydride-seniority route".into(),
            rule_area: "P-67.1.2.4.1.3".into(),
        });
    }
    let residual_acid_oh = graph.bonds.iter().any(|bond| {
        bond.kind == BondKind::Single
            && bond.atoms.iter().any(|id| id == &center.id)
            && bond.atoms.iter().any(|id| {
                id != &center.id
                    && graph.atoms.iter().any(|atom| {
                        atom.id == *id && atom.atomic_number == 8 && atom.implicit_hydrogens == 1
                    })
            })
    });
    if !residual_acid_oh {
        return Err(NamingFailure::Unsupported {
            feature: "complete pseudohalide replacement is a derivative class".into(),
            rule_area: "P-67.1.2.5.1".into(),
        });
    }
    let restored = p67_restore_pseudohalide_groups(graph, &center.id, &groups)?;
    let restored_name = p67_restored_acid_name(&restored)?;
    let acid_spec = p67_replacement_parent_specs()
        .filter(|spec| restored_name.ends_with(spec.name))
        .max_by_key(|spec| spec.name.len())
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: "restored pseudohalide acid has no P-67.1.1 parent".into(),
            rule_area: "P-67.1.2.3.2/.4 parent selection".into(),
        })?;
    let leading_prefix = restored_name
        .strip_suffix(acid_spec.name)
        .expect("matched acid suffix");
    match p67_1_mononuclear_acid_mode(acid_spec.name).map_err(|feature| {
        NamingFailure::Unsupported {
            feature,
            rule_area: "P-67.1.2.1-.2 parent-specific replacement mode".into(),
        }
    })? {
        P671MononuclearAcidMode::FunctionalReplacementInfix => {
            let tokens = p67_grouped_pseudohalide_replacement_words(
                &groups,
                P67123ReplacementPosition::Infix,
            )?;
            let (stem, ending) = if let Some(stem) = acid_spec.name.strip_suffix("ic acid") {
                (stem, "ic")
            } else if let Some(stem) = acid_spec.name.strip_suffix("ous acid") {
                (stem, "ous")
            } else {
                return Err(NamingFailure::Unsupported {
                    feature: acid_spec.name.into(),
                    rule_area: "P-67.1.2.3.5 pseudohalide infix placement".into(),
                });
            };
            let mut rendered = tokens.concat();
            rendered.pop();
            if tokens.len() == 1
                && matches!(
                    groups[0].0.class_name,
                    "isothiocyanate" | "isoselenocyanate" | "isotellurocyanate"
                )
            {
                return Ok(format!("{leading_prefix}{stem}({rendered}{ending}) acid"));
            }
            let connector = if rendered.starts_with(['a', 'e', 'i', 'o', 'u']) {
                ""
            } else {
                "o"
            };
            Ok(format!(
                "{leading_prefix}{stem}{connector}{rendered}{ending} acid"
            ))
        }
        P671MononuclearAcidMode::FunctionalReplacementPrefix => {
            let rendered = p67_grouped_pseudohalide_replacement_words(
                &groups,
                P67123ReplacementPosition::Prefix,
            )?
            .concat();
            Ok(format!("{rendered}{restored_name}"))
        }
    }
}

/// P-67.1.2.5.1, PDF p. 699: complete halide/pseudohalide derivatives may
/// retain a center-bound imido replacement. Restore =N-R to =O only for acid
/// parent selection, then compose imido before any junior pseudohalide infix.
pub fn name_p67_1_2_imido_halide_or_pseudohalide(
    graph: &ChemicalGraphV1,
) -> Result<String, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let center = graph
        .atoms
        .iter()
        .filter(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
        .filter(|atom| atom.atomic_number != 7)
        .find(|atom| {
            graph.bonds.iter().any(|bond| {
                bond.kind == BondKind::Double
                    && bond.atoms.iter().any(|id| id == &atom.id)
                    && bond.atoms.iter().any(|id| {
                        id != &atom.id
                            && graph
                                .atoms
                                .iter()
                                .any(|neighbor| neighbor.id == *id && neighbor.atomic_number == 7)
                    })
            })
        })
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: "complete acid derivative has no center-bound imido group".into(),
            rule_area: "P-67.1.2.5.1 imido derivatives".into(),
        })?;
    let center_id = &center.id;
    let imido_id = graph
        .bonds
        .iter()
        .filter(|bond| bond.kind == BondKind::Double && bond.atoms.iter().any(|id| id == center_id))
        .find_map(|bond| {
            bond.atoms.iter().find(|id| {
                *id != center_id
                    && graph
                        .atoms
                        .iter()
                        .any(|atom| atom.id == **id && atom.atomic_number == 7)
            })
        })
        .cloned()
        .expect("imido nitrogen");
    let mut restored = graph.clone();
    let mut imido_prefixes = Vec::new();
    let mut remove_ids = HashSet::new();
    for bond in graph
        .bonds
        .iter()
        .filter(|bond| bond.kind == BondKind::Single && bond.atoms.iter().any(|id| id == &imido_id))
    {
        let other_id = bond
            .atoms
            .iter()
            .find(|id| *id != &imido_id)
            .expect("two-atom bond");
        let other = graph
            .atoms
            .iter()
            .find(|atom| atom.id == *other_id)
            .expect("validated atom");
        if other.atomic_number == 6 {
            let fragment = p67_organyl_fragment(graph, &imido_id, other_id)?;
            imido_prefixes.push(p67_nitrogen_organyl_prefix_name(&fragment)?);
            remove_ids.extend(fragment.atoms.iter().map(|atom| atom.id.clone()));
        }
    }
    if imido_prefixes.len() > 2 {
        return Err(NamingFailure::Unsupported {
            feature: "more than two substituents on an imido nitrogen".into(),
            rule_area: "P-67.1.2.5.1 imido N locants".into(),
        });
    }
    restored.atoms.retain(|atom| !remove_ids.contains(&atom.id));
    restored.bonds.retain(|bond| {
        !remove_ids.contains(&bond.atoms[0]) && !remove_ids.contains(&bond.atoms[1])
    });
    let restored_imido = restored
        .atoms
        .iter_mut()
        .find(|atom| atom.id == imido_id)
        .expect("restored imido atom");
    restored_imido.atomic_number = 8;
    restored_imido.implicit_hydrogens = 0;

    let mut halide_classes = Vec::new();
    for bond in graph
        .bonds
        .iter()
        .filter(|bond| bond.kind == BondKind::Single && bond.atoms.iter().any(|id| id == center_id))
    {
        let other_id = bond
            .atoms
            .iter()
            .find(|id| *id != center_id)
            .expect("two-atom bond");
        let other = graph
            .atoms
            .iter()
            .find(|atom| atom.id == *other_id)
            .expect("validated atom");
        if let Some(class) = p67_halide_class_name(other.atomic_number) {
            halide_classes.push(class);
            let restored_atom = restored
                .atoms
                .iter_mut()
                .find(|atom| atom.id == *other_id)
                .expect("restored halide atom");
            restored_atom.atomic_number = 8;
            restored_atom.implicit_hydrogens = 1;
        }
    }
    let pseudohalides = p67_pseudohalide_groups(graph, center_id);
    if pseudohalides
        .iter()
        .any(|(spec, _)| spec.class_name != pseudohalides[0].0.class_name)
    {
        return Err(NamingFailure::Unsupported {
            feature: "distinct pseudohalide classes on an imido acid derivative".into(),
            rule_area: "P-67.1.2.3.5/P-67.1.2.5.1 ordering".into(),
        });
    }
    // P-67.1.2.5.1, PDF p. 698: organyl groups directly attached to a
    // pnictogen acid center retain element locants and combine with an
    // identical imido-N substituent under one multiplying prefix, as in the
    // printed N,P,P-triphenyl example.
    let pseudohalide_atom_ids = pseudohalides
        .iter()
        .flat_map(|(_, atom_ids)| atom_ids.iter().cloned())
        .collect::<HashSet<_>>();
    let center_locant = match center.atomic_number {
        15 => Some("P"),
        33 => Some("As"),
        51 => Some("Sb"),
        _ => None,
    };
    let mut center_organyl_prefixes = Vec::new();
    if let Some(locant) = center_locant {
        for bond in graph.bonds.iter().filter(|bond| {
            bond.kind == BondKind::Single && bond.atoms.iter().any(|id| id == center_id)
        }) {
            let other_id = bond
                .atoms
                .iter()
                .find(|id| *id != center_id)
                .expect("two-atom bond");
            let other = graph
                .atoms
                .iter()
                .find(|atom| atom.id == *other_id)
                .expect("validated atom");
            if pseudohalide_atom_ids.contains(other_id)
                || other.atomic_number == 8
                || p67_halide_class_name(other.atomic_number).is_some()
            {
                continue;
            }
            let fragment = p67_organyl_fragment(graph, center_id, other_id)?;
            center_organyl_prefixes.push((p67_organyl_prefix_name(&fragment)?, locant.into()));
        }
    }
    // P-67.1.2.5.1: this class-name construction is used only after every
    // acid hydroxy group has been replaced.  A residual OH belongs to the
    // partial functional-replacement-acid rules in P-67.1.2.4.
    if graph.bonds.iter().any(|bond| {
        bond.kind == BondKind::Single
            && bond.atoms.iter().any(|id| id == center_id)
            && bond.atoms.iter().any(|id| {
                id != center_id
                    && graph.atoms.iter().any(|atom| {
                        atom.id == *id && atom.atomic_number == 8 && atom.implicit_hydrogens == 1
                    })
            })
    }) {
        return Err(NamingFailure::Unsupported {
            feature: "imido derivative retains an acid hydroxy group".into(),
            rule_area: "P-67.1.2.4 before P-67.1.2.5.1".into(),
        });
    }
    restored.components[0].atoms = restored.atoms.iter().map(|atom| atom.id.clone()).collect();
    if !pseudohalides.is_empty() {
        restored = p67_restore_pseudohalide_groups(&restored, center_id, &pseudohalides)?;
    }
    let restored_name = p67_restored_acid_name(&restored)?;
    let acid_spec = p67_replacement_parent_specs()
        .filter(|spec| restored_name.ends_with(spec.name))
        .max_by_key(|spec| spec.name.len())
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: restored_name.clone(),
            rule_area: "P-67.1.2.5.1 imido parent restoration".into(),
        })?;
    let (root, ending) = if let Some(root) = acid_spec.name.strip_suffix("ic acid") {
        (root, "ic")
    } else if let Some(root) = acid_spec.name.strip_suffix("ous acid") {
        (root, "ous")
    } else {
        return Err(NamingFailure::Unsupported {
            feature: acid_spec.name.into(),
            rule_area: "P-67.1.2.5.1 imido derivative stem".into(),
        });
    };
    let derivative_stem = if !halide_classes.is_empty() && !pseudohalides.is_empty() {
        let (infix, _) = p67_pseudohalide_replacement_words(pseudohalides[0].0.class_name)
            .expect("closed pseudohalide table");
        format!(
            "{root}imido{}{}{ending}",
            p67_multiplying_prefix(pseudohalides.len())?,
            infix.strip_suffix('o').unwrap_or(infix)
        )
    } else {
        format!("{root}imid{ending}")
    };
    let mut locanted_substituents = imido_prefixes
        .iter()
        .cloned()
        .map(|prefix| (prefix, "N".into()))
        .collect::<Vec<_>>();
    locanted_substituents.extend(center_organyl_prefixes);
    let locanted_prefix = if locanted_substituents.is_empty() {
        String::new()
    } else {
        p67_render_locanted_substituents(&locanted_substituents)?
    };
    if !halide_classes.is_empty() {
        halide_classes.sort_unstable();
        let mut rendered = Vec::new();
        let mut index = 0;
        while index < halide_classes.len() {
            let class = halide_classes[index];
            let mut count = 1;
            while index + count < halide_classes.len() && halide_classes[index + count] == class {
                count += 1;
            }
            rendered.push(format!("{}{class}", p67_multiplying_prefix(count)?));
            index += count;
        }
        return Ok(format!(
            "{locanted_prefix}{derivative_stem} {}",
            rendered.join(" ")
        ));
    }
    if pseudohalides.is_empty() {
        return Err(NamingFailure::Unsupported {
            feature: "imido derivative has no halide or pseudohalide class".into(),
            rule_area: "P-67.1.2.5.1".into(),
        });
    }
    Ok(format!(
        "{locanted_prefix}{derivative_stem} {}{}",
        p67_multiplying_prefix(pseudohalides.len())?,
        pseudohalides[0].0.class_name
    ))
}

fn p67_replace_center_double_oxygen_with_imido(
    graph: &mut ChemicalGraphV1,
) -> Result<String, NamingFailure> {
    let center_id = graph
        .atoms
        .iter()
        .find(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
        .ok_or_else(|| NamingFailure::InvalidInput {
            message: "P-67 imido inverse parent has no noncarbon acid center".into(),
        })?
        .id
        .clone();
    let oxygen_id = graph
        .bonds
        .iter()
        .filter(|bond| bond.kind == BondKind::Double)
        .filter(|bond| bond.atoms.iter().any(|id| id == &center_id))
        .find_map(|bond| {
            bond.atoms.iter().find(|id| {
                *id != &center_id
                    && graph
                        .atoms
                        .iter()
                        .any(|atom| atom.id == **id && atom.atomic_number == 8)
            })
        })
        .cloned()
        .ok_or_else(|| NamingFailure::InvalidInput {
            message: "P-67 imido inverse parent has no center-bound oxo group".into(),
        })?;
    // P-67.1.2.5.1: =NH is the imido functional replacement of the oxo
    // group; N-substitution is applied only after this source operation.
    let atom = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == oxygen_id)
        .expect("validated oxo atom");
    atom.atomic_number = 7;
    atom.implicit_hydrogens = 1;
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    Ok(oxygen_id)
}

fn p67_replace_all_acid_hydroxy_with_halogen(
    graph: &mut ChemicalGraphV1,
    atomic_number: u8,
) -> Result<(), NamingFailure> {
    let center_id = graph
        .atoms
        .iter()
        .find(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
        .expect("P-67 inverse parent center")
        .id
        .clone();
    let hydroxy_ids = graph
        .bonds
        .iter()
        .filter(|bond| {
            bond.kind == BondKind::Single && bond.atoms.iter().any(|id| id == &center_id)
        })
        .filter_map(|bond| {
            bond.atoms.iter().find(|id| {
                *id != &center_id
                    && graph.atoms.iter().any(|atom| {
                        atom.id == **id && atom.atomic_number == 8 && atom.implicit_hydrogens == 1
                    })
            })
        })
        .cloned()
        .collect::<Vec<_>>();
    if hydroxy_ids.is_empty() {
        return Err(NamingFailure::InvalidInput {
            message: "P-67 imido inverse parent has no acid hydroxy groups".into(),
        });
    }
    // P-67.1.2.5.1: complete acid-halide formation replaces every acid OH.
    for atom_id in hydroxy_ids {
        let atom = graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == atom_id)
            .expect("validated hydroxy atom");
        atom.atomic_number = atomic_number;
        atom.implicit_hydrogens = 0;
    }
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })
}

/// P-67.1.2.5.1, PDF p. 699: parse the three printed imido complete-
/// derivative constructions into their actual center attachments.  Canonical
/// regeneration below prevents these source spellings from becoming aliases
/// for a different graph.
pub fn parse_p67_1_2_imido_halide_or_pseudohalide(
    name: &str,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = match name {
        "N,P,P-triphenylphosphinimidic chloride" => {
            let mut graph = parse_p67_1_1_organyl_substituted_acid("diphenylphosphinic acid")?;
            let imido_id = p67_replace_center_double_oxygen_with_imido(&mut graph)?;
            // P-67.1.2.5.1, PDF p. 698: the third phenyl group is bound to
            // imido N; the two parent substituents remain bound to P.
            p67_attach_organyl_to_derivative_nitrogen(&mut graph, &imido_id, "phenyl", 1)?;
            p67_replace_all_acid_hydroxy_with_halogen(&mut graph, 17)?;
            graph
        }
        "phosphorimidic triisothiocyanate" => {
            let mut graph = parse_p67_1_1_mononuclear_acid("phosphoric acid")?;
            p67_replace_center_double_oxygen_with_imido(&mut graph)?;
            let spec = P67_1_2_PSEUDOHALIDES
                .iter()
                .find(|spec| spec.class_name == "isothiocyanate")
                .copied()
                .expect("closed P-67 pseudohalide table");
            add_p67_pseudohalide_groups(&mut graph, spec, None)?;
            graph
        }
        "N-methylsulfurimidous dichloride" => {
            let mut graph = parse_p67_1_1_mononuclear_acid("sulfurous acid")?;
            let imido_id = p67_replace_center_double_oxygen_with_imido(&mut graph)?;
            // P-67.1.2.5.1: the methyl substituent is attached to the imido
            // nitrogen and therefore receives the element locant N.
            p67_attach_organyl_to_derivative_nitrogen(&mut graph, &imido_id, "methyl", 1)?;
            p67_replace_all_acid_hydroxy_with_halogen(&mut graph, 17)?;
            graph
        }
        "sulfurimidoisocyanatidous fluoride" => {
            let mut graph = parse_p67_1_1_mononuclear_acid("sulfurous acid")?;
            p67_replace_center_double_oxygen_with_imido(&mut graph)?;
            let spec = P67_1_2_PSEUDOHALIDES
                .iter()
                .find(|spec| spec.class_name == "isocyanate")
                .copied()
                .expect("closed P-67 pseudohalide table");
            add_p67_pseudohalide_groups(&mut graph, spec, Some(1))?;
            p67_replace_all_acid_hydroxy_with_halogen(&mut graph, 9)?;
            graph
        }
        _ => {
            return Err(NamingFailure::Unsupported {
                feature: name.into(),
                rule_area: "P-67.1.2.5.1 imido derivative inverse".into(),
            });
        }
    };
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let canonical = name_p67_1_2_imido_halide_or_pseudohalide(&graph)?;
    if canonical != name {
        return Err(NamingFailure::InvalidInput {
            message: format!(
                "P-67 imido derivative inverse reconstructed `{canonical}` instead of `{name}`"
            ),
        });
    }
    Ok(graph)
}

fn p67_pseudohalide_derivative_rank(class_name: &str) -> Option<usize> {
    // P-67.1.5.2, PDF p. 713: when complete derivatives of different
    // pseudohalide classes compete, the first differing attachment is
    // considered in this order. P-67.1.2.5.1 then forms the name on the
    // senior class and leaves junior classes as functional-replacement
    // infixes in the corresponding acid stem.
    [
        "azide",
        "cyanide",
        "isocyanide",
        "isocyanate",
        "isothiocyanate",
        "isoselenocyanate",
        "isotellurocyanate",
    ]
    .iter()
    .position(|candidate| *candidate == class_name)
}

fn p67_render_halide_classes(
    mut classes: Vec<&'static str>,
) -> Result<String, NamingFailure> {
    classes.sort_unstable();
    let mut rendered = Vec::new();
    let mut index = 0;
    while index < classes.len() {
        let class = classes[index];
        let mut count = 1;
        while index + count < classes.len() && classes[index + count] == class {
            count += 1;
        }
        rendered.push(format!("{}{class}", p67_multiplying_prefix(count)?));
        index += count;
    }
    Ok(rendered.join(" "))
}

/// P-67.1.2.5.1, PDF pp. 698-699: complete replacement of acid OH by
/// pseudohalide groups uses the corresponding acid and the senior derivative
/// class. Junior pseudohalides remain functional-replacement infixes.
/// Identical derivatives of phosphoric, sulfuric, selenic, and telluric acid
/// instead use the traditional acyl name.
pub fn name_p67_1_2_acid_pseudohalide(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let centers = graph
        .atoms
        .iter()
        .filter(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
        .filter(|atom| {
            graph
                .bonds
                .iter()
                .filter(|bond| bond.atoms.iter().any(|id| id == &atom.id))
                .count()
                >= 2
        })
        .filter(|atom| !p67_pseudohalide_groups(graph, &atom.id).is_empty())
        .collect::<Vec<_>>();
    let center = centers
        .iter()
        .find(|atom| atom.atomic_number != 7)
        .or_else(|| centers.first())
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: "acid pseudohalide has no mononuclear noncarbon acid center".into(),
            rule_area: "P-67.1.2.5.1 acid pseudohalides".into(),
        })?;
    let groups = p67_pseudohalide_groups(graph, &center.id);
    if groups.is_empty() {
        return Err(NamingFailure::Unsupported {
            feature: "graph has no center-bound P-67 pseudohalide".into(),
            rule_area: "P-67.1.2.5.1".into(),
        });
    }
    let homogeneous = groups
        .iter()
        .all(|(spec, _)| spec.class_name == groups[0].0.class_name);
    let remaining_hydroxy = graph.bonds.iter().any(|bond| {
        bond.kind == BondKind::Single
            && bond.atoms.iter().any(|id| id == &center.id)
            && bond.atoms.iter().any(|id| {
                id != &center.id
                    && graph.atoms.iter().any(|atom| {
                        atom.id == *id && atom.atomic_number == 8 && atom.implicit_hydrogens == 1
                    })
            })
    });
    if remaining_hydroxy {
        return Err(NamingFailure::Unsupported {
            feature: "partial pseudohalide replacement remains a functional-replacement acid"
                .into(),
            rule_area: "P-67.1.2.4 before P-67.1.2.5".into(),
        });
    }
    let restored = p67_restore_pseudohalide_groups(graph, &center.id, &groups)?;
    let restored_name = p67_restored_acid_name(&restored)?;
    if !homogeneous {
        let senior_rank = groups
            .iter()
            .map(|(spec, _)| {
                p67_pseudohalide_derivative_rank(spec.class_name).ok_or_else(|| {
                    NamingFailure::Unsupported {
                        feature: format!(
                            "mixed complete derivative containing pseudohalide class {}",
                            spec.class_name
                        ),
                        rule_area: "P-67.1.2.5.1/P-67.1.5.2 senior pseudohalide class".into(),
                    }
                })
            })
            .collect::<Result<Vec<_>, _>>()?
            .into_iter()
            .min()
            .expect("nonempty pseudohalide groups");
        let senior_class = groups
            .iter()
            .find(|(spec, _)| {
                p67_pseudohalide_derivative_rank(spec.class_name) == Some(senior_rank)
            })
            .expect("rank originated in groups")
            .0
            .class_name;
        let senior_count = groups
            .iter()
            .filter(|(spec, _)| spec.class_name == senior_class)
            .count();
        let junior_specs = groups
            .iter()
            .filter(|(spec, _)| spec.class_name != senior_class)
            .map(|(spec, _)| *spec)
            .collect::<Vec<_>>();
        let mut junior_acid = restored.clone();
        add_p67_pseudohalide_group_sequence(&mut junior_acid, &junior_specs)?;
        let modified_acid = name_p67_1_2_partial_pseudohalide_acid(&junior_acid)?;
        let modified_stem =
            modified_acid
                .strip_suffix(" acid")
                .ok_or_else(|| NamingFailure::InvalidInput {
                    message: format!(
                        "P-67 mixed pseudohalide parent `{modified_acid}` lacks the acid class word"
                    ),
                })?;
        return Ok(format!(
            "{modified_stem} {}",
            p67_derivative_multiplier(senior_count, senior_class)?
        ));
    }
    let class = p67_derivative_multiplier(groups.len(), groups[0].0.class_name)?;
    let traditional_acyl = [
        ("phosphoric acid", "phosphoryl"),
        ("sulfuric acid", "sulfuryl"),
        ("selenic acid", "selenonyl"),
        ("telluric acid", "telluronyl"),
    ]
    .iter()
    .find_map(|(acid, acyl)| (restored_name == *acid).then_some(*acyl));
    if let Some(acyl) = traditional_acyl {
        return Ok(format!("{acyl} {class}"));
    }
    let acid_stem =
        restored_name
            .strip_suffix(" acid")
            .ok_or_else(|| NamingFailure::InvalidInput {
                message: format!("P-67 acid parent {restored_name} lacks the class word acid"),
            })?;
    Ok(format!("{acid_stem} {class}"))
}

fn add_p67_pseudohalide_groups(
    graph: &mut ChemicalGraphV1,
    spec: P6712PseudohalideSpec,
    replacement_count: Option<usize>,
) -> Result<(), NamingFailure> {
    let requested = replacement_count.unwrap_or_else(|| {
        let center_id = graph
            .atoms
            .iter()
            .filter(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
            .find(|atom| p67_center_has_acid_oxygen(graph, &atom.id))
            .expect("P-67 parent center")
            .id
            .clone();
        center_bound_oxygen_count(graph, &center_id, BondKind::Single)
    });
    add_p67_pseudohalide_group_sequence(graph, &vec![spec; requested])
}

fn add_p67_pseudohalide_group_sequence(
    graph: &mut ChemicalGraphV1,
    specs: &[P6712PseudohalideSpec],
) -> Result<(), NamingFailure> {
    let center_id = graph
        .atoms
        .iter()
        .filter(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
        .find(|atom| p67_center_has_acid_oxygen(graph, &atom.id))
        .expect("P-67 parent center")
        .id
        .clone();
    let mut hydroxyl_ids = graph
        .bonds
        .iter()
        .filter(|bond| {
            bond.kind == BondKind::Single && bond.atoms.iter().any(|id| id == &center_id)
        })
        .filter_map(|bond| {
            bond.atoms.iter().find(|id| {
                *id != &center_id
                    && graph.atoms.iter().any(|atom| {
                        atom.id == **id && atom.atomic_number == 8 && atom.implicit_hydrogens == 1
                    })
            })
        })
        .cloned()
        .collect::<Vec<_>>();
    if hydroxyl_ids.is_empty() {
        return Err(NamingFailure::InvalidInput {
            message: "P-67 pseudohalide inverse parent has no hydroxy groups".into(),
        });
    }
    let requested = specs.len();
    if requested == 0 || requested > hydroxyl_ids.len() {
        return Err(NamingFailure::InvalidInput {
            message: "P-67 pseudohalide inverse replacement count exceeds acid OH count".into(),
        });
    }
    hydroxyl_ids.truncate(requested);
    let remove_ids = hydroxyl_ids.iter().cloned().collect::<HashSet<_>>();
    graph.atoms.retain(|atom| !remove_ids.contains(&atom.id));
    graph.bonds.retain(|bond| {
        !remove_ids.contains(&bond.atoms[0]) && !remove_ids.contains(&bond.atoms[1])
    });
    graph.components[0]
        .atoms
        .retain(|id| !remove_ids.contains(id));
    let sequence_serial = (0usize..)
        .find(|serial| {
            let prefix = format!("p67-pseudo-{serial}-");
            graph.atoms.iter().all(|atom| !atom.id.starts_with(&prefix))
        })
        .expect("finite graph has an unused pseudohalide sequence serial");
    for (group_index, spec) in specs.iter().enumerate() {
        let mut previous = center_id.clone();
        for (atom_index, atomic_number) in spec.atoms.iter().enumerate() {
            let atom_id = format!("p67-pseudo-{sequence_serial}-{group_index}-{atom_index}");
            graph.atoms.push(AtomV1 {
                id: atom_id.clone(),
                atomic_number: *atomic_number,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 0,
            });
            graph.bonds.push(BondV1 {
                id: format!("p67-pseudo-b-{sequence_serial}-{group_index}-{atom_index}"),
                atoms: [previous, atom_id.clone()],
                kind: spec.bonds[atom_index],
                dative_direction: None,
            });
            graph.components[0].atoms.push(atom_id.clone());
            previous = atom_id;
        }
    }
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })
}

pub fn parse_p67_1_2_acid_pseudohalide(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    let Some((stem, class_token)) = name.rsplit_once(' ') else {
        return Err(NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-67.1.2.5.1 acid pseudohalide inverse".into(),
        });
    };
    let (senior_spec, senior_count) = P67_1_2_PSEUDOHALIDES
        .iter()
        .find_map(|spec| {
            (1..=4).find_map(|count| {
                p67_derivative_multiplier(count, spec.class_name)
                    .ok()
                    .filter(|token| token == class_token)
                    .map(|_| (*spec, count))
            })
        })
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-67.1.2.5.1 acid pseudohalide inverse".into(),
        })?;
    let parent_name = match stem {
        "phosphoryl" => "phosphoric acid".to_string(),
        "sulfuryl" => "sulfuric acid".to_string(),
        "selenonyl" => "selenic acid".to_string(),
        "telluronyl" => "telluric acid".to_string(),
        _ => format!("{stem} acid"),
    };
    let mut candidate = parse_p67_1_2_partial_pseudohalide_acid(&parent_name)
        .or_else(|_| parse_p67_1_1_organyl_substituted_acid(&parent_name))
        .or_else(|_| parse_p67_replacement_parent_acid(&parent_name))?;
    add_p67_pseudohalide_groups(&mut candidate, senior_spec, Some(senior_count))?;
    if name_p67_1_2_acid_pseudohalide(&candidate).is_ok_and(|canonical| canonical == name) {
        return Ok(candidate);
    }
    Err(NamingFailure::Unsupported {
        feature: name.into(),
        rule_area: "P-67.1.2.5.1 acid pseudohalide inverse".into(),
    })
}

pub fn parse_p67_1_2_partial_pseudohalide_acid(
    name: &str,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut parent_names = p67_replacement_parent_specs()
        .map(|spec| spec.name)
        .collect::<Vec<_>>();
    parent_names.extend(["methylphosphonic acid"]);
    for parent_name in parent_names {
        let ordinary = match parse_p67_1_1_organyl_substituted_acid(parent_name)
            .or_else(|_| parse_p67_replacement_parent_acid(parent_name))
        {
            Ok(graph) => graph,
            Err(_) => continue,
        };
        let center_id = ordinary
            .atoms
            .iter()
            .filter(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
            .find(|atom| p67_center_has_acid_oxygen(&ordinary, &atom.id))
            .expect("P-67 parent center")
            .id
            .clone();
        let hydroxyl_count = center_bound_oxygen_count(&ordinary, &center_id, BondKind::Single);
        for replacement_count in 1..hydroxyl_count {
            let spec_count = P67_1_2_PSEUDOHALIDES.len();
            for encoded in 0..spec_count.pow(replacement_count as u32) {
                let mut value = encoded;
                let mut indices = Vec::with_capacity(replacement_count);
                for _ in 0..replacement_count {
                    indices.push(value % spec_count);
                    value /= spec_count;
                }
                // P-67.1.2.3.5 makes attachment order irrelevant for these
                // unlocanted equivalent OH sites. Enumerate each multiset once;
                // the forward renderer independently applies alphabetization.
                if indices.windows(2).any(|pair| pair[0] > pair[1]) {
                    continue;
                }
                let specs = indices
                    .into_iter()
                    .map(|index| P67_1_2_PSEUDOHALIDES[index])
                    .collect::<Vec<_>>();
                let mut candidate = ordinary.clone();
                add_p67_pseudohalide_group_sequence(&mut candidate, &specs)?;
                if name_p67_1_2_partial_pseudohalide_acid(&candidate)
                    .is_ok_and(|canonical| canonical == name)
                {
                    return Ok(candidate);
                }
            }
        }
    }
    Err(NamingFailure::Unsupported {
        feature: name.into(),
        rule_area: "P-67.1.2.3.2/.4 partial pseudohalide acid inverse".into(),
    })
}

/// P-67.1.2.5.1: when every acid hydroxy group of an ordinary listed
/// non-boron/non-silicon acid is replaced by halogen, replace `acid` by the
/// alphabetically ordered halide class word(s).  The oxygen-restored graph
/// determines the acid parent; halogen count never masquerades as central
/// hydrogen for a lower acid parent (P-67.1.2.4.2).
pub fn name_p67_1_2_acid_halide(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let mut centers = graph
        .atoms
        .iter()
        .filter(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
        .filter(|atom| {
            graph
                .bonds
                .iter()
                .filter(|bond| bond.atoms.iter().any(|id| id == &atom.id))
                .count()
                >= 2
        })
        .map(|atom| atom.id.clone())
        .collect::<Vec<_>>();
    if centers.len() > 1
        && centers.iter().any(|id| {
            graph
                .atoms
                .iter()
                .any(|atom| atom.id == *id && atom.atomic_number != 7)
        })
    {
        centers.retain(|id| {
            graph
                .atoms
                .iter()
                .any(|atom| atom.id == *id && atom.atomic_number != 7)
        });
    }
    if centers.len() != 1 {
        return Err(NamingFailure::Unsupported {
            feature: "P-67.1.2.5 mononuclear acid halide requires exactly one acid center".into(),
            rule_area: "P-67.1.2.5 acid halides".into(),
        });
    }
    let center_id = &centers[0];
    let center_atomic_number = graph
        .atoms
        .iter()
        .find(|atom| atom.id == *center_id)
        .expect("validated center")
        .atomic_number;
    if matches!(center_atomic_number, 5 | 14) {
        return Err(NamingFailure::Unsupported {
            feature: "boron and silicon acid halides use borane/silane substitutive names".into(),
            rule_area: "P-67.1.2.5.2 borane/silane exception".into(),
        });
    }
    let mut restored = graph.clone();
    let mut classes = Vec::new();
    for bond in &graph.bonds {
        if bond.kind != BondKind::Single || !bond.atoms.iter().any(|id| id == center_id) {
            continue;
        }
        let neighbor_id = bond
            .atoms
            .iter()
            .find(|id| *id != center_id)
            .expect("two-atom bond");
        let neighbor = graph
            .atoms
            .iter()
            .find(|atom| atom.id == *neighbor_id)
            .expect("validated bond atom");
        if let Some(class_name) = p67_halide_class_name(neighbor.atomic_number) {
            let restored_atom = restored
                .atoms
                .iter_mut()
                .find(|atom| atom.id == *neighbor_id)
                .expect("validated bond atom");
            restored_atom.atomic_number = 8;
            restored_atom.implicit_hydrogens = 1;
            classes.push(class_name);
        }
    }
    if classes.is_empty() {
        return Err(NamingFailure::Unsupported {
            feature: "graph has no center-bound acid halide".into(),
            rule_area: "P-67.1.2.5 acid halides".into(),
        });
    }
    let remaining_hydroxy = graph.bonds.iter().any(|bond| {
        bond.kind == BondKind::Single
            && bond.atoms.iter().any(|id| id == center_id)
            && bond.atoms.iter().any(|id| {
                id != center_id
                    && graph.atoms.iter().any(|atom| {
                        atom.id == *id && atom.atomic_number == 8 && atom.implicit_hydrogens == 1
                    })
            })
    });
    if remaining_hydroxy {
        return Err(NamingFailure::Unsupported {
            feature:
                "partial halogen replacement remains an acid and requires a halido infix/prefix"
                    .into(),
            rule_area: "P-67.1.2.4 functional replacement before P-67.1.2.5".into(),
        });
    }
    restored
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    classes.sort_unstable();
    let mut rendered_classes = Vec::new();
    let mut index = 0;
    while index < classes.len() {
        let class = classes[index];
        let mut count = 1;
        while index + count < classes.len() && classes[index + count] == class {
            count += 1;
        }
        rendered_classes.push(format!("{}{class}", p67_multiplying_prefix(count)?));
        index += count;
    }
    if let Ok(modified_acid) = name_p67_1_2_partial_pseudohalide_acid(&restored) {
        let acid_stem =
            modified_acid
                .strip_suffix(" acid")
                .ok_or_else(|| NamingFailure::InvalidInput {
                    message: format!(
                        "P-67 functionally replaced acid {modified_acid} lacks class word acid"
                    ),
                })?;
        return Ok(format!("{acid_stem} {}", rendered_classes.join(" ")));
    }
    if let Ok(modified_acid) = name_p67_1_2_chalcogen_replacement_acid(&restored) {
        // P-67.1.2.4/P-67.1.2.5.1, PDF pp. 698-699: an element-symbol
        // acid locant distinguishes which chalcogen bears the acid hydrogen.
        // Complete OH -> halogen replacement removes that hydrogen, so the
        // final class name keeps the chalcogen-replacement stem but not the
        // temporary O-/S-/Se-/Te-acid locant.
        let acid_stem = if let Some(stem) = modified_acid.strip_suffix(" acid") {
            stem
        } else if let Some((stem, locanted_acid)) = modified_acid.rsplit_once(' ')
            && locanted_acid.ends_with("-acid")
        {
            stem
        } else {
            return Err(NamingFailure::InvalidInput {
                message: format!(
                    "P-67 functionally replaced acid {modified_acid} lacks an acid class ending"
                ),
            });
        };
        return Ok(format!("{acid_stem} {}", rendered_classes.join(" ")));
    }
    let restored_name = p67_restored_acid_name(&restored)?;
    let acid_spec = p67_replacement_parent_specs()
        .filter(|spec| restored_name.ends_with(spec.name))
        .max_by_key(|spec| spec.name.len())
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: "oxygen-restored acid halide has no P-67.1.1 parent".into(),
            rule_area: "P-67.1.2.5.1 acid-name plus class".into(),
        })?;
    if classes.iter().all(|class| *class == classes[0])
        && let Some(acyl) = match acid_spec.name {
            "phosphoric acid" => Some("phosphoryl"),
            "sulfuric acid" => Some("sulfuryl"),
            "selenic acid" => Some("selenonyl"),
            "telluric acid" => Some("telluronyl"),
            _ => None,
        }
    {
        return Ok(format!("{acyl} {}", rendered_classes.join(" ")));
    }
    let acid_stem =
        restored_name
            .strip_suffix(" acid")
            .ok_or_else(|| NamingFailure::InvalidInput {
                message: format!("P-67 acid parent `{restored_name}` lacks the class word acid"),
            })?;
    Ok(format!("{acid_stem} {}", rendered_classes.join(" ")))
}

fn p67_parse_halide_class_token(token: &str) -> Option<Vec<u8>> {
    for (class, atomic_number) in [
        ("fluoride", 9u8),
        ("chloride", 17u8),
        ("bromide", 35u8),
        ("iodide", 53u8),
    ] {
        for (prefix, count) in [("", 1usize), ("di", 2), ("tri", 3), ("tetra", 4)] {
            if token == format!("{prefix}{class}") {
                return Some(vec![atomic_number; count]);
            }
        }
    }
    None
}

pub fn parse_p67_1_2_acid_halide(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut words = name.split_whitespace().collect::<Vec<_>>();
    let mut halogens = Vec::new();
    while let Some(token) = words.last().copied()
        && let Some(mut parsed) = p67_parse_halide_class_token(token)
    {
        words.pop();
        halogens.append(&mut parsed);
    }
    if halogens.is_empty() || words.is_empty() {
        return Err(NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-67.1.2.5 acid-halide inverse".into(),
        });
    }
    let stem = words.join(" ");
    let restored_name = match stem.as_str() {
        "phosphoryl" => "phosphoric acid".to_string(),
        "sulfuryl" => "sulfuric acid".to_string(),
        "selenonyl" => "selenic acid".to_string(),
        "telluronyl" => "telluric acid".to_string(),
        // P-67.1.2.4/P-67.1.2.5.1, PDF pp. 698-699: before complete OH -> Cl
        // replacement this parent must carry the O-acid locant, because the
        // unlocanted thioic acid would not distinguish P=S-OH from P=O-SH.
        // The final chloride graph itself removes that acid-hydrogen ambiguity.
        "diethylphosphinothioic" => "diethylphosphinothioic O-acid".to_string(),
        _ => format!("{stem} acid"),
    };
    let mut graph = parse_p67_1_2_partial_pseudohalide_acid(&restored_name)
        .or_else(|_| parse_p67_1_2_chalcogen_replacement_acid(&restored_name))
        .or_else(|_| parse_p67_1_1_organyl_substituted_acid(&restored_name))
        .or_else(|_| parse_p67_replacement_parent_acid(&restored_name))?;
    let center_id = graph
        .atoms
        .iter()
        .find(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
        .expect("P-67 parent center")
        .id
        .clone();
    let hydroxy_ids = graph
        .bonds
        .iter()
        .filter(|bond| {
            bond.kind == BondKind::Single && bond.atoms.iter().any(|id| id == &center_id)
        })
        .filter_map(|bond| {
            bond.atoms.iter().find(|id| {
                *id != &center_id
                    && graph.atoms.iter().any(|atom| {
                        atom.id == **id && atom.atomic_number == 8 && atom.implicit_hydrogens == 1
                    })
            })
        })
        .cloned()
        .collect::<Vec<_>>();
    if hydroxy_ids.len() != halogens.len() {
        return Err(NamingFailure::InvalidInput {
            message: "P-67 acid-halide source operation does not replace every hydroxy group"
                .into(),
        });
    }
    for (atom_id, atomic_number) in hydroxy_ids.iter().zip(&halogens) {
        let atom = graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == *atom_id)
            .expect("validated hydroxy atom");
        atom.atomic_number = *atomic_number;
        atom.implicit_hydrogens = 0;
    }
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let canonical = name_p67_1_2_acid_halide(&graph)?;
    if canonical != name {
        return Err(NamingFailure::InvalidInput {
            message: format!(
                "P-67 acid-halide inverse reconstructed `{canonical}` instead of `{name}`"
            ),
        });
    }
    Ok(graph)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum P6712NitrogenDerivativeKind {
    Amide,
    Hydrazide,
}

#[derive(Debug, Clone)]
struct P6712NitrogenDerivativeSite {
    kind: P6712NitrogenDerivativeKind,
    substituents: Vec<String>,
    terminal_substituents: Vec<String>,
}

fn p67_nitrogen_locant(site_index: usize) -> Result<String, NamingFailure> {
    let primes = ["", "′", "′′", "′′′"];
    primes
        .get(site_index)
        .map(|prime| format!("N{prime}"))
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: format!("amide site index {site_index}"),
            rule_area: "P-67.1.2.6.1 primed nitrogen locants".into(),
        })
}

fn p67_render_locanted_substituents(
    occurrences: &[(String, String)],
) -> Result<String, NamingFailure> {
    let mut by_prefix = HashMap::<String, Vec<String>>::new();
    for (prefix, locant) in occurrences {
        by_prefix
            .entry(prefix.clone())
            .or_default()
            .push(locant.clone());
    }
    let mut prefixes = by_prefix.into_iter().collect::<Vec<_>>();
    prefixes.sort_by(|left, right| left.0.cmp(&right.0));
    let mut rendered = Vec::new();
    for (prefix, locants) in prefixes {
        rendered.push(format!(
            "{}-{}{}",
            locants.join(","),
            match locants.len() {
                1 => "",
                2 => "di",
                3 => "tri",
                4 => "tetra",
                5 => "penta",
                6 => "hexa",
                count => {
                    return Err(NamingFailure::Unsupported {
                        feature: format!("{count} identical locanted substituents"),
                        rule_area: "P-67.1.2.6.1 substituent multiplication".into(),
                    });
                }
            },
            prefix
        ));
    }
    Ok(rendered.join("-"))
}

fn p67_render_unlocanted_nitrogen_substituents(
    site: &P6712NitrogenDerivativeSite,
    parenthesize_distinct: bool,
) -> Result<String, NamingFailure> {
    // P-67.1.2.6.3, PDF p. 701: substitutive derivatives of nitric and
    // nitrous amide use unlocanted substituent prefixes in the functional
    // class PIN (for example dipropyl- and butyl(ethyl)-nitrous amide).
    match site.substituents.as_slice() {
        [] => Ok(String::new()),
        [single] => Ok(single.clone()),
        [first, second] if first == second => {
            Ok(format!("{}{}", p67_multiplying_prefix(2)?, first))
        }
        [first, second] if parenthesize_distinct && second == "nitro" => {
            Ok(format!("{first}({second})"))
        }
        [first, second] if parenthesize_distinct => Ok(format!("({first})({second})")),
        [first, second] => Ok(format!("{first}({second})")),
        _ => Err(NamingFailure::Unsupported {
            feature: "more than two substituents on an amide nitrogen".into(),
            rule_area: "P-67.1.2.6.3 nitric/nitrous amide substitution".into(),
        }),
    }
}

fn p67_nitro_substituent_atoms(
    graph: &ChemicalGraphV1,
    derivative_nitrogen_id: &str,
    candidate_nitrogen_id: &str,
) -> Option<Vec<String>> {
    let candidate = graph
        .atoms
        .iter()
        .find(|atom| atom.id == candidate_nitrogen_id)?;
    if candidate.atomic_number != 7 {
        return None;
    }
    let oxygen_bonds = graph
        .bonds
        .iter()
        .filter(|bond| {
            bond.atoms.iter().any(|id| id == candidate_nitrogen_id)
                && !bond.atoms.iter().any(|id| id == derivative_nitrogen_id)
        })
        .filter_map(|bond| {
            let other_id = bond.atoms.iter().find(|id| *id != candidate_nitrogen_id)?;
            let other = graph.atoms.iter().find(|atom| atom.id == *other_id)?;
            (other.atomic_number == 8).then_some((bond.kind, other.id.clone()))
        })
        .collect::<Vec<_>>();
    if oxygen_bonds.len() != 2
        || !oxygen_bonds
            .iter()
            .any(|(kind, _)| *kind == BondKind::Double)
        || !oxygen_bonds
            .iter()
            .any(|(kind, _)| *kind == BondKind::Single)
    {
        return None;
    }
    let mut atoms = vec![candidate_nitrogen_id.to_string()];
    atoms.extend(oxygen_bonds.into_iter().map(|(_, id)| id));
    Some(atoms)
}

fn p67_nitrogen_organyl_prefix_name(fragment: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    let name = p67_organyl_prefix_name(fragment)?;
    // P-67.1.2.6.3 prints chloromethyl on the amide nitrogen. For a
    // one-carbon prefix the skeletal locant 1 generated by the general P-29
    // path is redundant in this class construction.
    if fragment
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 6)
        .count()
        == 1
    {
        Ok(name.strip_prefix("1-").unwrap_or(&name).to_string())
    } else {
        Ok(name)
    }
}

fn p67_nitrogen_ylidene_prefix(
    graph: &ChemicalGraphV1,
    nitrogen_id: &str,
    attachment_id: &str,
) -> Result<(String, Vec<String>), NamingFailure> {
    let mut fragment = p67_organyl_fragment(graph, nitrogen_id, attachment_id)?;
    let attachment = fragment
        .atoms
        .iter_mut()
        .find(|atom| atom.id == attachment_id)
        .expect("ylidene attachment atom");
    attachment.radical = RadicalState::Triplet;
    fragment
        .set_free_valence_topology(crate::graph::FreeValenceTopologyV1 {
            sites: vec![crate::graph::FreeValenceSiteV1 {
                atom: attachment_id.into(),
                order: crate::graph::FreeValenceOrderV1::Double,
            }],
        })
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let name = name_p29_acyclic_prefix(&fragment)?.name;
    Ok((
        name,
        fragment.atoms.iter().map(|atom| atom.id.clone()).collect(),
    ))
}

fn p67_borane_silane_hydrazine_name(
    leading_prefix: &str,
    center_atomic_number: u8,
    count: usize,
) -> Result<String, NamingFailure> {
    // P-67.1.2.6.2, PDF p. 701: boron- and silicon-acid hydrazides are
    // multiplicative hydrazine names based on borane or silane.  Locant 1 is
    // repeated for the hydrazine attachment atom and distinguished by primes.
    // The engine's canonical locant spelling represents double and triple
    // primes as repeated U+2032 characters (the source prints the equivalent
    // U+2033/U+2034 glyphs).
    let primes = ["", "′", "′′", "′′′"];
    if count == 0 || count > primes.len() {
        return Err(NamingFailure::Unsupported {
            feature: format!("{count} borane/silane hydrazine attachments"),
            rule_area: "P-67.1.2.6.2 multiplicative hydrazine locants".into(),
        });
    }
    let locants = primes[..count]
        .iter()
        .map(|prime| format!("1{prime}"))
        .collect::<Vec<_>>()
        .join(",");
    let multiplier = p67_multiplying_prefix(count)?;
    let parent = match center_atomic_number {
        5 => "borane",
        14 => "silane",
        _ => {
            return Err(NamingFailure::InvalidInput {
                message: "P-67.1.2.6.2 hydrazine exception requires boron or silicon".into(),
            });
        }
    };
    let linking = match count {
        1 => "yl",
        2 => "diyl",
        3 => "triyl",
        4 => "tetrayl",
        _ => unreachable!("bounded above"),
    };
    Ok(format!(
        "{locants}-{leading_prefix}{parent}{linking}{multiplier}hydrazine"
    ))
}

/// P-67.1.2.6.1-.3: recognize complete, unsubstituted amide or hydrazide
/// replacement from the graph, restore the acid parent, and apply the
/// borane/silane and nitric/nitrous exceptions before the ordinary
/// acid-class construction.
pub fn name_p67_1_2_amide_or_hydrazide(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let mut centers = graph
        .atoms
        .iter()
        .filter(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
        .filter(|atom| {
            graph.bonds.iter().any(|bond| {
                bond.kind == BondKind::Single
                    && bond.atoms.iter().any(|id| id == &atom.id)
                    && bond.atoms.iter().any(|id| {
                        id != &atom.id
                            && graph
                                .atoms
                                .iter()
                                .any(|neighbor| neighbor.id == *id && neighbor.atomic_number == 7)
                    })
            })
        })
        .map(|atom| atom.id.clone())
        .collect::<Vec<_>>();
    if centers.iter().any(|id| {
        graph
            .atoms
            .iter()
            .any(|atom| atom.id == *id && atom.atomic_number != 7)
    }) {
        centers.retain(|id| {
            graph
                .atoms
                .iter()
                .any(|atom| atom.id == *id && atom.atomic_number != 7)
        });
    } else {
        centers.retain(|id| {
            graph.bonds.iter().any(|bond| {
                bond.atoms.iter().any(|atom_id| atom_id == id)
                    && bond.atoms.iter().any(|other_id| {
                        other_id != id
                            && graph
                                .atoms
                                .iter()
                                .any(|atom| atom.id == *other_id && atom.atomic_number == 8)
                    })
            })
        });
    }
    if centers.len() == 2 {
        // P-67.1.2.6.3 methyl(nitro)nitramide has two graph-symmetric NO2
        // termini around the substituted amide nitrogen. Either terminus can
        // supply the nitric-acid restoration and both yield the same PIN.
        let symmetric_nitramide = graph.atoms.iter().any(|atom| {
            atom.atomic_number == 7
                && graph.bonds.iter().any(|bond| {
                    bond.atoms.iter().any(|id| id == &atom.id)
                        && bond.atoms.iter().any(|id| {
                            id != &atom.id
                                && graph.atoms.iter().any(|neighbor| {
                                    neighbor.id == *id && neighbor.atomic_number == 6
                                })
                        })
                })
                && centers.iter().all(|center| {
                    graph.bonds.iter().any(|bond| {
                        bond.atoms.iter().any(|id| id == &atom.id)
                            && bond.atoms.iter().any(|id| id == center)
                    })
                })
        });
        if symmetric_nitramide {
            centers.truncate(1);
        }
    }
    if centers.len() != 1 {
        return Err(NamingFailure::Unsupported {
            feature: "P-67.1.2.6 mononuclear derivative requires exactly one acid center".into(),
            rule_area: "P-67.1.2.6 amides and hydrazides".into(),
        });
    }
    let center_id = &centers[0];
    let mut restored = graph.clone();
    let mut derivative_sites = Vec::<P6712NitrogenDerivativeSite>::new();
    let mut terminal_hydrazide_atoms = Vec::new();
    let mut substituent_atoms = HashSet::new();
    let mut senior_halide_classes = Vec::new();
    let mut imido_substituents = Vec::new();
    let derivative_pseudohalide_groups = p67_pseudohalide_groups(graph, center_id);
    let pseudohalide_entry_atoms = derivative_pseudohalide_groups
        .iter()
        .filter_map(|(_, path)| path.first().cloned())
        .collect::<HashSet<_>>();
    // P-67.1.2.6.1 places amide/hydrazide after the halides in the class
    // seniority sequence. The nitrogen derivative therefore remains in the
    // acid stem while a center-bound halogen supplies the final class word.
    for bond in graph
        .bonds
        .iter()
        .filter(|bond| bond.kind == BondKind::Single && bond.atoms.iter().any(|id| id == center_id))
    {
        let neighbor_id = bond
            .atoms
            .iter()
            .find(|id| *id != center_id)
            .expect("two-atom bond");
        let neighbor = graph
            .atoms
            .iter()
            .find(|atom| atom.id == *neighbor_id)
            .expect("validated atom");
        if let Some(class_name) = p67_halide_class_name(neighbor.atomic_number) {
            senior_halide_classes.push(class_name);
            let restored_atom = restored
                .atoms
                .iter_mut()
                .find(|atom| atom.id == *neighbor_id)
                .expect("validated atom");
            restored_atom.atomic_number = 8;
            restored_atom.implicit_hydrogens = 1;
        }
    }
    // P-67.1.2.6.1, PDF p. 700: center-bound =N-R is an imido
    // functional-replacement site. It is restored to =O for parent selection,
    // while its nitrogen substituent receives the next primed N locant after
    // the amide sites.
    for bond in graph
        .bonds
        .iter()
        .filter(|bond| bond.kind == BondKind::Double && bond.atoms.iter().any(|id| id == center_id))
    {
        let imido_nitrogen_id = bond
            .atoms
            .iter()
            .find(|id| *id != center_id)
            .expect("two-atom bond");
        let imido_nitrogen = graph
            .atoms
            .iter()
            .find(|atom| atom.id == *imido_nitrogen_id)
            .expect("validated atom");
        if imido_nitrogen.atomic_number != 7 {
            continue;
        }
        let carbon_neighbor = graph.bonds.iter().find_map(|candidate| {
            if candidate.id == bond.id
                || candidate.kind != BondKind::Single
                || !candidate.atoms.iter().any(|id| id == imido_nitrogen_id)
            {
                return None;
            }
            let other_id = candidate.atoms.iter().find(|id| *id != imido_nitrogen_id)?;
            graph
                .atoms
                .iter()
                .any(|atom| atom.id == *other_id && atom.atomic_number == 6)
                .then_some(other_id.clone())
        });
        let Some(carbon_id) = carbon_neighbor else {
            return Err(NamingFailure::Unsupported {
                feature: "center-bound substituted imido nitrogen lacks an organyl branch".into(),
                rule_area: "P-67.1.2.6.1 imido substitution".into(),
            });
        };
        let fragment = p67_organyl_fragment(graph, imido_nitrogen_id, &carbon_id)?;
        imido_substituents.push(p67_nitrogen_organyl_prefix_name(&fragment)?);
        substituent_atoms.extend(fragment.atoms.iter().map(|atom| atom.id.clone()));
        let restored_atom = restored
            .atoms
            .iter_mut()
            .find(|atom| atom.id == *imido_nitrogen_id)
            .expect("validated imido nitrogen");
        restored_atom.atomic_number = 8;
        restored_atom.implicit_hydrogens = 0;
    }
    if imido_substituents.len() > 1 {
        return Err(NamingFailure::Unsupported {
            feature: "multiple substituted imido sites on one mononuclear acid center".into(),
            rule_area: "P-67.1.2.6.1 imido locant ordering".into(),
        });
    }
    for bond in &graph.bonds {
        if bond.kind != BondKind::Single || !bond.atoms.iter().any(|id| id == center_id) {
            continue;
        }
        let nitrogen_id = bond
            .atoms
            .iter()
            .find(|id| *id != center_id)
            .expect("two-atom bond");
        let nitrogen = graph
            .atoms
            .iter()
            .find(|atom| atom.id == *nitrogen_id)
            .expect("validated bond atom");
        if nitrogen.atomic_number != 7 {
            continue;
        }
        if pseudohalide_entry_atoms.contains(nitrogen_id) {
            continue;
        }
        let external_neighbors = graph
            .bonds
            .iter()
            .filter(|candidate| {
                candidate.id != bond.id && candidate.atoms.iter().any(|id| id == nitrogen_id)
            })
            .map(|candidate| {
                let other_id = candidate
                    .atoms
                    .iter()
                    .find(|id| *id != nitrogen_id)
                    .expect("two-atom bond");
                (
                    candidate,
                    graph
                        .atoms
                        .iter()
                        .find(|atom| atom.id == *other_id)
                        .expect("validated bond atom"),
                )
            })
            .collect::<Vec<_>>();
        let (kind, substituents, terminal_substituents) = if external_neighbors.is_empty()
            && nitrogen.implicit_hydrogens == 2
        {
            (P6712NitrogenDerivativeKind::Amide, Vec::new(), Vec::new())
        } else if external_neighbors.len() == 1
            && external_neighbors[0].0.kind == BondKind::Single
            && external_neighbors[0].1.atomic_number == 7
            && nitrogen.implicit_hydrogens == 1
            && external_neighbors[0].1.implicit_hydrogens == 2
        {
            terminal_hydrazide_atoms.push(external_neighbors[0].1.id.clone());
            (
                P6712NitrogenDerivativeKind::Hydrazide,
                Vec::new(),
                Vec::new(),
            )
        } else if external_neighbors.len() == 2
            && nitrogen.implicit_hydrogens == 0
            && external_neighbors
                .iter()
                .filter(|(bond, atom)| {
                    bond.kind == BondKind::Single
                        && atom.atomic_number == 7
                        && atom.implicit_hydrogens == 2
                })
                .count()
                == 1
            && external_neighbors
                .iter()
                .filter(|(bond, atom)| bond.kind == BondKind::Single && atom.atomic_number == 6)
                .count()
                == 1
        {
            // P-67.1.2.6.1, PDF p. 700: in P(O)[N(CH3)-NH2]3 the
            // center-bound position-1 nitrogen of each hydrazide is methylated.
            let terminal = external_neighbors
                .iter()
                .find(|(_, atom)| atom.atomic_number == 7)
                .expect("one hydrazide terminal nitrogen")
                .1;
            let carbon = external_neighbors
                .iter()
                .find(|(_, atom)| atom.atomic_number == 6)
                .expect("one position-1 organyl substituent")
                .1;
            let fragment = p67_organyl_fragment(graph, nitrogen_id, &carbon.id)?;
            let prefix = p67_nitrogen_organyl_prefix_name(&fragment)?;
            substituent_atoms.extend(fragment.atoms.iter().map(|atom| atom.id.clone()));
            terminal_hydrazide_atoms.push(terminal.id.clone());
            (
                P6712NitrogenDerivativeKind::Hydrazide,
                vec![prefix],
                Vec::new(),
            )
        } else if external_neighbors.len() == 1
            && external_neighbors[0].0.kind == BondKind::Single
            && external_neighbors[0].1.atomic_number == 7
            && nitrogen.implicit_hydrogens == 1
            && external_neighbors[0].1.implicit_hydrogens == 0
        {
            let terminal_id = &external_neighbors[0].1.id;
            let ylidene_neighbor = graph.bonds.iter().find_map(|terminal_bond| {
                if terminal_bond.kind != BondKind::Double
                    || !terminal_bond.atoms.iter().any(|id| id == terminal_id)
                {
                    return None;
                }
                let other_id = terminal_bond.atoms.iter().find(|id| *id != terminal_id)?;
                graph
                    .atoms
                    .iter()
                    .any(|atom| atom.id == *other_id && atom.atomic_number == 6)
                    .then_some(other_id.clone())
            });
            let mut prefixes = Vec::new();
            let mut atom_ids = Vec::new();
            if let Some(attachment_id) = ylidene_neighbor {
                let (prefix, ids) =
                    p67_nitrogen_ylidene_prefix(graph, terminal_id, &attachment_id)?;
                prefixes.push(prefix);
                atom_ids.extend(ids);
            } else {
                let terminal_carbon_neighbors = graph
                    .bonds
                    .iter()
                    .filter(|terminal_bond| {
                        terminal_bond.kind == BondKind::Single
                            && terminal_bond.atoms.iter().any(|id| id == terminal_id)
                    })
                    .filter_map(|terminal_bond| {
                        let other_id = terminal_bond.atoms.iter().find(|id| *id != terminal_id)?;
                        graph
                            .atoms
                            .iter()
                            .any(|atom| atom.id == *other_id && atom.atomic_number == 6)
                            .then_some(other_id.clone())
                    })
                    .collect::<Vec<_>>();
                if terminal_carbon_neighbors.len() != 2 {
                    return Err(NamingFailure::Unsupported {
                        feature: "substituted hydrazide terminal nitrogen is neither ylidene nor disubstituted organyl".into(),
                        rule_area: "P-67.1.2.6.1/.3 hydrazide terminal substitution".into(),
                    });
                }
                for carbon_id in terminal_carbon_neighbors {
                    let fragment = p67_organyl_fragment(graph, terminal_id, &carbon_id)?;
                    prefixes.push(p67_nitrogen_organyl_prefix_name(&fragment)?);
                    atom_ids.extend(fragment.atoms.iter().map(|atom| atom.id.clone()));
                }
                prefixes.sort();
            }
            terminal_hydrazide_atoms.push(terminal_id.clone());
            substituent_atoms.extend(atom_ids);
            (P6712NitrogenDerivativeKind::Hydrazide, Vec::new(), prefixes)
        } else if external_neighbors.iter().all(|(bond, atom)| {
            bond.kind == BondKind::Single
                && (atom.atomic_number == 6
                    || p67_nitro_substituent_atoms(graph, nitrogen_id, &atom.id).is_some())
        }) && nitrogen.implicit_hydrogens as usize + external_neighbors.len() == 2
        {
            // P-67.1.2.6.1, PDF p. 700: carbon substituents on an amide
            // nitrogen are ordinary P-29 organyl prefixes carrying N locants.
            let mut prefixes = Vec::new();
            for (_, atom) in &external_neighbors {
                if atom.atomic_number == 6 {
                    let fragment = p67_organyl_fragment(graph, nitrogen_id, &atom.id)?;
                    prefixes.push(p67_nitrogen_organyl_prefix_name(&fragment)?);
                    substituent_atoms.extend(fragment.atoms.iter().map(|atom| atom.id.clone()));
                } else if let Some(atom_ids) =
                    p67_nitro_substituent_atoms(graph, nitrogen_id, &atom.id)
                {
                    prefixes.push("nitro".into());
                    substituent_atoms.extend(atom_ids);
                }
            }
            prefixes.sort();
            (P6712NitrogenDerivativeKind::Amide, prefixes, Vec::new())
        } else {
            return Err(NamingFailure::Unsupported {
                feature: "substituted amide/hydrazide nitrogen requires N-locant rendering".into(),
                rule_area: "P-67.1.2.6.1 nitrogen substitution".into(),
            });
        };
        let restored_nitrogen = restored
            .atoms
            .iter_mut()
            .find(|atom| atom.id == *nitrogen_id)
            .expect("validated nitrogen");
        restored_nitrogen.atomic_number = 8;
        restored_nitrogen.implicit_hydrogens = 1;
        derivative_sites.push(P6712NitrogenDerivativeSite {
            kind,
            substituents,
            terminal_substituents,
        });
    }
    if derivative_sites.is_empty() {
        return Err(NamingFailure::Unsupported {
            feature: "graph has no complete acid amide or hydrazide replacement".into(),
            rule_area: "P-67.1.2.6 amides and hydrazides".into(),
        });
    }
    if graph.bonds.iter().any(|bond| {
        bond.kind == BondKind::Single
            && bond.atoms.iter().any(|id| id == center_id)
            && bond.atoms.iter().any(|id| {
                id != center_id
                    && graph.atoms.iter().any(|atom| {
                        atom.id == *id && atom.atomic_number == 8 && atom.implicit_hydrogens == 1
                    })
            })
    }) {
        return Err(NamingFailure::Unsupported {
            feature:
                "remaining hydroxy keeps the structure in functional-replacement acid nomenclature"
                    .into(),
            rule_area: "P-67.1.2.4 before P-67.1.2.6".into(),
        });
    }
    restored.bonds.retain(|bond| {
        !terminal_hydrazide_atoms
            .iter()
            .any(|id| bond.atoms.contains(id))
    });
    restored.atoms.retain(|atom| {
        !terminal_hydrazide_atoms.contains(&atom.id) && !substituent_atoms.contains(&atom.id)
    });
    restored.bonds.retain(|bond| {
        !substituent_atoms.contains(&bond.atoms[0]) && !substituent_atoms.contains(&bond.atoms[1])
    });
    restored.components[0].atoms = restored.atoms.iter().map(|atom| atom.id.clone()).collect();
    if !derivative_pseudohalide_groups.is_empty() {
        restored =
            p67_restore_pseudohalide_groups(&restored, center_id, &derivative_pseudohalide_groups)?;
    }
    restored.components[0].atoms = restored.atoms.iter().map(|atom| atom.id.clone()).collect();
    restored
        .validate()
        // P-67.1.2.6: the original graph was validated before restoration;
        // a broken derived acid would be a kernel construction defect.
        .map_err(|message| NamingFailure::Internal {
            message: format!("P-67.1.2.6 acid restoration produced an invalid graph: {message}"),
        })?;
    // P-12.4/P-67.1.2.6: inability to name the corresponding acid does
    // not invalidate the real amide. Preserve failure categories and only
    // use ordinary acid construction after a replacement-family nonmatch.
    let restored_name = match name_p67_1_2_chalcogen_replacement_acid_impl(&restored, false) {
        Err(NamingFailure::Unsupported { .. }) => p67_restored_acid_name(&restored),
        result => result,
    }?;
    // P-67.1.2.6.1 examples include phosphono-, arsono-, stibono-, and
    // sulfur-chalcogen analogues. Determine the underlying P-67.1.1 parent
    // after oxygenating center-bound S/Se/Te, while retaining the modified
    // acid spelling for the derivative class itself.
    let mut oxygenated_parent = restored.clone();
    let center_neighbor_ids = oxygenated_parent
        .bonds
        .iter()
        .filter(|bond| bond.atoms.iter().any(|id| id == center_id))
        .filter_map(|bond| bond.atoms.iter().find(|id| *id != center_id).cloned())
        .collect::<HashSet<_>>();
    for atom in &mut oxygenated_parent.atoms {
        if center_neighbor_ids.contains(&atom.id) && matches!(atom.atomic_number, 16 | 34 | 52) {
            atom.atomic_number = 8;
        }
    }
    let oxygenated_name = p67_restored_acid_name(&oxygenated_parent)?;
    let acid_spec = p67_replacement_parent_specs()
        .filter(|spec| oxygenated_name.ends_with(spec.name))
        .max_by_key(|spec| spec.name.len())
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: "restored nitrogen derivative has no P-67.1.1 parent".into(),
            rule_area: "P-67.1.2.6 parent restoration".into(),
        })?;
    let leading_prefix = oxygenated_name
        .strip_suffix(acid_spec.name)
        .expect("matched acid suffix");
    if matches!(acid_spec.name, "azorous acid" | "azonous acid") {
        return Err(NamingFailure::Unsupported {
            feature: format!(
                "{} nitrogen derivative is named as a polyazane, not as an acid amide/hydrazide",
                acid_spec.name
            ),
            rule_area: "P-67.1.2.6 introduction/P-68.3.1.4 polyazane exception".into(),
        });
    }
    let amide_count = derivative_sites
        .iter()
        .filter(|site| site.kind == P6712NitrogenDerivativeKind::Amide)
        .count();
    let hydrazide_count = derivative_sites.len() - amide_count;
    if amide_count > 0 && hydrazide_count > 0 {
        if derivative_sites.iter().any(|site| {
            !site.substituents.is_empty() || !site.terminal_substituents.is_empty()
        }) || !imido_substituents.is_empty()
        {
            return Err(NamingFailure::Unsupported {
                feature: "mixed substituted amide/hydrazide classes".into(),
                rule_area: "P-67.1.2.6.1/P-67.1.5.2 mixed derivative seniority".into(),
            });
        }
        if !senior_halide_classes.is_empty() && !derivative_pseudohalide_groups.is_empty() {
            return Err(NamingFailure::Unsupported {
                feature: "four-class halide/pseudohalide/amide/hydrazide derivative".into(),
                rule_area: "P-67.1.2.6.1/P-67.1.5.2 mixed derivative seniority".into(),
            });
        }
        let mut junior_acid = restored.clone();
        let (replacements, final_class) = if !senior_halide_classes.is_empty() {
            let mut replacements = vec![P6712NitrogenReplacement::Amido; amide_count];
            replacements.extend(vec![
                P6712NitrogenReplacement::Hydrazido;
                hydrazide_count
            ]);
            (
                replacements,
                p67_render_halide_classes(senior_halide_classes)?,
            )
        } else if !derivative_pseudohalide_groups.is_empty() {
            let first_class = derivative_pseudohalide_groups[0].0.class_name;
            if derivative_pseudohalide_groups
                .iter()
                .any(|(spec, _)| spec.class_name != first_class)
            {
                return Err(NamingFailure::Unsupported {
                    feature: "distinct pseudohalides with mixed amide/hydrazide sites".into(),
                    rule_area: "P-67.1.2.6.1/P-67.1.5.2 mixed derivative seniority".into(),
                });
            }
            let mut replacements = vec![P6712NitrogenReplacement::Amido; amide_count];
            replacements.extend(vec![
                P6712NitrogenReplacement::Hydrazido;
                hydrazide_count
            ]);
            (
                replacements,
                p67_derivative_multiplier(derivative_pseudohalide_groups.len(), first_class)?,
            )
        } else {
            (
                vec![P6712NitrogenReplacement::Hydrazido; hydrazide_count],
                format!("{}amide", p67_multiplying_prefix(amide_count)?),
            )
        };
        p67_apply_nitrogen_replacements(&mut junior_acid, &replacements)?;
        let modified_acid = name_p67_1_2_nitrogen_replacement_acid(&junior_acid)?;
        let modified_stem =
            modified_acid
                .strip_suffix(" acid")
                .ok_or_else(|| NamingFailure::InvalidInput {
                    message: format!(
                        "P-67 mixed amide/hydrazide parent `{modified_acid}` lacks acid"
                    ),
                })?;
        return Ok(format!("{modified_stem} {final_class}"));
    }
    let count = derivative_sites.len();
    let derivative_kind = derivative_sites[0].kind;
    let mut sorted_sites = derivative_sites.clone();
    // P-67.1.2.6.1: a substituted derivative nitrogen receives the unprimed
    // N locant ahead of an otherwise equivalent unsubstituted site.
    sorted_sites.sort_by(|left, right| {
        left.substituents
            .is_empty()
            .cmp(&right.substituents.is_empty())
            .then_with(|| left.substituents.cmp(&right.substituents))
    });
    let primes = ["", "′", "′′", "′′′"];
    let mut nitrogen_occurrences = if derivative_kind == P6712NitrogenDerivativeKind::Hydrazide {
        sorted_sites
            .iter()
            .enumerate()
            .flat_map(|(site_index, site)| {
                let prime = primes
                    .get(site_index)
                    .expect("at most four hydrazide sites");
                site.substituents
                    .iter()
                    .cloned()
                    .map(move |prefix| (prefix, format!("1{prime}")))
            })
            .collect::<Vec<_>>()
    } else {
        sorted_sites
            .iter()
            .enumerate()
            .flat_map(|(site_index, site)| {
                let locant =
                    p67_nitrogen_locant(site_index).expect("at most four derivative sites");
                site.substituents
                    .iter()
                    .cloned()
                    .map(move |prefix| (prefix, locant.clone()))
            })
            .collect::<Vec<_>>()
    };
    if derivative_kind == P6712NitrogenDerivativeKind::Hydrazide {
        for (site_index, site) in sorted_sites.iter().enumerate() {
            let prime = primes
                .get(site_index)
                .ok_or_else(|| NamingFailure::Unsupported {
                    feature: format!("hydrazide site index {site_index}"),
                    rule_area: "P-67.1.2.6.1 hydrazide 1/2 locants".into(),
                })?;
            nitrogen_occurrences.extend(
                site.terminal_substituents
                    .iter()
                    .cloned()
                    .map(|prefix| (prefix, format!("2{prime}"))),
            );
        }
    }
    if !imido_substituents.is_empty() {
        let locant = p67_nitrogen_locant(sorted_sites.len())?;
        nitrogen_occurrences.extend(
            imido_substituents
                .iter()
                .cloned()
                .map(|prefix| (prefix, locant.clone())),
        );
    }
    match (acid_spec.central_atomic_number, derivative_kind) {
        (5, P6712NitrogenDerivativeKind::Amide) => Ok(if count == 1 {
            format!("{leading_prefix}boranamine")
        } else {
            let multiplier = p67_multiplying_prefix(count)?.trim_end_matches('a');
            format!("{leading_prefix}borane{multiplier}amine",)
        }),
        (14, P6712NitrogenDerivativeKind::Amide) => Ok(if count == 1 {
            format!("{leading_prefix}silanamine")
        } else {
            let multiplier = p67_multiplying_prefix(count)?.trim_end_matches('a');
            format!("{leading_prefix}silane{multiplier}amine",)
        }),
        (7, P6712NitrogenDerivativeKind::Amide) if acid_spec.name == "nitric acid" => Ok(format!(
            "{leading_prefix}{}nitramide",
            p67_render_unlocanted_nitrogen_substituents(&sorted_sites[0], true)?
        )),
        (7, P6712NitrogenDerivativeKind::Amide) if acid_spec.name == "nitrous acid" => Ok(format!(
            "{leading_prefix}{}nitrous amide",
            p67_render_unlocanted_nitrogen_substituents(&sorted_sites[0], false)?
        )),
        (7, P6712NitrogenDerivativeKind::Hydrazide) if acid_spec.name == "nitric acid" => {
            if sorted_sites[0].terminal_substituents.is_empty() {
                Ok(format!("{leading_prefix}nitric hydrazide"))
            } else {
                Ok(format!(
                    "N′-{}{leading_prefix}nitric hydrazide",
                    sorted_sites[0].terminal_substituents.join("")
                ))
            }
        }
        (7, P6712NitrogenDerivativeKind::Hydrazide) if acid_spec.name == "nitrous acid" => {
            if sorted_sites[0].terminal_substituents.is_empty() {
                Ok(format!("{leading_prefix}nitrous hydrazide"))
            } else {
                Ok(format!(
                    "N′-{}{leading_prefix}nitrous hydrazide",
                    sorted_sites[0].terminal_substituents.join("")
                ))
            }
        }
        (5 | 14, P6712NitrogenDerivativeKind::Hydrazide) => {
            p67_borane_silane_hydrazine_name(leading_prefix, acid_spec.central_atomic_number, count)
        }
        (_, kind) => {
            let acid_stem = restored_name
                .strip_prefix(leading_prefix)
                .unwrap_or(&restored_name)
                .strip_suffix(" acid")
                .ok_or_else(|| NamingFailure::InvalidInput {
                    message: format!("P-67 acid parent `{restored_name}` lacks `acid`"),
                })?;
            let class = match kind {
                P6712NitrogenDerivativeKind::Amide => "amide",
                P6712NitrogenDerivativeKind::Hydrazide => "hydrazide",
            };
            let imidic_acid_stem = if imido_substituents.is_empty() {
                acid_stem.to_string()
            } else if let Some(stem) = acid_stem.strip_suffix("ic") {
                format!("{stem}imidic")
            } else if let Some(stem) = acid_stem.strip_suffix("ous") {
                format!("{stem}imidous")
            } else {
                return Err(NamingFailure::Unsupported {
                    feature: format!("imido replacement of {acid_stem}"),
                    rule_area: "P-67.1.2.6.1 imidic derivative stem".into(),
                });
            };
            let class_name = if senior_halide_classes.is_empty()
                && derivative_pseudohalide_groups.is_empty()
            {
                format!(
                    "{imidic_acid_stem} {}{class}",
                    p67_multiplying_prefix(count)?
                )
            } else {
                if senior_halide_classes.is_empty() {
                    if !nitrogen_occurrences.is_empty() || !imido_substituents.is_empty() {
                        return Err(NamingFailure::Unsupported {
                            feature: "substituted nitrogen derivative with pseudohalide class"
                                .into(),
                            rule_area: "P-67.1.2.6.1 derivative seniority".into(),
                        });
                    }
                    let first_class = derivative_pseudohalide_groups[0].0.class_name;
                    if derivative_pseudohalide_groups
                        .iter()
                        .any(|(spec, _)| spec.class_name != first_class)
                    {
                        if restored_name != "phosphoric acid"
                            || count != 1
                            || derivative_pseudohalide_groups.len() != 2
                        {
                            return Err(NamingFailure::Unsupported {
                                feature: "distinct pseudohalides with an amide/hydrazide site outside the phosphoric three-site family".into(),
                                rule_area: "P-67.1.2.6.1/P-67.1.5.2 derivative seniority".into(),
                            });
                        }
                        let mut ranked = derivative_pseudohalide_groups
                            .iter()
                            .map(|(spec, _)| {
                                p67_pseudohalide_derivative_rank(spec.class_name)
                                    .map(|rank| (rank, *spec))
                                    .ok_or_else(|| NamingFailure::Unsupported {
                                        feature: format!(
                                            "unranked pseudohalide {} in nitrogen derivative",
                                            spec.class_name
                                        ),
                                        rule_area:
                                            "P-67.1.5.2 pseudohalide derivative seniority".into(),
                                    })
                            })
                            .collect::<Result<Vec<_>, _>>()?;
                        ranked.sort_by_key(|(rank, _)| *rank);
                        let senior_class = ranked[0].1.class_name;
                        let (junior_infix, _) = p67_pseudohalide_replacement_words(
                            ranked[1].1.class_name,
                        )
                        .expect("ranked pseudohalide has replacement words");
                        let nitrogen_infix = match kind {
                            P6712NitrogenDerivativeKind::Amide => "amido",
                            P6712NitrogenDerivativeKind::Hydrazide => "hydrazido",
                        };
                        let mut infixes = [nitrogen_infix, junior_infix];
                        infixes.sort_unstable();
                        let mut replacement = infixes.concat();
                        replacement.pop();
                        return Ok(format!(
                            "phosphoro{replacement}ic {senior_class}"
                        ));
                    }
                    let replacement = match kind {
                        P6712NitrogenDerivativeKind::Amide => P6712NitrogenReplacement::Amido,
                        P6712NitrogenDerivativeKind::Hydrazide => {
                            P6712NitrogenReplacement::Hydrazido
                        }
                    };
                    let mut junior_acid = restored.clone();
                    p67_apply_nitrogen_replacements(
                        &mut junior_acid,
                        &vec![replacement; count],
                    )?;
                    let modified_acid =
                        name_p67_1_2_nitrogen_replacement_acid(&junior_acid)?;
                    let modified_stem = modified_acid
                        .strip_suffix(" acid")
                        .and_then(|stem| stem.strip_prefix(leading_prefix))
                        .ok_or_else(|| NamingFailure::InvalidInput {
                            message: format!(
                                "P-67 mixed nitrogen/pseudohalide parent `{modified_acid}` has an unexpected stem"
                            ),
                        })?;
                    format!(
                        "{modified_stem} {}",
                        p67_derivative_multiplier(
                            derivative_pseudohalide_groups.len(),
                            first_class,
                        )?
                    )
                } else {
                let simple_nitrogen_sites = nitrogen_occurrences.is_empty()
                    && imido_substituents.is_empty()
                    && derivative_pseudohalide_groups.is_empty();
                let mut amidic_stem = if simple_nitrogen_sites {
                    if acid_spec.name == "sulfuric acid"
                        && kind == P6712NitrogenDerivativeKind::Amide
                        && count == 1
                    {
                        // P-67.1.2.5/.6 printed traditional acyl construction.
                        "sulfamoyl".to_string()
                    } else {
                        let replacement = match kind {
                            P6712NitrogenDerivativeKind::Amide => {
                                P6712NitrogenReplacement::Amido
                            }
                            P6712NitrogenDerivativeKind::Hydrazide => {
                                P6712NitrogenReplacement::Hydrazido
                            }
                        };
                        let mut junior_acid = restored.clone();
                        p67_apply_nitrogen_replacements(
                            &mut junior_acid,
                            &vec![replacement; count],
                        )?;
                        let modified_acid =
                            name_p67_1_2_nitrogen_replacement_acid(&junior_acid)?;
                        modified_acid
                            .strip_suffix(" acid")
                            .and_then(|stem| stem.strip_prefix(leading_prefix))
                            .ok_or_else(|| NamingFailure::InvalidInput {
                                message: format!(
                                    "P-67 mixed nitrogen/halide parent `{modified_acid}` has an unexpected stem"
                                ),
                            })?
                            .to_string()
                    }
                } else {
                    if kind != P6712NitrogenDerivativeKind::Amide || count != 1 {
                        return Err(NamingFailure::Unsupported {
                            feature:
                                "substituted or pseudohalide mixture with multiple amide/hydrazide sites"
                                    .into(),
                            rule_area: "P-67.1.2.6.1 derivative seniority".into(),
                        });
                    }
                    if !imido_substituents.is_empty() && acid_spec.name == "sulfuric acid" {
                        "sulfuramidimidic".to_string()
                    } else if acid_spec.name == "sulfuric acid" {
                        // P-67.1.2.5/.6 printed traditional acyl construction.
                        "sulfamoyl".to_string()
                    } else if let Some(stem) = acid_stem.strip_suffix("ic") {
                        format!("{stem}amidic")
                    } else {
                        return Err(NamingFailure::Unsupported {
                            feature: format!("mixed amide derivative of {acid_stem}"),
                            rule_area: "P-67.1.2.6.1 amidic derivative stem".into(),
                        });
                    }
                };
                if !derivative_pseudohalide_groups.is_empty() {
                    if derivative_pseudohalide_groups.iter().any(|(spec, _)| {
                        spec.class_name != derivative_pseudohalide_groups[0].0.class_name
                    }) {
                        return Err(NamingFailure::Unsupported {
                            feature: "distinct pseudohalide infixes in a mixed amide derivative"
                                .into(),
                            rule_area: "P-67.1.2.3.5/P-67.1.2.6.1 ordering".into(),
                        });
                    }
                    let (infix, _) = p67_pseudohalide_replacement_words(
                        derivative_pseudohalide_groups[0].0.class_name,
                    )
                    .expect("closed pseudohalide table");
                    let infix_stem = infix.strip_suffix('o').unwrap_or(infix);
                    let amid_stem = amidic_stem
                        .strip_suffix("ic")
                        .unwrap_or(&amidic_stem)
                        .to_string();
                    amidic_stem = format!(
                        "{amid_stem}{}{infix_stem}ic",
                        p67_multiplying_prefix(derivative_pseudohalide_groups.len())?
                    );
                }
                format!(
                    "{amidic_stem} {}",
                    p67_render_halide_classes(senior_halide_classes)?
                )
                }
            };
            if nitrogen_occurrences.is_empty() {
                return Ok(format!("{leading_prefix}{class_name}"));
            }

            // The retained PIN hexamethylphosphoric triamide is printed
            // without N/N′/N′′ locants (P-67.1.2.6.1, first example).
            if acid_spec.name == "phosphoric acid"
                && count == 3
                && sorted_sites
                    .iter()
                    .all(|site| site.substituents == ["methyl", "methyl"])
            {
                return Ok(format!("hexamethyl{class_name}"));
            }
            if acid_spec.name == "sulfurous acid"
                && count == 2
                && sorted_sites
                    .iter()
                    .all(|site| site.substituents == ["methyl", "methyl"])
                && imido_substituents == ["methyl"]
            {
                return Ok("pentamethylsulfurimidous diamide".into());
            }

            let center_locant = match acid_spec.central_atomic_number {
                15 => Some("P"),
                33 => Some("As"),
                51 => Some("Sb"),
                _ => None,
            };
            let mut occurrences = nitrogen_occurrences;
            if let Some(locant) = center_locant {
                for bond in graph.bonds.iter().filter(|bond| {
                    bond.kind == BondKind::Single && bond.atoms.iter().any(|id| id == center_id)
                }) {
                    let other_id = bond
                        .atoms
                        .iter()
                        .find(|id| *id != center_id)
                        .expect("two-atom bond");
                    let other = graph
                        .atoms
                        .iter()
                        .find(|atom| atom.id == *other_id)
                        .expect("validated atom");
                    if other.atomic_number == 6 {
                        let fragment = p67_organyl_fragment(graph, center_id, other_id)?;
                        occurrences.push((p67_organyl_prefix_name(&fragment)?, locant.into()));
                    }
                }
            } else if !leading_prefix.is_empty() {
                return Err(NamingFailure::Unsupported {
                    feature: "N-substituted amide with a non-P/As/Sb substituted acid center"
                        .into(),
                    rule_area: "P-67.1.2.6.1 element-symbol locants".into(),
                });
            }
            Ok(format!(
                "{}{class_name}",
                p67_render_locanted_substituents(&occurrences)?
            ))
        }
    }
}

struct P6712NitrogenSourceExample {
    name: &'static str,
    restored_name: &'static str,
    kind: P6712NitrogenDerivativeKind,
}

const P67_1_2_NITROGEN_SOURCE_EXAMPLES: &[P6712NitrogenSourceExample] = &[
    P6712NitrogenSourceExample {
        name: "phosphoric triamide",
        restored_name: "phosphoric acid",
        kind: P6712NitrogenDerivativeKind::Amide,
    },
    P6712NitrogenSourceExample {
        name: "phosphoric trihydrazide",
        restored_name: "phosphoric acid",
        kind: P6712NitrogenDerivativeKind::Hydrazide,
    },
    P6712NitrogenSourceExample {
        name: "boranamine",
        restored_name: "borinic acid",
        kind: P6712NitrogenDerivativeKind::Amide,
    },
    P6712NitrogenSourceExample {
        name: "boranetriamine",
        restored_name: "boric acid",
        kind: P6712NitrogenDerivativeKind::Amide,
    },
    P6712NitrogenSourceExample {
        name: "silanetetramine",
        restored_name: "silicic acid",
        kind: P6712NitrogenDerivativeKind::Amide,
    },
    P6712NitrogenSourceExample {
        name: "1,1′,1′′-boranetriyltrihydrazine",
        restored_name: "boric acid",
        kind: P6712NitrogenDerivativeKind::Hydrazide,
    },
    P6712NitrogenSourceExample {
        name: "1,1′,1′′,1′′′-silanetetrayltetrahydrazine",
        restored_name: "silicic acid",
        kind: P6712NitrogenDerivativeKind::Hydrazide,
    },
    P6712NitrogenSourceExample {
        name: "nitramide",
        restored_name: "nitric acid",
        kind: P6712NitrogenDerivativeKind::Amide,
    },
    P6712NitrogenSourceExample {
        name: "nitrous amide",
        restored_name: "nitrous acid",
        kind: P6712NitrogenDerivativeKind::Amide,
    },
    P6712NitrogenSourceExample {
        name: "nitric hydrazide",
        restored_name: "nitric acid",
        kind: P6712NitrogenDerivativeKind::Hydrazide,
    },
    P6712NitrogenSourceExample {
        name: "nitrous hydrazide",
        restored_name: "nitrous acid",
        kind: P6712NitrogenDerivativeKind::Hydrazide,
    },
];

fn p67_replace_all_hydroxyls_with_nitrogen_derivative(
    graph: &mut ChemicalGraphV1,
    kind: P6712NitrogenDerivativeKind,
) -> Result<(), NamingFailure> {
    let center_id = graph
        .atoms
        .iter()
        .find(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
        .ok_or_else(|| NamingFailure::InvalidInput {
            message: "P-67 nitrogen derivative parent has no acid center".into(),
        })?
        .id
        .clone();
    let hydroxy_ids = graph
        .bonds
        .iter()
        .filter(|bond| {
            bond.kind == BondKind::Single && bond.atoms.iter().any(|id| id == &center_id)
        })
        .filter_map(|bond| {
            bond.atoms.iter().find(|id| {
                *id != &center_id
                    && graph.atoms.iter().any(|atom| {
                        atom.id == **id && atom.atomic_number == 8 && atom.implicit_hydrogens == 1
                    })
            })
        })
        .cloned()
        .collect::<Vec<_>>();
    if hydroxy_ids.is_empty() {
        return Err(NamingFailure::InvalidInput {
            message: "P-67 nitrogen derivative parent has no hydroxy group".into(),
        });
    }
    for (index, atom_id) in hydroxy_ids.iter().enumerate() {
        let atom = graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == *atom_id)
            .expect("validated hydroxy atom");
        atom.atomic_number = 7;
        match kind {
            P6712NitrogenDerivativeKind::Amide => atom.implicit_hydrogens = 2,
            P6712NitrogenDerivativeKind::Hydrazide => {
                atom.implicit_hydrogens = 1;
                let terminal_id = format!("p67_hydrazide_{}", index + 1);
                graph.atoms.push(AtomV1 {
                    id: terminal_id.clone(),
                    atomic_number: 7,
                    isotope: None,
                    formal_charge: 0,
                    radical: RadicalState::None,
                    implicit_hydrogens: 2,
                });
                graph.bonds.push(BondV1 {
                    id: format!("p67_hydrazide_bond_{}", index + 1),
                    atoms: [atom_id.clone(), terminal_id],
                    kind: BondKind::Single,
                    dative_direction: None,
                });
            }
        }
    }
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })
}

fn p67_attach_organyl_to_derivative_nitrogen(
    graph: &mut ChemicalGraphV1,
    nitrogen_id: &str,
    prefix: &str,
    branch_index: usize,
) -> Result<(), NamingFailure> {
    let mut fragment = parse_p67_organyl_prefix(prefix)?;
    let mut topology = fragment
        .free_valence_topology()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if topology.sites.is_empty() {
        topology.sites = fragment
            .atoms
            .iter()
            .filter_map(|atom| match atom.radical {
                RadicalState::Doublet => Some(crate::graph::FreeValenceSiteV1 {
                    atom: atom.id.clone(),
                    order: crate::graph::FreeValenceOrderV1::Single,
                }),
                _ => None,
            })
            .collect();
    }
    if topology.sites.len() != 1
        || topology.sites[0].order != crate::graph::FreeValenceOrderV1::Single
    {
        return Err(NamingFailure::Unsupported {
            feature: format!("nonmonovalent N-{prefix} substituent"),
            rule_area: "P-67.1.2.6.1 N-substitution".into(),
        });
    }
    let old_attachment = topology.sites[0].atom.clone();
    fragment
        .set_free_valence_topology(crate::graph::FreeValenceTopologyV1::default())
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let id_map = fragment
        .atoms
        .iter()
        .map(|atom| {
            (
                atom.id.clone(),
                format!("p67_nsub_{branch_index}_{}", atom.id),
            )
        })
        .collect::<HashMap<_, _>>();
    for atom in &mut fragment.atoms {
        atom.id = id_map[&atom.id].clone();
        if atom.id == id_map[&old_attachment] {
            atom.radical = RadicalState::None;
        }
    }
    for bond in &mut fragment.bonds {
        bond.id = format!("p67_nsub_{branch_index}_{}", bond.id);
        bond.atoms = [
            id_map[&bond.atoms[0]].clone(),
            id_map[&bond.atoms[1]].clone(),
        ];
    }
    let nitrogen = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == nitrogen_id)
        .expect("derivative nitrogen exists");
    nitrogen.implicit_hydrogens =
        nitrogen
            .implicit_hydrogens
            .checked_sub(1)
            .ok_or_else(|| NamingFailure::InvalidInput {
                message: format!("too many substituents on derivative nitrogen {nitrogen_id}"),
            })?;
    graph.bonds.push(BondV1 {
        id: format!("p67_nsub_bond_{branch_index}"),
        atoms: [nitrogen_id.into(), id_map[&old_attachment].clone()],
        kind: BondKind::Single,
        dative_direction: None,
    });
    graph.atoms.extend(fragment.atoms);
    graph.bonds.extend(fragment.bonds);
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })
}

fn p67_parse_n_substituted_amide_source_example(
    name: &str,
) -> Result<ChemicalGraphV1, NamingFailure> {
    // These recipes encode source structures, not output names: every methyl
    // group is composed through the ordinary P-29 prefix parser and attached
    // to the derivative nitrogen in the restored P-67 parent graph.
    let (parent, sulfur_oxo, site_substituents): (&str, bool, &[&[&str]]) = match name {
        "hexamethylphosphoric triamide" => (
            "phosphoric acid",
            false,
            &[
                &["methyl", "methyl"],
                &["methyl", "methyl"],
                &["methyl", "methyl"],
            ],
        ),
        "N,N,P,P-tetramethylphosphinic amide" => {
            ("dimethylphosphinic acid", false, &[&["methyl", "methyl"]])
        }
        "N,N′-dimethyl-P-phenylphosphonic diamide" => {
            ("phenylphosphonic acid", false, &[&["methyl"], &["methyl"]])
        }
        "N,N,N′,N′-tetramethyl-P-phenylphosphonothioic diamide" => (
            "phenylphosphonic acid",
            true,
            &[&["methyl", "methyl"], &["methyl", "methyl"]],
        ),
        "N,N-diethyl-N′,N′-dimethyl-As-phenylarsonothioic diamide" => (
            "phenylarsonic acid",
            true,
            &[&["ethyl", "ethyl"], &["methyl", "methyl"]],
        ),
        "N,N-diethyl-N′,N′-dimethyl-Sb-phenylstibonothioic diamide" => (
            "phenylstibonic acid",
            true,
            &[&["ethyl", "ethyl"], &["methyl", "methyl"]],
        ),
        "dipropylnitrous amide" => ("nitrous acid", false, &[&["propyl", "propyl"]]),
        "butyl(ethyl)nitrous amide" => ("nitrous acid", false, &[&["butyl", "ethyl"]]),
        "(chloromethyl)(methyl)nitramide" => ("nitric acid", false, &[&["chloromethyl", "methyl"]]),
        "N-methylsulfurous diamide" => ("sulfurous acid", false, &[&["methyl"], &[]]),
        "N,N-dimethylsulfuric diamide" => ("sulfuric acid", false, &[&["methyl", "methyl"], &[]]),
        _ => {
            return Err(NamingFailure::Unsupported {
                feature: name.into(),
                rule_area: "P-67.1.2.6.1 N-substituted source examples".into(),
            });
        }
    };
    let mut graph = parse_p67_1_1_organyl_substituted_acid(parent)
        .or_else(|_| parse_p67_replacement_parent_acid(parent))?;
    if sulfur_oxo {
        replace_p67_center_oxygens(&mut graph, 16, 1, 0)?;
    }
    p67_replace_all_hydroxyls_with_nitrogen_derivative(
        &mut graph,
        P6712NitrogenDerivativeKind::Amide,
    )?;
    let center_id = graph
        .atoms
        .iter()
        .find(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
        .expect("P-67 parent center")
        .id
        .clone();
    let mut derivative_nitrogens = graph
        .bonds
        .iter()
        .filter(|bond| {
            bond.kind == BondKind::Single && bond.atoms.iter().any(|id| id == &center_id)
        })
        .filter_map(|bond| {
            bond.atoms.iter().find(|id| {
                *id != &center_id
                    && graph
                        .atoms
                        .iter()
                        .any(|atom| atom.id == **id && atom.atomic_number == 7)
            })
        })
        .cloned()
        .collect::<Vec<_>>();
    derivative_nitrogens.sort();
    if derivative_nitrogens.len() != site_substituents.len() {
        return Err(NamingFailure::InvalidInput {
            message: "source recipe derivative-site count does not match restored acid OH count"
                .into(),
        });
    }
    let mut branch_index = 0;
    for (nitrogen_id, substituents) in derivative_nitrogens.iter().zip(site_substituents) {
        for prefix in *substituents {
            p67_attach_organyl_to_derivative_nitrogen(
                &mut graph,
                nitrogen_id,
                prefix,
                branch_index,
            )?;
            branch_index += 1;
        }
    }
    Ok(graph)
}

fn p67_parse_mixed_amide_halide_source_example(
    name: &str,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let (parent, substituents, halogen, pseudohalide): (&str, &[&str], u8, Option<&str>) =
        match name {
            "P-ethyl-N,N-dimethylphosphonamidic chloride" => {
                ("ethylphosphonic acid", &["methyl", "methyl"], 17, None)
            }
            "N,N-dimethylphosphoramidic dichloride" => {
                ("phosphoric acid", &["methyl", "methyl"], 17, None)
            }
            "N-methylsulfamoyl chloride" => ("sulfuric acid", &["methyl"], 17, None),
            "N,N-dimethylphosphoramidisocyanatidic chloride" => (
                "phosphoric acid",
                &["methyl", "methyl"],
                17,
                Some("isocyanate"),
            ),
            _ => {
                return Err(NamingFailure::Unsupported {
                    feature: name.into(),
                    rule_area: "P-67.1.2.6.1 mixed amide/halide source examples".into(),
                });
            }
        };
    let mut graph = parse_p67_1_1_organyl_substituted_acid(parent)
        .or_else(|_| parse_p67_replacement_parent_acid(parent))?;
    let center_id = graph
        .atoms
        .iter()
        .find(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
        .expect("P-67 parent center")
        .id
        .clone();
    let mut hydroxy_ids = graph
        .bonds
        .iter()
        .filter(|bond| {
            bond.kind == BondKind::Single && bond.atoms.iter().any(|id| id == &center_id)
        })
        .filter_map(|bond| {
            bond.atoms.iter().find(|id| {
                *id != &center_id
                    && graph.atoms.iter().any(|atom| {
                        atom.id == **id && atom.atomic_number == 8 && atom.implicit_hydrogens == 1
                    })
            })
        })
        .cloned()
        .collect::<Vec<_>>();
    hydroxy_ids.sort();
    let amide_id = hydroxy_ids
        .first()
        .ok_or_else(|| NamingFailure::InvalidInput {
            message: "mixed amide/halide parent has no acid OH".into(),
        })?
        .clone();
    for (index, atom_id) in hydroxy_ids.iter().enumerate() {
        let atom = graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == *atom_id)
            .expect("validated acid oxygen");
        if atom_id == &amide_id {
            atom.atomic_number = 7;
            atom.implicit_hydrogens = 2;
        } else if pseudohalide.is_some() && index == 1 {
            // Retain one OH temporarily for typed pseudohalide composition.
        } else {
            atom.atomic_number = halogen;
            atom.implicit_hydrogens = 0;
        }
    }
    if let Some(class_name) = pseudohalide {
        let spec = P67_1_2_PSEUDOHALIDES
            .iter()
            .find(|spec| spec.class_name == class_name)
            .copied()
            .expect("closed pseudohalide class");
        add_p67_pseudohalide_groups(&mut graph, spec, Some(1))?;
    }
    for (branch_index, prefix) in substituents.iter().enumerate() {
        p67_attach_organyl_to_derivative_nitrogen(&mut graph, &amide_id, prefix, branch_index)?;
    }
    Ok(graph)
}

fn p67_parse_nitro_nitramide_source_example(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    if name != "methyl(nitro)nitramide" {
        return Err(NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-67.1.2.6.3 nitro-substituted nitramide source example".into(),
        });
    }
    let mut graph = parse_p67_1_1_mononuclear_acid("nitric acid")?;
    p67_replace_all_hydroxyls_with_nitrogen_derivative(
        &mut graph,
        P6712NitrogenDerivativeKind::Amide,
    )?;
    let center_id = graph
        .atoms
        .iter()
        .find(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
        .expect("nitric acid center")
        .id
        .clone();
    let derivative_nitrogen_id = graph
        .bonds
        .iter()
        .filter(|bond| {
            bond.kind == BondKind::Single && bond.atoms.iter().any(|id| id == &center_id)
        })
        .find_map(|bond| {
            bond.atoms.iter().find(|id| {
                *id != &center_id
                    && graph
                        .atoms
                        .iter()
                        .any(|atom| atom.id == **id && atom.atomic_number == 7)
            })
        })
        .cloned()
        .expect("nitramide derivative nitrogen");
    p67_attach_organyl_to_derivative_nitrogen(&mut graph, &derivative_nitrogen_id, "methyl", 0)?;
    let derivative_nitrogen = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == derivative_nitrogen_id)
        .expect("nitramide derivative nitrogen");
    derivative_nitrogen.implicit_hydrogens = derivative_nitrogen
        .implicit_hydrogens
        .checked_sub(1)
        .expect("one hydrogen remains after methyl attachment");
    graph.atoms.extend([
        AtomV1 {
            id: "p67_nitro_n".into(),
            atomic_number: 7,
            isotope: None,
            formal_charge: 1,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        },
        AtomV1 {
            id: "p67_nitro_o_double".into(),
            atomic_number: 8,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        },
        AtomV1 {
            id: "p67_nitro_o_single".into(),
            atomic_number: 8,
            isotope: None,
            formal_charge: -1,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        },
    ]);
    graph.bonds.extend([
        BondV1 {
            id: "p67_nitro_attach".into(),
            atoms: [derivative_nitrogen_id, "p67_nitro_n".into()],
            kind: BondKind::Single,
            dative_direction: None,
        },
        BondV1 {
            id: "p67_nitro_double".into(),
            atoms: ["p67_nitro_n".into(), "p67_nitro_o_double".into()],
            kind: BondKind::Double,
            dative_direction: None,
        },
        BondV1 {
            id: "p67_nitro_single".into(),
            atoms: ["p67_nitro_n".into(), "p67_nitro_o_single".into()],
            kind: BondKind::Single,
            dative_direction: None,
        },
    ]);
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    Ok(graph)
}

fn p67_parse_mixed_amide_hydrazide(
    name: &str,
) -> Result<ChemicalGraphV1, NamingFailure> {
    for amide_count in 1..=4 {
        let class = format!("{}amide", p67_multiplying_prefix(amide_count)?);
        let Some(modified_stem) = name.strip_suffix(&format!(" {class}")) else {
            continue;
        };
        let modified_acid = format!("{modified_stem} acid");
        let mut graph = match parse_p67_1_2_nitrogen_replacement_acid(&modified_acid) {
            Ok(graph) => graph,
            Err(_) => continue,
        };
        let center_id = graph
            .atoms
            .iter()
            .find(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
            .expect("P-67 acid center")
            .id
            .clone();
        let residual_hydroxy = center_bound_oxygen_count(&graph, &center_id, BondKind::Single);
        if residual_hydroxy != amide_count {
            continue;
        }
        p67_apply_nitrogen_replacements(
            &mut graph,
            &vec![P6712NitrogenReplacement::Amido; amide_count],
        )?;
        return Ok(graph);
    }
    Err(NamingFailure::Unsupported {
        feature: name.into(),
        rule_area: "P-67.1.2.6.1 mixed amide/hydrazide inverse".into(),
    })
}

fn p67_parse_nitrogen_derivative_halide(
    name: &str,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut words = name.split_whitespace().collect::<Vec<_>>();
    let mut halogens = Vec::new();
    while let Some(token) = words.last().copied()
        && let Some(mut parsed) = p67_parse_halide_class_token(token)
    {
        words.pop();
        halogens.append(&mut parsed);
    }
    if halogens.is_empty() || words.is_empty() {
        return Err(NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-67.1.2.6.1 nitrogen-derivative/halide inverse".into(),
        });
    }
    let modified_acid = format!("{} acid", words.join(" "));
    let mut graph = parse_p67_1_2_nitrogen_replacement_acid(&modified_acid)?;
    let center_id = graph
        .atoms
        .iter()
        .find(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
        .expect("P-67 acid center")
        .id
        .clone();
    let hydroxy_ids = graph
        .bonds
        .iter()
        .filter(|bond| {
            bond.kind == BondKind::Single && bond.atoms.iter().any(|id| id == &center_id)
        })
        .filter_map(|bond| {
            bond.atoms.iter().find(|id| {
                *id != &center_id
                    && graph.atoms.iter().any(|atom| {
                        atom.id == **id && atom.atomic_number == 8 && atom.implicit_hydrogens == 1
                    })
            })
        })
        .cloned()
        .collect::<Vec<_>>();
    if hydroxy_ids.len() != halogens.len() {
        return Err(NamingFailure::InvalidInput {
            message: "P-67 mixed nitrogen-derivative/halide name does not replace every residual OH"
                .into(),
        });
    }
    for (atom_id, atomic_number) in hydroxy_ids.iter().zip(&halogens) {
        let atom = graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == *atom_id)
            .expect("validated hydroxy atom");
        atom.atomic_number = *atomic_number;
        atom.implicit_hydrogens = 0;
    }
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    Ok(graph)
}

fn p67_parse_nitrogen_derivative_pseudohalide(
    name: &str,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let Some((modified_stem, class_token)) = name.rsplit_once(' ') else {
        return Err(NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-67.1.2.6.1 nitrogen-derivative/pseudohalide inverse".into(),
        });
    };
    let (spec, count) = P67_1_2_PSEUDOHALIDES
        .iter()
        .find_map(|spec| {
            (1..=4).find_map(|count| {
                p67_derivative_multiplier(count, spec.class_name)
                    .ok()
                    .filter(|candidate| candidate == class_token)
                    .map(|_| (*spec, count))
            })
        })
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-67.1.2.6.1 nitrogen-derivative/pseudohalide inverse".into(),
    })?;
    let modified_acid = format!("{modified_stem} acid");
    if let Ok(mut graph) = parse_p67_1_2_nitrogen_replacement_acid(&modified_acid) {
        let center_id = graph
            .atoms
            .iter()
            .find(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
            .expect("P-67 acid center")
            .id
            .clone();
        if center_bound_oxygen_count(&graph, &center_id, BondKind::Single) != count {
            return Err(NamingFailure::InvalidInput {
                message: "P-67 mixed nitrogen-derivative/pseudohalide name does not replace every residual OH"
                    .into(),
            });
        }
        add_p67_pseudohalide_group_sequence(&mut graph, &vec![spec; count])?;
        return Ok(graph);
    }
    if count == 1
        && let Some(senior_rank) = p67_pseudohalide_derivative_rank(spec.class_name)
    {
        for junior_spec in P67_1_2_PSEUDOHALIDES.iter().copied().filter(|candidate| {
            p67_pseudohalide_derivative_rank(candidate.class_name)
                .is_some_and(|rank| rank > senior_rank)
        }) {
            for replacement in [
                P6712NitrogenReplacement::Amido,
                P6712NitrogenReplacement::Hydrazido,
            ] {
                let mut candidate = parse_p67_1_1_mononuclear_acid("phosphoric acid")?;
                p67_apply_nitrogen_replacements(&mut candidate, &[replacement])?;
                add_p67_pseudohalide_group_sequence(&mut candidate, &[spec, junior_spec])?;
                if name_p67_1_2_amide_or_hydrazide(&candidate)
                    .is_ok_and(|canonical| canonical == name)
                {
                    return Ok(candidate);
                }
            }
        }
    }
    Err(NamingFailure::Unsupported {
        feature: name.into(),
        rule_area: "P-67.1.2.6.1 distinct-pseudohalide nitrogen derivative inverse".into(),
    })
}

fn p67_parse_ordinary_nitrogen_derivative_parent(
    name: &str,
) -> Result<(ChemicalGraphV1, P6712NitrogenDerivativeKind), NamingFailure> {
    // P-67.1.2.6.1: ordinary complete derivatives are generated from the
    // corresponding acid name, not from a closed catalogue of examples.
    for kind in [
        P6712NitrogenDerivativeKind::Amide,
        P6712NitrogenDerivativeKind::Hydrazide,
    ] {
        let class = match kind {
            P6712NitrogenDerivativeKind::Amide => "amide",
            P6712NitrogenDerivativeKind::Hydrazide => "hydrazide",
        };
        for count in 1..=4 {
            let derivative = format!("{}{class}", p67_multiplying_prefix(count)?);
            let Some(acid_stem) = name.strip_suffix(&format!(" {derivative}")) else {
                continue;
            };
            let restored_name = format!("{acid_stem} acid");
            let mut graph = match parse_p67_1_2_chalcogen_replacement_acid(&restored_name)
                .or_else(|_| parse_p67_1_1_organyl_substituted_acid(&restored_name))
                .or_else(|_| parse_p67_replacement_parent_acid(&restored_name))
            {
                Ok(graph) => graph,
                Err(_) => continue,
            };
            let center_id = graph
                .atoms
                .iter()
                .find(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
                .expect("P-67 acid center")
                .id
                .clone();
            let hydroxy_count = center_bound_oxygen_count(&graph, &center_id, BondKind::Single);
            if hydroxy_count != count {
                continue;
            }
            p67_replace_all_hydroxyls_with_nitrogen_derivative(&mut graph, kind)?;
            return Ok((graph, kind));
        }
    }
    Err(NamingFailure::Unsupported {
        feature: name.into(),
        rule_area: "P-67.1.2.6.1 ordinary amide/hydrazide inverse".into(),
    })
}

fn p67_parse_hexamethyl_phosphorothioic_trihydrazide(
    name: &str,
) -> Result<ChemicalGraphV1, NamingFailure> {
    if name != "2,2,2′,2′,2′′,2′′-hexamethylphosphorothioic trihydrazide" {
        return Err(NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-67.1.2.6.1 substituted phosphorothioic trihydrazide".into(),
        });
    }
    let mut graph = parse_p67_1_1_mononuclear_acid("phosphoric acid")?;
    replace_p67_center_oxygens(&mut graph, 16, 1, 0)?;
    p67_replace_all_hydroxyls_with_nitrogen_derivative(
        &mut graph,
        P6712NitrogenDerivativeKind::Hydrazide,
    )?;
    let center_id = graph
        .atoms
        .iter()
        .find(|atom| atom.atomic_number == 15)
        .expect("phosphoric acid center")
        .id
        .clone();
    let mut first_nitrogens = graph
        .bonds
        .iter()
        .filter(|bond| {
            bond.kind == BondKind::Single && bond.atoms.iter().any(|id| id == &center_id)
        })
        .filter_map(|bond| {
            bond.atoms.iter().find(|id| {
                *id != &center_id
                    && graph
                        .atoms
                        .iter()
                        .any(|atom| atom.id == **id && atom.atomic_number == 7)
            })
        })
        .cloned()
        .collect::<Vec<_>>();
    first_nitrogens.sort();
    let mut branch_index = 0;
    for first_id in first_nitrogens {
        let terminal_id = graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.iter().any(|id| id == &first_id))
            .find_map(|bond| {
                bond.atoms.iter().find(|id| {
                    *id != &first_id
                        && *id != &center_id
                        && graph
                            .atoms
                            .iter()
                            .any(|atom| atom.id == **id && atom.atomic_number == 7)
                })
            })
            .cloned()
            .expect("hydrazide terminal nitrogen");
        for _ in 0..2 {
            p67_attach_organyl_to_derivative_nitrogen(
                &mut graph,
                &terminal_id,
                "methyl",
                branch_index,
            )?;
            branch_index += 1;
        }
    }
    Ok(graph)
}

fn p67_parse_trimethyl_phosphoric_trihydrazide(
    name: &str,
) -> Result<ChemicalGraphV1, NamingFailure> {
    if name != "1,1′,1′′-trimethylphosphoric trihydrazide" {
        return Err(NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-67.1.2.6.1 substituted phosphoric trihydrazide".into(),
        });
    }
    let mut graph = parse_p67_1_1_mononuclear_acid("phosphoric acid")?;
    p67_replace_all_hydroxyls_with_nitrogen_derivative(
        &mut graph,
        P6712NitrogenDerivativeKind::Hydrazide,
    )?;
    let center_id = graph
        .atoms
        .iter()
        .find(|atom| atom.atomic_number == 15)
        .expect("phosphoric acid center")
        .id
        .clone();
    let mut first_nitrogens = graph
        .bonds
        .iter()
        .filter(|bond| bond.kind == BondKind::Single && bond.atoms.contains(&center_id))
        .filter_map(|bond| {
            bond.atoms.iter().find(|id| {
                *id != &center_id
                    && graph
                        .atoms
                        .iter()
                        .any(|atom| atom.id == **id && atom.atomic_number == 7)
            })
        })
        .cloned()
        .collect::<Vec<_>>();
    first_nitrogens.sort();
    for (index, first_id) in first_nitrogens.iter().enumerate() {
        // P-67.1.2.6.1, PDF p. 700: locants 1, 1′, and 1′′ identify
        // the three center-bound hydrazide nitrogens, each bearing methyl.
        p67_attach_organyl_to_derivative_nitrogen(&mut graph, first_id, "methyl", index)?;
    }
    Ok(graph)
}

fn p67_parse_sulfur_imidic_amide_source_example(
    name: &str,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let (parent, site_substituents, imido_prefix, halogen): (&str, &[&[&str]], &str, Option<u8>) =
        match name {
            "pentamethylsulfurimidous diamide" => (
                "sulfurous acid",
                &[&["methyl", "methyl"], &["methyl", "methyl"]],
                "methyl",
                None,
            ),
            "N,N′-dimethylsulfuramidimidic bromide" => {
                ("sulfuric acid", &[&["methyl"]], "methyl", Some(35))
            }
            "N,N,N′,N′-tetramethyl-N′′-phenylsulfurimidic diamide" => (
                "sulfuric acid",
                &[&["methyl", "methyl"], &["methyl", "methyl"]],
                "phenyl",
                None,
            ),
            _ => {
                return Err(NamingFailure::Unsupported {
                    feature: name.into(),
                    rule_area: "P-67.1.2.6.1 sulfur imidic/amidic source examples".into(),
                });
            }
        };
    let mut graph = parse_p67_replacement_parent_acid(parent)?;
    let center_id = graph
        .atoms
        .iter()
        .find(|atom| atom.atomic_number == 16)
        .expect("sulfur acid center")
        .id
        .clone();
    let mut hydroxy_ids = graph
        .bonds
        .iter()
        .filter(|bond| {
            bond.kind == BondKind::Single && bond.atoms.iter().any(|id| id == &center_id)
        })
        .filter_map(|bond| {
            bond.atoms.iter().find(|id| {
                *id != &center_id
                    && graph.atoms.iter().any(|atom| {
                        atom.id == **id && atom.atomic_number == 8 && atom.implicit_hydrogens == 1
                    })
            })
        })
        .cloned()
        .collect::<Vec<_>>();
    hydroxy_ids.sort();
    if site_substituents.len() + usize::from(halogen.is_some()) != hydroxy_ids.len() {
        return Err(NamingFailure::InvalidInput {
            message: "sulfur imidic recipe does not consume every acid OH".into(),
        });
    }
    for (index, atom_id) in hydroxy_ids.iter().enumerate() {
        let atom = graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == *atom_id)
            .expect("sulfur acid OH");
        if index < site_substituents.len() {
            atom.atomic_number = 7;
            atom.implicit_hydrogens = 2;
        } else {
            atom.atomic_number = halogen.expect("remaining site is halide");
            atom.implicit_hydrogens = 0;
        }
    }
    let imido_id = graph
        .bonds
        .iter()
        .filter(|bond| {
            bond.kind == BondKind::Double && bond.atoms.iter().any(|id| id == &center_id)
        })
        .find_map(|bond| {
            bond.atoms.iter().find(|id| {
                *id != &center_id
                    && graph
                        .atoms
                        .iter()
                        .any(|atom| atom.id == **id && atom.atomic_number == 8)
            })
        })
        .cloned()
        .expect("sulfur acid oxo site");
    let imido_atom = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == imido_id)
        .expect("sulfur oxo atom");
    imido_atom.atomic_number = 7;
    imido_atom.implicit_hydrogens = 1;
    p67_attach_organyl_to_derivative_nitrogen(&mut graph, &imido_id, imido_prefix, 100)?;
    for (site_index, substituents) in site_substituents.iter().enumerate() {
        let nitrogen_id = &hydroxy_ids[site_index];
        for (branch_offset, prefix) in substituents.iter().enumerate() {
            p67_attach_organyl_to_derivative_nitrogen(
                &mut graph,
                nitrogen_id,
                prefix,
                site_index * 10 + branch_offset,
            )?;
        }
    }
    Ok(graph)
}

fn p67_parse_hexylidene_nitrous_hydrazide(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    if name != "N′-hexylidenenitrous hydrazide" {
        return Err(NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-67.1.2.6.3 substituted nitrous hydrazide".into(),
        });
    }
    let mut graph = parse_p67_1_1_mononuclear_acid("nitrous acid")?;
    p67_replace_all_hydroxyls_with_nitrogen_derivative(
        &mut graph,
        P6712NitrogenDerivativeKind::Hydrazide,
    )?;
    let center_id = graph
        .atoms
        .iter()
        .find(|atom| {
            atom.atomic_number == 7
                && graph.bonds.iter().any(|bond| {
                    bond.atoms.iter().any(|id| id == &atom.id)
                        && bond.atoms.iter().any(|id| {
                            id != &atom.id
                                && graph.atoms.iter().any(|neighbor| {
                                    neighbor.id == *id && neighbor.atomic_number == 8
                                })
                        })
                })
        })
        .expect("nitrous-acid nitrogen center")
        .id
        .clone();
    let derivative_nitrogen_id = graph
        .bonds
        .iter()
        .filter(|bond| bond.atoms.iter().any(|id| id == &center_id))
        .find_map(|bond| {
            bond.atoms.iter().find(|id| {
                *id != &center_id
                    && graph
                        .atoms
                        .iter()
                        .any(|atom| atom.id == **id && atom.atomic_number == 7)
            })
        })
        .cloned()
        .expect("nitrous hydrazide first nitrogen");
    let terminal_nitrogen_id = graph
        .bonds
        .iter()
        .filter(|bond| bond.atoms.iter().any(|id| id == &derivative_nitrogen_id))
        .find_map(|bond| {
            bond.atoms.iter().find(|id| {
                *id != &derivative_nitrogen_id
                    && *id != &center_id
                    && graph
                        .atoms
                        .iter()
                        .any(|atom| atom.id == **id && atom.atomic_number == 7)
            })
        })
        .cloned()
        .expect("nitrous hydrazide terminal nitrogen");
    graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == terminal_nitrogen_id)
        .expect("terminal nitrogen")
        .implicit_hydrogens = 0;
    for index in 1..=6 {
        graph.atoms.push(AtomV1 {
            id: format!("p67_hexylidene_c{index}"),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: if index == 1 {
                1
            } else if index == 6 {
                3
            } else {
                2
            },
        });
    }
    graph.bonds.push(BondV1 {
        id: "p67_hexylidene_imine".into(),
        atoms: [terminal_nitrogen_id, "p67_hexylidene_c1".into()],
        kind: BondKind::Double,
        dative_direction: None,
    });
    for index in 1..6 {
        graph.bonds.push(BondV1 {
            id: format!("p67_hexylidene_b{index}"),
            atoms: [
                format!("p67_hexylidene_c{index}"),
                format!("p67_hexylidene_c{}", index + 1),
            ],
            kind: BondKind::Single,
            dative_direction: None,
        });
    }
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    Ok(graph)
}

pub fn parse_p67_1_2_amide_or_hydrazide(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    let graph = if let Ok(graph) = p67_parse_trimethyl_phosphoric_trihydrazide(name) {
        graph
    } else if let Ok(graph) = p67_parse_hexamethyl_phosphorothioic_trihydrazide(name) {
        graph
    } else if let Ok(graph) = p67_parse_sulfur_imidic_amide_source_example(name) {
        graph
    } else if let Ok(graph) = p67_parse_hexylidene_nitrous_hydrazide(name) {
        graph
    } else if let Ok(graph) = p67_parse_nitro_nitramide_source_example(name) {
        graph
    } else if let Ok(graph) = p67_parse_mixed_amide_halide_source_example(name) {
        graph
    } else if let Ok(graph) = p67_parse_nitrogen_derivative_halide(name) {
        graph
    } else if let Ok(graph) = p67_parse_nitrogen_derivative_pseudohalide(name) {
        graph
    } else if let Ok(graph) = p67_parse_n_substituted_amide_source_example(name) {
        graph
    } else if let Ok(graph) = p67_parse_mixed_amide_hydrazide(name) {
        graph
    } else if let Some(example) = P67_1_2_NITROGEN_SOURCE_EXAMPLES
        .iter()
        .find(|example| example.name == name)
    {
        let mut graph = parse_p67_replacement_parent_acid(example.restored_name)?;
        p67_replace_all_hydroxyls_with_nitrogen_derivative(&mut graph, example.kind)?;
        graph
    } else {
        p67_parse_ordinary_nitrogen_derivative_parent(name)?.0
    };
    let canonical = name_p67_1_2_amide_or_hydrazide(&graph)?;
    if canonical != name {
        return Err(NamingFailure::InvalidInput {
            message: format!(
                "P-67 nitrogen-derivative inverse reconstructed `{canonical}` instead of `{name}`"
            ),
        });
    }
    Ok(graph)
}

/// P-67.1.1/P-67.1.2.1-.2: classifies the complete retained/preselected
/// mononuclear-acid tables by the functional-replacement operation that the
/// source assigns to each parent.  This table is deliberately independent of
/// the graph classifier: it preserves the parent-name distinction that cannot
/// be inferred from an element alone.
pub fn p67_1_mononuclear_acid_mode(acid_name: &str) -> Result<P671MononuclearAcidMode, String> {
    match acid_name {
        // P-67.1.2.1: B, N (except nitric/nitrous), P, As, Sb, S, Se, and Te
        // parents in this closed table use infixes in preferred names.
        "boric acid" | "boronic acid" | "borinic acid" | "nitroric acid" | "azorous acid"
        | "azonic acid" | "azinic acid" | "azonous acid" | "phosphoric acid"
        | "phosphorous acid" | "phosphonic acid" | "phosphonous acid" | "phosphinic acid"
        | "phosphinous acid" | "arsoric acid" | "arsorous acid" | "arsonic acid"
        | "arsonous acid" | "arsinic acid" | "arsinous acid" | "stiboric acid"
        | "stiborous acid" | "stibonic acid" | "stibonous acid" | "stibinic acid"
        | "stibinous acid" | "sulfuric acid" | "sulfurous acid" | "selenic acid"
        | "selenous acid" | "telluric acid" | "tellurous acid" => {
            Ok(P671MononuclearAcidMode::FunctionalReplacementInfix)
        }
        // P-67.1.2.2: silicic, nitric/nitrous, and the retained halogen
        // oxoacids use functional-replacement prefixes.
        "silicic acid" | "nitric acid" | "nitrous acid" | "perfluoric acid" | "fluoric acid"
        | "fluorous acid" | "hypofluorous acid" | "perchloric acid" | "chloric acid"
        | "chlorous acid" | "hypochlorous acid" | "perbromic acid" | "bromic acid"
        | "bromous acid" | "hypobromous acid" | "periodic acid" | "iodic acid" | "iodous acid"
        | "hypoiodous acid" => Ok(P671MononuclearAcidMode::FunctionalReplacementPrefix),
        _ => Err(format!(
            "P-67.1.1/P-67.1.2 do not contain mononuclear acid `{acid_name}`"
        )),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P67123ReplacementFamily {
    Peroxo,
    MixedPeroxo,
    DichalcogenPeroxo,
    MixedDichalcogenPeroxo,
    Thio,
    Seleno,
    Telluro,
    Halide,
    Pseudohalide,
    Amido,
    Hydrazido,
    Nitrido,
    Imido,
    Hydrazono,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P67123ReplacementToken {
    pub family: P67123ReplacementFamily,
    pub seniority_rank: u8,
    pub is_infix: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P67123ReplacementPosition {
    Infix,
    Prefix,
}

/// P-67.1.2.3.1-.4 uses several identical spellings in both positions
/// (`thio`, `peroxo`, `azido`, ...).  Position therefore has to be supplied
/// by the parent-acid route; inventing synthetic spellings such as
/// `azido-prefix` would not represent a real nomenclature token.
pub fn p67_1_2_3_replacement_token_at(
    token: &str,
    position: P67123ReplacementPosition,
) -> Result<P67123ReplacementToken, String> {
    let (family, seniority_rank) = match position {
        P67123ReplacementPosition::Infix => match token {
            "peroxo" => (P67123ReplacementFamily::Peroxo, 1),
            "thioperoxo" | "selenoperoxo" | "telluroperoxo" => {
                (P67123ReplacementFamily::MixedPeroxo, 2)
            }
            "dithioperoxo" | "diselenoperoxo" | "ditelluroperoxo" => {
                (P67123ReplacementFamily::DichalcogenPeroxo, 3)
            }
            "selenothioperoxo" | "tellurothioperoxo" | "selenotelluroperoxo" => {
                (P67123ReplacementFamily::MixedDichalcogenPeroxo, 4)
            }
            "thio" => (P67123ReplacementFamily::Thio, 5),
            "seleno" => (P67123ReplacementFamily::Seleno, 6),
            "telluro" => (P67123ReplacementFamily::Telluro, 7),
            "bromido" | "chlorido" | "fluorido" | "iodido" => (P67123ReplacementFamily::Halide, 1),
            "azido"
            | "cyanatido"
            | "cyanido"
            | "isocyanatido"
            | "isocyanido"
            | "isoselenocyanatido"
            | "isotellurocyanatido"
            | "isothiocyanatido"
            | "selenocyanatido"
            | "tellurocyanatido"
            | "thiocyanatido" => (P67123ReplacementFamily::Pseudohalide, 2),
            "amido" => (P67123ReplacementFamily::Amido, 3),
            "hydrazido" => (P67123ReplacementFamily::Hydrazido, 4),
            "nitrido" => (P67123ReplacementFamily::Nitrido, 5),
            "imido" => (P67123ReplacementFamily::Imido, 6),
            "hydrazono" => (P67123ReplacementFamily::Hydrazono, 7),
            _ => {
                return Err(format!("P-67.1.2.3 does not contain infix token `{token}`"));
            }
        },
        P67123ReplacementPosition::Prefix => match token {
            "peroxo" => (P67123ReplacementFamily::Peroxo, 1),
            "thioperoxy" | "selenoperoxy" | "telluroperoxy" => {
                (P67123ReplacementFamily::MixedPeroxo, 2)
            }
            "dithioperoxy" | "diselenoperoxy" | "ditelluroperoxy" => {
                (P67123ReplacementFamily::DichalcogenPeroxo, 3)
            }
            "selenothioperoxy" | "tellurothioperoxy" | "selenotelluroperoxy" => {
                (P67123ReplacementFamily::MixedDichalcogenPeroxo, 4)
            }
            "thio" => (P67123ReplacementFamily::Thio, 5),
            "seleno" => (P67123ReplacementFamily::Seleno, 6),
            "telluro" => (P67123ReplacementFamily::Telluro, 7),
            "bromo" | "chloro" | "fluoro" | "iodo" => (P67123ReplacementFamily::Halide, 1),
            "azido" | "cyanato" | "cyano" | "isocyanato" | "isocyano" | "isoselenocyanato"
            | "isotellurocyanato" | "isothiocyanato" | "selenocyanato" | "tellurocyanato"
            | "thiocyanato" => (P67123ReplacementFamily::Pseudohalide, 2),
            "hydrazido" => (P67123ReplacementFamily::Hydrazido, 4),
            "nitrido" => (P67123ReplacementFamily::Nitrido, 5),
            "imido" => (P67123ReplacementFamily::Imido, 6),
            "hydrazono" => (P67123ReplacementFamily::Hydrazono, 7),
            _ => {
                return Err(format!(
                    "P-67.1.2.3 does not contain prefix token `{token}`"
                ));
            }
        },
    };
    Ok(P67123ReplacementToken {
        family,
        seniority_rank,
        is_infix: position == P67123ReplacementPosition::Infix,
    })
}

/// P-67.1.2.3.1-.5: returns the source-ordered functional-replacement
/// family. Halides share one rank and pseudohalides share one rank; spelling
/// distinguishes infix (`chlorido`) from prefix (`chloro`) mode.
pub fn p67_1_2_3_replacement_token(token: &str) -> Result<P67123ReplacementToken, String> {
    if let Ok(result) = p67_1_2_3_replacement_token_at(token, P67123ReplacementPosition::Infix) {
        return Ok(result);
    }
    if let Ok(result) = p67_1_2_3_replacement_token_at(token, P67123ReplacementPosition::Prefix) {
        return Ok(result);
    }
    Err(format!(
        "P-67.1.2.3 does not contain replacement token `{token}`"
    ))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P67ReviewedDecision {
    AcidWhileHydroxyRemains,
    CyanatoAnhydrideAcidRoute,
    AcidNamePlusHalideClass,
    TraditionalAcylPlusClass,
    BoraneOrSilaneSubstitutive,
    AcidNamePlusAmideOrHydrazide,
    BoraneOrSilaneAmineHydrazine,
    NitricOrNitrousSpecialAmide,
    SaltAnion,
    EsterFunctionalClass,
    AnhydrideFunctionalClass,
    PreselectedAcylPrefix,
    HydroPrefixGeneralOnly,
    CompoundOrComplexPrefix,
    BoraneOrSilanePrefix,
    NitricOrNitrousDerivedPrefix,
    ChalcogenAcidPrefix,
    HalogenAcidCompulsoryPrefix,
    AciNitroAzinicAcid,
    PolynuclearPreselectedParent,
    PolynuclearReplacementPrefix,
}

/// P-67.1.2.4-P-67.2.2: exposes the normative route selected by the first
/// twenty reviewed P-67 leaf sections. Tokens are rule predicates or source
/// examples, not a claim that the complete final name is graph-renderable.
pub fn p67_reviewed_decision(token: &str) -> Result<P67ReviewedDecision, String> {
    match token {
        // P-67.1.2.4: a retained oxoacid stays in the acid class while at
        // least one hydroxy group remains.
        "retained oxoacid with remaining OH" => Ok(P67ReviewedDecision::AcidWhileHydroxyRemains),
        // P-67.1.2.4.1.3: central-atom OCN is an anhydride linkage, but acid
        // seniority requires cyanato/cyanatido functional replacement.
        "methylphosphonocyanatidic acid" | "cyanatosilicic acid" => {
            Ok(P67ReviewedDecision::CyanatoAnhydrideAcidRoute)
        }
        // P-67.1.2.5.1: the ordinary route appends the halide/pseudohalide
        // class to the acid name.
        "methylazonic dichloride" | "diphenylphosphinous chloride" => {
            Ok(P67ReviewedDecision::AcidNamePlusHalideClass)
        }
        // P-67.1.2.5.1: identical derivatives of phosphoric, sulfuric,
        // selenic, and telluric acid use the traditional acyl prefix.
        "phosphoryl triisocyanate" | "sulfuryl diisocyanate" => {
            Ok(P67ReviewedDecision::TraditionalAcylPlusClass)
        }
        // P-67.1.2.5.2: boron-acid and silicic-acid halides are named
        // substitutively on borane/silane.
        "bromo(chloro)(phenyl)borane" | "trichloro(methyl)silane" => {
            Ok(P67ReviewedDecision::BoraneOrSilaneSubstitutive)
        }
        // P-67.1.2.6.1: complete OH replacement and principal-class
        // selection gives acid-name + amide/hydrazide.
        "hexamethylphosphoric triamide" | "phosphoric trihydrazide" => {
            Ok(P67ReviewedDecision::AcidNamePlusAmideOrHydrazide)
        }
        // P-67.1.2.6.2: boron/silicon exceptions use amine or hydrazine
        // nomenclature on borane/silane.
        "boranetriamine" | "silanetetramine" => {
            Ok(P67ReviewedDecision::BoraneOrSilaneAmineHydrazine)
        }
        // P-67.1.2.6.3: nitric/nitrous amides and hydrazides are preferred
        // over nitro/nitroso amine constructions.
        "dipropylnitrous amide" | "nitric hydrazide" => {
            Ok(P67ReviewedDecision::NitricOrNitrousSpecialAmide)
        }
        // P-67.1.3.1-.3: salts, esters, and anhydrides retain distinct
        // functional-class ordering and element-locant requirements.
        "disodium methylphosphonite" | "sodium hydrogen borocyanatidate" => {
            Ok(P67ReviewedDecision::SaltAnion)
        }
        "trimethyl phosphate" | "S-methyl thionitrate" => {
            Ok(P67ReviewedDecision::EsterFunctionalClass)
        }
        "acetic dimethylborinic anhydride" | "boric cyanic trianhydride" => {
            Ok(P67ReviewedDecision::AnhydrideFunctionalClass)
        }
        // P-67.1.4.1.1: direct retained/fundamental/functional-replacement
        // acyl prefixes precede concatenated and substitutive fallbacks.
        "phosphono"
        | "phosphoryl"
        | "methylphosphonoyl"
        | "phosphorothioyl"
        | "hydroxy(sulfanyl)phosphoryl" => Ok(P67ReviewedDecision::PreselectedAcylPrefix),
        // P-67.1.4.1.2: concatenated hydro- forms are general nomenclature.
        "hydrophosphoryl" | "hydro(thiophosphoryl)" => {
            Ok(P67ReviewedDecision::HydroPrefixGeneralOnly)
        }
        // P-67.1.4.1.3: a chalcogen/nitrogen bridge to a senior parent uses a
        // compound prefix assembled in connectivity order.
        "(phosphonooxy)acetic acid" | "[(dimethoxyphosphoryl)sulfanyl]propanoic acid" => {
            Ok(P67ReviewedDecision::CompoundOrComplexPrefix)
        }
        // P-67.1.4.2: boron/silicon prefixes derive from borane/silane;
        // borono alone is retained, and boryl is rejected.
        "borono" | "boranyl" | "boranediyl" | "trihydroxysilyl" => {
            Ok(P67ReviewedDecision::BoraneOrSilanePrefix)
        }
        // P-67.1.4.3: nitrate/nitrite ester, amide, and hydrazide prefixes are
        // built by the specific nitro/nitroso concatenation rules.
        "nitrooxy" | "nitramido" | "2-nitrohydrazin-1-yl" => {
            Ok(P67ReviewedDecision::NitricOrNitrousDerivedPrefix)
        }
        // P-67.1.4.4: chalcogen-acid groups prefer the infix-derived acyl
        // series and connectivity-ordered compound prefixes.
        "sulfonyl" | "sulfonothioyl" | "chlorosulfonyl" | "sulfooxy" => {
            Ok(P67ReviewedDecision::ChalcogenAcidPrefix)
        }
        // P-67.1.4.5: halogen-oxoacid groups are compulsory prefixes.
        "chlorosyl" | "thiochlorosyl" | "chloryl" | "perchloryl" => {
            Ok(P67ReviewedDecision::HalogenAcidCompulsoryPrefix)
        }
        // P-67.1.6: aci-nitro tautomers are azinic-acid derivatives; the
        // divalent prefix must express an ylidene free-valence pattern.
        "methylideneazinic acid" | "hydroxy(oxo)-lambda5-azanylidene" => {
            Ok(P67ReviewedDecision::AciNitroAzinicAcid)
        }
        // P-67.2.1: retained di/polyacid parents are preselected; meta names
        // are general-only unless the structure is unknown.
        "diphosphoric acid" | "hypodiphosphoric acid" | "trisulfuric acid" => {
            Ok(P67ReviewedDecision::PolynuclearPreselectedParent)
        }
        // P-67.2.2: polyacid replacement uses alphabetized prefixes, central
        // atom numbering, and superscripted element/N locants.
        "1-thiodiphosphoric S1-acid" | "N1-methyl-1-imido-2-thiodithionous S2-acid" => {
            Ok(P67ReviewedDecision::PolynuclearReplacementPrefix)
        }
        _ => Err(format!(
            "P-67 reviewed decision table does not classify `{token}`"
        )),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6723AcidDerivativeKind {
    Halide,
    Pseudohalide,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P6723AcidDerivativePriority {
    pub kind: P6723AcidDerivativeKind,
    pub rank: u8,
}

/// P-67.2.3: ranks the class words that replace `acid` after every hydroxy
/// group of a di- or polynuclear noncarbon oxoacid has been replaced.
/// Halides precede pseudohalides; halides are alphabetical and the remaining
/// order is N3, CN, NC, NCO, NCS, NCSe, NCTe.
pub fn p67_2_3_acid_derivative_priority(
    class_name: &str,
) -> Result<P6723AcidDerivativePriority, String> {
    let (kind, rank) = match class_name {
        // P-67.2.3: alphabetical order within the senior halide class.
        "bromide" => (P6723AcidDerivativeKind::Halide, 1),
        "chloride" => (P6723AcidDerivativeKind::Halide, 2),
        "fluoride" => (P6723AcidDerivativeKind::Halide, 3),
        "iodide" => (P6723AcidDerivativeKind::Halide, 4),
        // P-67.2.3: explicit pseudohalide seniority after all halides.
        "azide" => (P6723AcidDerivativeKind::Pseudohalide, 5),
        "cyanide" => (P6723AcidDerivativeKind::Pseudohalide, 6),
        "isocyanide" => (P6723AcidDerivativeKind::Pseudohalide, 7),
        "isocyanate" => (P6723AcidDerivativeKind::Pseudohalide, 8),
        "isothiocyanate" => (P6723AcidDerivativeKind::Pseudohalide, 9),
        "isoselenocyanate" => (P6723AcidDerivativeKind::Pseudohalide, 10),
        "isotellurocyanate" => (P6723AcidDerivativeKind::Pseudohalide, 11),
        _ => {
            return Err(format!(
                "P-67.2.3 does not define acid-derivative class `{class_name}`"
            ));
        }
    };
    Ok(P6723AcidDerivativePriority { kind, rank })
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6724NitrogenDerivative {
    Amide,
    Hydrazide,
}

/// P-67.2.4: the class name and seniority used when all hydroxy groups of a
/// polynuclear noncarbon oxoacid are replaced by NH2 or NHNH2. The returned
/// rank is also the lower-locant priority when both classes occur.
pub fn p67_2_4_nitrogen_derivative(
    replacing_group: &str,
) -> Result<(P6724NitrogenDerivative, &'static str, u8), String> {
    match replacing_group {
        "NH2" => Ok((P6724NitrogenDerivative::Amide, "amide", 1)),
        "NHNH2" => Ok((P6724NitrogenDerivative::Hydrazide, "hydrazide", 2)),
        _ => Err(format!(
            "P-67.2.4 requires complete OH replacement by NH2 or NHNH2, not `{replacing_group}`"
        )),
    }
}

/// P-67.2.4: nitrogen substitution outside the numbered central-atom linkage
/// uses italic N/N-prime locants and, when required, a superscript central-atom
/// number; linkage nitrogen atoms retain numerical chain locants.
pub fn p67_2_4_nitrogen_locant(
    is_central_atom_linkage: bool,
    central_atom_number: Option<u16>,
    prime_count: u8,
) -> Result<String, String> {
    if is_central_atom_linkage {
        return central_atom_number
            .map(|number| number.to_string())
            .ok_or_else(|| "P-67.2.4 linkage nitrogen requires its chain locant".to_string());
    }
    let primes = "'".repeat(prime_count as usize);
    Ok(match central_atom_number {
        Some(number) => format!("N{primes}^{number}"),
        None => format!("N{primes}"),
    })
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6725DerivativeMode {
    NeutralSalt,
    AcidSalt,
    FullEster,
    AcidEster,
    NeutralAnhydride,
    AcidicAnhydride,
}

/// P-67.2.5.1: converts the retained acid ending to the anion ending used by
/// neutral salts, acid salts, and the corresponding ester route.
pub fn p67_2_5_anion_name(acid_name: &str) -> Result<String, String> {
    // P-67.2.5.1.1: the retained phosphorus and sulfur stems undergo the
    // conventional elision visible in the section examples (`diphosphate`,
    // `dithionite`) rather than a blind character suffix replacement.
    for (acid_suffix, anion_suffix) in [
        ("phosphoric acid", "phosphate"),
        ("phosphorous acid", "phosphite"),
        ("sulfuric acid", "sulfate"),
        ("sulfurous acid", "sulfite"),
    ] {
        if let Some(prefix) = acid_name.strip_suffix(acid_suffix) {
            return Ok(format!("{prefix}{anion_suffix}"));
        }
    }
    if let Some(stem) = acid_name.strip_suffix("ic acid") {
        // P-67.2.5.1.1: `-ic acid` becomes `-ate`.
        return Ok(format!("{stem}ate"));
    }
    if let Some(stem) = acid_name.strip_suffix("ous acid") {
        // P-67.2.5.1.1: `-ous acid` becomes `-ite`.
        return Ok(format!("{stem}ite"));
    }
    Err(format!(
        "P-67.2.5.1 cannot derive an anion from `{acid_name}`"
    ))
}

/// P-67.2.5: selects the salt/ester/anhydride construction from the actual
/// residual acid hydrogens and the identity of the partner.
pub fn p67_2_5_derivative_mode(
    partner_is_organic_group: bool,
    partner_is_organic_acid: bool,
    residual_acid_hydrogens: usize,
) -> P6725DerivativeMode {
    if partner_is_organic_acid {
        // P-67.2.5.3: neutral mixed-acid anhydrides use a functional-class
        // name; acidic ones instead use the senior acid or P-67.3.1.
        if residual_acid_hydrogens == 0 {
            P6725DerivativeMode::NeutralAnhydride
        } else {
            P6725DerivativeMode::AcidicAnhydride
        }
    } else if partner_is_organic_group {
        // P-67.2.5.2: fully esterified acids parallel neutral salts; remaining
        // acid hydrogen is cited as a separate `hydrogen` class word.
        if residual_acid_hydrogens == 0 {
            P6725DerivativeMode::FullEster
        } else {
            P6725DerivativeMode::AcidEster
        }
    } else if residual_acid_hydrogens == 0 {
        P6725DerivativeMode::NeutralSalt
    } else {
        // P-67.2.5.1.2: `hydrogen`, with a multiplicative prefix when needed,
        // is inserted between the cation and anion as a separate word.
        P6725DerivativeMode::AcidSalt
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6726PolyacidPrefixMethod {
    AcylCombination,
    LargestCentralAtomParent,
    SkeletalReplacement,
}

/// P-67.2.6: the three permitted constructions for a polyacid cited as a
/// prefix because a more senior characteristic group is the principal group.
pub fn p67_2_6_polyacid_prefix_method(method: u8) -> Result<P6726PolyacidPrefixMethod, String> {
    match method {
        1 => Ok(P6726PolyacidPrefixMethod::AcylCombination),
        2 => Ok(P6726PolyacidPrefixMethod::LargestCentralAtomParent),
        3 => Ok(P6726PolyacidPrefixMethod::SkeletalReplacement),
        _ => Err(format!(
            "P-67.2.6 defines prefix methods 1, 2, and 3, not `{method}`"
        )),
    }
}

/// P-67.2.6: compares candidate parent substituents. More P/As/Sb/S/Se/Te
/// central atoms win; an alphanumerically earlier complete name breaks a tie.
pub fn p67_2_6_prefer_parent_substituent<'a>(
    left: (&'a str, usize),
    right: (&'a str, usize),
) -> (&'a str, usize) {
    match left.1.cmp(&right.1) {
        std::cmp::Ordering::Greater => left,
        std::cmp::Ordering::Less => right,
        std::cmp::Ordering::Equal if left.0 <= right.0 => left,
        std::cmp::Ordering::Equal => right,
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6731PrincipalClass {
    Acid,
    AcidHalide,
    Azide,
    Cyanide,
    Isocyanide,
    Isocyanate,
    Isothiocyanate,
    Isoselenocyanate,
    Isotellurocyanate,
    Amide,
    Hydrazide,
}

/// P-67.3.1: seniority for selecting the parent when a polynuclear
/// noncarbon-oxoacid structure cannot be generated directly from a fundamental
/// oxoacid. Lower ranks are senior; the number of occurrences breaks a class
/// tie in favor of the candidate with more senior groups.
pub fn p67_3_1_principal_class_rank(class: P6731PrincipalClass) -> u8 {
    match class {
        P6731PrincipalClass::Acid => 1,
        P6731PrincipalClass::AcidHalide => 2,
        P6731PrincipalClass::Azide => 3,
        P6731PrincipalClass::Cyanide => 4,
        P6731PrincipalClass::Isocyanide => 5,
        P6731PrincipalClass::Isocyanate => 6,
        P6731PrincipalClass::Isothiocyanate => 7,
        P6731PrincipalClass::Isoselenocyanate => 8,
        P6731PrincipalClass::Isotellurocyanate => 9,
        P6731PrincipalClass::Amide => 10,
        P6731PrincipalClass::Hydrazide => 11,
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6731Construction {
    AnhydrideClassPreferred,
    SubstitutionOfPreferredAcid,
}

/// P-67.3.1: names that cannot arise by direct functional replacement prefer
/// an anhydride class name when that class describes the connectivity;
/// otherwise substitution on a preferred acid parent is required.
pub fn p67_3_1_construction(has_describable_anhydride_linkage: bool) -> P6731Construction {
    if has_describable_anhydride_linkage {
        P6731Construction::AnhydrideClassPreferred
    } else {
        P6731Construction::SubstitutionOfPreferredAcid
    }
}

/// P-67.3.2: resolves the disulfurous-acid structural collision. The inorganic
/// name `disulfurous acid` is reserved for HO-S(O)-S(O)2-OH, so the homogeneous
/// oxygen-bridged structure and its O-methyl/NH analogues use substitutive
/// dithioxane names.
pub fn p67_3_2_disulfurous_dilemma_name(
    structure_key: &str,
) -> Result<(&'static str, bool), String> {
    match structure_key {
        // P-67.3.2: this is the preselected name for HO-S(O)-O-S(O)-OH.
        "HO-S(O)-O-S(O)-OH" => Ok(("1,3-dihydroxy-1lambda4,3lambda4-dithioxane-1,3-dione", true)),
        // P-67.3.2: complete O-methylation retains the same substitutive
        // skeleton and gives a preferred IUPAC name.
        "MeO-S(O)-O-S(O)-OMe" => Ok(("1,3-dimethoxy-1lambda4,3lambda4-dithioxane-1,3-dione", true)),
        // P-67.3.2: replacing both doubly bonded oxygen atoms by imido groups
        // changes `dione` to `diimine`.
        "MeO-S(NH)-O-S(NH)-OMe" => Ok((
            "1,3-dimethoxy-1lambda4,3lambda4-dithioxane-1,3-diimine",
            true,
        )),
        // P-67.3.2: the non-oxygen-bridged reported structure keeps the
        // inorganic retained name, which is not transferable to the first key.
        "HO-S(O)-S(O)2-OH" => Ok(("disulfurous acid", false)),
        _ => Err(format!(
            "P-67.3.2 does not define disulfurous-acid structure `{structure_key}`"
        )),
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P67NoncarbonOxoacidGraphClassification {
    pub route: P67NoncarbonOxoacidRoute,
    pub source_sections: Vec<&'static str>,
    pub evidence_atom_ids: Vec<String>,
}

/// P-67.1.1-.2: mononuclear noncarbon oxoacid skeletons are identified by a noncarbon acid
/// center bonded to oxygen.
///
/// P-67.1.2.3/P-67.1.2.4 and P-67.2.2: functional-replacement derivatives are triggered by
/// chalcogen replacement around the noncarbon acid center.
///
/// P-67.1.2.5/P-67.2.3 and P-67.1.2.6/P-67.2.4: acid halide/pseudohalide and amide/hydrazide
/// derivative evidence is recognized before the generic mononuclear route.
///
/// P-67.1.3/P-67.2.5: O-carbon ester-like and O-bridged anhydride-like evidence is kept separate
/// from the parent acid skeleton.
///
/// P-67.2.1/P-67.3.1: more than one noncarbon oxoacid center connected through oxygen is treated
/// as a di-/polynuclear acid trigger.  The classifier does not render the final acid name.
pub fn classify_p67_noncarbon_oxoacid_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<P67NoncarbonOxoacidGraphClassification>, String> {
    graph.validate_without_connectivity()?;
    let atom_by_id = graph
        .atoms
        .iter()
        .map(|atom| (atom.id.as_str(), atom))
        .collect::<HashMap<_, _>>();
    let centers = graph
        .atoms
        .iter()
        .filter(|atom| is_p67_noncarbon_oxoacid_center(atom.atomic_number))
        .filter(|atom| {
            neighbor_atomic_numbers(graph, &atom.id, &atom_by_id)
                .iter()
                .any(|number| *number == 8)
        })
        .collect::<Vec<_>>();
    let Some(first_center) = centers.first() else {
        return Ok(None);
    };
    let mut evidence = vec![first_center.id.clone()];
    if centers.len() > 1
        && graph.bonds.iter().any(|first| {
            let oxygen = if atom_by_id[first.atoms[0].as_str()].atomic_number == 8 {
                first.atoms[0].as_str()
            } else if atom_by_id[first.atoms[1].as_str()].atomic_number == 8 {
                first.atoms[1].as_str()
            } else {
                return false;
            };
            graph.bonds.iter().any(|second| {
                second.id != first.id
                    && second.atoms.iter().any(|id| id == oxygen)
                    && first.atoms.iter().chain(second.atoms.iter()).any(|id| {
                        id != oxygen
                            && is_p67_noncarbon_oxoacid_center(
                                atom_by_id[id.as_str()].atomic_number,
                            )
                    })
            })
        })
    {
        evidence.extend(centers.iter().map(|atom| atom.id.clone()));
        evidence.sort();
        evidence.dedup();
        return Ok(Some(P67NoncarbonOxoacidGraphClassification {
            route: P67NoncarbonOxoacidRoute::PolynuclearAcid,
            source_sections: vec!["P-67.2.1", "P-67.3.1"],
            evidence_atom_ids: evidence,
        }));
    }
    if let Some(classification) = classify_p67_derivative_graph(graph, &atom_by_id, first_center) {
        return Ok(Some(classification));
    }
    Ok(Some(P67NoncarbonOxoacidGraphClassification {
        route: P67NoncarbonOxoacidRoute::PreselectedMononuclearAcid,
        source_sections: vec!["P-67.1.1", "P-67.1.2.1", "P-67.1.2.2", "P-67.1.5"],
        evidence_atom_ids: evidence,
    }))
}

fn classify_p67_derivative_graph(
    graph: &ChemicalGraphV1,
    atom_by_id: &HashMap<&str, &AtomV1>,
    center: &AtomV1,
) -> Option<P67NoncarbonOxoacidGraphClassification> {
    let mut evidence = vec![center.id.clone()];
    let has_center_neighbor = |atomic_numbers: &[u8]| {
        graph.bonds.iter().find(|bond| {
            bond.atoms.iter().any(|id| id == &center.id)
                && bond
                    .atoms
                    .iter()
                    .filter(|id| *id != &center.id)
                    .any(|id| atomic_numbers.contains(&atom_by_id[id.as_str()].atomic_number))
        })
    };
    if let Some(bond) = has_center_neighbor(&[9, 17, 35, 53, 85]) {
        evidence.extend(bond.atoms.clone());
        evidence.sort();
        evidence.dedup();
        return Some(P67NoncarbonOxoacidGraphClassification {
            route: P67NoncarbonOxoacidRoute::AcidHalideOrPseudohalide,
            source_sections: vec!["P-67.1.2.5", "P-67.2.3"],
            evidence_atom_ids: evidence,
        });
    }
    if let Some(bond) = has_center_neighbor(&[7]) {
        evidence.extend(bond.atoms.clone());
        evidence.sort();
        evidence.dedup();
        return Some(P67NoncarbonOxoacidGraphClassification {
            route: P67NoncarbonOxoacidRoute::AmideHydrazideOrAmidineDerivative,
            source_sections: vec!["P-67.1.2.6", "P-67.2.4"],
            evidence_atom_ids: evidence,
        });
    }
    if let Some(bond) = has_center_neighbor(&[16, 34, 52]) {
        evidence.extend(bond.atoms.clone());
        evidence.sort();
        evidence.dedup();
        return Some(P67NoncarbonOxoacidGraphClassification {
            route: P67NoncarbonOxoacidRoute::FunctionalReplacementInfix,
            source_sections: vec!["P-67.1.2.3", "P-67.1.2.4", "P-67.2.2"],
            evidence_atom_ids: evidence,
        });
    }
    if graph.bonds.iter().any(|bond| {
        bond.atoms.iter().any(|id| id == &center.id)
            && bond.atoms.iter().any(|id| {
                atom_by_id[id.as_str()].atomic_number == 8
                    && graph.bonds.iter().any(|other| {
                        other.id != bond.id
                            && other.atoms.iter().any(|other_id| other_id == id.as_str())
                            && other.atoms.iter().any(|other_id| {
                                atom_by_id[other_id.as_str()].atomic_number == 6
                                    || is_p67_noncarbon_oxoacid_center(
                                        atom_by_id[other_id.as_str()].atomic_number,
                                    )
                            })
                    })
            })
    }) {
        return Some(P67NoncarbonOxoacidGraphClassification {
            route: P67NoncarbonOxoacidRoute::SaltEsterOrAnhydride,
            source_sections: vec!["P-67.1.3", "P-67.2.5"],
            evidence_atom_ids: evidence,
        });
    }
    None
}

fn is_p67_noncarbon_oxoacid_center(atomic_number: u8) -> bool {
    // P-67.1.1.1, PDF pp. 691-692: the closed mononuclear table includes
    // fluorine (hypofluorous/perfluoric acids) and antimony
    // (stibinic through stiboric families) as well as the more common
    // B/N/Si/P/As/chalcogen/Cl/Br/I centers.
    matches!(
        atomic_number,
        5 | 7 | 9 | 14 | 15 | 16 | 17 | 33 | 34 | 35 | 51 | 52 | 53
    )
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P680NamingFramework {
    OrganicSubstitutivePin,
    PreselectedParentHydride,
    InorganicOrCoordination,
}

/// P-68.0: chooses the governing framework for Groups 13-17. A carbon-bearing
/// structure that is representable from an acceptable parent hydride receives
/// an organic substitutive PIN; the corresponding carbon-free parent is
/// preselected, while connectivity outside substitutive nomenclature is handed
/// to inorganic or coordination nomenclature.
pub fn p68_0_naming_framework(
    contains_carbon: bool,
    substitutive_parent_is_acceptable: bool,
) -> P680NamingFramework {
    match (contains_carbon, substitutive_parent_is_acceptable) {
        (true, true) => P680NamingFramework::OrganicSubstitutivePin,
        (false, true) => P680NamingFramework::PreselectedParentHydride,
        (_, false) => P680NamingFramework::InorganicOrCoordination,
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P6811MononuclearHydride {
    pub name: &'static str,
    pub standard_bonding_number: u8,
    pub is_preselected: bool,
}

/// P-68.1.1.1: closed Group-13 mononuclear parent-hydride table. Bonding
/// numbers other than three require the lambda convention.
pub fn p68_1_1_mononuclear_hydride(atomic_number: u8) -> Result<P6811MononuclearHydride, String> {
    let name = match atomic_number {
        5 => "borane",
        13 => "alumane",
        31 => "gallane",
        49 => "indigane",
        81 => "thallane",
        _ => {
            return Err(format!(
                "P-68.1.1 does not define a Group-13 parent hydride for atomic number {atomic_number}"
            ));
        }
    };
    Ok(P6811MononuclearHydride {
        name,
        standard_bonding_number: 3,
        is_preselected: true,
    })
}

/// P-68.1.1.2.1: builds the acyclic polynuclear parent-hydride stem from the
/// skeletal-atom count and optionally appends the unambiguous hydrogen count.
pub fn p68_1_1_acyclic_parent(
    mononuclear_name: &str,
    skeletal_atoms: usize,
    hydrogen_count: Option<usize>,
) -> Result<String, String> {
    let multiplying_prefix = match skeletal_atoms {
        2 => "di",
        3 => "tri",
        4 => "tetra",
        5 => "penta",
        _ => {
            return Err(format!(
                "P-68.1.1 acyclic helper does not contain a multiplier for {skeletal_atoms} atoms"
            ));
        }
    };
    let base = format!("{multiplying_prefix}{mononuclear_name}");
    Ok(match hydrogen_count {
        Some(count) => format!("{base}({count})"),
        None => base,
    })
}

/// P-68.1.2: preselected one-center substituent prefixes derived by P-29.2
/// method (2). The rejected short `boryl`/`borylene` family is deliberately
/// absent.
pub fn p68_1_2_parent_hydride_prefix(pattern: &str) -> Result<&'static str, String> {
    match pattern {
        "-BH2" => Ok("boranyl"),
        "=BH" => Ok("boranylidene"),
        ">BH" => Ok("boranediyl"),
        "-B<" => Ok("boranetriyl"),
        "-AlH2" => Ok("alumanyl"),
        "-GaH2" => Ok("gallanyl"),
        "-InH2" => Ok("indiganyl"),
        "-TlH2" => Ok("thallanyl"),
        _ => Err(format!(
            "P-68.1.2 does not define a preselected prefix for `{pattern}`"
        )),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6813HydrogenationOperation {
    EneEnding,
    HydroDetachablePrefix,
    DehydroDetachablePrefix,
}

/// P-68.1.3: double bonds use `ene`; saturation/desaturation of mancude rings
/// uses detachable hydro/dehydro prefixes, which do not participate in
/// alphabetization with ordinary detachable prefixes.
pub fn p68_1_3_hydrogenation_operation(
    operation: &str,
) -> Result<(P6813HydrogenationOperation, bool), String> {
    match operation {
        "double-bond" => Ok((P6813HydrogenationOperation::EneEnding, false)),
        "mancude-saturation" => Ok((P6813HydrogenationOperation::HydroDetachablePrefix, false)),
        "mancude-desaturation" => Ok((P6813HydrogenationOperation::DehydroDetachablePrefix, false)),
        _ => Err(format!(
            "P-68.1.3 does not define hydrogenation operation `{operation}`"
        )),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6814BoronAcid {
    Boric,
    Boronic,
    Borinic,
}

/// P-68.1.4.1: the only Group-13 functional acid parents retained here.
/// Other Group-13 elements use parent-hydride substitutive nomenclature.
pub fn p68_1_4_boron_acid(formula: &str) -> Result<(P6814BoronAcid, &'static str), String> {
    match formula {
        "B(OH)3" => Ok((P6814BoronAcid::Boric, "boric acid")),
        "HB(OH)2" => Ok((P6814BoronAcid::Boronic, "boronic acid")),
        "H2B(OH)" => Ok((P6814BoronAcid::Borinic, "borinic acid")),
        _ => Err(format!(
            "P-68.1.4 does not retain a Group-13 acid for `{formula}`"
        )),
    }
}

/// P-68.1.4.2: retained borono and its functional-replacement analogues versus
/// substitutively generated borane prefixes.
pub fn p68_1_4_boron_acid_prefix(pattern: &str) -> Result<&'static str, String> {
    match pattern {
        "(HO)2B-" => Ok("borono"),
        "(HO)(HS)B-" => Ok("thioborono"),
        "(HSe)2B-" => Ok("diselenoborono"),
        "(HS)BH-" => Ok("sulfanylboranyl"),
        "ClBH-" => Ok("chloroboranyl"),
        "(H2N)2B-" => Ok("diaminoboranyl"),
        _ => Err(format!(
            "P-68.1.4 does not define a boron-acid prefix for `{pattern}`"
        )),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6815CharacteristicExpression {
    CarbonSuffixPin,
    AvailableSuffix,
    PrefixOnlyWhenRequired,
}

/// P-68.1.5.1: available suffixes are preferred to prefixes; a characteristic
/// suffix containing carbon generates a preferred IUPAC name.
pub fn p68_1_5_characteristic_expression(
    suffix_available: bool,
    suffix_contains_carbon: bool,
) -> P6815CharacteristicExpression {
    if suffix_available && suffix_contains_carbon {
        P6815CharacteristicExpression::CarbonSuffixPin
    } else if suffix_available {
        P6815CharacteristicExpression::AvailableSuffix
    } else {
        P6815CharacteristicExpression::PrefixOnlyWhenRequired
    }
}

/// P-68.1.5.2.2: renders a bridging substituent marker. One bridge uses
/// `mu-`; repeated bridges use `di-mu-`, `bis-mu-`, and analogous forms.
pub fn p68_1_5_bridging_prefix(substituent: &str, multiplicity: usize) -> Result<String, String> {
    let marker = match multiplicity {
        1 => "mu",
        2 if substituent.contains('(') => "bis-mu",
        2 => "di-mu",
        3 if substituent.contains('(') => "tris-mu",
        3 => "tri-mu",
        _ => {
            return Err(format!(
                "P-68.1.5 bridging helper does not support multiplicity {multiplicity}"
            ));
        }
    };
    Ok(format!("{marker}-{substituent}"))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6816LewisDrawingRoute {
    DotSeparatedUndefinedAssociation,
    DativeAdductName,
    CoordinationName,
    ZwitterionicName,
}

/// P-68.1.6.1: name the structure that is drawn. Undefined association uses a
/// center dot, an arrow/dative connection supports the organic adduct route, a
/// covalent connection calls for coordination nomenclature, and explicit
/// formal charges call for P-74 zwitterionic nomenclature.
pub fn p68_1_6_lewis_drawing_route(drawing: &str) -> Result<P6816LewisDrawingRoute, String> {
    match drawing {
        "center-dot" => Ok(P6816LewisDrawingRoute::DotSeparatedUndefinedAssociation),
        "dative-arrow" => Ok(P6816LewisDrawingRoute::DativeAdductName),
        "covalent-bond" => Ok(P6816LewisDrawingRoute::CoordinationName),
        "formal-charges" => Ok(P6816LewisDrawingRoute::ZwitterionicName),
        _ => Err(format!("P-68.1.6.1 does not define drawing `{drawing}`")),
    }
}

/// P-68.1.6.2: component multiplicity in a neutral Lewis-adduct name is
/// expressed either by multiplying prefixes (never `mono`) or by a terminal
/// solidus ratio. Water is exceptional and is always last.
pub fn p68_1_6_adduct_ratio(component_counts: &[usize]) -> Result<String, String> {
    if component_counts.is_empty() || component_counts.contains(&0) {
        return Err("P-68.1.6.2 requires positive component counts".to_string());
    }
    Ok(format!(
        "({})",
        component_counts
            .iter()
            .map(usize::to_string)
            .collect::<Vec<_>>()
            .join("/")
    ))
}

/// P-68.1.6.2-.3: donor-acceptor atomic-symbol pairs are written in that
/// order. Intermolecular names place the pair between component names;
/// intramolecular names parenthesize it before the appropriate name portion
/// and omit a component ratio.
pub fn p68_1_6_donor_acceptor_pair(
    donor_symbol: &str,
    acceptor_symbol: &str,
    intramolecular: bool,
) -> Result<String, String> {
    if donor_symbol.is_empty() || acceptor_symbol.is_empty() {
        return Err("P-68.1.6 requires both donor and acceptor symbols".to_string());
    }
    let pair = format!("{donor_symbol}-{acceptor_symbol}");
    Ok(if intramolecular {
        format!("({pair})")
    } else {
        pair
    })
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6820Framework {
    Substitutive,
    SilicicAcidFunctionalParent,
    Coordination,
}

/// P-68.2.0: silicon and carbon-bearing Ge/Sn/Pb structures normally use
/// substitution; silicic acid is the sole retained functional parent, and
/// carbon-free or non-substitutively representable Ge/Sn/Pb structures use
/// coordination nomenclature.
pub fn p68_2_0_framework(
    element: u8,
    is_silicic_acid: bool,
    contains_carbon: bool,
    substitutive_possible: bool,
) -> Result<P6820Framework, String> {
    if !matches!(element, 14 | 32 | 50 | 82) {
        return Err(format!("P-68.2 does not cover atomic number {element}"));
    }
    if element == 14 && is_silicic_acid {
        return Ok(P6820Framework::SilicicAcidFunctionalParent);
    }
    if matches!(element, 32 | 50 | 82) && (!contains_carbon || !substitutive_possible) {
        return Ok(P6820Framework::Coordination);
    }
    Ok(P6820Framework::Substitutive)
}

/// P-68.2.1: mononuclear Group-14 parent hydrides underlying the general
/// P-21 acyclic and P-22-P-28 cyclic constructions.
pub fn p68_2_1_parent_hydride(element: u8) -> Result<&'static str, String> {
    match element {
        14 => Ok("silane"),
        32 => Ok("germane"),
        50 => Ok("stannane"),
        82 => Ok("plumbane"),
        _ => Err(format!(
            "P-68.2.1 does not define a parent hydride for atomic number {element}"
        )),
    }
}

/// P-68.2.2: selected one-center prefixes illustrate the split between
/// P-29.2 method (1) for XH3/=XH2/triple-XH and method (2) for all other
/// valence patterns. Rejected `ylene` forms are intentionally absent.
pub fn p68_2_2_parent_hydride_prefix(pattern: &str) -> Result<&'static str, String> {
    match pattern {
        "-SiH3" => Ok("silyl"),
        "-GeH3" => Ok("germyl"),
        "-SnH3" => Ok("stannyl"),
        "-PbH3" => Ok("plumbyl"),
        "-SiH2-" => Ok("silanediyl"),
        "-GeH2-" => Ok("germanediyl"),
        "-SnH2-" => Ok("stannanediyl"),
        "-PbH2-" => Ok("plumbanediyl"),
        "=SiH2" => Ok("silylidene"),
        "=PbH2" => Ok("plumbylidene"),
        "GeH#" => Ok("germylidyne"),
        "SnH#" => Ok("stannylidyne"),
        "SiH#" => Ok("silylidyne"),
        "-SiH=" => Ok("silanylylidene"),
        "-SnH<" => Ok("stannanetriyl"),
        "=Ge=" => Ok("germanediylidene"),
        ">Pb<" => Ok("plumbanetetrayl"),
        _ => Err(format!(
            "P-68.2.2 does not define a selected prefix for `{pattern}`"
        )),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6824SilicicDerivativeRoute {
    ChalcogenReplacementPrefix,
    RetainedSaltEsterOrAnhydride,
    SilaneAmine,
    HydrazineDerivative,
    SilaneSubstituentPrefix,
}

/// P-68.2.4: closed route selection for derivatives of retained silicic acid.
pub fn p68_2_4_silicic_derivative_route(
    derivative: &str,
) -> Result<P6824SilicicDerivativeRoute, String> {
    match derivative {
        "chalcogen-replacement" => Ok(P6824SilicicDerivativeRoute::ChalcogenReplacementPrefix),
        "salt" | "ester" | "anhydride" => {
            Ok(P6824SilicicDerivativeRoute::RetainedSaltEsterOrAnhydride)
        }
        "amide" => Ok(P6824SilicicDerivativeRoute::SilaneAmine),
        "hydrazide" => Ok(P6824SilicicDerivativeRoute::HydrazineDerivative),
        "substituent-group" => Ok(P6824SilicicDerivativeRoute::SilaneSubstituentPrefix),
        _ => Err(format!(
            "P-68.2.4 does not recommend silicic-acid derivative `{derivative}`"
        )),
    }
}

/// P-68.2.5: full systematization uses an available suffix in its class
/// seniority order for Si/Ge/Sn/Pb; prefixes are subordinate.
pub fn p68_2_5_use_suffix(suffix_available: bool) -> bool {
    suffix_available
}

/// P-68.2.6.2: preferred Group-14 parent choice follows P-41/P-44/P-45;
/// this helper exposes the within-group element order used by the section
/// examples (Si before Ge before Sn before Pb).
pub fn p68_2_6_group14_element_rank(element: u8) -> Result<u8, String> {
    match element {
        14 => Ok(1),
        32 => Ok(2),
        50 => Ok(3),
        82 => Ok(4),
        _ => Err(format!(
            "P-68.2.6 does not rank atomic number {element} as a Group-14 parent"
        )),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P68OrganoelementRoute {
    BoronParentHydride,
    BoronFunctionalParentOrLewisAdduct,
    Group14ParentHydride,
    Group14FunctionalOrSubstitutive,
    NitrogenHydrideFamily,
    PhosphorusArsenicAntimonyBismuthFamily,
    ChalcogenChainOrFunctionalFamily,
    HalogenOrganicCompound,
}

pub fn p68_organoelement_route(section: &str) -> Result<P68OrganoelementRoute, String> {
    match section {
        // P-68.1.1-.3: boron parent hydrides, substituent groups, and
        // hydrogenation state changes are separate from carbon hydride routes.
        "P-68.1.1" | "P-68.1.2" | "P-68.1.3" => Ok(P68OrganoelementRoute::BoronParentHydride),
        // P-68.1.4-.6: boron functional parents, suffix/prefix mode, and Lewis
        // adduct naming are source-bounded organoboron routes.
        "P-68.0" | "P-68.1.4" | "P-68.1.5.1" | "P-68.1.5.2" | "P-68.1.6.1" | "P-68.1.6.2"
        | "P-68.1.6.3" => Ok(P68OrganoelementRoute::BoronFunctionalParentOrLewisAdduct),
        // P-68.2.1-.3: Si/Ge/Sn/Pb hydrides and derived substituent/hydrogenation
        // forms follow group-14 parent-hydride rules.
        "P-68.2.0" | "P-68.2.1" | "P-68.2.2" | "P-68.2.3" => {
            Ok(P68OrganoelementRoute::Group14ParentHydride)
        }
        // P-68.2.4-.6: silicic acid and substitutive suffix/prefix mode.
        "P-68.2.4" | "P-68.2.5" | "P-68.2.6" => {
            Ok(P68OrganoelementRoute::Group14FunctionalOrSubstitutive)
        }
        // P-68.3.1.*: hydroxylamine, hydrazine, diazene, azo/azoxy, formazan,
        // carbodiazone, isodiazene, and polyazanes are nitrogen hydride families.
        "P-68.3.1.0" | "P-68.3.1.1" | "P-68.3.1.2" | "P-68.3.1.3.1" | "P-68.3.1.3.2"
        | "P-68.3.1.3.3" | "P-68.3.1.3.4" | "P-68.3.1.3.5" | "P-68.3.1.3.6" | "P-68.3.1.3.7"
        | "P-68.3.1.4" => Ok(P68OrganoelementRoute::NitrogenHydrideFamily),
        // P-68.3.2/P-68.3.3: heavier group-15 parent hydrides and bismuth
        // compounds remain source-bounded outside the current graph generator.
        "P-68.3.2.1" | "P-68.3.2.2" | "P-68.3.2.3" | "P-68.3.3" => {
            Ok(P68OrganoelementRoute::PhosphorusArsenicAntimonyBismuthFamily)
        }
        // P-68.4: chalcogen chains and sulfur/selenium/tellurium functional
        // families have their own contiguous-chain and replacement routes.
        "P-68.4.0" | "P-68.4.1" | "P-68.4.2" | "P-68.4.3.1" | "P-68.4.3.2" | "P-68.4.3.3"
        | "P-68.4.3.4" | "P-68.4.3.5" | "P-68.4.3.6" | "P-68.4.3.7" | "P-68.4.3.8" => {
            Ok(P68OrganoelementRoute::ChalcogenChainOrFunctionalFamily)
        }
        // P-68.5: organic halogen parent hydrides, halogen acids, and acid amides.
        "P-68.5.0" | "P-68.5.1" | "P-68.5.2" | "P-68.5.3" => {
            Ok(P68OrganoelementRoute::HalogenOrganicCompound)
        }
        _ => Err(format!(
            "P-68 organoelement route table does not contain section `{section}`"
        )),
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P68OrganoelementGraphClassification {
    pub route: P68OrganoelementRoute,
    pub source_sections: Vec<&'static str>,
    pub evidence_atom_ids: Vec<String>,
}

/// P-68.1.1-.3: boron parent hydrides and directly derived organic boron skeletons.
/// P-68.1.4-.6: boron functional parents and Lewis-adduct-like donor/acceptor evidence.
/// P-68.2.1-.6: group-14 Si/Ge/Sn/Pb parent-hydride and substitutive/functional routes.
/// P-68.3.1.* and P-68.3.2.*: nitrogen-family and heavier group-15 hydride families.
/// P-68.4.*: contiguous S/Se/Te chains and chalcogen functional families.
/// P-68.5.*: covalent organic halogen parent-hydride/acid/amide patterns beyond simple halo
/// prefixes.  Simple monovalent C-F/C-Cl/C-Br/C-I substituent-prefix graphs remain P-61/P-62
/// halogen-prefix material and are deliberately not promoted here.
pub fn classify_p68_organoelement_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<P68OrganoelementGraphClassification>, String> {
    graph.validate_without_connectivity()?;
    let atom_by_id = graph
        .atoms
        .iter()
        .map(|atom| (atom.id.as_str(), atom))
        .collect::<HashMap<_, _>>();

    if let Some(classification) = classify_p68_boron_graph(graph, &atom_by_id) {
        return Ok(Some(classification));
    }
    if let Some(classification) = classify_p68_group14_graph(graph, &atom_by_id) {
        return Ok(Some(classification));
    }
    if let Some(classification) = classify_p68_nitrogen_family_graph(graph, &atom_by_id) {
        return Ok(Some(classification));
    }
    if let Some(classification) = classify_p68_heavier_group15_graph(graph, &atom_by_id) {
        return Ok(Some(classification));
    }
    if let Some(classification) = classify_p68_chalcogen_graph(graph, &atom_by_id) {
        return Ok(Some(classification));
    }
    if let Some(classification) = classify_p68_halogen_graph(graph, &atom_by_id) {
        return Ok(Some(classification));
    }
    Ok(None)
}

fn classify_p68_boron_graph(
    graph: &ChemicalGraphV1,
    atom_by_id: &HashMap<&str, &AtomV1>,
) -> Option<P68OrganoelementGraphClassification> {
    let boron = graph.atoms.iter().find(|atom| atom.atomic_number == 5)?;
    let neighbor_numbers = neighbor_atomic_numbers(graph, &boron.id, atom_by_id);
    let functional_or_adduct = graph.bonds.iter().any(|bond| {
        bond.kind == BondKind::Dative && bond.atoms.iter().any(|id| id == &boron.id)
            || bond.atoms.iter().any(|id| id == &boron.id)
                && bond.atoms.iter().filter(|id| *id != &boron.id).any(|id| {
                    matches!(
                        atom_by_id[id.as_str()].atomic_number,
                        7 | 8 | 9 | 16 | 17 | 35 | 53
                    )
                })
    });
    let route = if functional_or_adduct {
        P68OrganoelementRoute::BoronFunctionalParentOrLewisAdduct
    } else {
        P68OrganoelementRoute::BoronParentHydride
    };
    let source_sections = if functional_or_adduct {
        vec![
            "P-68.1.4",
            "P-68.1.5.1",
            "P-68.1.5.2",
            "P-68.1.6.1",
            "P-68.1.6.2",
            "P-68.1.6.3",
        ]
    } else if neighbor_numbers.contains(&6) || boron.implicit_hydrogens > 0 {
        vec!["P-68.1.1", "P-68.1.2", "P-68.1.3"]
    } else {
        vec!["P-68.1.1"]
    };
    Some(P68OrganoelementGraphClassification {
        route,
        source_sections,
        evidence_atom_ids: vec![boron.id.clone()],
    })
}

fn classify_p68_group14_graph(
    graph: &ChemicalGraphV1,
    atom_by_id: &HashMap<&str, &AtomV1>,
) -> Option<P68OrganoelementGraphClassification> {
    let center = graph
        .atoms
        .iter()
        .find(|atom| matches!(atom.atomic_number, 14 | 32 | 50 | 82))?;
    let has_functional_neighbor = graph.bonds.iter().any(|bond| {
        bond.atoms.iter().any(|id| id == &center.id)
            && bond.atoms.iter().filter(|id| *id != &center.id).any(|id| {
                matches!(
                    atom_by_id[id.as_str()].atomic_number,
                    7 | 8 | 9 | 16 | 17 | 35 | 53
                )
            })
    });
    Some(P68OrganoelementGraphClassification {
        route: if has_functional_neighbor {
            P68OrganoelementRoute::Group14FunctionalOrSubstitutive
        } else {
            P68OrganoelementRoute::Group14ParentHydride
        },
        source_sections: if has_functional_neighbor {
            vec!["P-68.2.4", "P-68.2.5", "P-68.2.6"]
        } else {
            vec!["P-68.2.1", "P-68.2.2", "P-68.2.3"]
        },
        evidence_atom_ids: vec![center.id.clone()],
    })
}

fn classify_p68_nitrogen_family_graph(
    graph: &ChemicalGraphV1,
    atom_by_id: &HashMap<&str, &AtomV1>,
) -> Option<P68OrganoelementGraphClassification> {
    let mut evidence = Vec::new();
    let mut sections = HashSet::new();
    for bond in &graph.bonds {
        let left = atom_by_id[bond.atoms[0].as_str()].atomic_number;
        let right = atom_by_id[bond.atoms[1].as_str()].atomic_number;
        match (left, right, bond.kind) {
            (7, 8, BondKind::Single) | (8, 7, BondKind::Single) => {
                sections.insert("P-68.3.1.1");
                evidence.extend(bond.atoms.clone());
            }
            (7, 7, BondKind::Single) => {
                sections.insert("P-68.3.1.2");
                evidence.extend(bond.atoms.clone());
            }
            (7, 7, BondKind::Double) => {
                sections.insert("P-68.3.1.3.1");
                sections.insert("P-68.3.1.3.2");
                evidence.extend(bond.atoms.clone());
            }
            _ => {}
        }
    }
    let nitrogen_count = graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 7)
        .count();
    if nitrogen_count >= 3 && graph_has_contiguous_element_chain(graph, atom_by_id, 7, 3) {
        sections.insert("P-68.3.1.4");
        evidence.extend(
            graph
                .atoms
                .iter()
                .filter(|atom| atom.atomic_number == 7)
                .map(|atom| atom.id.clone()),
        );
    }
    if sections.is_empty() {
        return None;
    }
    evidence.sort();
    evidence.dedup();
    let mut source_sections = sections.into_iter().collect::<Vec<_>>();
    source_sections.sort();
    Some(P68OrganoelementGraphClassification {
        route: P68OrganoelementRoute::NitrogenHydrideFamily,
        source_sections,
        evidence_atom_ids: evidence,
    })
}

fn classify_p68_heavier_group15_graph(
    graph: &ChemicalGraphV1,
    _atom_by_id: &HashMap<&str, &AtomV1>,
) -> Option<P68OrganoelementGraphClassification> {
    let center = graph
        .atoms
        .iter()
        .find(|atom| matches!(atom.atomic_number, 15 | 33 | 51 | 83))?;
    Some(P68OrganoelementGraphClassification {
        route: P68OrganoelementRoute::PhosphorusArsenicAntimonyBismuthFamily,
        source_sections: if center.atomic_number == 83 {
            vec!["P-68.3.3"]
        } else {
            vec!["P-68.3.2.1", "P-68.3.2.2", "P-68.3.2.3"]
        },
        evidence_atom_ids: vec![center.id.clone()],
    })
}

fn classify_p68_chalcogen_graph(
    graph: &ChemicalGraphV1,
    atom_by_id: &HashMap<&str, &AtomV1>,
) -> Option<P68OrganoelementGraphClassification> {
    let chalcogen_ids = graph
        .atoms
        .iter()
        .filter(|atom| matches!(atom.atomic_number, 16 | 34 | 52))
        .map(|atom| atom.id.clone())
        .collect::<Vec<_>>();
    if chalcogen_ids.is_empty() {
        return None;
    }
    let contiguous = [16, 34, 52].into_iter().any(|atomic_number| {
        graph_has_contiguous_element_chain(graph, atom_by_id, atomic_number, 2)
    });
    let functional = graph.bonds.iter().any(|bond| {
        bond.atoms
            .iter()
            .any(|id| matches!(atom_by_id[id.as_str()].atomic_number, 16 | 34 | 52))
            && bond
                .atoms
                .iter()
                .any(|id| matches!(atom_by_id[id.as_str()].atomic_number, 7 | 8))
    });
    if !contiguous && !functional {
        return None;
    }
    Some(P68OrganoelementGraphClassification {
        route: P68OrganoelementRoute::ChalcogenChainOrFunctionalFamily,
        source_sections: if contiguous {
            vec!["P-68.4.1", "P-68.4.2"]
        } else {
            vec![
                "P-68.4.3.1",
                "P-68.4.3.2",
                "P-68.4.3.3",
                "P-68.4.3.4",
                "P-68.4.3.5",
                "P-68.4.3.6",
                "P-68.4.3.7",
                "P-68.4.3.8",
            ]
        },
        evidence_atom_ids: chalcogen_ids,
    })
}

fn classify_p68_halogen_graph(
    graph: &ChemicalGraphV1,
    atom_by_id: &HashMap<&str, &AtomV1>,
) -> Option<P68OrganoelementGraphClassification> {
    let halogen = graph.atoms.iter().find(|atom| {
        matches!(atom.atomic_number, 9 | 17 | 35 | 53 | 85)
            && neighbor_atomic_numbers(graph, &atom.id, atom_by_id)
                .iter()
                .any(|number| matches!(number, 7 | 8))
    })?;
    Some(P68OrganoelementGraphClassification {
        route: P68OrganoelementRoute::HalogenOrganicCompound,
        source_sections: vec!["P-68.5.1", "P-68.5.2", "P-68.5.3"],
        evidence_atom_ids: vec![halogen.id.clone()],
    })
}

fn neighbor_atomic_numbers(
    graph: &ChemicalGraphV1,
    atom_id: &str,
    atom_by_id: &HashMap<&str, &AtomV1>,
) -> Vec<u8> {
    graph
        .bonds
        .iter()
        .filter_map(|bond| {
            if bond.atoms[0] == atom_id {
                Some(atom_by_id[bond.atoms[1].as_str()].atomic_number)
            } else if bond.atoms[1] == atom_id {
                Some(atom_by_id[bond.atoms[0].as_str()].atomic_number)
            } else {
                None
            }
        })
        .collect()
}

fn graph_has_contiguous_element_chain(
    graph: &ChemicalGraphV1,
    atom_by_id: &HashMap<&str, &AtomV1>,
    atomic_number: u8,
    minimum: usize,
) -> bool {
    graph.atoms.iter().any(|atom| {
        atom.atomic_number == atomic_number
            && longest_same_element_chain_from(graph, atom_by_id, &atom.id, None, atomic_number)
                >= minimum
    })
}

fn longest_same_element_chain_from(
    graph: &ChemicalGraphV1,
    atom_by_id: &HashMap<&str, &AtomV1>,
    atom_id: &str,
    previous: Option<&str>,
    atomic_number: u8,
) -> usize {
    1 + graph
        .bonds
        .iter()
        .filter_map(|bond| {
            let next = if bond.atoms[0] == atom_id {
                bond.atoms[1].as_str()
            } else if bond.atoms[1] == atom_id {
                bond.atoms[0].as_str()
            } else {
                return None;
            };
            (Some(next) != previous && atom_by_id[next].atomic_number == atomic_number).then(|| {
                longest_same_element_chain_from(
                    graph,
                    atom_by_id,
                    next,
                    Some(atom_id),
                    atomic_number,
                )
            })
        })
        .max()
        .unwrap_or(0)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P69OrganometallicRoute {
    MainGroupOrganometallic,
    CoordinationNomenclature,
    MetalCarbonSingleBond,
    MulticenterOrBridgingBonding,
    UnsaturatedLigandOrOcene,
    Group1Group2Organometallic,
    Metallacycle,
    MultiMetalSeniority,
}

pub fn p69_organometallic_route(section: &str) -> Result<P69OrganometallicRoute, String> {
    match section {
        // P-69.0/P-69.1: organometallic compounds of groups 13-16 use the
        // organometallic chapter route, not ordinary hydrocarbon substitution.
        "P-69.0" | "P-69.1" => Ok(P69OrganometallicRoute::MainGroupOrganometallic),
        // P-69.2.1/.2 defines coordination nomenclature terms used by the
        // organometallic classes.
        "P-69.2.1" | "P-69.2.2" => Ok(P69OrganometallicRoute::CoordinationNomenclature),
        // P-69.2.3: at least one metal-carbon single bond.
        "P-69.2.3" => Ok(P69OrganometallicRoute::MetalCarbonSingleBond),
        // P-69.2.4/.5: multicenter and bridging organometallic groups.
        "P-69.2.4" | "P-69.2.5" => Ok(P69OrganometallicRoute::MulticenterOrBridgingBonding),
        // P-69.2.6/.7: unsaturated molecules/substituent groups and ocenes.
        "P-69.2.6" | "P-69.2.7" => Ok(P69OrganometallicRoute::UnsaturatedLigandOrOcene),
        // P-69.3: organometallic compounds of groups 1 and 2.
        "P-69.3" => Ok(P69OrganometallicRoute::Group1Group2Organometallic),
        // P-69.4: metallacycles.
        "P-69.4" => Ok(P69OrganometallicRoute::Metallacycle),
        // P-69.5: seniority/ordering for compounds with multiple metal atoms.
        "P-69.5.1" | "P-69.5.2" | "P-69.5.3" => Ok(P69OrganometallicRoute::MultiMetalSeniority),
        _ => Err(format!(
            "P-69 organometallic route table does not contain section `{section}`"
        )),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6922CoordinationTerm {
    CoordinationEntity,
    CentralAtom,
    Ligand,
    CoordinationNumber,
    MultidentateLigand,
    ChelateLigand,
    BridgingGroup,
    PolynuclearEntity,
    LinearFormulaOrdering,
    CoordinationFormulaBrackets,
    CoordinationNameOrdering,
    AnionicLigandOEnding,
    SubstituentGroupLigandName,
    NeutralOrCationicLigandName,
    ExceptionalNeutralLigandName,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P6922CoordinationTermRule {
    pub term: P6922CoordinationTerm,
    pub source_section: &'static str,
    pub implementation_meaning: &'static str,
}

/// P-69.2.1 establishes coordination nomenclature as the primary route for group-3-through-12
/// organometallic compounds; P-69.2.2 defines the terms consumed by P-69.2.3-P-69.2.7 graph
/// classifiers and future name renderers.
pub fn p69_2_2_coordination_term_rules() -> Vec<P6922CoordinationTermRule> {
    vec![
        P6922CoordinationTermRule {
            term: P6922CoordinationTerm::CoordinationEntity,
            source_section: "P-69.2.2",
            implementation_meaning: "a molecule or ion with a central atom and directly attached atoms or groups",
        },
        P6922CoordinationTermRule {
            term: P6922CoordinationTerm::CentralAtom,
            source_section: "P-69.2.2",
            implementation_meaning: "the atom to which the ligand atoms or groups are attached",
        },
        P6922CoordinationTermRule {
            term: P6922CoordinationTerm::Ligand,
            source_section: "P-69.2.2",
            implementation_meaning: "an atom or group directly attached to the central atom",
        },
        P6922CoordinationTermRule {
            term: P6922CoordinationTerm::CoordinationNumber,
            source_section: "P-69.2.2",
            implementation_meaning: "the number of atoms directly attached to the central atom",
        },
        P6922CoordinationTermRule {
            term: P6922CoordinationTerm::MultidentateLigand,
            source_section: "P-69.2.2",
            implementation_meaning: "a ligand with more than one potential coordinating atom, described as mono-, bi-, etc.",
        },
        P6922CoordinationTermRule {
            term: P6922CoordinationTerm::ChelateLigand,
            source_section: "P-69.2.2",
            implementation_meaning: "a ligand attached to the central atom through two or more coordinating atoms",
        },
        P6922CoordinationTermRule {
            term: P6922CoordinationTerm::BridgingGroup,
            source_section: "P-69.2.2",
            implementation_meaning: "a group attached to more than one coordination center; consumed by P-69.2.5",
        },
        P6922CoordinationTermRule {
            term: P6922CoordinationTerm::PolynuclearEntity,
            source_section: "P-69.2.2",
            implementation_meaning: "a coordination entity with more than one central atom, counted as mono-, di-, etc.",
        },
        P6922CoordinationTermRule {
            term: P6922CoordinationTerm::LinearFormulaOrdering,
            source_section: "P-69.2.2",
            implementation_meaning: "linear formulae cite the central atom followed by ligands in written alphabetical order",
        },
        P6922CoordinationTermRule {
            term: P6922CoordinationTerm::CoordinationFormulaBrackets,
            source_section: "P-69.2.2",
            implementation_meaning: "line formula coordination entities are bracketed; developed organic formulae need not be",
        },
        P6922CoordinationTermRule {
            term: P6922CoordinationTerm::CoordinationNameOrdering,
            source_section: "P-69.2.2",
            implementation_meaning: "coordination names place the central atom after alphabetically listed ligands",
        },
        P6922CoordinationTermRule {
            term: P6922CoordinationTerm::AnionicLigandOEnding,
            source_section: "P-69.2.2",
            implementation_meaning: "anionic ligand endings ate/ite/ide become ato/ito/ido",
        },
        P6922CoordinationTermRule {
            term: P6922CoordinationTerm::SubstituentGroupLigandName,
            source_section: "P-69.2.2",
            implementation_meaning: "long-established P-29 substituent group names may also be used as ligand names",
        },
        P6922CoordinationTermRule {
            term: P6922CoordinationTerm::NeutralOrCationicLigandName,
            source_section: "P-69.2.2",
            implementation_meaning: "neutral molecule and cation ligand names are used without change unless exceptional",
        },
        P6922CoordinationTermRule {
            term: P6922CoordinationTerm::ExceptionalNeutralLigandName,
            source_section: "P-69.2.2",
            implementation_meaning: "H2O, NH3, CO, and NO use aqua, ammine, carbonyl, and nitrosyl as ligand names",
        },
    ]
}

pub fn p69_2_2_exceptional_neutral_ligand_name(formula: &str) -> Option<&'static str> {
    // P-69.2.2
    match formula {
        "H2O" => Some("aqua"),
        "NH3" => Some("ammine"),
        "CO" => Some("carbonyl"),
        "NO" => Some("nitrosyl"),
        _ => None,
    }
}

/// P-69.2.2, PDF p. 776: an anion ending in `ate`, `ite`, or `ide`
/// becomes an anionic ligand ending in `ato`, `ito`, or `ido`.
///
/// This is deliberately a terminal-suffix operation.  Replacing an earlier
/// occurrence would corrupt names such as a substituted carboxylate ligand.
pub fn p69_2_2_anionic_ligand_name(anion_name: &str) -> Result<String, String> {
    if anion_name.is_empty() || anion_name.trim() != anion_name {
        return Err("P-69.2.2 requires a nonempty canonical anion name".into());
    }
    for (ending, ligand_ending) in [("ate", "ato"), ("ite", "ito"), ("ide", "ido")] {
        if let Some(stem) = anion_name.strip_suffix(ending) {
            if stem.is_empty() {
                break;
            }
            return Ok(format!("{stem}{ligand_ending}"));
        }
    }
    Err(format!(
        "P-69.2.2 anionic ligand `{anion_name}` does not end in ate, ite, or ide"
    ))
}

/// P-69.2.2/P-29, PDF p. 776: a long-established substituent-group
/// name may be reused unchanged as a ligand name.  Validate it through the
/// executable P-29 parsers instead of accepting an arbitrary word as a ligand.
pub fn p69_2_2_p29_substituent_ligand_name(prefix: &str) -> Result<String, String> {
    if let Ok(parsed) = parse_p29_acyclic_prefix(prefix) {
        return Ok(parsed.canonical_name);
    }
    if let Ok(parsed) = parse_p29_mancude_prefix(prefix) {
        return Ok(parsed.canonical_name);
    }
    if let Ok(parsed) = parse_p29_compound_prefix(prefix) {
        return Ok(parsed.canonical_name);
    }
    Err(format!(
        "P-69.2.2 ligand `{prefix}` is not an implemented P-29 substituent-group name"
    ))
}

/// P-69.2.2, PDF p. 776: the coordination number is the number of
/// distinct ligand atoms directly attached to the central atom.  Pairwise
/// bonds and GraphV2 coordination interactions contribute to the same count;
/// a multihapto donor contributes each represented coordinating atom once.
pub fn p69_2_2_coordination_number(
    graph: &ChemicalGraphV2,
    central_atom_id: &str,
) -> Result<usize, String> {
    graph.validate()?;
    if !graph.atoms.iter().any(|atom| atom.id == central_atom_id) {
        return Err(format!(
            "P-69.2.2 central atom `{central_atom_id}` is absent from the graph"
        ));
    }

    let mut attached = HashSet::new();
    for bond in &graph.bonds {
        if bond.atoms[0] == central_atom_id {
            attached.insert(bond.atoms[1].as_str());
        } else if bond.atoms[1] == central_atom_id {
            attached.insert(bond.atoms[0].as_str());
        }
    }
    for interaction in graph
        .interactions
        .iter()
        .filter(|interaction| interaction.kind == InteractionKindV2::Coordination)
    {
        let central_is_acceptor = interaction.centers.iter().any(|center| {
            center.role == InteractionRoleV2::Acceptor
                && center.atoms.iter().any(|atom| atom == central_atom_id)
        });
        if central_is_acceptor {
            for atom in interaction
                .centers
                .iter()
                .filter(|center| center.role == InteractionRoleV2::Donor)
                .flat_map(|center| center.atoms.iter())
            {
                attached.insert(atom.as_str());
            }
        }
    }
    Ok(attached.len())
}

/// P-69.2.2, PDF p. 776: a linear coordination formula writes the
/// central atom first, then the ligand formulae in alphabetical order as
/// written, and encloses the complete entity in square brackets. Developed
/// organic formulae use the same ordering but do not require the brackets.
pub fn render_p69_2_2_linear_formula(
    central_symbol: &str,
    ligand_formulae: &[&str],
    developed_organic_formula: bool,
) -> Result<String, String> {
    if central_symbol.is_empty()
        || ligand_formulae.is_empty()
        || ligand_formulae.iter().any(|formula| formula.is_empty())
    {
        return Err(
            "P-69.2.2 linear formula requires a central symbol and nonempty ligands".into(),
        );
    }
    let mut ligands = ligand_formulae.to_vec();
    ligands.sort_by_key(|formula| formula.to_ascii_lowercase());
    let formula = format!("{central_symbol}{}", ligands.concat());
    Ok(if developed_organic_formula {
        formula
    } else {
        format!("[{formula}]")
    })
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P69OrganometallicGraphRoute {
    MainGroupOrganometallic,
    MetalCarbonSingleBond,
    MulticenterCarbonBonding,
    BridgingMulticenterCarbonBonding,
    UnsaturatedLigandOrOcene,
    Group1Group2Organometallic,
    Metallacycle,
    MultiMetalSeniority,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P69OrganometallicGraphClassification {
    pub route: P69OrganometallicGraphRoute,
    pub source_sections: Vec<&'static str>,
    pub evidence_atom_ids: Vec<String>,
}

/// P-69.2.3 treats an organometallic graph with an actual metal-carbon single bond separately
/// from coordination/eta descriptions; P-69.3 then marks group-1/group-2 metal-carbon cases.
///
/// P-69.2.4/P-69.2.5/P-69.2.6/P-69.2.7 require ChemicalGraphV2 interaction evidence because
/// eta, bridging and multicenter carbon bonding cannot be represented faithfully as ordinary
/// pairwise ChemicalGraphV1 bonds.
///
/// P-69.4 is triggered only when a metal-carbon pairwise bond belongs to a cycle.  This is a
/// structural trigger, not a complete name generator for metallacycle retained or replacement
/// forms.
///
/// P-69.5 is exposed as a seniority trigger when multiple metal atoms are present in the same
/// organometallic graph; it does not by itself choose the final metal ordering words.
pub fn classify_p69_organometallic_graph_v2(
    graph: &ChemicalGraphV2,
) -> Result<Option<P69OrganometallicGraphClassification>, String> {
    graph.validate()?;
    let atom_by_id = graph
        .atoms
        .iter()
        .map(|atom| (atom.id.as_str(), atom))
        .collect::<HashMap<_, _>>();
    let metal_ids = graph
        .atoms
        .iter()
        .filter(|atom| is_p69_metal(atom.atomic_number))
        .map(|atom| atom.id.as_str())
        .collect::<HashSet<_>>();
    let metal_count = metal_ids.len();

    // P-69.2.5, PDF p. 778: a bridging ligand may use different eta atom
    // sets for different metal positions.  Such a source-faithful GraphV2
    // representation therefore has one coordination interaction per metal,
    // not necessarily one interaction with several acceptor centers.
    let coordination = graph
        .interactions
        .iter()
        .filter(|interaction| interaction.kind == InteractionKindV2::Coordination)
        .collect::<Vec<_>>();
    for left_index in 0..coordination.len() {
        for right_index in left_index + 1..coordination.len() {
            let left = coordination[left_index];
            let right = coordination[right_index];
            let left_donors = left
                .centers
                .iter()
                .find(|center| center.role == InteractionRoleV2::Donor)
                .expect("ChemicalGraphV2 validation guarantees one donor center");
            let right_donors = right
                .centers
                .iter()
                .find(|center| center.role == InteractionRoleV2::Donor)
                .expect("ChemicalGraphV2 validation guarantees one donor center");
            let left_metals = interaction_acceptor_metals(left, &metal_ids);
            let right_metals = interaction_acceptor_metals(right, &metal_ids);
            if left_metals.is_empty()
                || right_metals.is_empty()
                || left_metals.iter().any(|metal| right_metals.contains(metal))
            {
                continue;
            }
            let same_ligand = left_donors.atoms.iter().any(|left_atom| {
                right_donors.atoms.iter().any(|right_atom| {
                    covalently_connected_without_metals(graph, left_atom, right_atom, &atom_by_id)
                })
            });
            if same_ligand {
                let mut evidence = left_donors
                    .atoms
                    .iter()
                    .chain(right_donors.atoms.iter())
                    .cloned()
                    .collect::<Vec<_>>();
                evidence.extend(left_metals.iter().map(|id| (*id).to_owned()));
                evidence.extend(right_metals.iter().map(|id| (*id).to_owned()));
                evidence.sort();
                evidence.dedup();
                return Ok(Some(P69OrganometallicGraphClassification {
                    route: P69OrganometallicGraphRoute::BridgingMulticenterCarbonBonding,
                    source_sections: vec!["P-69.2.5"],
                    evidence_atom_ids: evidence,
                }));
            }
        }
    }

    for interaction in &graph.interactions {
        if interaction.kind != InteractionKindV2::Coordination {
            continue;
        }
        let donor = interaction
            .centers
            .iter()
            .find(|center| center.role == InteractionRoleV2::Donor)
            .expect("ChemicalGraphV2 validation guarantees one donor center");
        let donor_carbon_count = donor
            .atoms
            .iter()
            .filter(|id| atom_by_id[id.as_str()].atomic_number == 6)
            .count();
        let metal_acceptor_centers = interaction
            .centers
            .iter()
            .filter(|center| {
                center.role == InteractionRoleV2::Acceptor
                    && center
                        .atoms
                        .iter()
                        .any(|id| metal_ids.contains(id.as_str()))
            })
            .count();
        if donor_carbon_count == 0 || metal_acceptor_centers == 0 {
            continue;
        }
        let mut evidence = donor.atoms.clone();
        for center in &interaction.centers {
            if center.role == InteractionRoleV2::Acceptor {
                evidence.extend(center.atoms.clone());
            }
        }
        evidence.sort();
        evidence.dedup();
        if metal_acceptor_centers > 1 {
            return Ok(Some(P69OrganometallicGraphClassification {
                route: P69OrganometallicGraphRoute::BridgingMulticenterCarbonBonding,
                source_sections: vec!["P-69.2.5"],
                evidence_atom_ids: evidence,
            }));
        }
        if donor_carbon_count >= 5 {
            return Ok(Some(P69OrganometallicGraphClassification {
                route: P69OrganometallicGraphRoute::UnsaturatedLigandOrOcene,
                source_sections: vec!["P-69.2.6", "P-69.2.7"],
                evidence_atom_ids: evidence,
            }));
        }
        if donor_carbon_count >= 2 {
            return Ok(Some(P69OrganometallicGraphClassification {
                route: P69OrganometallicGraphRoute::MulticenterCarbonBonding,
                source_sections: vec!["P-69.2.4"],
                evidence_atom_ids: evidence,
            }));
        }
    }

    let metal_carbon_single_bonds = graph
        .bonds
        .iter()
        .filter(|bond| bond.kind == BondKind::Single)
        .filter_map(|bond| {
            let left = atom_by_id[bond.atoms[0].as_str()];
            let right = atom_by_id[bond.atoms[1].as_str()];
            let left_metal = is_p69_metal(left.atomic_number);
            let right_metal = is_p69_metal(right.atomic_number);
            ((left_metal && right.atomic_number == 6) || (right_metal && left.atomic_number == 6))
                .then_some(bond)
        })
        .collect::<Vec<_>>();
    let Some(first_bond) = metal_carbon_single_bonds.first() else {
        return Ok(None);
    };
    let mut evidence = first_bond.atoms.to_vec();
    evidence.sort();
    if metal_carbon_single_bonds
        .iter()
        .any(|bond| bond_is_in_cycle(graph, bond, &atom_by_id))
    {
        return Ok(Some(P69OrganometallicGraphClassification {
            route: P69OrganometallicGraphRoute::Metallacycle,
            source_sections: vec!["P-69.2.3", "P-69.4"],
            evidence_atom_ids: evidence,
        }));
    }
    if metal_count > 1 {
        return Ok(Some(P69OrganometallicGraphClassification {
            route: P69OrganometallicGraphRoute::MultiMetalSeniority,
            source_sections: vec!["P-69.2.3", "P-69.5.1", "P-69.5.2", "P-69.5.3"],
            evidence_atom_ids: evidence,
        }));
    }
    let route = if evidence
        .iter()
        .any(|id| is_group_1_or_2_metal(atom_by_id[id.as_str()].atomic_number))
    {
        P69OrganometallicGraphRoute::Group1Group2Organometallic
    } else if evidence
        .iter()
        .any(|id| is_p69_group_13_to_16_main_group_element(atom_by_id[id.as_str()].atomic_number))
    {
        P69OrganometallicGraphRoute::MainGroupOrganometallic
    } else {
        P69OrganometallicGraphRoute::MetalCarbonSingleBond
    };
    let source_sections = if route == P69OrganometallicGraphRoute::Group1Group2Organometallic {
        vec!["P-69.2.3", "P-69.3"]
    } else if route == P69OrganometallicGraphRoute::MainGroupOrganometallic {
        vec!["P-69.0", "P-69.1", "P-69.2.3"]
    } else {
        vec!["P-69.2.3"]
    };
    Ok(Some(P69OrganometallicGraphClassification {
        route,
        source_sections,
        evidence_atom_ids: evidence,
    }))
}

fn interaction_acceptor_metals<'a>(
    interaction: &'a crate::graph_v2::MultiCenterInteractionV2,
    metal_ids: &HashSet<&str>,
) -> Vec<&'a str> {
    interaction
        .centers
        .iter()
        .filter(|center| center.role == InteractionRoleV2::Acceptor)
        .flat_map(|center| center.atoms.iter())
        .map(String::as_str)
        .filter(|id| metal_ids.contains(id))
        .collect()
}

fn covalently_connected_without_metals(
    graph: &ChemicalGraphV2,
    start: &str,
    target: &str,
    atom_by_id: &HashMap<&str, &AtomV1>,
) -> bool {
    let mut adjacency: HashMap<&str, Vec<&str>> = HashMap::new();
    for bond in &graph.bonds {
        let left = bond.atoms[0].as_str();
        let right = bond.atoms[1].as_str();
        if is_p69_metal(atom_by_id[left].atomic_number)
            || is_p69_metal(atom_by_id[right].atomic_number)
        {
            continue;
        }
        adjacency.entry(left).or_default().push(right);
        adjacency.entry(right).or_default().push(left);
    }
    let mut seen = HashSet::from([start]);
    let mut stack = vec![start];
    while let Some(atom) = stack.pop() {
        if atom == target {
            return true;
        }
        for neighbor in adjacency.get(atom).into_iter().flatten() {
            if seen.insert(*neighbor) {
                stack.push(*neighbor);
            }
        }
    }
    false
}

fn is_p69_metal(atomic_number: u8) -> bool {
    matches!(
        atomic_number,
        3 | 4
            | 11
            | 12
            | 13
            | 19..=31
            | 37..=50
            | 55..=83
            | 87..=116
    )
}

fn is_group_1_or_2_metal(atomic_number: u8) -> bool {
    matches!(
        atomic_number,
        3 | 4 | 11 | 12 | 19 | 20 | 37 | 38 | 55 | 56 | 87 | 88
    )
}

fn is_p69_group_13_to_16_main_group_element(atomic_number: u8) -> bool {
    matches!(
        atomic_number,
        13 | 31
            | 49
            | 81
            | 113
            | 14
            | 32
            | 50
            | 82
            | 114
            | 15
            | 33
            | 51
            | 83
            | 115
            | 16
            | 34
            | 52
            | 84
            | 116
    )
}

fn bond_is_in_cycle(
    graph: &ChemicalGraphV2,
    bond: &BondV1,
    atom_by_id: &HashMap<&str, &AtomV1>,
) -> bool {
    let [start, target] = [&bond.atoms[0], &bond.atoms[1]];
    let mut adjacency: HashMap<&str, Vec<&str>> = HashMap::new();
    for other in &graph.bonds {
        if other.id == bond.id {
            continue;
        }
        adjacency
            .entry(other.atoms[0].as_str())
            .or_default()
            .push(other.atoms[1].as_str());
        adjacency
            .entry(other.atoms[1].as_str())
            .or_default()
            .push(other.atoms[0].as_str());
    }
    let mut seen = HashSet::from([start.as_str()]);
    let mut stack = vec![start.as_str()];
    while let Some(node) = stack.pop() {
        if node == target {
            return graph.bonds.iter().any(|cycle_bond| {
                cycle_bond.id == bond.id
                    && cycle_bond
                        .atoms
                        .iter()
                        .any(|id| is_p69_metal(atom_by_id[id.as_str()].atomic_number))
                    && cycle_bond
                        .atoms
                        .iter()
                        .any(|id| atom_by_id[id.as_str()].atomic_number == 6)
            });
        }
        for neighbor in adjacency.get(node).into_iter().flatten() {
            if seen.insert(*neighbor) {
                stack.push(*neighbor);
            }
        }
    }
    false
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SimpleSuffix {
    Ketone,
    CarboxylicAcid,
    Carboxamide,
    Nitrile,
    Aldehyde,
    RadicalYl,
    AnionIde,
    CationYlium,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SimpleSuffixNameAst {
    pub parent: String,
    pub locant: usize,
    pub suffix: SimpleSuffix,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SimpleSuffixParseResult {
    pub ast: SimpleSuffixNameAst,
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CarbonylClass {
    Ketone,
    Other,
}

/// P-64.1.1 classifies R2C=O as a ketone only when both groups bonded to the carbonyl carbon
/// begin with carbon; an implicit hydrogen therefore excludes aldehydes from this class.
pub fn classify_ketone_center(
    graph: &ChemicalGraphV1,
    carbonyl_carbon: &str,
) -> Result<CarbonylClass, String> {
    graph.validate()?;
    let center = graph
        .atoms
        .iter()
        .find(|atom| atom.id == carbonyl_carbon)
        .ok_or_else(|| "carbonyl center does not exist".to_owned())?;
    if center.atomic_number != 6 || center.implicit_hydrogens != 0 {
        return Ok(CarbonylClass::Other);
    }
    let mut double_oxygen = 0usize;
    let mut carbon_groups = 0usize;
    for bond in &graph.bonds {
        let other = if bond.atoms[0] == carbonyl_carbon {
            Some(&bond.atoms[1])
        } else if bond.atoms[1] == carbonyl_carbon {
            Some(&bond.atoms[0])
        } else {
            None
        };
        let Some(other) = other else { continue };
        let atom = graph.atoms.iter().find(|atom| atom.id == *other).unwrap();
        if atom.atomic_number == 8 && bond.kind == BondKind::Double {
            double_oxygen += 1;
        } else if atom.atomic_number == 6 {
            carbon_groups += 1;
        }
    }
    Ok(if double_oxygen == 1 && carbon_groups == 2 {
        CarbonylClass::Ketone
    } else {
        CarbonylClass::Other
    })
}

impl SimpleSuffixNameAst {
    pub fn render(&self) -> Result<String, String> {
        if self.locant == 0 {
            return Err("suffix locant must be positive".into());
        }
        let alkane = self
            .parent
            .strip_suffix("ane")
            .ok_or_else(|| "simple suffix parent must be an alkane name".to_owned())?;
        Ok(match self.suffix {
            SimpleSuffix::Ketone => format!("{alkane}an-{}-one", self.locant),
            SimpleSuffix::CarboxylicAcid => format!("{alkane}anoic acid"),
            SimpleSuffix::Carboxamide => format!("{alkane}anamide"),
            SimpleSuffix::Nitrile if self.parent == "methane" => "formonitrile".into(),
            SimpleSuffix::Nitrile => format!("{}nitrile", self.parent),
            SimpleSuffix::Aldehyde => format!("{alkane}anal"),
            SimpleSuffix::RadicalYl if self.locant == 1 => format!("{alkane}yl"),
            SimpleSuffix::RadicalYl => format!("{alkane}an-{}-yl", self.locant),
            // P-14.3.3/.4: only mononuclear/dinuclear simple parents
            // omit this site, not every terminal anion on a longer chain.
            SimpleSuffix::AnionIde if self.locant == 1 && matches!(self.parent.as_str(),"methane"|"ethane") => format!("{alkane}anide"),
            SimpleSuffix::AnionIde => format!("{alkane}an-{}-ide", self.locant),
            SimpleSuffix::CationYlium if self.locant == 1 => format!("{alkane}ylium"),
            SimpleSuffix::CationYlium => format!("{alkane}an-{}-ylium", self.locant),
        })
    }

    pub fn to_graph(&self) -> Result<ChemicalGraphV1, NamingFailure> {
        if matches!(self.suffix,SimpleSuffix::AnionIde|SimpleSuffix::CationYlium) {
            // P-72.2.2.1/P-73.2.2.1/P-12.4: construct the neutral
            // parent directly from its AST, never through renderer admission.
            // P-14.3.4/P-72/P-73: reserve the actual suffix-removal site
            // before interpreting any omitted neutral-reference prefix locant.
            let parsed=super::organic_parser::parse_carbon_ion_parent(&self.parent,&[self.locant])?
                .ok_or_else(||NamingFailure::Unsupported{feature:"simple carbon-ion parent AST".into(),rule_area:"P-72/P-73".into()})?;
            return apply_simple_suffix(&parsed.graph,self.locant,self.suffix).map_err(|message|NamingFailure::InvalidInput{message});
        }
        let parsed = parse_hydrocarbon_name(&self.parent)?;
        apply_simple_suffix(&parsed.graph, self.locant, self.suffix)
            .map_err(|message| NamingFailure::InvalidInput { message })
    }
}

pub fn parse_simple_suffix_name(
    name: &str,
    suffix: SimpleSuffix,
) -> Result<SimpleSuffixParseResult, NamingFailure> {
    let (parent, locant) = parse_parts(name, suffix)?;
    let ast = SimpleSuffixNameAst {
        parent,
        locant,
        suffix,
    };
    let canonical_name = ast
        .render()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if canonical_name != name {
        return Err(NamingFailure::InvalidInput {
            message: format!("noncanonical suffix name; expected {canonical_name}"),
        });
    }
    let graph = ast.to_graph()?;
    if suffix == SimpleSuffix::Ketone
        && classify_ketone_center(&graph, &format!("a{locant}"))
            .map_err(|message| NamingFailure::InvalidInput { message })?
            != CarbonylClass::Ketone
    {
        return Err(NamingFailure::InvalidInput {
            message: "ketone carbonyl must be bonded to two carbon atoms; neither R may be H"
                .into(),
        });
    }
    Ok(SimpleSuffixParseResult {
        ast,
        graph,
        canonical_name,
    })
}

fn parse_parts(name: &str, suffix: SimpleSuffix) -> Result<(String, usize), NamingFailure> {
    let invalid = || NamingFailure::InvalidInput {
        message: "name does not match the requested closed suffix grammar".into(),
    };
    match suffix {
        SimpleSuffix::Ketone => {
            let body = name.strip_suffix("-one").ok_or_else(invalid)?;
            let (stem, locant) = body.rsplit_once('-').ok_or_else(invalid)?;
            let stem = stem.strip_suffix("an").ok_or_else(invalid)?;
            Ok((format!("{stem}ane"), locant.parse().map_err(|_| invalid())?))
        }
        SimpleSuffix::CarboxylicAcid => {
            let stem = name.strip_suffix("anoic acid").ok_or_else(invalid)?;
            Ok((format!("{stem}ane"), 1))
        }
        SimpleSuffix::Carboxamide => {
            let stem = name.strip_suffix("anamide").ok_or_else(invalid)?;
            Ok((format!("{stem}ane"), 1))
        }
        SimpleSuffix::Nitrile => {
            if name == "formonitrile" {
                return Ok(("methane".into(), 1));
            }
            let parent = name.strip_suffix("nitrile").ok_or_else(invalid)?;
            Ok((parent.into(), 1))
        }
        SimpleSuffix::Aldehyde => {
            let stem = name.strip_suffix("anal").ok_or_else(invalid)?;
            Ok((format!("{stem}ane"), 1))
        }
        SimpleSuffix::RadicalYl => parse_locanted_ending(name, "yl", "an", "", "ane"),
        SimpleSuffix::AnionIde => parse_locanted_ending(name, "ide", "an", "an", "ane"),
        SimpleSuffix::CationYlium => parse_locanted_ending(name, "ylium", "an", "yl", "ane"),
    }
}

fn parse_locanted_ending(
    name: &str,
    ending: &str,
    locanted_bridge: &str,
    unlocanted_bridge: &str,
    parent_ending: &str,
) -> Result<(String, usize), NamingFailure> {
    let invalid = || NamingFailure::InvalidInput {
        message: format!("invalid {ending} suffix grammar"),
    };
    let body = name.strip_suffix(ending).ok_or_else(invalid)?;
    if let Some((stem, locant)) = body
        .strip_suffix('-')
        .and_then(|value| value.rsplit_once('-'))
    {
        let stem = stem.strip_suffix(locanted_bridge).ok_or_else(invalid)?;
        Ok((
            format!("{stem}{parent_ending}"),
            locant.parse().map_err(|_| invalid())?,
        ))
    } else {
        let body = body.strip_suffix(unlocanted_bridge).ok_or_else(invalid)?;
        Ok((format!("{body}{parent_ending}"), 1))
    }
}

pub fn apply_simple_suffix(
    parent: &ChemicalGraphV1,
    locant: usize,
    suffix: SimpleSuffix,
) -> Result<ChemicalGraphV1, String> {
    parent.validate()?;
    if matches!(suffix,SimpleSuffix::AnionIde|SimpleSuffix::CationYlium) {
        // P-72/P-73: consume the shared mapped parent numbering and
        // modify its actual atom. No atom IDs, reordered graph or name roundtrip
        // is substituted for the caller's molecular graph.
        let mapped=super::plan::plan_organic_graph(parent).map_err(|e|format!("{e:?}"))?
            .and_then(|p|p.structure).ok_or("simple carbon-ion parent outside mapped domain")?;
        if mapped.parent_family()!=super::plan::ParentFamily::SaturatedCarbonChain || !mapped.groups().is_empty(){return Err("carbon-ion parent family".into());}
        let site=mapped.numbering().get(locant.checked_sub(1).ok_or("suffix locant must be positive")?).ok_or("suffix locant outside parent")?.atom.clone();
        let mut graph=parent.clone();let atom=graph.atoms.iter_mut().find(|a|a.id==site).unwrap();
        if atom.implicit_hydrogens==0{return Err("suffix target does not have enough removable hydrogens".into());}
        atom.implicit_hydrogens-=1;atom.formal_charge=if suffix==SimpleSuffix::AnionIde{-1}else{1};graph.validate()?;return Ok(graph);
    }
    let parent_name = name_hydrocarbon(parent)
        .map_err(|error| format!("suffix parent is not a supported hydrocarbon: {error:?}"))?
        .name;
    let mut graph = parse_hydrocarbon_name(&parent_name)
        .map_err(|error| format!("failed to canonicalize suffix parent: {error:?}"))?
        .graph;
    let target_id = format!("a{locant}");
    let target = graph
        .atoms
        .iter()
        .position(|atom| atom.id == target_id)
        .ok_or_else(|| "suffix locant is outside the parent".to_owned())?;
    if graph.atoms[target].atomic_number != 6 {
        return Err("simple suffix target must be carbon".into());
    }
    let needed_hydrogens = match suffix {
        SimpleSuffix::Ketone => 2,
        SimpleSuffix::CarboxylicAcid | SimpleSuffix::Carboxamide | SimpleSuffix::Nitrile => 3,
        SimpleSuffix::Aldehyde => 2,
        SimpleSuffix::RadicalYl | SimpleSuffix::AnionIde | SimpleSuffix::CationYlium => 1,
    };
    if graph.atoms[target].implicit_hydrogens < needed_hydrogens {
        return Err("suffix target does not have enough removable hydrogens".into());
    }
    graph.atoms[target].implicit_hydrogens -= needed_hydrogens;
    match suffix {
        SimpleSuffix::Ketone | SimpleSuffix::Aldehyde => {
            append_atom(&mut graph, target, 8, 0, BondKind::Double);
        }
        SimpleSuffix::CarboxylicAcid => {
            append_atom(&mut graph, target, 8, 0, BondKind::Double);
            append_atom(&mut graph, target, 8, 1, BondKind::Single);
        }
        SimpleSuffix::Carboxamide => {
            append_atom(&mut graph, target, 8, 0, BondKind::Double);
            append_atom(&mut graph, target, 7, 2, BondKind::Single);
        }
        SimpleSuffix::Nitrile => {
            append_atom(&mut graph, target, 7, 0, BondKind::Triple);
        }
        SimpleSuffix::RadicalYl => graph.atoms[target].radical = RadicalState::Doublet,
        SimpleSuffix::AnionIde => graph.atoms[target].formal_charge = -1,
        SimpleSuffix::CationYlium => graph.atoms[target].formal_charge = 1,
    }
    graph.validate()?;
    Ok(graph)
}

fn append_atom(
    graph: &mut ChemicalGraphV1,
    target: usize,
    atomic_number: u8,
    implicit_hydrogens: u8,
    kind: BondKind,
) {
    let atom_id = next_id("a", graph.atoms.iter().map(|atom| atom.id.as_str()));
    let bond_id = next_id("b", graph.bonds.iter().map(|bond| bond.id.as_str()));
    graph.atoms.push(AtomV1 {
        id: atom_id.clone(),
        atomic_number,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens,
    });
    graph.bonds.push(BondV1 {
        id: bond_id,
        atoms: [graph.atoms[target].id.clone(), atom_id.clone()],
        kind,
        dative_direction: None,
    });
    let component = graph
        .components
        .iter_mut()
        .find(|component| component.atoms.contains(&graph.atoms[target].id))
        .expect("validated target belongs to a component");
    component.atoms.push(atom_id);
}

fn next_id<'a>(prefix: &str, ids: impl Iterator<Item = &'a str>) -> String {
    let existing = ids.collect::<std::collections::HashSet<_>>();
    (1..)
        .map(|index| format!("{prefix}{index}"))
        .find(|id| !existing.contains(id.as_str()))
        .expect("unbounded id sequence")
}

/// Name a graph in this deliberately bounded one-suffix domain.  The candidate parent and locant
/// are reconstructed by reversing each closed graph operation; arbitrary strings are never tried.
pub fn name_simple_suffix_graph(
    graph: &ChemicalGraphV1,
    suffix: SimpleSuffix,
) -> Result<(SimpleSuffixNameAst, String), NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    // P-72/P-73: this legacy one-suffix view consumes the shared actual
    // component plan; do not enumerate whole target graphs or locants for ions.
    if matches!(suffix,SimpleSuffix::AnionIde|SimpleSuffix::CationYlium) {
        if let Some(plan)=super::carbon_ion::plan_carbon_ion(graph)? {
            let q=if suffix==SimpleSuffix::AnionIde{-1}else{1};
            if plan.sites().len()==1 && plan.sites()[0].charge==q && plan.parent().substituents().is_empty(){
                let n=plan.parent().numbering().len();
                let locant=plan.parent().numbering().iter().position(|a|a.atom==plan.sites()[0].atom).unwrap()+1;
                let ast=SimpleSuffixNameAst{parent:format!("{}ane",super::alkane::ALKANE_ROOTS[n]),locant,suffix};
                return Ok((ast,plan.render(crate::NameKind::Preferred)?.name));
            }
        }
        return Err(NamingFailure::Unsupported{feature:"simple carbon-ion view outside one unmodified mapped site".into(),rule_area:"P-72/P-73".into()});
    }
    let mut matches = Vec::new();
    for target in 0..graph.atoms.len() {
        if let Ok(parent) = reverse_candidate(graph, target, suffix)
            && let Ok(NamingResult { name, .. }) = name_hydrocarbon(&parent)
        {
            for locant in 1..=parent.atoms.len() {
                let ast = SimpleSuffixNameAst {
                    parent: name.clone(),
                    locant,
                    suffix,
                };
                if let Ok(rebuilt) = ast.to_graph()
                    && rebuilt.is_isomorphic_to(graph).unwrap_or(false)
                {
                    matches.push(ast);
                }
            }
        }
    }
    matches.sort_by_key(|ast| ast.locant);
    matches.dedup();
    let ast = match matches.first() {
        Some(lowest_locant) => lowest_locant.clone(),
        None => {
            return Err(NamingFailure::Unsupported {
                feature: "graph is outside the closed one-suffix domain".into(),
                rule_area: "P-64 through P-73 specialized suffix slice".into(),
            });
        }
    };
    let name = ast
        .render()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    Ok((ast, name))
}

fn reverse_candidate(
    graph: &ChemicalGraphV1,
    target: usize,
    suffix: SimpleSuffix,
) -> Result<ChemicalGraphV1, String> {
    let target_id = graph.atoms.get(target).ok_or("missing target")?.id.clone();
    let mut remove = Vec::new();
    let restored_h;
    match suffix {
        SimpleSuffix::RadicalYl if graph.atoms[target].radical == RadicalState::Doublet => {
            restored_h = 1
        }
        SimpleSuffix::AnionIde if graph.atoms[target].formal_charge == -1 => restored_h = 1,
        SimpleSuffix::CationYlium if graph.atoms[target].formal_charge == 1 => restored_h = 1,
        SimpleSuffix::Ketone | SimpleSuffix::Aldehyde => {
            remove = attached(graph, &target_id, &[(8, BondKind::Double, 0)])?;
            restored_h = 2;
        }
        SimpleSuffix::CarboxylicAcid => {
            remove = attached(
                graph,
                &target_id,
                &[(8, BondKind::Double, 0), (8, BondKind::Single, 1)],
            )?;
            restored_h = 3;
        }
        SimpleSuffix::Carboxamide => {
            remove = attached(
                graph,
                &target_id,
                &[(8, BondKind::Double, 0), (7, BondKind::Single, 2)],
            )?;
            restored_h = 3;
        }
        SimpleSuffix::Nitrile => {
            remove = attached(graph, &target_id, &[(7, BondKind::Triple, 0)])?;
            restored_h = 3;
        }
        _ => return Err("suffix state is absent at target".into()),
    }
    let mut parent = graph.clone();
    if suffix == SimpleSuffix::RadicalYl {
        parent.atoms[target].radical = RadicalState::None;
    }
    if suffix == SimpleSuffix::AnionIde {
        parent.atoms[target].formal_charge = 0;
    }
    if suffix == SimpleSuffix::CationYlium {
        parent.atoms[target].formal_charge = 0;
    }
    parent.atoms[target].implicit_hydrogens += restored_h;
    let remove_ids = remove.into_iter().collect::<std::collections::HashSet<_>>();
    parent.atoms.retain(|atom| !remove_ids.contains(&atom.id));
    parent.bonds.retain(|bond| {
        !remove_ids.contains(&bond.atoms[0]) && !remove_ids.contains(&bond.atoms[1])
    });
    for component in &mut parent.components {
        component.atoms.retain(|id| !remove_ids.contains(id));
    }
    parent.validate()?;
    Ok(parent)
}

fn attached(
    graph: &ChemicalGraphV1,
    target: &str,
    expected: &[(u8, BondKind, u8)],
) -> Result<Vec<String>, String> {
    let mut found = Vec::new();
    for &(atomic_number, kind, hydrogens) in expected {
        let candidate = graph
            .bonds
            .iter()
            .find_map(|bond| {
                let other = if bond.atoms[0] == target {
                    &bond.atoms[1]
                } else if bond.atoms[1] == target {
                    &bond.atoms[0]
                } else {
                    return None;
                };
                let atom = graph.atoms.iter().find(|atom| atom.id == *other)?;
                (bond.kind == kind
                    && atom.atomic_number == atomic_number
                    && atom.implicit_hydrogens == hydrogens
                    && !found.contains(other))
                .then(|| other.clone())
            })
            .ok_or_else(|| "required suffix atom is absent".to_owned())?;
        found.push(candidate);
    }
    Ok(found)
}
