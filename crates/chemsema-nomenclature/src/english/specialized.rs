//! Graph-backed suffix operations shared by the specialized P-64 through P-73 rules.
//!
//! This module intentionally starts with closed, unambiguous one-center operations.  It does not
//! accept arbitrary suffix strings and it never infers a structure from a rendered name alone.

use crate::english::{name_hydrocarbon, parse_hydrocarbon_name};
use crate::graph::{AtomV1, BondKind, BondV1, ChemicalGraphV1, RadicalState};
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
        "P-76.1" => Ok(SpecializedRuleTopic::Radical),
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
            SimpleSuffix::Nitrile => format!("{}nitrile", self.parent),
            SimpleSuffix::Aldehyde => format!("{alkane}anal"),
            SimpleSuffix::RadicalYl if self.locant == 1 => format!("{alkane}yl"),
            SimpleSuffix::RadicalYl => format!("{alkane}an-{}-yl", self.locant),
            SimpleSuffix::AnionIde if self.locant == 1 => format!("{alkane}anide"),
            SimpleSuffix::AnionIde => format!("{alkane}an-{}-ide", self.locant),
            SimpleSuffix::CationYlium if self.locant == 1 => format!("{alkane}ylium"),
            SimpleSuffix::CationYlium => format!("{alkane}an-{}-ylium", self.locant),
        })
    }

    pub fn to_graph(&self) -> Result<ChemicalGraphV1, NamingFailure> {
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

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P6SpecializedPolicy {
    pub section: String,
    pub topic: SpecializedRuleTopic,
    pub representative_name: &'static str,
    pub semantic_scope: &'static str,
}

pub fn p6_specialized_section_policy(section: &str) -> Result<P6SpecializedPolicy, String> {
    let topic = if section.starts_with("P-61.") || section == "P-61.0" {
        SpecializedRuleTopic::PrefixMode
    } else if section.starts_with("P-62.") || section == "P-62.0" {
        SpecializedRuleTopic::NitrogenDerivative
    } else if section.starts_with("P-63.") || section == "P-63.0" {
        classify_specialized_rule_topic(section)
            .unwrap_or(SpecializedRuleTopic::ChalcogenDerivative)
    } else {
        return Err(format!("unknown P-6 section policy: {section}"));
    };
    let (representative_name, semantic_scope) = match topic {
        SpecializedRuleTopic::PrefixMode => (
            "chloromethane",
            "P-61 halogen and heteroatom prefix/class handling for preferred and retained slices",
        ),
        SpecializedRuleTopic::NitrogenDerivative => (
            "propan-2-amine",
            "P-62 amine, imine, hydrazine, and nitrogen substitutive/replacement semantics",
        ),
        SpecializedRuleTopic::ChalcogenDerivative => (
            "propan-1-ol",
            "P-63 alcohol, phenol, ether, peroxide, chalcogen analogue, and salt semantics",
        ),
        SpecializedRuleTopic::AcidDerivative => (
            "sodium propan-1-olate",
            "P-63 chalcogen salt and cyclic salt semantics",
        ),
        _ => (
            "propan-1-ol",
            "P-6 specialized characteristic group policy semantics",
        ),
    };
    Ok(P6SpecializedPolicy {
        section: section.to_owned(),
        topic,
        representative_name,
        semantic_scope,
    })
}
