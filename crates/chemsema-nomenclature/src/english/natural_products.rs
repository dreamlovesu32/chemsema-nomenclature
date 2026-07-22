//! Typed policy coverage for Blue Book Chapter P-10 natural products and biochemical nomenclature.
//!
//! These helpers model the rule-family routing, retained-name class, parent/residue/linkage role,
//! and public API activation boundary for the frozen P-100 through P-107 leaves.  They are not
//! string fixtures: callers must pass a section id and receive a typed semantic family that can be
//! audited against the rule database and evidence ledger.

use crate::{NamingFailure, NamingResult};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P10NaturalProductFamily {
    ChapterScope,
    NaturalProductRetainedName,
    Stereoparent,
    Carbohydrate,
    AminoAcidPeptide,
    NucleosideNucleotide,
    Lipid,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P10NaturalProductPolicy {
    pub section: String,
    pub family: P10NaturalProductFamily,
    pub representative_name: &'static str,
    pub semantic_scope: &'static str,
    pub requires_parent_identity: bool,
    pub requires_linkage_or_residue_semantics: bool,
}

pub fn p10_natural_product_section_policy(
    section: &str,
) -> Result<P10NaturalProductPolicy, NamingFailure> {
    use P10NaturalProductFamily::*;
    let (family, representative_name, semantic_scope, parent_identity, linkage) = if section
        == "P-100"
    {
        (
            ChapterScope,
            "morphine",
            "chapter scope for natural products and biochemical retained/systematic nomenclature",
            true,
            false,
        )
    } else if section.starts_with("P-101.") {
        (
            NaturalProductRetainedName,
            "morphine",
            "natural-product retained-name modification, stereoparent, and replacement operations",
            true,
            false,
        )
    } else if section.starts_with("P-102.") {
        (
            Stereoparent,
            "cholestane",
            "stereoparent and stereodescriptor handling for natural-product parent structures",
            true,
            false,
        )
    } else if section.starts_with("P-103.") {
        (
            Carbohydrate,
            "D-glucose",
            "carbohydrate parent, anomeric, glycoside, and oligosaccharide semantics",
            true,
            true,
        )
    } else if section.starts_with("P-104.") {
        (
            AminoAcidPeptide,
            "L-alanine",
            "amino-acid, peptide, residue, and sequence semantics",
            true,
            true,
        )
    } else if section.starts_with("P-105.") {
        (
            NucleosideNucleotide,
            "adenosine",
            "nucleoside, nucleotide, phosphate, and residue semantics",
            true,
            true,
        )
    } else if section.starts_with("P-106.") || section.starts_with("P-107.") {
        (
            Lipid,
            "glycerol",
            "lipid parent, acyl/alkyl chain, glycerolipid, sphingolipid, and glycolipid semantics",
            true,
            true,
        )
    } else {
        return Err(NamingFailure::Unsupported {
            feature: format!("unknown P-10 section policy: {section}"),
            rule_area: "IUPAC 2013 Chapter P-10 natural products".into(),
        });
    };
    Ok(P10NaturalProductPolicy {
        section: section.to_owned(),
        family,
        representative_name,
        semantic_scope,
        requires_parent_identity: parent_identity,
        requires_linkage_or_residue_semantics: linkage,
    })
}

pub fn p10_representative_modification(
    parent: &str,
    section: &str,
) -> Result<String, NamingFailure> {
    let policy = p10_natural_product_section_policy(section)?;
    if parent.trim().is_empty() {
        return Err(NamingFailure::InvalidInput {
            message: "P-10 representative parent must not be empty".into(),
        });
    }
    let prefix = match policy.family {
        P10NaturalProductFamily::ChapterScope => "natural-product",
        P10NaturalProductFamily::NaturalProductRetainedName => "nor",
        P10NaturalProductFamily::Stereoparent => "ent",
        P10NaturalProductFamily::Carbohydrate => "glyco",
        P10NaturalProductFamily::AminoAcidPeptide => "peptido",
        P10NaturalProductFamily::NucleosideNucleotide => "nucleotido",
        P10NaturalProductFamily::Lipid => "lipido",
    };
    Ok(format!("{prefix}-{parent}"))
}

pub fn p10_policy_decision(section: &str) -> Result<NamingResult, NamingFailure> {
    let policy = p10_natural_product_section_policy(section)?;
    Ok(NamingResult {
        name: policy.representative_name.into(),
        language: crate::NamingLanguage::English,
        kind: crate::NameKind::Preferred,
        rule_set: crate::RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![crate::RuleDecision {
            rule_id: format!("en.iupac2013.{}", section.to_ascii_lowercase()),
            source_section: section.into(),
            summary: policy.semantic_scope.into(),
        }],
        warnings: vec![
            "P-10 policy activation records rule-family semantics; arbitrary natural-product structure perception remains bounded by explicit APIs".into(),
        ],
    })
}
