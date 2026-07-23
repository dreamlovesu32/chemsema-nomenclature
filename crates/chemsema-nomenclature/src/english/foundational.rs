use crate::{NamingFailure, RuleDecision};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FoundationalRuleStatus {
    ImplementedPolicy,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FoundationalRuleFamily {
    Scope,
    NameCategory,
    NomenclatureOperation,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct FoundationalSectionRule {
    pub section: &'static str,
    pub title: &'static str,
    pub family: FoundationalRuleFamily,
    pub summary: &'static str,
    pub structure_to_name: bool,
    pub name_to_structure: bool,
    pub boundary: &'static str,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FoundationalRuleAtomPolicy {
    pub atom_id: String,
    pub section: &'static str,
    pub status: FoundationalRuleStatus,
    pub section_rule: FoundationalSectionRule,
    pub decision: RuleDecision,
}

pub const ENGLISH_FOUNDATIONAL_FIRST20_SECTIONS: &[FoundationalSectionRule] = &[
    section(
        "P-10",
        "Introduction",
        FoundationalRuleFamily::Scope,
        "Organic nomenclature is a versioned, source-bound rule system; unsupported domains must remain explicit rather than inferred from examples.",
        true,
        true,
        "introductory policy only; it does not name a molecule by itself",
    ),
    section(
        "P-11",
        "Scope of nomenclature for organic compounds",
        FoundationalRuleFamily::Scope,
        "The organic rule set has a defined chemical scope; objects outside that scope must be rejected or routed to another rule set.",
        true,
        true,
        "scope policy only; no graph transformation is implied",
    ),
    section(
        "P-12.1",
        "Preferred IUPAC Names",
        FoundationalRuleFamily::NameCategory,
        "Preferred IUPAC names are a distinct name category selected by the preferred-name rules.",
        true,
        true,
        "a preferred-name assertion is invalid unless a supporting rule selects that name",
    ),
    section(
        "P-12.2",
        "Preselected Names",
        FoundationalRuleFamily::NameCategory,
        "Preselected names are reserved names chosen before ordinary rule application.",
        true,
        true,
        "preselected-name status must not be inferred from a retained or systematic name",
    ),
    section(
        "P-12.3",
        "Retained Names",
        FoundationalRuleFamily::NameCategory,
        "Retained names are source-listed names whose acceptability is rule-set specific.",
        true,
        true,
        "a familiar/common name is unsupported unless the rule set retains it",
    ),
    section(
        "P-12.4",
        "Methodology",
        FoundationalRuleFamily::NameCategory,
        "Name construction must record the method and rule path that produced a selected name.",
        true,
        true,
        "methodology records do not replace executable naming rules",
    ),
    section(
        "P-13.1",
        "The Substitutive Operation",
        FoundationalRuleFamily::NomenclatureOperation,
        "Substitutive nomenclature expresses replacement of hydrogen atoms of a parent structure by atoms or groups.",
        true,
        true,
        "requires a recognized parent and substituent attachment; otherwise unsupported",
    ),
    section(
        "P-13.2",
        "The Replacement Operation",
        FoundationalRuleFamily::NomenclatureOperation,
        "Replacement nomenclature expresses replacement of skeletal atoms or groups by other atoms or groups while preserving the parent framework relationship.",
        true,
        true,
        "replacement must be chemically located and source-authorized",
    ),
    section(
        "P-13.3.1",
        "By an additive prefix",
        FoundationalRuleFamily::NomenclatureOperation,
        "Additive prefix rules express addition to a parent by a prefix construction.",
        true,
        true,
        "prefix addition is not a generic string prepend operation",
    ),
    section(
        "P-13.3.2",
        "By an additive suffix",
        FoundationalRuleFamily::NomenclatureOperation,
        "Additive suffix rules express addition to a parent by a suffix construction.",
        true,
        true,
        "suffix addition requires a rule-authorized suffix domain",
    ),
    section(
        "P-13.3.3",
        "By a separate word",
        FoundationalRuleFamily::NomenclatureOperation,
        "Some additive operations are expressed by a separate word rather than affix morphology.",
        true,
        true,
        "separate-word output must be selected by a specific additive rule",
    ),
    section(
        "P-13.4.1",
        "By a suffix",
        FoundationalRuleFamily::NomenclatureOperation,
        "Subtractive operations may be expressed through suffix changes.",
        true,
        true,
        "the removed atom or group must be source-authorized for suffix expression",
    ),
    section(
        "P-13.4.2",
        "By a change in ending",
        FoundationalRuleFamily::NomenclatureOperation,
        "Subtractive operations may be expressed by changing a parent ending.",
        true,
        true,
        "ending changes are morphology rules, not arbitrary spelling edits",
    ),
    section(
        "P-13.4.3",
        "By the prefixes dehydro and nor",
        FoundationalRuleFamily::NomenclatureOperation,
        "Subtractive operations may use dehydro/nor-style prefixes where the source rules define their meaning.",
        true,
        true,
        "these prefixes require a concrete loss/removal semantics",
    ),
    section(
        "P-13.5.1",
        "By placing a multiplicative prefix bi, ter, quater, etc.",
        FoundationalRuleFamily::NomenclatureOperation,
        "Conjunctive naming may connect identical or related components with multiplicative prefixes.",
        true,
        true,
        "multiplicative joining must not be reduced to lexical duplication",
    ),
    section(
        "P-13.5.2",
        "By juxtaposition of component names (conjunctive nomenclature)",
        FoundationalRuleFamily::NomenclatureOperation,
        "Conjunctive nomenclature may form names by juxtaposing component names.",
        true,
        true,
        "component juxtaposition requires a supported connection rule",
    ),
    section(
        "P-13.5.3",
        "Ring formation",
        FoundationalRuleFamily::NomenclatureOperation,
        "Conjunctive operations may create a ring by forming a new bond between components.",
        true,
        true,
        "ring formation requires graph evidence for the new bond",
    ),
    section(
        "P-13.6",
        "The Multiplicative Operation",
        FoundationalRuleFamily::NomenclatureOperation,
        "Multiplicative nomenclature names assemblies of repeated identical units using multiplicative rules.",
        true,
        true,
        "repeated units must be equivalent under the rule, not merely textually similar",
    ),
    section(
        "P-13.7",
        "The Fusion Operation",
        FoundationalRuleFamily::NomenclatureOperation,
        "Fusion nomenclature expresses fused ring systems through source-defined fusion operations.",
        true,
        true,
        "fusion requires shared ring atoms/bonds in the graph",
    ),
    section(
        "P-13.8.1",
        "By the prefixes de and des",
        FoundationalRuleFamily::NomenclatureOperation,
        "Detachment operations may be expressed with de/des-style prefixes where the rule defines removal from a parent.",
        true,
        true,
        "de/des prefixes require a supported detachment target",
    ),
];

const fn section(
    section: &'static str,
    title: &'static str,
    family: FoundationalRuleFamily,
    summary: &'static str,
    structure_to_name: bool,
    name_to_structure: bool,
    boundary: &'static str,
) -> FoundationalSectionRule {
    FoundationalSectionRule {
        section,
        title,
        family,
        summary,
        structure_to_name,
        name_to_structure,
        boundary,
    }
}

pub fn english_foundational_first20_sections() -> &'static [FoundationalSectionRule] {
    ENGLISH_FOUNDATIONAL_FIRST20_SECTIONS
}

pub fn english_foundational_rule_for_section(
    section_id: &str,
) -> Result<FoundationalSectionRule, NamingFailure> {
    ENGLISH_FOUNDATIONAL_FIRST20_SECTIONS
        .iter()
        .copied()
        .find(|rule| rule.section == section_id)
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: format!("English foundational section {section_id}"),
            rule_area: "Blue Book first-20 foundational section registry".to_string(),
        })
}

pub fn english_foundational_rule_atom_policy(
    section_id: &str,
    atom_id: &str,
) -> Result<FoundationalRuleAtomPolicy, NamingFailure> {
    let section_rule = english_foundational_rule_for_section(section_id)?;
    let expected_prefix = format!(
        "{}_",
        section_id.to_ascii_lowercase().replace(['-', '.'], "_")
    );
    if !atom_id.starts_with(&expected_prefix) {
        return Err(NamingFailure::InvalidInput {
            message: format!("rule atom {atom_id} is not in section {section_id}"),
        });
    }
    Ok(FoundationalRuleAtomPolicy {
        atom_id: atom_id.to_string(),
        section: section_rule.section,
        status: FoundationalRuleStatus::ImplementedPolicy,
        section_rule,
        decision: RuleDecision {
            rule_id: format!("en.iupac2013.{atom_id}"),
            source_section: section_rule.section.to_string(),
            summary: section_rule.summary.to_string(),
        },
    })
}
