//! Typed Blue Book appendix inventories consumed by rule audits.

use crate::NamingFailure;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AppendixRuleFamily {
    ElementSeniorityAndSkeletalReplacement,
    DetachablePrefixes,
    NaturalProductParentStructures,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AppendixTablePolicy {
    pub appendix: String,
    pub family: AppendixRuleFamily,
    pub representative_entry: &'static str,
    pub consuming_rule_area: &'static str,
    pub preserves_ordered_inventory: bool,
}

pub fn appendix_table_policy(appendix: &str) -> Result<AppendixTablePolicy, NamingFailure> {
    use AppendixRuleFamily::*;
    let (family, representative_entry, consuming_rule_area) = match appendix {
        "A-1" => (
            ElementSeniorityAndSkeletalReplacement,
            "O > S > Se > Te skeletal replacement seniority slice",
            "seniority and skeletal replacement rule families",
        ),
        "A-2" => (
            DetachablePrefixes,
            "cyclo / homo / nor detachable prefix inventory slice",
            "detachable prefix and natural-product modification rule families",
        ),
        "A-3" => (
            NaturalProductParentStructures,
            "alkaloid, steroid, terpenoid, and related parent structure inventory slice",
            "P-10 natural-product parent and retained-name rule families",
        ),
        _ => {
            return Err(NamingFailure::Unsupported {
                feature: format!("unknown Blue Book appendix policy: {appendix}"),
                rule_area: "IUPAC 2013 appendices".into(),
            });
        }
    };
    Ok(AppendixTablePolicy {
        appendix: appendix.to_owned(),
        family,
        representative_entry,
        consuming_rule_area,
        preserves_ordered_inventory: true,
    })
}
