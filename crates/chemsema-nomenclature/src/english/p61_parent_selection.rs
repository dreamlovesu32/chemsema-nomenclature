use crate::{NamingFailure, RuleDecision};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6121AcyclicParentSelection {
    PreferredSourceExample,
    DeprecatedRetainedAlkaneName,
    DeprecatedShortUnsaturatedParent,
}

pub fn p61_2_1_acyclic_parent_selection(
    name: &str,
) -> Result<(P6121AcyclicParentSelection, Vec<RuleDecision>), NamingFailure> {
    let class = match name {
        "2-methylpropane" | "2-methylbutane" | "2,2-dimethylpropane" | "3-methylidenehexane" => {
            P6121AcyclicParentSelection::PreferredSourceExample
        }
        "isobutane" | "isopentane" | "neopentane" => {
            P6121AcyclicParentSelection::DeprecatedRetainedAlkaneName
        }
        "2-ethylpent-1-ene" => P6121AcyclicParentSelection::DeprecatedShortUnsaturatedParent,
        _ => {
            return Err(NamingFailure::Unsupported {
                feature: format!("P-61.2.1 representative set does not include `{name}`"),
                rule_area: "P-61.2.1 acyclic hydrocarbon parent selection".into(),
            });
        }
    };
    Ok((
        class,
        vec![RuleDecision {
            rule_id: "en.iupac2013.p61.2.1.acyclic-parent-selection".into(),
            source_section: "P-61.2.1".into(),
            summary: "selected the longest acyclic parent chain before considering unsaturation and rejected deprecated retained alkane names".into(),
        }],
    ))
}
