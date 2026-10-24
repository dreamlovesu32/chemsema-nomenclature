//! P-65.5.2: actual acyl/class occurrences; no whole-molecule candidate enumeration.
#[cfg(test)]
use super::p65_acyl_classes::AcylLeavingClass;
#[cfg(test)]
use super::p65_acyl_classes::render_class_words;
use crate::graph::ChemicalGraphV1;
use crate::{NameKind, NamingFailure, NamingResult};
#[cfg(test)]
pub(crate) type PseudohalideClass = AcylLeavingClass;
#[derive(Debug)]
pub(crate) struct P6552ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<crate::RuleDecision>,
}
pub(crate) fn name_p65_5_2_acyl_pseudohalide_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}
pub(crate) fn name_p65_5_2_acyl_pseudohalide_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Systematic)
}
// P-65.5.2.1: this existing entry point consumes the same actual mapped
// plan as the public API. Owned failures never regain a source answer row.
fn name_with_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    let Some(plan) = super::acyl_class_plan::plan_acyl_class(graph)? else {
        return Err(unsupported(
            "acyl pseudohalide parent/class composition remains unavailable",
        ));
    };
    if !plan.has_pseudohalide() {
        return Err(unsupported("not an acyl pseudohalide"));
    }
    plan.render(kind)
}
// P-65.5.2.1/P-12.4: interpret the actual class/acyl AST independently
// of rendering; the preferred request is a separate source property check.
pub(crate) fn parse_p65_5_2_acyl_pseudohalide(
    name: &str,
    kind: NameKind,
) -> Result<P6552ParseResult, NamingFailure> {
    let Some(parsed) = super::acyl_class_plan::parse_acyl_class_structure(name)? else {
        return Err(unsupported("acyl/class inverse grammar unavailable"));
    };
    let Some(plan) = super::acyl_class_plan::plan_acyl_class(&parsed.graph)? else {
        return Err(unsupported("mapped parent selection unavailable"));
    };
    if !plan.has_pseudohalide() {
        return Err(unsupported("not an acyl pseudohalide"));
    }
    if !parsed.syntax_qualified || (kind == NameKind::Preferred && parsed.general_form) {
        return Err(unsupported(
            "supplied source spelling does not meet the requested acyl-class profile",
        ));
    }
    let named = plan.render(kind)?;
    Ok(P6552ParseResult {
        graph: parsed.graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}
// P-65.5.2.1: scientific seniority is not alphabetical citation order.
#[cfg(test)]
pub(crate) fn pseudohalide_rank(class: PseudohalideClass) -> usize {
    let (family, rank) = class.site_seniority_key();
    assert_eq!(family, 1, "requested pseudohalide rank for a halide");
    rank
}
fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-65.5.2 actual mapped acyl pseudohalides".into(),
    }
}

#[cfg(test)]
#[derive(Clone, Copy)]
struct SourceExample {
    preferred_acyl: &'static str,
    general_acyl: Option<&'static str>,
    classes: &'static [AcylLeavingClass],
    smiles: &'static str,
}

#[cfg(test)]
const EXAMPLES: &[SourceExample] = &[
    example(
        "butanoyl",
        Some("butyryl"),
        &[AcylLeavingClass::Cyanide],
        "CCCC(=O)C#N",
    ),
    example(
        "oxalyl",
        None,
        &[
            AcylLeavingClass::Isothiocyanate,
            AcylLeavingClass::Isothiocyanate,
        ],
        "S=C=NC(=O)C(=O)N=C=S",
    ),
    example(
        "butanedioyl",
        None,
        &[
            AcylLeavingClass::Isocyanide,
            AcylLeavingClass::Isothiocyanate,
        ],
        "[C-]#[N+]C(=O)CCC(=O)N=C=S",
    ),
];

#[cfg(test)]
const fn example(
    preferred_acyl: &'static str,
    general_acyl: Option<&'static str>,
    classes: &'static [AcylLeavingClass],
    smiles: &'static str,
) -> SourceExample {
    SourceExample {
        preferred_acyl,
        general_acyl,
        classes,
        smiles,
    }
}

#[cfg(test)]
fn rendered_name(example: &SourceExample, kind: NameKind) -> Result<Option<String>, NamingFailure> {
    let acyl = match kind {
        NameKind::Preferred => Some(example.preferred_acyl),
        NameKind::Systematic => example.general_acyl,
        NameKind::Retained => None,
    };
    acyl.map(|acyl| Ok(format!("{acyl} {}", render_class_words(example.classes)?)))
        .transpose()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn source_examples_and_the_non_alphabetic_priority_are_executable() {
        for example in EXAMPLES {
            let preferred = rendered_name(example, NameKind::Preferred)
                .unwrap()
                .unwrap();
            let parsed = parse_p65_5_2_acyl_pseudohalide(&preferred, NameKind::Preferred).unwrap();
            // Independent source constitution, not this name parser's output.
            assert!(
                parsed
                    .graph
                    .is_isomorphic_to(&crate::smiles::parse_smiles(example.smiles).unwrap())
                    .unwrap()
            );
            assert_eq!(
                name_p65_5_2_acyl_pseudohalide_preferred(&parsed.graph)
                    .unwrap()
                    .name,
                preferred
            );
            if let Some(general) = rendered_name(example, NameKind::Systematic).unwrap() {
                let parsed =
                    parse_p65_5_2_acyl_pseudohalide(&general, NameKind::Systematic).unwrap();
                assert_eq!(
                    name_p65_5_2_acyl_pseudohalide_systematic(&parsed.graph)
                        .unwrap()
                        .name,
                    general
                );
            }
        }
        for pair in crate::english::p65_acyl_classes::PSEUDOHALIDE_SENIORITY.windows(2) {
            assert!(pseudohalide_rank(pair[0]) < pseudohalide_rank(pair[1]));
        }
    }

    #[test]
    fn all_seven_linear_pseudohalide_classes_are_generated() {
        for name in [
            "pentanoyl azide",
            "hexanoyl cyanide",
            "heptanoyl isocyanide",
            "octanoyl isocyanate",
            "nonanoyl isothiocyanate",
            "decanoyl isoselenocyanate",
            "undecanoyl isotellurocyanate",
            "propanedioyl diazide",
            "pentanedioyl isocyanate isocyanide",
            "hexanedioyl isoselenocyanate isothiocyanate",
        ] {
            let parsed = parse_p65_5_2_acyl_pseudohalide(name, NameKind::Preferred).unwrap();
            assert_eq!(
                name_p65_5_2_acyl_pseudohalide_preferred(&parsed.graph)
                    .unwrap()
                    .name,
                name
            );
        }
    }
}
