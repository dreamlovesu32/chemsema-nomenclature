//! P-65.5.1 acyl halides formed from suffix acids.

use crate::graph::ChemicalGraphV1;
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

use super::p65_acyl_classes::{
    AcylLeavingClass, linear_diacyl_name, linear_monoacyl_name, parse_class_words,
    parse_linear_diacyl_name, parse_linear_monoacyl_name, render_class_words,
};

#[derive(Debug)]
pub(crate) struct P6551ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

#[derive(Clone, Copy)]
struct SourceExample {
    preferred_acyl: &'static str,
    general_acyl: Option<&'static str>,
    classes: &'static [AcylLeavingClass],
    smiles: &'static str,
}

// P-65.5.1, PDF pp. 608-609. Each string encodes the displayed constitution;
// naming never queries an external name/structure registry.
const EXAMPLES: &[SourceExample] = &[
    example(
        "cyclohexanecarboximidoyl",
        None,
        &[AcylLeavingClass::Chloride],
        "C1CCCCC1C(=N)Cl",
    ),
    example(
        "benzenesulfinyl",
        None,
        &[AcylLeavingClass::Chloride],
        "c1ccccc1S(=O)Cl",
    ),
    example(
        "cyclohexanecarbothioyl",
        None,
        &[AcylLeavingClass::Chloride],
        "C1CCCCC1C(=S)Cl",
    ),
    example(
        "benzeneseleninyl",
        None,
        &[AcylLeavingClass::Chloride],
        "c1ccccc1[Se](=O)Cl",
    ),
    example(
        "benzene-1,4-dicarbonyl",
        Some("terephthaloyl"),
        &[AcylLeavingClass::Chloride, AcylLeavingClass::Chloride],
        "O=C(Cl)c1ccc(C(=O)Cl)cc1",
    ),
    example(
        "ethane-1,2-disulfonyl",
        None,
        &[AcylLeavingClass::Bromide, AcylLeavingClass::Bromide],
        "BrS(=O)(=O)CCS(=O)(=O)Br",
    ),
    example(
        "oxamoyl",
        None,
        &[AcylLeavingClass::Bromide],
        "NC(=O)C(=O)Br",
    ),
];

#[cfg(test)]
const MIGRATED_EXAMPLES: &[SourceExample] = &[
    example("acetyl", None, &[AcylLeavingClass::Chloride], "CC(=O)Cl"),
    example("formyl", None, &[AcylLeavingClass::Bromide], "O=CBr"),
    example(
        "hexanoyl",
        None,
        &[AcylLeavingClass::Fluoride],
        "CCCCCC(=O)F",
    ),
    example(
        "propanedioyl",
        Some("malonyl"),
        &[AcylLeavingClass::Chloride, AcylLeavingClass::Chloride],
        "ClC(=O)CC(=O)Cl",
    ),
    example(
        "oxalyl",
        Some("ethanedioyl"),
        &[AcylLeavingClass::Chloride, AcylLeavingClass::Chloride],
        "ClC(=O)C(=O)Cl",
    ),
    example(
        "butanedioyl",
        Some("succinyl"),
        &[AcylLeavingClass::Bromide, AcylLeavingClass::Chloride],
        "BrC(=O)CCC(=O)Cl",
    ),
];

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

fn rendered_name(example: &SourceExample, kind: NameKind) -> Result<Option<String>, NamingFailure> {
    let acyl = match kind {
        NameKind::Preferred => Some(example.preferred_acyl),
        NameKind::Systematic => example.general_acyl,
        NameKind::Retained => None,
    };
    acyl.map(|acyl| Ok(format!("{acyl} {}", render_class_words(example.classes)?)))
        .transpose()
}

pub(crate) fn name_p65_5_1_acyl_halide_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p65_5_1_acyl_halide_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Systematic)
}

fn name_with_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    // P-65.5.1: actual class and parent plans replace complete candidate enumeration.
    if let Some(plan) = super::acyl_class_plan::plan_acyl_class(graph)? {
        if !plan.has_pseudohalide() {
            return plan.render(kind);
        }
    }
    for example in EXAMPLES {
        let selected = rendered_name(example, kind)?;
        let Some(name) = selected else { continue };
        if graph
            .is_isomorphic_to(&source_graph(example)?)
            .map_err(invalid)?
        {
            return Ok(result(&name, kind));
        }
    }
    Err(unsupported("graph is not a reviewed P-65.5.1 acyl halide"))
}

pub(crate) fn parse_p65_5_1_acyl_halide(
    name: &str,
    kind: NameKind,
) -> Result<P6551ParseResult, NamingFailure> {
    // P-65.5.1/P-12.4: independently interpreted source AST precedes
    // optional rendering and any remaining unmigrated source cases.
    if let Some(parsed) = super::acyl_class_plan::parse_acyl_class_structure(name)? {
        if let Some(plan) = super::acyl_class_plan::plan_acyl_class(&parsed.graph)? {
            if !plan.has_pseudohalide() {
                if !parsed.syntax_qualified || (kind == NameKind::Preferred && parsed.general_form)
                {
                    return Err(unsupported(
                        "source spelling does not satisfy requested acyl-class profile",
                    ));
                }
                let named = plan.render(kind)?;
                return Ok(P6551ParseResult {
                    graph: parsed.graph,
                    canonical_name: named.name,
                    decisions: named.decisions,
                });
            }
        }
    }
    if kind == NameKind::Preferred {
        if let Some((acid_carbons, classes)) = parse_generated_acyl_halide_name(name)? {
            let graph = match classes.as_slice() {
                [class] => linear_monoacyl_halide_graph(acid_carbons, *class)?,
                [left, right] => linear_diacyl_halide_graph(acid_carbons, *left, *right)?,
                _ => {
                    return Err(unsupported(
                        "generated acyl halide requires one or two classes",
                    ));
                }
            };
            let canonical_name = match classes.as_slice() {
                [class] => linear_monoacyl_halide_name(acid_carbons, *class)?,
                [left, right] => linear_diacyl_halide_name(acid_carbons, *left, *right)?,
                _ => unreachable!(),
            };
            let named = result(&canonical_name, kind);
            return Ok(P6551ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
            });
        }
    }
    let example = EXAMPLES
        .iter()
        .find(|example| rendered_name(example, kind).ok().flatten().as_deref() == Some(name))
        .ok_or_else(|| unsupported("name is not a reviewed P-65.5.1 acyl halide"))?;
    let graph = source_graph(example)?;
    let named = name_with_kind(&graph, kind)?;
    Ok(P6551ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

fn halogen_smiles(class: AcylLeavingClass) -> Result<&'static str, NamingFailure> {
    match class {
        AcylLeavingClass::Fluoride => Ok("F"),
        AcylLeavingClass::Chloride => Ok("Cl"),
        AcylLeavingClass::Bromide => Ok("Br"),
        AcylLeavingClass::Iodide => Ok("I"),
        _ => Err(invalid("P-65.5.1 generated family accepts halides only")),
    }
}

fn linear_monoacyl_halide_name(
    acid_carbons: usize,
    class: AcylLeavingClass,
) -> Result<String, NamingFailure> {
    Ok(format!(
        "{} {}",
        linear_monoacyl_name(acid_carbons)?,
        render_class_words(&[class])?
    ))
}

fn linear_diacyl_halide_name(
    acid_carbons: usize,
    left: AcylLeavingClass,
    right: AcylLeavingClass,
) -> Result<String, NamingFailure> {
    Ok(format!(
        "{} {}",
        linear_diacyl_name(acid_carbons)?,
        render_class_words(&[left, right])?
    ))
}

fn parse_generated_acyl_halide_name(
    name: &str,
) -> Result<Option<(usize, Vec<AcylLeavingClass>)>, NamingFailure> {
    let Some((acyl, words)) = name.split_once(' ') else {
        return Ok(None);
    };
    let classes = match parse_class_words(words) {
        Ok(classes) if classes.iter().all(|class| class.is_halide()) => classes,
        Ok(_) | Err(_) => return Ok(None),
    };
    let acid_carbons = match classes.len() {
        1 => parse_linear_monoacyl_name(acyl),
        2 => parse_linear_diacyl_name(acyl),
        _ => None,
    };
    Ok(acid_carbons.map(|carbons| (carbons, classes)))
}

fn linear_monoacyl_halide_graph(
    acid_carbons: usize,
    class: AcylLeavingClass,
) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-65.5.1: replace the sole suffix-acid hydroxy group by the typed
    // halogen without changing the acyl group.
    crate::smiles::parse_smiles(&format!(
        "{}(=O){}",
        "C".repeat(acid_carbons),
        halogen_smiles(class)?
    ))
    .map_err(invalid)
}

fn linear_diacyl_halide_graph(
    acid_carbons: usize,
    left: AcylLeavingClass,
    right: AcylLeavingClass,
) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-65.5.1: every suffix-acid OH is replaced. The unbranched dicarboxylic
    // parent is end-symmetric, while the two class words are independently
    // sorted alphabetically by Table 6.3.
    crate::smiles::parse_smiles(&format!(
        "{}C(=O){}C(=O){}",
        halogen_smiles(left)?,
        "C".repeat(acid_carbons - 2),
        halogen_smiles(right)?
    ))
    .map_err(invalid)
}

fn source_graph(example: &SourceExample) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(example.smiles).map_err(invalid)
}

fn result(name: &str, kind: NameKind) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p65.5.1.all-suffix-hydroxy-replacement".into(),
                source_section: "P-65.5.1/P-65.1.7".into(),
                summary: "replaced every hydroxy group of the principal suffix acid group by halogen and cited the unchanged acyl-group name before the separate halide class word".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p65.5.1.halide-order-and-multiplicity".into(),
                source_section: "P-65.5.1/Table 6.3".into(),
                summary: "ordered different halide class words alphabetically and applied a multiplicative prefix when the same class occurred more than once".into(),
            },
        ],
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-65.5.1 acyl halides from suffix acids".into(),
    }
}

fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_displayed_acyl_halide_is_graph_backed_in_each_printed_kind() {
        for example in EXAMPLES.iter().chain(MIGRATED_EXAMPLES) {
            let preferred = rendered_name(example, NameKind::Preferred)
                .unwrap()
                .unwrap();
            let parsed = parse_p65_5_1_acyl_halide(&preferred, NameKind::Preferred).unwrap();
            assert_eq!(
                name_p65_5_1_acyl_halide_preferred(&parsed.graph)
                    .unwrap()
                    .name,
                preferred
            );
            if let Some(general) = rendered_name(example, NameKind::Systematic).unwrap() {
                let parsed = parse_p65_5_1_acyl_halide(&general, NameKind::Systematic).unwrap();
                assert_eq!(
                    name_p65_5_1_acyl_halide_systematic(&parsed.graph)
                        .unwrap()
                        .name,
                    general
                );
            }
        }
    }

    #[test]
    fn linear_mono_and_diacid_halides_are_generated() {
        for name in [
            "pentanoyl iodide",
            "decanoyl bromide",
            "propanedioyl difluoride",
            "pentanedioyl bromide iodide",
            "hexanedioyl chloride fluoride",
        ] {
            let parsed = parse_p65_5_1_acyl_halide(name, NameKind::Preferred).unwrap();
            assert_eq!(
                name_p65_5_1_acyl_halide_preferred(&parsed.graph)
                    .unwrap()
                    .name,
                name
            );
        }
    }

    #[test]
    fn class_word_order_is_canonical() {
        assert!(
            parse_p65_5_1_acyl_halide("hexanedioyl fluoride chloride", NameKind::Preferred)
                .is_err()
        );
    }
}
