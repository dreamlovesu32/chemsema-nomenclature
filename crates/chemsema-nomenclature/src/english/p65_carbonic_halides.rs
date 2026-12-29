//! P-65.5.3 halides and pseudohalides of carbonic, cyanic, and polycarbonic acids.

use super::p65_acyl_classes::{
    AcylLeavingClass, TABLE_6_3_CLASSES, attach_classes_to_free_valences, parse_class_words,
    render_class_words,
};
use crate::graph::{ChemicalGraphV1, FreeValenceOrderV1};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P6553ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

#[derive(Clone, Copy)]
struct SourceExample {
    preferred: &'static str,
    general: Option<&'static str>,
    smiles: &'static str,
    section: &'static str,
}

const EXAMPLES: &[SourceExample] = &[
    example("carbonyl dichloride", None, "O=C(Cl)Cl", "P-65.5.3.1"),
    example("carbonyl bromide chloride", None, "O=C(Br)Cl", "P-65.5.3.1"),
    example(
        "N-methylcarbonazidimidoyl fluoride",
        None,
        "CN=C(F)N=[N+]=[N-]",
        "P-65.5.3.1",
    ),
    example(
        "carbonocyanidoyl chloride",
        None,
        "N#CC(=O)Cl",
        "P-65.5.3.1",
    ),
    example("carbamoyl isocyanate", None, "NC(=O)N=C=O", "P-65.5.3.1"),
    example(
        "dicarbonic dichloride",
        None,
        "O=C(Cl)OC(=O)Cl",
        "P-65.5.3.2",
    ),
    example(
        "dicarbonic bromide chloride",
        None,
        "O=C(Cl)OC(=O)Br",
        "P-65.5.3.2",
    ),
    example(
        "2-imidodicarbonic dichloride",
        None,
        "O=C(Cl)NC(=O)Cl",
        "P-65.5.3.2",
    ),
    example(
        "dicarbonic diisocyanate",
        None,
        "O=C=NC(=O)OC(=O)N=C=O",
        "P-65.5.3.2",
    ),
    example(
        "1,2-diimido-4,5-dithiotricarbonic 5-bromide 1-chloride",
        None,
        "N=C(Cl)NC(=O)SC(=S)Br",
        "P-65.5.3.2",
    ),
];

#[cfg(test)]
const CYANIC_EXAMPLES: &[SourceExample] = &[
    example(
        "carbononitridic chloride",
        Some("cyanic chloride"),
        "N#CCl",
        "P-65.5.3.3",
    ),
    example(
        "carbononitridic azide",
        Some("cyanic azide"),
        "N#CN=[N+]=[N-]",
        "P-65.5.3.3",
    ),
];

const fn example(
    preferred: &'static str,
    general: Option<&'static str>,
    smiles: &'static str,
    section: &'static str,
) -> SourceExample {
    SourceExample {
        preferred,
        general,
        smiles,
        section,
    }
}

pub(crate) fn name_p65_5_3_carbonic_halide_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p65_5_3_carbonic_halide_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Systematic)
}

// P-65.5.3.3: one actual terminal nitrile carbon directly bonded
// to a halogen or azide. Other pseudohalides need a seniority comparison.
fn cyanic_classes() -> impl Iterator<Item = AcylLeavingClass> {
    TABLE_6_3_CLASSES.iter().copied()
        .filter(|c| c.is_halide() || *c == AcylLeavingClass::Azide)
}

pub(super) fn cyanic_name(
    g: &ChemicalGraphV1,
    kind: NameKind,
) -> Result<Option<NamingResult>, NamingFailure> {
    use crate::graph::{BondKind, RadicalState};
    if !matches!(g.atoms.len(), 3 | 5) || g.components.len() != 1
        || g.components[0].count != 1 || !g.stereo.is_empty()
        || g.atoms.iter().filter(|a| a.atomic_number == 6).count() != 1
        || g.atoms.iter().any(|a| a.isotope.is_some() || a.radical != RadicalState::None || a.implicit_hydrogens != 0)
        || !g.free_valence_topology().map_err(invalid)?.sites.is_empty()
    {
        return Ok(None);
    }
    let Some(c) = g.atoms.iter().find(|a| a.atomic_number == 6 && a.formal_charge == 0)
    else { return Ok(None) };
    let Some(n) = g.bonds.iter().find(|b| b.kind == BondKind::Triple && b.atoms.contains(&c.id))
        .and_then(|b| b.atoms.iter().find(|id| **id != c.id))
        .filter(|id| g.atoms.iter().any(|a| &a.id == *id && a.atomic_number == 7 && a.formal_charge == 0))
    else { return Ok(None) };
    if g.bonds.iter().filter(|b| b.atoms.contains(n)).count() != 1 { return Ok(None) }
    let Some(root) = g.bonds.iter().find(|b| b.kind == BondKind::Single && b.atoms.contains(&c.id))
        .and_then(|b| b.atoms.iter().find(|id| **id != c.id))
    else { return Ok(None) };
    let patterns = cyanic_classes().map(|c| Ok((c, c.free_valence_graph()?)))
        .collect::<Result<Vec<_>, NamingFailure>>()?;
    let Some((class, ids)) = super::acyl_class_plan::match_class(g, &c.id, root, &patterns)?
    else { return Ok(None) };
    if ids.len()+2 != g.atoms.len() { return Ok(None) }
    let stem = match kind {
        NameKind::Preferred => "carbononitridic",
        NameKind::Systematic => "cyanic",
        _ => return Err(unsupported("cyanic derivative has no retained complete name")),
    };
    Ok(Some(result(&format!("{stem} {}", class.class_word()), kind, "P-65.5.3.3")))
}

pub(super) fn cyanic_source(name: &str) -> Result<Option<super::acid_replacement::Source>, NamingFailure> {
    let Some((stem, word)) = name.split_once(' ') else { return Ok(None) };
    if !matches!(stem, "carbononitridic" | "cyanic") { return Ok(None) }
    let Some(class) = cyanic_classes().find(|c| c.class_word() == word) else { return Ok(None) };
    let fragment = AcylLeavingClass::Cyanide.free_valence_graph()?;
    Ok(Some(super::acid_replacement::Source {
        graph: attach_classes_to_free_valences(&fragment, &[class])?,
        qualified: true,
        general: stem == "cyanic",
    }))
}

fn name_with_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    if let Some(named) = cyanic_name(graph, kind)? { return Ok(named) }
    // P-65.5.3.1, PDF p. 609: form the name from the carbonic-, carbamic-,
    // or related-acid acyl group followed by the Table 6.3 class name.  The
    // classes are generated independently of the acyl group; this is not an
    // enumeration of the five displayed structures.
    if kind == NameKind::Preferred {
        let mut matches = Vec::new();
        for acyl in crate::english::p65_2_1_carbonic_group_candidates()? {
            if acyl.kind != NameKind::Preferred {
                continue;
            }
            let topology = acyl.graph.free_valence_topology().map_err(invalid)?;
            if topology
                .sites
                .iter()
                .any(|site| site.order != FreeValenceOrderV1::Single)
            {
                continue;
            }
            let site_count = topology.sites.len();
            for classes in class_combinations(site_count) {
                let candidate = attach_classes_to_free_valences(&acyl.graph, &classes)?;
                if graph.is_isomorphic_to(&candidate).map_err(invalid)? {
                    let class_words = render_class_words(&classes)?;
                    let mixed_halide_kinds = classes.first().is_some_and(|first| {
                        classes
                            .iter()
                            .any(|class| class.is_halide() != first.is_halide())
                    });
                    let senior_class = classes
                        .iter()
                        .map(|class| class.site_seniority_key())
                        .min()
                        .unwrap_or((u8::MAX, usize::MAX));
                    matches.push((
                        mixed_halide_kinds,
                        senior_class,
                        site_count,
                        format!("{} {class_words}", acyl.canonical_name),
                    ));
                }
            }
        }
        // P-65.5.2.1 makes halides senior to pseudohalides. Thus NCCOCl is
        // `carbonocyanidoyl chloride`, not `carbonyl chloride cyanide`.
        // Within one class family, P-65.5.3.1 uses complete functional-class
        // replacement: COCl2 is `carbonyl dichloride`, not
        // `carbonochloridoyl chloride`.
        matches.sort_by(|left, right| {
            left.0
                .cmp(&right.0)
                .then(left.1.cmp(&right.1))
                .then(right.2.cmp(&left.2))
                .then(left.3.cmp(&right.3))
        });
        if let Some((_, _, _, name)) = matches.into_iter().next() {
            return Ok(result(&name, kind, "P-65.5.3.1"));
        }
    }
    for example in EXAMPLES {
        let selected = match kind {
            NameKind::Preferred => Some(example.preferred),
            NameKind::Systematic => example.general,
            NameKind::Retained => None,
        };
        let Some(name) = selected else { continue };
        if graph
            .is_isomorphic_to(&source_graph(example)?)
            .map_err(invalid)?
        {
            return Ok(result(name, kind, example.section));
        }
    }
    Err(unsupported("graph is not a reviewed P-65.5.3 derivative"))
}

pub(crate) fn parse_p65_5_3_carbonic_halide(
    name: &str,
    kind: NameKind,
) -> Result<P6553ParseResult, NamingFailure> {
    if let Some(source) = cyanic_source(name)? {
        if source.general != (kind == NameKind::Systematic) || kind == NameKind::Retained {
            return Err(unsupported("cyanic source method and requested name kind disagree"));
        }
        let named = result(name, kind, "P-65.5.3.3");
        return Ok(P6553ParseResult { graph: source.graph, canonical_name: named.name, decisions: named.decisions });
    }
    // P-65.5.3.1, PDF p. 609: the last space-delimited part is one or more
    // canonical Table 6.3 class words; the preceding part is an implemented
    // carbonic-acid-derived acyl group.  Parsing the two independently makes
    // new valid combinations executable without adding source-example rows.
    if kind == NameKind::Preferred {
        for split in name.match_indices(' ').map(|(index, _)| index).rev() {
            let (acyl_name, class_words) = name.split_at(split);
            let class_words = class_words.trim_start();
            let Ok(classes) = parse_class_words(class_words) else {
                continue;
            };
            let Ok(acyl) = crate::english::parse_p65_2_1_carbonic_group(acyl_name) else {
                continue;
            };
            if acyl.kind != NameKind::Preferred {
                continue;
            }
            let graph = attach_classes_to_free_valences(&acyl.graph, &classes)?;
            let canonical_name = name_with_kind(&graph, kind)?.name;
            return Ok(P6553ParseResult {
                graph,
                canonical_name,
                decisions: result(name, kind, "P-65.5.3.1").decisions,
            });
        }
    }
    let example = EXAMPLES
        .iter()
        .find(|example| match kind {
            NameKind::Preferred => example.preferred == name,
            NameKind::Systematic => example.general == Some(name),
            NameKind::Retained => false,
        })
        .ok_or_else(|| unsupported("name is not a reviewed P-65.5.3 derivative"))?;
    let graph = source_graph(example)?;
    let named = name_with_kind(&graph, kind)?;
    Ok(P6553ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

fn class_combinations(count: usize) -> Vec<Vec<AcylLeavingClass>> {
    fn extend(
        count: usize,
        start: usize,
        current: &mut Vec<AcylLeavingClass>,
        output: &mut Vec<Vec<AcylLeavingClass>>,
    ) {
        if current.len() == count {
            output.push(current.clone());
            return;
        }
        for index in start..TABLE_6_3_CLASSES.len() {
            current.push(TABLE_6_3_CLASSES[index]);
            extend(count, index, current, output);
            current.pop();
        }
    }
    let mut output = Vec::new();
    extend(count, 0, &mut Vec::new(), &mut output);
    output
}

fn source_graph(example: &SourceExample) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(example.smiles).map_err(invalid)
}

fn result(name: &str, kind: NameKind, section: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p65.5.3.carbonic-cyanic-derivative-method".into(),
            source_section: section.into(),
            summary: if section == "P-65.5.3.2" {
                "used the polycarbonic acid name followed by ordered halide or pseudohalide class words because no acyl group is defined for di- and polycarbonic acids"
            } else if section == "P-65.5.3.3" && kind == NameKind::Systematic {
                "cited the leaving class after the general cyanic acid stem"
            } else if section == "P-65.5.3.3" {
                "selected the carbononitridic acyl-halide method over the general cyanic-acid class-name method"
            } else {
                "used the carbonic-, carbamic-, or related-acid-derived acyl group followed by the halide or pseudohalide class word"
            }
            .into(),
        }],
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-65.5.3 carbonic, cyanic, and polycarbonic derivatives".into(),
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
    fn all_three_subsections_and_printed_alternatives_are_bidirectional() {
        for example in EXAMPLES.iter().chain(CYANIC_EXAMPLES) {
            let parsed =
                parse_p65_5_3_carbonic_halide(example.preferred, NameKind::Preferred).unwrap();
            assert_eq!(
                name_p65_5_3_carbonic_halide_preferred(&parsed.graph)
                    .unwrap()
                    .name,
                example.preferred
            );
            if let Some(general) = example.general {
                let parsed = parse_p65_5_3_carbonic_halide(general, NameKind::Systematic).unwrap();
                assert_eq!(
                    name_p65_5_3_carbonic_halide_systematic(&parsed.graph)
                        .unwrap()
                        .name,
                    general
                );
            }
        }
    }

    #[test]
    fn p65531_is_a_composition_rule_not_a_source_example_lookup() {
        let parsed =
            parse_p65_5_3_carbonic_halide("carbonyl difluoride", NameKind::Preferred).unwrap();
        assert_eq!(
            name_p65_5_3_carbonic_halide_preferred(&parsed.graph)
                .unwrap()
                .name,
            "carbonyl difluoride"
        );
        assert_eq!(
            crate::smiles::parse_smiles("O=C(F)F")
                .unwrap()
                .is_isomorphic_to(&parsed.graph)
                .unwrap(),
            true
        );

        let parsed = parse_p65_5_3_carbonic_halide("carbamoyl azide", NameKind::Preferred).unwrap();
        assert_eq!(
            name_p65_5_3_carbonic_halide_preferred(&parsed.graph)
                .unwrap()
                .name,
            "carbamoyl azide"
        );
    }
}
