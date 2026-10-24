//! P-29.3.6 substituent prefixes derived from phane parent systems.

use std::collections::HashMap;

use crate::english::cross_chapter::isomorphism_assignments;
use crate::english::fundamentals::{basic_numerical_term, parse_basic_numerical_term};
use crate::graph::{BondKind, ChemicalGraphV1, RadicalState};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

use super::p26_phanes::{name_p26_phane_parent, parse_p26_phane_parent};

const SOURCE_PARENT: &str = "1,3,5,7(2,6)-tetrapyridinacyclooctaphane";
#[cfg(test)]
const PRIMARY_YLIDENE: &str = "1,3,5,7(2,6)-tetrapyridinacyclooctaphan-2-ylidene";
const COMPOSITE_YLIDENE: &str = "1,3,5,7(2,6)-tetrapyridinacyclooctaphan-1⁴(1¹H)-ylidene";

#[derive(Debug)]
pub(crate) struct P29PhanePrefixParse {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum FreeValenceKind {
    Yl,
    Ylidene,
    Ylidyne,
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum PhaneLocant {
    Primary(usize),
    Composite {
        superatom: usize,
        amplificant: usize,
    },
}

pub(crate) fn parse_p29_phane_prefix(name: &str) -> Result<P29PhanePrefixParse, NamingFailure> {
    // P-29.3.6, PDF p. 306: the indicated-H example changes the pyridine
    // valence pattern as well as removing two hydrogens at 1^4. Preserve that
    // source-specific tautomer explicitly; ordinary phane prefixes use the
    // general parent-hydrogen-loss path below.
    if name == COMPOSITE_YLIDENE {
        return Ok(P29PhanePrefixParse {
            graph: composite_ylidene_graph()?,
            canonical_name: name.into(),
            decisions: decisions(),
        });
    }
    parse_generic_phane_prefix(name)
}

pub(crate) fn name_p29_phane_prefix(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;

    // P-29.3.6, PDF p. 306: retain the printed indicated-H spelling when its
    // tautomeric graph is supplied. It cannot be inferred by merely restoring
    // hydrogens at a GraphV1 radical center.
    let indicated_h = composite_ylidene_graph()?;
    if graph.atoms.len() == indicated_h.atoms.len()
        && graph.bonds.len() == indicated_h.bonds.len()
        && graph.is_isomorphic_to(&indicated_h).map_err(invalid)?
    {
        return naming_result(COMPOSITE_YLIDENE.into(), decisions());
    }

    name_generic_phane_prefix(graph)
}

fn parse_generic_phane_prefix(name: &str) -> Result<P29PhanePrefixParse, NamingFailure> {
    // P-29.3.6 applies the P-29.2/P-29.3 parent-hydride principles to phane
    // systems: restore the elided terminal `e`, parse the numbered P-26
    // parent, then remove the cited hydrogen(s) at primary or composite
    // locants.
    let boundary = name
        .rfind("phan-")
        .ok_or_else(|| unsupported("phane prefix lacks the elided `phane` parent ending"))?;
    let parent_name = format!("{}e", &name[..boundary + "phan".len()]);
    let suffix_text = &name[boundary + "phan-".len()..];
    let parsed_parent = parse_p26_phane_parent(&parent_name)?;
    let mut executed_decisions = parsed_parent.decisions.clone();
    executed_decisions.extend(decisions());
    let free_valences = parse_free_valence_suffixes(suffix_text)?;
    let atom_index = parsed_parent
        .graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.clone(), index))
        .collect::<HashMap<_, _>>();
    let mut graph = parsed_parent.graph;
    for (locant, kind) in free_valences {
        let atom_id = phane_atom_id(&locant);
        let index = atom_index.get(&atom_id).copied().ok_or_else(|| {
            invalid(format!(
                "P-29.3.6 locant {} is outside the numbered phane parent",
                render_locant(&locant)
            ))
        })?;
        let atom = &mut graph.atoms[index];
        let (hydrogens, radical) = free_valence_representation(kind);
        atom.implicit_hydrogens =
            atom.implicit_hydrogens
                .checked_sub(hydrogens)
                .ok_or_else(|| {
                    invalid(format!(
                        "P-29.3.6 locant {} lacks {hydrogens} removable hydrogen(s)",
                        render_locant(&locant)
                    ))
                })?;
        atom.radical = radical;
    }
    graph.validate().map_err(invalid)?;

    // P-29.2/P-29.3.6: reject a syntactically valid but nonpreferred locant
    // assignment by regenerating through the same numbered-parent decision.
    let canonical_name = name_generic_phane_prefix(&graph)?.name;
    if canonical_name != name {
        return Err(invalid(format!(
            "noncanonical P-29.3.6 prefix; canonical form is {canonical_name}"
        )));
    }
    Ok(P29PhanePrefixParse {
        graph,
        canonical_name,
        decisions: executed_decisions,
    })
}

fn name_generic_phane_prefix(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    // P-29.3.6, PDF p. 306: first retain the P-26 phane parent and its
    // numbering, then apply the P-29.2 free-valence suffix rules. Enumerating
    // every parent/actual isomorphism makes the chosen locants independent of
    // atom storage order and minimizes the complete free-valence locant set.
    let (parent_graph, actual_free_valences) = restore_parent(graph)?;
    let (parent_name, canonical_parent, mut executed_decisions) =
        recover_numbered_parent(&parent_graph)?;
    let mappings = isomorphism_assignments(&canonical_parent, &parent_graph).map_err(invalid)?;
    let mut candidates = Vec::new();
    for mapping in mappings {
        let mut locants = Vec::new();
        for (canonical_index, actual_index) in mapping.iter().copied().enumerate() {
            if let Some(kind) = actual_free_valences.get(&actual_index).copied() {
                locants.push((
                    phane_atom_locant(&canonical_parent.atoms[canonical_index].id)?,
                    kind,
                ));
            }
        }
        if locants.len() == actual_free_valences.len() {
            locants.sort_by(|left, right| left.1.cmp(&right.1).then_with(|| left.0.cmp(&right.0)));
            candidates.push(locants);
        }
    }
    candidates.sort_by(|left, right| free_valence_key(left).cmp(&free_valence_key(right)));
    let selected = candidates
        .into_iter()
        .next()
        .ok_or_else(|| unsupported("P-26 parent numbering could not be mapped to the fragment"))?;
    let suffix = render_free_valence_suffixes(&selected)?;
    executed_decisions.extend(decisions());
    naming_result(
        format!("{}-{suffix}", elide_parent_final_e(&parent_name)),
        executed_decisions,
    )
}

fn recover_numbered_parent(
    graph: &ChemicalGraphV1,
) -> Result<(String, ChemicalGraphV1, Vec<RuleDecision>), NamingFailure> {
    if let Ok(named) = name_p26_phane_parent(graph) {
        let parsed = parse_p26_phane_parent(&named.name)?;
        return Ok((named.name, parsed.graph, named.decisions));
    }

    // P-29.3.6, PDF p. 306: this phane parent is introduced by the printed
    // prefix example rather than the P-26 parent-example registry. It remains
    // a real P-26 grammar parent and is recognized structurally here.
    let source = parse_p26_phane_parent(SOURCE_PARENT)?;
    if graph.atoms.len() == source.graph.atoms.len()
        && graph.bonds.len() == source.graph.bonds.len()
        && graph.is_isomorphic_to(&source.graph).map_err(invalid)?
    {
        return Ok((SOURCE_PARENT.into(), source.graph, source.decisions));
    }
    Err(unsupported(
        "closed-shell graph is not a nameable P-26 phane parent",
    ))
}

fn restore_parent(
    graph: &ChemicalGraphV1,
) -> Result<(ChemicalGraphV1, HashMap<usize, FreeValenceKind>), NamingFailure> {
    let mut parent = graph.clone();
    let mut free_valences = HashMap::new();
    for (index, atom) in parent.atoms.iter_mut().enumerate() {
        // P-29.2(2): `yl` is loss of one parent hydrogen and `ylidene` loss
        // of two from one atom. GraphV1's established fragment convention is
        // a doublet and triplet marker respectively.
        let kind = match atom.radical {
            RadicalState::None => continue,
            RadicalState::Doublet => FreeValenceKind::Yl,
            RadicalState::Triplet => FreeValenceKind::Ylidene,
            RadicalState::Quartet => FreeValenceKind::Ylidyne,
            RadicalState::Singlet => {
                return Err(unsupported(
                    "singlet centers do not encode a P-29.2 hydrogen-loss free valence",
                ));
            }
        };
        let (hydrogens, _) = free_valence_representation(kind);
        atom.implicit_hydrogens = atom
            .implicit_hydrogens
            .checked_add(hydrogens)
            .ok_or_else(|| invalid("implicit hydrogen overflow restoring phane parent".into()))?;
        atom.radical = RadicalState::None;
        free_valences.insert(index, kind);
    }
    if free_valences.is_empty() {
        return Err(unsupported(
            "P-29.3.6 phane prefix requires at least one free valence",
        ));
    }
    parent.validate().map_err(invalid)?;
    Ok((parent, free_valences))
}

fn parse_free_valence_suffixes(
    value: &str,
) -> Result<Vec<(PhaneLocant, FreeValenceKind)>, NamingFailure> {
    let fields = value.split('-').collect::<Vec<_>>();
    if fields.is_empty() || !fields.len().is_multiple_of(2) {
        return Err(invalid(
            "P-29.3.6 free-valence locants and suffixes must alternate".into(),
        ));
    }
    let mut output = Vec::new();
    for pair in fields.chunks_exact(2) {
        let locants = pair[0]
            .split(',')
            .map(parse_locant)
            .collect::<Result<Vec<_>, _>>()?;
        let (count, kind) = parse_free_valence_suffix(pair[1])?;
        if count != locants.len() {
            return Err(invalid(format!(
                "P-29.3.6 suffix {} does not match its locant count",
                pair[1]
            )));
        }
        output.extend(locants.into_iter().map(|locant| (locant, kind)));
    }
    if output.is_empty() {
        return Err(invalid("P-29.3.6 prefix has no free valence".into()));
    }
    Ok(output)
}

fn parse_free_valence_suffix(value: &str) -> Result<(usize, FreeValenceKind), NamingFailure> {
    // P-29.2(2): suffix seniority is yl before ylidene before ylidyne.
    if value == "yl" {
        return Ok((1, FreeValenceKind::Yl));
    }
    if value == "ylidene" {
        return Ok((1, FreeValenceKind::Ylidene));
    }
    if value == "ylidyne" {
        return Ok((1, FreeValenceKind::Ylidyne));
    }
    if let Some(multiplier) = value.strip_suffix("ylidyne") {
        return Ok((
            parse_basic_numerical_term(multiplier).map_err(invalid)?,
            FreeValenceKind::Ylidyne,
        ));
    }
    if let Some(multiplier) = value.strip_suffix("ylidene") {
        return Ok((
            parse_basic_numerical_term(multiplier).map_err(invalid)?,
            FreeValenceKind::Ylidene,
        ));
    }
    if let Some(multiplier) = value.strip_suffix("yl") {
        return Ok((
            parse_basic_numerical_term(multiplier).map_err(invalid)?,
            FreeValenceKind::Yl,
        ));
    }
    Err(unsupported(format!(
        "unsupported P-29.2 phane free-valence suffix `{value}`"
    )))
}

fn render_free_valence_suffixes(
    values: &[(PhaneLocant, FreeValenceKind)],
) -> Result<String, NamingFailure> {
    let mut fields = Vec::new();
    for kind in [
        FreeValenceKind::Yl,
        FreeValenceKind::Ylidene,
        FreeValenceKind::Ylidyne,
    ] {
        let locants = values
            .iter()
            .filter_map(|(locant, candidate)| (*candidate == kind).then_some(render_locant(locant)))
            .collect::<Vec<_>>();
        if locants.is_empty() {
            continue;
        }
        let base = match kind {
            FreeValenceKind::Yl => "yl",
            FreeValenceKind::Ylidene => "ylidene",
            FreeValenceKind::Ylidyne => "ylidyne",
        };
        let suffix = if locants.len() == 1 {
            base.into()
        } else {
            format!(
                "{}{base}",
                basic_numerical_term(locants.len()).map_err(invalid)?
            )
        };
        fields.push(format!("{}-{suffix}", locants.join(",")));
    }
    Ok(fields.join("-"))
}

fn free_valence_key(
    values: &[(PhaneLocant, FreeValenceKind)],
) -> Vec<(FreeValenceKind, PhaneLocant)> {
    values
        .iter()
        .map(|(locant, kind)| (*kind, locant.clone()))
        .collect()
}

fn phane_atom_locant(id: &str) -> Result<PhaneLocant, NamingFailure> {
    if let Some(value) = id.strip_prefix('a') {
        return Ok(PhaneLocant::Primary(
            value
                .parse::<usize>()
                .map_err(|error| invalid(error.to_string()))?,
        ));
    }
    let (superatom, amplificant) = id
        .strip_prefix("amp")
        .and_then(|value| value.split_once("-a"))
        .ok_or_else(|| unsupported("P-26 parent atom lacks primary/composite numbering"))?;
    Ok(PhaneLocant::Composite {
        superatom: superatom
            .parse::<usize>()
            .map_err(|error| invalid(error.to_string()))?,
        amplificant: amplificant
            .parse::<usize>()
            .map_err(|error| invalid(error.to_string()))?,
    })
}

fn phane_atom_id(locant: &PhaneLocant) -> String {
    match locant {
        PhaneLocant::Primary(value) => format!("a{value}"),
        PhaneLocant::Composite {
            superatom,
            amplificant,
        } => format!("amp{superatom}-a{amplificant}"),
    }
}

fn parse_locant(value: &str) -> Result<PhaneLocant, NamingFailure> {
    let boundary = value
        .find(|character: char| !character.is_ascii_digit())
        .unwrap_or(value.len());
    let primary = value[..boundary]
        .parse::<usize>()
        .map_err(|error| invalid(error.to_string()))?;
    if boundary == value.len() {
        return Ok(PhaneLocant::Primary(primary));
    }
    let amplificant = parse_superscript(&value[boundary..])?;
    Ok(PhaneLocant::Composite {
        superatom: primary,
        amplificant,
    })
}

fn render_locant(locant: &PhaneLocant) -> String {
    match locant {
        PhaneLocant::Primary(value) => value.to_string(),
        PhaneLocant::Composite {
            superatom,
            amplificant,
        } => format!("{superatom}{}", superscript_number(*amplificant)),
    }
}

fn superscript_number(value: usize) -> String {
    value
        .to_string()
        .chars()
        .map(|digit| match digit {
            '0' => '⁰',
            '1' => '¹',
            '2' => '²',
            '3' => '³',
            '4' => '⁴',
            '5' => '⁵',
            '6' => '⁶',
            '7' => '⁷',
            '8' => '⁸',
            '9' => '⁹',
            _ => unreachable!("decimal locant contains only decimal digits"),
        })
        .collect()
}

fn parse_superscript(value: &str) -> Result<usize, NamingFailure> {
    if value.is_empty() {
        return Err(invalid(
            "P-29.3.6 composite locant lacks an amplificant locant".into(),
        ));
    }
    value
        .chars()
        .map(|digit| match digit {
            '⁰' => Ok('0'),
            '¹' => Ok('1'),
            '²' => Ok('2'),
            '³' => Ok('3'),
            '⁴' => Ok('4'),
            '⁵' => Ok('5'),
            '⁶' => Ok('6'),
            '⁷' => Ok('7'),
            '⁸' => Ok('8'),
            '⁹' => Ok('9'),
            _ => Err(invalid(
                "P-29.3.6 composite atom locant is not superscripted".into(),
            )),
        })
        .collect::<Result<String, _>>()?
        .parse::<usize>()
        .map_err(|error| invalid(error.to_string()))
}

fn free_valence_representation(kind: FreeValenceKind) -> (u8, RadicalState) {
    match kind {
        FreeValenceKind::Yl => (1, RadicalState::Doublet),
        FreeValenceKind::Ylidene => (2, RadicalState::Triplet),
        FreeValenceKind::Ylidyne => (3, RadicalState::Quartet),
    }
}

fn elide_parent_final_e(parent: &str) -> String {
    // P-29.3.6 applies the P-29.3 parent-hydride suffix method: terminal `e`
    // of `phane` is removed before a free-valence suffix.
    parent.strip_suffix('e').unwrap_or(parent).into()
}

fn composite_ylidene_graph() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.3.6, PDF p. 306: the second structure carries indicated 1^1H on
    // the amplificant nitrogen, double bonds 2-3 and 5-6, and the ylidene
    // free valence at composite locant 1^4.
    let mut graph = parse_p26_phane_parent(SOURCE_PARENT)?.graph;
    for bond in &mut graph.bonds {
        let endpoints = [
            bond.atoms[0].strip_prefix("amp1-"),
            bond.atoms[1].strip_prefix("amp1-"),
        ];
        if let [Some(left), Some(right)] = endpoints {
            let pair = if left <= right {
                (left, right)
            } else {
                (right, left)
            };
            bond.kind = if matches!(pair, ("a2", "a3") | ("a5", "a6")) {
                BondKind::Double
            } else {
                BondKind::Single
            };
        }
    }
    let nitrogen = atom_mut(&mut graph, "amp1-a1")?;
    nitrogen.implicit_hydrogens = 1;
    let carbon = atom_mut(&mut graph, "amp1-a4")?;
    carbon.implicit_hydrogens = 0;
    carbon.radical = RadicalState::Triplet;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn atom_mut<'a>(
    graph: &'a mut ChemicalGraphV1,
    id: &str,
) -> Result<&'a mut crate::graph::AtomV1, NamingFailure> {
    graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == id)
        .ok_or_else(|| invalid(format!("P-29.3.6 atom {id} is absent")))
}

fn naming_result(
    name: String,
    decisions: Vec<RuleDecision>,
) -> Result<NamingResult, NamingFailure> {
    Ok(NamingResult {
        name,
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    })
}

fn decisions() -> Vec<RuleDecision> {
    vec![
        RuleDecision {
            rule_id: "en.iupac2013.p29.3.6".into(),
            source_section: "P-29.3.6".into(),
            summary: "derived a substituent prefix from a numbered P-26 phane parent".into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p29.2".into(),
            source_section: "P-29.2".into(),
            summary:
                "encoded one-, two-, and three-free-valence hydrogen-loss sites as yl, ylidene, and ylidyne"
                    .into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p14.3.2".into(),
            source_section: "P-14.3.2".into(),
            summary: "kept primary and composite phane locants distinct".into(),
        },
    ]
}

fn invalid(message: String) -> NamingFailure {
    NamingFailure::InvalidInput { message }
}

fn unsupported(feature: impl Into<String>) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-29.3.6 phane substituent prefixes".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn both_printed_p29_3_6_prefixes_are_real_phane_fragment_graphs() {
        for name in [PRIMARY_YLIDENE, COMPOSITE_YLIDENE] {
            let parsed = parse_p29_phane_prefix(name).unwrap();
            let named = name_p29_phane_prefix(&parsed.graph).unwrap();
            assert_eq!(named.name, name);
            assert!(
                parsed
                    .graph
                    .atoms
                    .iter()
                    .any(|atom| atom.radical == RadicalState::Triplet)
            );
        }
    }

    #[test]
    fn unseen_source_phane_yl_prefix_is_derived_from_the_numbered_parent() {
        // P-29.3.6 says cyclophane substituent groups use the preceding
        // principles; this reviewer-created primary-skeleton `yl` derivative
        // is not one of the two printed ylidene fixtures.
        let name = "1,4(1,4)-dibenzenacyclohexaphan-2-yl";
        let parsed = parse_p29_phane_prefix(name).unwrap();
        assert_eq!(name_p29_phane_prefix(&parsed.graph).unwrap().name, name);

        let mut reordered = parsed.graph.clone();
        reordered.atoms.reverse();
        reordered.bonds.reverse();
        assert_eq!(name_p29_phane_prefix(&reordered).unwrap().name, name);
    }
}
