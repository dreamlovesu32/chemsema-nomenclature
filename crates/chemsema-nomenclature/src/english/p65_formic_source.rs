//! Direct-source P-65.1.8 formic-acid substitution and prefix rules.

use crate::graph::{FreeValenceOrderV1, FreeValenceSiteV1, FreeValenceTopologyV1, RadicalState};
use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

#[derive(Debug)]
pub(crate) struct P6518SourceParse {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

#[derive(Clone, Copy)]
struct FormicSource {
    name: &'static str,
    hydrogenated_smiles: &'static str,
    attachment: Option<usize>,
    section: &'static str,
    method: &'static str,
}

const SOURCES: &[FormicSource] = &[
    // P-65.1.8.2, PDF p. 593: carbon-bound formic-acid hydrogen may be
    // substituted by groups outside the expressly discouraged set in
    // P-65.1.8.1. Nitro substitution is the direct source example.
    source(
        "nitroformic acid",
        "O=[N+]([O-])C(=O)O",
        None,
        "P-65.1.8.2",
        "permitted-formic-substitution",
    ),
    // P-65.1.8.3, PDF pp. 593-594: formyl keeps its carbon-bound hydrogen
    // and may itself be substituted under the .2 conditions. Concatenation
    // through O or S forms the preferred prefixes below.
    #[cfg(test)]
    source(
        "formyloxy",
        "O=CO",
        Some(2),
        "P-65.1.8.3",
        "formyl-heteroatom-concatenation",
    ),
    source(
        "formylsulfanyl",
        "O=CS",
        Some(2),
        "P-65.1.8.3",
        "formyl-heteroatom-concatenation",
    ),
];

// P-65.1.8.1 and .3, PDF p. 593: these displayed constructions are
// displaced by carbonic-acid functional-replacement or systematic acyl
// nomenclature. Keeping them as hard parser rejections prevents a generic
// fallback from silently admitting a source-forbidden name.
const REJECTED_NAMES: &[&str] = &[
    "carbazic acid",
    "chloroformic acid",
    "sulfanylformic acid",
    "chloroformyl",
    "bromo(thioformyl)",
];

const fn source(
    name: &'static str,
    hydrogenated_smiles: &'static str,
    attachment: Option<usize>,
    section: &'static str,
    method: &'static str,
) -> FormicSource {
    FormicSource {
        name,
        hydrogenated_smiles,
        attachment,
        section,
        method,
    }
}

pub(crate) fn p65_1_8_rejected_source_name(name: &str) -> bool {
    // P-65.1.8.1/.3: test the complete group replacing the one
    // formic hydrogen. An internal halo atom in a longer group does
    // not turn its attachment into a halogen.
    REJECTED_NAMES.contains(&name) || ["formic acid", "formyl"].iter().any(|suffix| {
        matches!(name.strip_suffix(suffix), Some(
            "fluoro" | "chloro" | "bromo" | "iodo" | "hydroperoxy" |
            "sulfanyl" | "selanyl" | "tellanyl" | "azido" | "isocyano" |
            "cyano" | "isocyanato" | "isothiocyanato" | "isoselenocyanato" |
            "isotellurocyanato" | "amino" | "hydrazinyl"
        ))
    })
}

pub(crate) fn name_p65_1_8_source(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for source in SOURCES {
        if graph
            .is_isomorphic_to(&source_graph(source)?)
            .map_err(invalid)?
        {
            return Ok(result(source));
        }
    }
    Err(unsupported(
        "graph is outside the directly reviewed P-65.1.8 source examples",
    ))
}

pub(crate) fn parse_p65_1_8_source(
    name: &str,
    requested_kind: Option<NameKind>,
) -> Result<P6518SourceParse, NamingFailure> {
    if p65_1_8_rejected_source_name(name) {
        return Err(invalid(format!(
            "{name} is explicitly displaced by P-65.1.8"
        )));
    }
    let source = SOURCES
        .iter()
        .find(|source| source.name == name)
        .ok_or_else(|| unsupported("name is outside the directly reviewed P-65.1.8 source set"))?;
    if let Some(kind) = requested_kind
        && kind != NameKind::Preferred
    {
        return Err(invalid(format!(
            "{} is Preferred, not {kind:?}",
            source.name
        )));
    }
    let graph = source_graph(source)?;
    let named = name_p65_1_8_source(&graph)?;
    Ok(P6518SourceParse {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

fn source_graph(source: &FormicSource) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = crate::smiles::parse_smiles(source.hydrogenated_smiles).map_err(invalid)?;
    if let Some(index) = source.attachment {
        let atom = graph.atoms.get_mut(index).ok_or_else(|| {
            invalid(format!(
                "{} attachment index {index} is absent",
                source.name
            ))
        })?;
        if atom.implicit_hydrogens == 0 {
            return Err(invalid(format!(
                "{} hydrogenated source has no removable hydrogen at atom {index}",
                source.name
            )));
        }
        atom.implicit_hydrogens -= 1;
        atom.radical = RadicalState::Doublet;
        let atom_id = atom.id.clone();
        graph
            .set_free_valence_topology(FreeValenceTopologyV1 {
                sites: vec![FreeValenceSiteV1 {
                    atom: atom_id,
                    order: FreeValenceOrderV1::Single,
                }],
            })
            .map_err(invalid)?;
    }
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn result(source: &FormicSource) -> NamingResult {
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p65.1.8.{}", source.method),
            source_section: source.section.into(),
            summary: match source.attachment {
                Some(_) => {
                    "preserved the formyl carbon hydrogen and represented heteroatom concatenation as a typed free-valence prefix"
                }
                None => {
                    "applied a permitted substitution to the carbon-bound hydrogen of retained formic acid"
                }
            }
            .into(),
        }],
        warnings: Vec::new(),
    }
}

fn invalid(message: impl ToString) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.to_string(),
    }
}

fn unsupported(message: impl ToString) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: message.to_string(),
        rule_area: "P-65.1.8 formic acid".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{EnglishIupac2013Engine, NameInput, NamingOptions, NomenclatureEngine};

    #[test]
    fn p65_1_8_source_examples_use_the_public_graph_name_routes() {
        let engine = EnglishIupac2013Engine;
        for source in SOURCES {
            let parsed = engine
                .parse_name(&NameInput {
                    name: source.name.into(),
                    language: NamingLanguage::English,
                    kind: Some(NameKind::Preferred),
                })
                .unwrap_or_else(|error| panic!("{} parse: {error:?}", source.name));
            assert_eq!(
                !parsed
                    .graph
                    .free_valence_topology()
                    .expect("valid free-valence topology")
                    .sites
                    .is_empty(),
                source.attachment.is_some(),
                "{}",
                source.name
            );
            let named = engine
                .name_graph(
                    &parsed.graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind: NameKind::Preferred,
                    },
                )
                .unwrap_or_else(|error| panic!("{} name: {error:?}", source.name));
            assert_eq!(named.name, source.name);
            assert!(
                named
                    .decisions
                    .iter()
                    .any(|decision| decision.source_section.starts_with("P-65.1.8"))
            );
        }
    }

    #[test]
    fn p65_1_8_displayed_displaced_names_are_invalid() {
        let engine = EnglishIupac2013Engine;
        for name in REJECTED_NAMES {
            let error = engine
                .parse_name(&NameInput {
                    name: (*name).into(),
                    language: NamingLanguage::English,
                    kind: None,
                })
                .unwrap_err();
            assert!(
                matches!(error, NamingFailure::InvalidInput { .. }),
                "{name}"
            );
        }
    }

    #[test]
    fn formic_carbon_substitution_precedes_the_generic_acid_parser() {
        for name in ["fluoroformic acid", "bromoformic acid", "iodoformyl",
                     "aminoformic acid", "cyanoformic acid", "selanylformic acid"] {
            let input = NameInput { name:name.into(), language:NamingLanguage::English, kind:None };
            assert!(matches!(EnglishIupac2013Engine.parse_name(&input),
                Err(NamingFailure::InvalidInput {message}) if message.contains("P-65.1.8")), "{name}");
        }
        for (word, sm) in [("nitroformic acid","O=[N+]([O-])C(=O)O"),
                           ("carbonochloridic acid","ClC(=O)O"),
                           ("chloroacetic acid","ClCC(=O)O")] {
            let target = crate::smiles::parse_smiles(sm).unwrap();
            let input = NameInput { name:word.into(), language:NamingLanguage::English, kind:None };
            let p = EnglishIupac2013Engine.parse_name(&input).unwrap_or_else(|e|panic!("{word}: {e:?}"));
            assert!(p.graph.is_isomorphic_to(&target).unwrap(), "{word}");
        }
    }

    #[test]
    fn p65_1_8_cross_referenced_carbonic_names_keep_both_sources() {
        let engine = EnglishIupac2013Engine;
        for name in ["carbonochloridoyl", "carbonobromidothioyl"] {
            let parsed = engine
                .parse_name(&NameInput {
                    name: name.into(),
                    language: NamingLanguage::English,
                    kind: Some(NameKind::Preferred),
                })
                .unwrap_or_else(|error| panic!("{name}: {error:?}"));
            assert!(parsed.decisions.iter().any(|decision| {
                decision.source_section.contains("P-65.1.8.3")
                    && decision.source_section.contains("P-65.2.1.5")
            }));
        }
    }
}
