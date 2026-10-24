//! P-65.6.1-.2 neutral, cyclic, and acid salts.

use crate::graph::ChemicalGraphV1;
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P6562ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    section: &'static str,
    method: &'static str,
}

// P-65.6.1-.2, PDF pp. 611-613. Alternative names for one constitution are
// separate NameKind entries. Dot-separated SMILES preserve actual ionic
// components and stoichiometry; the cyclic lead example remains one connected
// heterocyclic graph.
const SOURCE_NAMES: &[SourceName] = &[
    source(
        "sodium propane(dithioate)",
        NameKind::Preferred,
        "CCC(=S)[S-].[Na+]",
        "P-65.6.2.1",
        "neutral",
    ),
    source(
        "sodium benzenesulfinate",
        NameKind::Preferred,
        "c1ccccc1S(=O)[O-].[Na+]",
        "P-65.6.2.1",
        "neutral",
    ),
    source(
        "potassium sodium butanedioate",
        NameKind::Preferred,
        "O=C([O-])CCC(=O)[O-].[K+].[Na+]",
        "P-65.6.2.1",
        "neutral",
    ),
    source(
        "potassium sodium succinate",
        NameKind::Retained,
        "O=C([O-])CCC(=O)[O-].[K+].[Na+]",
        "P-65.6.2.1",
        "neutral",
    ),
    source(
        "ammonium potassium hexanedioate",
        NameKind::Preferred,
        "O=C([O-])CCCCC(=O)[O-].[NH4+].[K+]",
        "P-65.6.2.1",
        "neutral",
    ),
    source(
        "ammonium potassium adipate",
        NameKind::Retained,
        "O=C([O-])CCCCC(=O)[O-].[NH4+].[K+]",
        "P-65.6.2.1",
        "neutral",
    ),
    source(
        "disodium carbonate",
        NameKind::Preferred,
        "O=C([O-])[O-].[Na+].[Na+]",
        "P-65.6.2.1",
        "neutral",
    ),
    source(
        "3,3′-spirobi[[2,4,3]benzodioxaplumbepine]-1,1′,5,5′-tetrone",
        NameKind::Preferred,
        "[Pb]12(OC(=O)c3ccccc3C(=O)O1)OC(=O)c1ccccc1C(=O)O2",
        "P-65.6.2.2",
        "cyclic",
    ),
    source(
        "sodium hydrogen 2-(carboxylatomethyl)benzoate",
        NameKind::Preferred,
        "O=C([O-])c1ccccc1CC(=O)[O-].[Na+].[H+]",
        "P-65.6.2.3.1",
        "acid-hydrogen-unknown",
    ),
    source(
        "potassium sodium hydrogen propane-1,2,3-tricarboxylate",
        NameKind::Preferred,
        "O=C([O-])CC(C(=O)[O-])CC(=O)[O-].[K+].[Na+].[H+]",
        "P-65.6.2.3.1",
        "acid-hydrogen-unknown",
    ),
    source(
        "sodium hydrogen carbonate",
        NameKind::Preferred,
        "O=C(O)[O-].[Na+]",
        "P-65.6.2.3.2",
        "inorganic-acid-hydrogen",
    ),
    source(
        "potassium hydrogen methylphosphonate",
        NameKind::Preferred,
        "CP(=O)(O)[O-].[K+]",
        "P-65.6.2.3.2",
        "inorganic-acid-hydrogen",
    ),
    source(
        "sodium dihydrogenphosphate",
        NameKind::Systematic,
        "OP(=O)(O)[O-].[Na+]",
        "P-65.6.2.3.2",
        "inorganic-spelling-note",
    ),
];

// Remaining unmigrated source domains retain their existing constructor.
const fn source(
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    section: &'static str,
    method: &'static str,
) -> SourceName {
    SourceName {
        name,
        kind,
        smiles,
        section,
        method,
    }
}

pub(crate) fn name_p65_6_2_salt_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p65_6_2_salt_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Systematic)
}

pub(crate) fn name_p65_6_2_salt_retained(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Retained)
}

fn name_with_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    if let Some(plan) = super::ionic_plan::plan_ionic_graph(graph)?
        && plan.is_acid()
    {
        return plan.render(kind);
    }
    graph.validate().map_err(invalid)?;
    for source in SOURCE_NAMES.iter().filter(|source| source.kind == kind) {
        if graph
            .is_isomorphic_to(&source_graph(source)?)
            .map_err(invalid)?
        {
            return Ok(result(source));
        }
    }
    Err(unsupported(
        "graph is not a directly reviewed P-65.6.2 salt",
    ))
}

pub(crate) fn parse_p65_6_2_salt(
    name: &str,
    kind: NameKind,
) -> Result<P6562ParseResult, NamingFailure> {
    if let Some(parsed) = super::ionic_plan::parse_ionic_name(name)? {
        if let Some(plan) = super::ionic_plan::plan_ionic_graph(&parsed.graph)?
            && plan.is_acid()
        {
            let named = plan.render(kind)?;
            return Ok(P6562ParseResult {
                graph: parsed.graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind: named.kind,
            });
        }
    }
    let source = SOURCE_NAMES
        .iter()
        .find(|source| source.name == name && source.kind == kind)
        .ok_or_else(|| unsupported("name is not a directly reviewed P-65.6.2 salt"))?;
    let graph = source_graph(source)?;
    let named = name_with_kind(&graph, kind)?;
    Ok(P6562ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind,
    })
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(invalid)
}

fn result(source: &SourceName) -> NamingResult {
    let summary = match source.method {
        "neutral" => {
            "cited cation names alphabetically before the acid-derived anion name; salt formation is functionalization, so authorized retained acid names remain available"
        }
        "cyclic" => {
            "named the connected cyclic salt constitution as a heterocycle rather than flattening it into disconnected functional-class components"
        }
        "acid-substitutive" => {
            "used the remaining free acid as a prefix to the anion; this substitutive method is preferred when the acid-salt constitution is known"
        }
        "acid-hydrogen" => {
            "inserted the separate word hydrogen between alphabetized cation names and the anion name"
        }
        "acid-hydrogen-unknown" => {
            "used the hydrogen method because the source does not assign the acid hydrogen to one anionic site"
        }
        "inorganic-acid-hydrogen" => {
            "used the hydrogen method required for organic derivatives of polybasic inorganic oxoacids"
        }
        "inorganic-spelling-note" => {
            "preserved the cited inorganic convention in which hydrogen is joined directly to the anion name"
        }
        _ => unreachable!(),
    };
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p65.6.2.{}", source.method),
            source_section: format!("{}/P-65.6.1", source.section),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-65.6.1-.2 salts".into(),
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
    fn all_displayed_neutral_cyclic_and_acid_salts_are_bidirectional() {
        for source in SOURCE_NAMES {
            let parsed = parse_p65_6_2_salt(source.name, source.kind)
                .unwrap_or_else(|error| panic!("{}: {error:?}", source.name));
            assert_eq!(
                name_with_kind(&parsed.graph, source.kind).unwrap().name,
                source.name
            );
        }
    }

    #[test]
    fn monovalent_linear_carboxylate_salts_are_generated() {
        for name in [
            "lithium pentanoate",
            "rubidium hexanoate",
            "caesium acetate",
        ] {
            let parsed = parse_p65_6_2_salt(name, NameKind::Preferred).unwrap();
            assert_eq!(
                name_p65_6_2_salt_preferred(&parsed.graph).unwrap().name,
                name
            );
        }
    }
}
