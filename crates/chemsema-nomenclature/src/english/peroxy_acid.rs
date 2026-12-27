//! P-65.1.4. Track both peroxide oxygens before choosing acid precedence.
use super::acid_replacement::{self as shared, Binding, Position, Source};
use super::plan::{ParentFamily as F, decision};
use crate::chemistry::{FunctionalOccurrence as Fact, functional_occurrences};
use crate::graph::*;
use crate::{
    NameInput, NameInterpretationContext as Context, NameKind, NameParseResult,
    NamingFailure as Error, NamingLanguage, NamingResult, RuleSetId,
};
fn invalid(m: impl Into<String>) -> Error {
    Error::InvalidInput { message: m.into() }
}
fn unsupported(m: &str) -> Error {
    Error::Unsupported {
        feature: m.into(),
        rule_area: "P-65.1.4".into(),
    }
}

pub(crate) fn name(g: &ChemicalGraphV1, kind: NameKind) -> Result<Option<NamingResult>, Error> {
    if g.components.len() != 1
        || g.components[0].count != 1
        || !g.stereo.is_empty()
        || g.atoms.iter().filter(|a| a.atomic_number == 8).count() < 3
        || g.atoms.iter().any(|a| {
            a.isotope.is_some()
                || a.formal_charge != 0
                || a.radical != RadicalState::None
                || !matches!(a.atomic_number, 6 | 7 | 8 | 9 | 17 | 35 | 53)
        })
        || !g.free_valence_topology().map_err(invalid)?.sites.is_empty()
    {
        return Ok(None);
    }
    let facts = functional_occurrences(g).map_err(invalid)?;
    let sites = facts
        .iter()
        .filter_map(|f| match f {
            Fact::Peroxycarboxyl {
                carbon,
                proximal,
                terminal,
                ..
            } => Some((carbon, proximal, terminal)),
            _ => None,
        })
        .collect::<Vec<_>>();
    if sites.is_empty() {
        return Ok(None);
    }
    let acids = facts
        .iter()
        .filter_map(|f| match f {
            Fact::Carboxyl { carbon, .. } => Some(carbon),
            _ => None,
        })
        .collect::<Vec<_>>();
    let mut view = g.clone();
    for &(c, o, h) in &sites {
        if !g
            .atoms
            .iter()
            .any(|a| &a.id == c && a.implicit_hydrogens == 1)
            && !g.bonds.iter().any(|b| {
                b.kind == BondKind::Single
                    && b.atoms.contains(c)
                    && b.atoms.iter().any(|id| {
                        id != c && g.atoms.iter().any(|a| a.id == *id && a.atomic_number == 6)
                    })
            })
        {
            return Ok(None);
        }
        shared::remove_terminal(&mut view, h);
        view.atoms
            .iter_mut()
            .find(|a| a.id == *o)
            .unwrap()
            .implicit_hydrogens = 1;
    }
    let (name, clause) = match (acids.as_slice(), sites.as_slice()) {
        ([acid], [(site, _, _)]) => {
            if g.atoms.iter().filter(|a| a.atomic_number != 6).count() != 5 {
                return Ok(None);
            }
            let Some(pos) = shared::position(&view, acid, site)? else {
                return Ok(None);
            };
            let word = match pos {
                Position::Chain(n) => format!(
                    "{n}-hydroperoxy-{n}-oxo{}anoic acid",
                    super::plan::carbon_root(n)?
                ),
                Position::Ring(i, parent) => format!("{i}-carbonoperoxoyl{parent}"),
            };
            (word, "P-65.1.4.2")
        }
        ([], _) => {
            let Some(plan) = super::plan::plan_organic_graph(&view)?.and_then(|p| p.structure)
            else {
                return Ok(None);
            };
            if let Some(err) = plan.preferred_issue() {
                return Err(err);
            }
            let mapped = plan
                .groups()
                .iter()
                .filter(|a| a.role == super::plan::GroupRole::PrincipalAcid)
                .collect::<Vec<_>>();
            if mapped.len() != sites.len()
                || sites.iter().any(|(c, o, _)| {
                    !mapped.iter().any(|a| {
                        matches!(&a.occurrence,
                    Fact::Carboxyl { carbon, hydroxy, .. } if carbon == *c && hydroxy == *o)
                    })
                })
            {
                return Ok(None);
            }
            let external = sites
                .iter()
                .all(|(c, _, _)| !plan.numbering().iter().any(|a| a.atom == **c));
            let base = if external {
                plan.external_acid_operation("carboperoxoic acid")?
            } else if matches!(
                plan.parent_family(),
                F::SaturatedCarbonChain | F::UnsaturatedCarbonChain
            ) && sites.len() <= 2
            {
                format!(
                    "{}{}peroxoic acid",
                    plan.carbon_parent_hydride_word()?,
                    if sites.len() == 2 { "di" } else { "" }
                )
            } else {
                return Ok(None);
            };
            let oxamic = super::plan::carbamoyl_prefix::oxamic_parts(&plan)
                .is_some_and(|(children, o)| children.is_empty() && o.is_none());
            if !oxamic
                && plan.substituents().iter().any(|s| {
                    !matches!(
                        s.structure,
                        super::plan::SubstituentStructure::Halogen { .. }
                    )
                })
            {
                return Ok(None);
            }
            let sole = plan.parent_family() == F::SaturatedCarbonChain
                && plan.numbering().len() == 2
                && sites.len() == 1;
            (
                format!("{}{base}", plan.suffix_operation_prefixes(sole)?),
                "P-65.1.4.1",
            )
        }
        _ => return Ok(None),
    };
    if kind == NameKind::Retained {
        return Err(unsupported(
            "retained acid root does not assign retained peracid status",
        ));
    }
    let mut trace = decision(
        "P-65.1.4",
        "located each carbonyl and its two ordered O-OH atoms before choosing suffix or subordinate prefix",
    );
    trace.source_section = clause.into();
    Ok(Some(NamingResult {
        name,
        kind: NameKind::Preferred,
        language: NamingLanguage::English,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![trace],
        warnings: vec![],
    }))
}

fn extend(g: &mut ChemicalGraphV1, oh: &str) -> Result<(), Error> {
    let o = g
        .atoms
        .iter_mut()
        .find(|a| a.id == oh && a.atomic_number == 8 && a.implicit_hydrogens == 1)
        .ok_or_else(|| invalid("missing mapped acid OH"))?;
    o.implicit_hydrogens = 0;
    shared::attach(g, oh, 8);
    Ok(())
}
fn interpret_prefix(word: &str) -> Result<Option<Source>, Error> {
    // P-65.1.4.1: one peroxy site on a symmetric retained aromatic
    // diacid. The remaining acid is principal. Only the actual second
    // suffix site is converted, even when both oxygens look identical.
    let retained = word
        .strip_prefix("monoperoxy")
        .and_then(|s| s.strip_suffix("ic acid"))
        .and_then(|stem| {
            super::p65_acyl_classes::PHTHALOYL_ROOTS
                .iter()
                .find_map(|(site, root)| (root.strip_suffix("oyl") == Some(stem)).then_some(*site))
        });
    if let Some(site) = retained {
        return from_prefix_site("benzoic acid", site, Binding::External, true);
    }
    let Some((first, tail)) = word.split_once('-') else {
        return Ok(None);
    };
    let Ok(i) = first.parse::<usize>() else {
        return Ok(None);
    };
    if i == 0 || first != i.to_string() {
        return Err(invalid("invalid peroxy site"));
    }
    let (parent, binding, alternative) = if let Some(parent) = tail.strip_prefix("carbonoperoxoyl")
    {
        (parent, Binding::External, false)
    } else if let Some(parent) = tail.strip_prefix("(hydroperoxycarbonyl)") {
        (parent, Binding::External, true)
    } else if let Some(parent) = tail.strip_prefix(&format!("hydroperoxy-{i}-oxo")) {
        (parent, Binding::Incorporated, false)
    } else {
        return Ok(None);
    };
    from_prefix_site(parent, i, binding, alternative)
}
fn from_prefix_site(
    parent: &str,
    i: usize,
    binding: Binding,
    alternative: bool,
) -> Result<Option<Source>, Error> {
    let external = matches!(binding, Binding::External);
    let Some(s) = shared::interpret(parent, i, binding)? else {
        return Ok(None);
    };
    let mut graph = s.graph;
    let facts = functional_occurrences(&graph).map_err(invalid)?;
    let oh = facts
        .iter()
        .find_map(|f| match f {
            Fact::Carboxyl { oxo, hydroxy, .. } if *oxo == s.oxo => Some(hydroxy),
            _ => None,
        })
        .ok_or_else(|| invalid("lost peroxy prefix carbonyl"))?;
    extend(&mut graph, oh)?;
    Ok(Some(Source {
        graph,
        qualified: s.qualified,
        general: alternative || external && s.chain,
    }))
}
fn interpret_suffix(word: &str) -> Result<Option<Source>, Error> {
    use super::organic_parser::{
        OrganicPrefixAst as B, OrganicPrincipalGroupAtoms as Group, interpret_mapped_organic_ast,
        parse_organic_ast,
    };
    let (basis, general) = if let Some(stem) = word.strip_suffix("carboperoxoic acid") {
        (format!("{stem}carboxylic acid"), false)
    } else if let Some(stem) = word.strip_suffix("ediperoxoic acid") {
        (format!("{stem}edioic acid"), false)
    } else if let Some(stem) = word.strip_suffix("eperoxoic acid") {
        (format!("{stem}oic acid"), false)
    } else if let Some(acid) = word
        .strip_prefix("diperoxy")
        .filter(|a| super::organic_parser::retained_diacid_source_parent(a) == Some(*a))
    {
        (acid.into(), true)
    } else if let Some(acid) = word
        .strip_prefix("peroxy")
        .or_else(|| word.strip_prefix("per").filter(|a| *a != "oxamic acid"))
        .filter(|a| {
            matches!(
                *a,
                "formic acid" | "acetic acid" | "benzoic acid" | "oxamic acid"
            )
        })
    {
        (acid.into(), true)
    } else {
        return Ok(None);
    };
    let Some(ast) = parse_organic_ast(&basis)? else {
        return Ok(None);
    };
    if !general
        && !matches!(
            ast.family,
            F::BenzoicParent
                | F::BenzeneParent
                | F::SaturatedCarbonChain
                | F::UnsaturatedCarbonChain
                | F::SaturatedCarbonRing
        )
    {
        return Ok(None);
    }
    let oxamic =
        super::plan::carbamoyl_prefix::oxamoyl_ast_children(&ast).is_some_and(|c| c.is_empty());
    if !oxamic && ast.prefixes.iter().any(|p| !matches!(p, B::Halogen { .. })) {
        return Ok(None);
    }
    // P-65.1.4.1 uses systematic parent names even for substituted
    // acetic acid. Retain the mapped numbering and all syntax flags.
    let systematic_two = ast.family == F::SaturatedCarbonChain
        && ast.carbons == 2
        && basis.ends_with("ethanoic acid");
    let parsed = interpret_mapped_organic_ast(ast)?;
    let ast = &parsed.ast;
    let qualified = !ast.unqualified_syntax
        && (general
            || !ast.general_form
            || systematic_two
            || matches!(
                basis.as_str(),
                "methanoic acid"
                    | "ethanoic acid"
                    | "ethanedioic acid"
                    | "benzenecarboxylic acid"
                    | "amino(oxo)ethanoic acid"
            ));
    let ids = match parsed.principal_group {
        Some(Group::Acid { hydroxy, .. }) => vec![hydroxy],
        Some(Group::Polyacid { sites }) => sites.into_iter().map(|(_, _, h)| h).collect(),
        _ => return Ok(None),
    };
    let mut graph = parsed.graph;
    for id in ids {
        extend(&mut graph, &id)?;
    }
    Ok(Some(Source {
        graph,
        qualified,
        general,
    }))
}
pub(crate) fn parse(
    input: &NameInput,
    context: Context,
    evidence: &mut Option<crate::name_analysis::NameEvidence>,
) -> Result<Option<NameParseResult>, Error> {
    let word = &input.name;
    if !word.ends_with("ic acid") || !word.contains("per") {
        return Ok(None);
    }
    let source = if let Some(s) = interpret_prefix(word)? {
        s
    } else if let Some(s) = interpret_suffix(word)? {
        s
    } else {
        return Ok(None);
    };
    shared::finish(input, context, evidence, source, "P-65.1.4", name)
}
