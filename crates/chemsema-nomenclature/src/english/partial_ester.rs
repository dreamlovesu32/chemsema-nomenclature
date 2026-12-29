//! P-65.6.3.3.5(2). A neutral hydrogen ester retains the numbering
//! of the underlying diacid. Its preferred substitutive parent is
//! selected separately on the whole, unhydrolysed molecule.
use super::ester_assembly::{attach, fragment, same_rooted_component};
use super::*;
use crate::chemistry::FunctionalOccurrence as F;
use crate::english::{plan, rooted_residue};
const SECTION: &str = "P-65.6.3.3.5";

fn ring_alias(word: &str) -> Option<(&str, &'static str)> {
    for (alias, positions) in [
        ("isophthalate", "1,3"),
        ("terephthalate", "1,4"),
        ("phthalate", "1,2"),
    ] {
        if let Some(prefix) = word.strip_suffix(alias) {
            return Some((prefix, positions));
        }
    }
    None
}

pub(in crate::english) fn read(name: &str) -> Result<Option<OwnerSource>, NamingFailure> {
    let Some((head, anion)) = name.split_once(" hydrogen ") else {
        return Ok(None);
    };
    if head.contains(' ')
        || !head.trim_end_matches([')', ']', '}']).ends_with("yl")
        || !anion.ends_with("ate")
    {
        return Ok(None);
    }
    let alias = ring_alias(anion);
    let expanded = alias.map(|(prefix, sites)| format!("{prefix}benzene-{sites}-dicarboxylate"));
    let Some(acid) =
        polyester_network::written_acid(expanded.as_deref().unwrap_or(if anion == "adipate" {
            "hexanedioate"
        } else {
            anion
        }))?
    else {
        return Ok(None);
    };
    let [a, b] = acid.sites.as_slice() else {
        return Err(invalid("expected two carboxyl sites"));
    };
    let equivalent = same_rooted_component(&acid.graph, &a.2, &acid.graph, &b.2)?;
    // A locant within the alcohol residue is not an acid site.
    let mut locant = None;
    let mut syntax = acid.qualified;
    let local = if head.starts_with(|c: char| c.is_ascii_digit()) && head.ends_with("yl") {
        crate::english::organic_parser::parse_carbon_residue_word(head)?
    } else {
        None
    };
    let unit = if let Some(parsed) = local {
        (
            crate::english::organic_parser::carbon_child_ast_graph(&parsed.unit)?,
            1,
            head.to_owned(),
            parsed.syntax_qualified,
            parsed.general_form,
        )
    } else if let Some(u) = polyester_network::organyl(head)? {
        u
    } else {
        let Some((label, word)) = head.split_once('-') else {
            return Ok(None);
        };
        let Ok(n) = label.parse::<usize>() else {
            return Ok(None);
        };
        let Some(u) = polyester_network::organyl(word)? else {
            return Ok(None);
        };
        syntax &= ordinary_locant_spelling(label, n);
        locant = Some(n);
        u
    };
    let (child, count, _, qualified, _) = unit;
    if count != 1 {
        return Err(invalid("hydrogen ester source needs one organyl"));
    }
    let site = if let Some(n) = locant {
        let matches = acid.written_locants.map(|k| k == n);
        match matches {
            [true, _] => a,
            [false, true] => b,
            _ => return Err(invalid("organyl locant is not a carboxyl site")),
        }
    } else if equivalent {
        a
    } else {
        return Err(NamingFailure::Ambiguous {
            message: "the two acid sites are not equivalent".into(),
        });
    };
    let graph = attach(&acid.graph, std::slice::from_ref(site), &[child], &[0])?;
    let retained = alias.is_some()
        || matches!(
            anion,
            "oxalate" | "malonate" | "succinate" | "glutarate" | "adipate"
        );
    let designation =
        (syntax && qualified && (locant.is_some() != equivalent)).then_some(if retained {
            D::RetainedGeneral
        } else {
            D::GeneralSystematic
        });
    let selected = match plan::plan_organic_graph(&graph) {
        Ok(Some(p)) => p
            .structure
            .ok_or_else(|| failure("partial acid lacks a mapped parent"))
            .and_then(|p| p.render()),
        Ok(None) => Err(failure("partial acid lacks a preferred construction")),
        Err(e @ (NamingFailure::Unsupported { .. } | NamingFailure::Unresolved { .. })) => Err(e),
        Err(e) => return Err(e),
    };
    Ok(Some(OwnerSource {
        family: EsterOwnerFamily::Partial,
        graph,
        construction: None,
        designation,
        selected,
        section: SECTION,
    }))
}

// Construct the hydrogen-method name directly from the single
// esterified carboxyl group on the acid carbon skeleton. Other
// ester groups, e.g. an acetyloxy substituent, stay on that skeleton.
pub(crate) fn general(
    g: &ChemicalGraphV1,
    kind: NameKind,
) -> Result<Option<NamingResult>, NamingFailure> {
    if kind == NameKind::Preferred || !closed(g) {
        return Ok(None);
    }
    let facts = crate::chemistry::functional_occurrences(g).map_err(|m| invalid(&m))?;
    let free = facts
        .iter()
        .filter_map(|f| {
            if let F::Carboxyl {
                carbon, hydroxy, ..
            } = f
            {
                Some((carbon, hydroxy))
            } else {
                None
            }
        })
        .collect::<Vec<_>>();
    let [(root, oh)] = free.as_slice() else {
        return Ok(None);
    };
    let carbs = g
        .atoms
        .iter()
        .filter(|a| a.atomic_number == 6)
        .map(|a| a.id.clone())
        .collect::<BTreeSet<_>>();
    let skeleton = rooted_residue::component(g, root, oh, &carbs);
    let esters = facts
        .iter()
        .filter_map(|f| match f {
            F::Ester {
                carbon,
                oxygen,
                organyl,
                ..
            } if skeleton.contains(carbon) => Some((carbon, oxygen, organyl)),
            _ => None,
        })
        .collect::<Vec<_>>();
    let [(carbon, oxygen, organyl)] = esters.as_slice() else {
        return Ok(None);
    };
    let all = g
        .atoms
        .iter()
        .map(|a| a.id.clone())
        .collect::<BTreeSet<_>>();
    let atoms = rooted_residue::component(g, organyl, oxygen, &all);
    if !atoms.is_disjoint(&skeleton) || atoms.contains(*oh) {
        return Ok(None);
    }
    let Some(child) = rooted_residue::carbon_child(g, oxygen, organyl, &atoms, 0)? else {
        return Ok(None);
    };
    let mut acid = fragment(g, &all.difference(&atoms).cloned().collect(), "").0;
    acid.atoms
        .iter_mut()
        .find(|a| a.id == **oxygen)
        .ok_or_else(|| invalid("missing ester oxygen"))?
        .implicit_hydrogens = 1;
    crate::engine::validate_public_graph_semantics(&acid)?;
    let Some(parent) = plan::plan_organic_graph(&acid)?.and_then(|p| p.structure) else {
        return Ok(None);
    };
    let sites = parent
        .groups()
        .iter()
        .filter_map(|a| match &a.occurrence {
            F::Carboxyl { carbon, .. } if a.role == plan::GroupRole::PrincipalAcid => Some(carbon),
            _ => None,
        })
        .collect::<BTreeSet<_>>();
    if sites != BTreeSet::from([*carbon, *root]) {
        return Ok(None);
    }
    let mut label = String::new();
    if !same_rooted_component(&acid, oh, &acid, oxygen)? {
        let numbering = parent
            .numbering()
            .iter()
            .map(|n| n.atom.clone())
            .collect::<Vec<_>>();
        let loc = carboxylic_polyester::site_locant(&acid, &numbering, carbon)?;
        label = format!("{loc}-");
    }
    let mut anion = parent
        .render()?
        .name
        .strip_suffix("ic acid")
        .ok_or_else(|| failure("expected diacid ending"))?
        .to_string()
        + "ate";
    if kind == NameKind::Retained {
        if let Some((tail, word)) = [
            ("benzene-1,2-dicarboxylate", "phthalate"),
            ("benzene-1,3-dicarboxylate", "isophthalate"),
            ("benzene-1,4-dicarboxylate", "terephthalate"),
        ]
        .into_iter()
        .find(|(tail, _)| anion.ends_with(tail))
        {
            anion = anion.strip_suffix(tail).unwrap().to_owned() + word;
        } else {
            anion = match anion.as_str() {
                "oxalate" => "oxalate",
                "propanedioate" => "malonate",
                "butanedioate" => "succinate",
                "pentanedioate" => "glutarate",
                "hexanedioate" => "adipate",
                _ => return Ok(None),
            }
            .into();
        }
    }
    let word = replacement::terminal_word(&child)?;
    let word = if label.is_empty() {
        word
    } else if carboxylic_polyester::ester_bearing_organyl(&child) {
        enclose(&word)
    } else {
        carboxylic_polyester::organyl_word(&word, &child, 1)?
    };
    let mut n = result(format!("{label}{word} hydrogen {anion}"), kind, SECTION);
    n.decisions.push(trace(SECTION,&format!("mapped free acid {root}, ester carbon {carbon}, oxygen {oxygen} and organyl root {organyl}")));
    Ok(Some(n))
}
