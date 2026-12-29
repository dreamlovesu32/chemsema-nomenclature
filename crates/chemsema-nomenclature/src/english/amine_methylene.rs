//! P-62.2.5.2(1),(2)(ii). Priming the second parent differs from
//! priming a geminal N within one parent (P-16.9.3).
use super::{
    ester_owner::{
        closed,
        ester_assembly::{Builder, fragment},
    },
    organic_parser::{self, OrganicPrincipalGroupAtoms as Group},
    plan::{self, GroupRole, ParentFamily},
    preferred, rooted_residue,
};
use crate::{NamingFailure as E, NamingResult, graph::*};
use std::collections::BTreeSet;
fn invalid(message: impl Into<String>) -> E {
    E::InvalidInput {
        message: message.into(),
    }
}
fn arm(
    g: &ChemicalGraphV1,
    n: &str,
    center: &str,
    ids: &BTreeSet<String>,
) -> Result<Option<(usize, usize, String)>, E> {
    let atoms = rooted_residue::component(g, n, center, ids);
    if atoms.len() * 2 + 1 != g.atoms.len() {
        return Ok(None);
    }
    let (mut a, _) = fragment(g, &atoms, n);
    a.atoms
        .iter_mut()
        .find(|v| v.id == n)
        .unwrap()
        .implicit_hydrogens = 2;
    let cs = a
        .atoms
        .iter()
        .filter(|v| v.atomic_number == 6)
        .map(|v| v.id.clone())
        .collect::<BTreeSet<_>>();
    let count = a.atoms.len() - cs.len();
    if cs.len() < 2
        || a.atoms
            .iter()
            .any(|v| v.atomic_number == 7 && v.implicit_hydrogens != 2)
    {
        return Ok(None);
    }
    if plan::chain(&a, &cs).is_none() && plan::benzene_cycle(&a, &cs, cs.first().unwrap()).is_none()
    {
        return Ok(None);
    }
    let Some(p) = plan::plan_organic_graph(&a)?.and_then(|p| p.structure) else {
        return Ok(None);
    };
    if !matches!(
        p.parent_family(),
        ParentFamily::SaturatedCarbonChain | ParentFamily::BenzeneParent
    ) || p.numbering().len() != cs.len()
        || p.groups().len() != count
        || p.groups()
            .iter()
            .any(|v| v.role != GroupRole::PrincipalAmine)
    {
        return Ok(None);
    }
    let root=p.groups().iter().find(|v|matches!(&v.occurrence,crate::chemistry::FunctionalOccurrence::Amino{nitrogen,..} if nitrogen==n)).ok_or_else(||invalid("missing bridge amine"))?;
    if p.groups()
        .iter()
        .filter(|v| v.parent_atom == root.parent_atom)
        .count()
        != 1
    {
        return Ok(None);
    }
    let numbered = p.with_multiplicative_attachment(&root.parent_atom)?;
    let locant = numbered
        .numbering()
        .iter()
        .position(|v| v.atom == root.parent_atom)
        .unwrap()
        + 1;
    Ok(Some((count, locant, numbered.render()?.name)))
}
pub(super) fn name(g: &ChemicalGraphV1) -> Result<Option<NamingResult>, E> {
    Ok(select(g)?.map(|(n, _)| n))
}
pub(super) fn select(g: &ChemicalGraphV1) -> Result<Option<(NamingResult, Option<String>)>, E> {
    if g.atoms
        .iter()
        .filter(|a| a.atomic_number == 7 && a.implicit_hydrogens == 1)
        .count()
        != 2
        || g.atoms.iter().any(|a| !matches!(a.atomic_number, 6 | 7))
        || !closed(g)
    {
        return Ok(None);
    }
    plan::check_mapped_atom_budget(g.atoms.len())?;
    let ns = g
        .atoms
        .iter()
        .filter(|a| a.atomic_number == 7 && a.implicit_hydrogens == 1)
        .map(|a| &a.id)
        .collect::<Vec<_>>();
    let mut centers = g.atoms.iter().filter(|a| {
        a.atomic_number == 6
            && a.implicit_hydrogens == 2
            && ns.iter().all(|n| {
                g.bonds.iter().any(|b| {
                    b.kind == BondKind::Single && b.atoms.contains(&a.id) && b.atoms.contains(n)
                })
            })
    });
    let Some(c) = centers.next() else {
        return Ok(None);
    };
    if centers.next().is_some() {
        return Ok(None);
    }
    let ids = g.atoms.iter().map(|a| a.id.clone()).collect();
    let Some(left) = arm(g, ns[0], &c.id, &ids)? else {
        return Ok(None);
    };
    let Some(right) = arm(g, ns[1], &c.id, &ids)? else {
        return Ok(None);
    };
    if left != right {
        return Ok(None);
    }
    let (count, locant, word) = left;
    let norm = crate::chemistry::normalized_benzene_representation(g).map_err(invalid)?;
    let l = locant.to_string();
    let facts =
        preferred::p45_1_single_center_eligibility(&norm, &c.id, &[&l, &l]).map_err(invalid)?;
    if !preferred::p51_3_1_multiplicative_criteria_met(facts.into()) {
        return Ok(None);
    }
    let (site, body) = if count == 1 {
        (
            "N".to_owned(),
            if word.contains('-') {
                format!("({word})")
            } else {
                word
            },
        )
    } else {
        (format!("N{locant}"), format!("({word})"))
    };
    let multiplied = format!("{site},{site}'-methylenedi{body}");
    // V3 p.102 and correction dated 2025-12-03 to P-15.3.2.2.1
    // supersede the earlier opposite PIN labels on p.517. Preserve
    // both characteristic groups on the methanediamine carrier.
    let (selected, alternative) = if count == 1 {
        let mut residues = Vec::new();
        for n in ns {
            let Some((mut units, _)) = super::amine_plan::subordinate_amino_children(g, n, &c.id)?
            else {
                return Ok(None);
            };
            if units.len() != 1 {
                return Ok(None);
            }
            residues.push(units.remove(0));
        }
        let mut words = std::collections::BTreeMap::new();
        for (i, child) in residues.iter().enumerate() {
            let key = plan::MappedNamePlan::n_child_word(child)?;
            let locant = if i == 0 {
                super::fundamentals::Locant::ItalicElement("N".into())
            } else {
                super::fundamentals::Locant::LetterPrimed {
                    symbol: "N".into(),
                    primes: i,
                }
            };
            words.entry(key).or_insert_with(Vec::new).push(locant);
        }
        if words.len() != 1 {
            return Ok(None);
        }
        let prefix = plan::MappedNamePlan::typed_prefix_units(words, false)?
            .remove(0)
            .1
            .replace('′', "'");
        (format!("{prefix}methanediamine"), Some(multiplied))
    } else {
        (multiplied, None)
    };
    Ok(Some((
        NamingResult {
            name: selected,
            kind: crate::NameKind::Preferred,
            language: crate::NamingLanguage::English,
            rule_set: crate::RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            warnings: vec![],
            decisions: vec![
                super::linear_polyamine::trace(
                    "P-62.2.5",
                    "attached the methylene group to equivalent nitrogen positions on separate parent structures",
                ),
                super::linear_polyamine::trace(
                    "P-45.1.1",
                    if count == 1 {
                        "P-15.3.2.2.1 (2025 correction): selected methanediamine over two monoamine copies"
                    } else {
                        "verified the rooted amine fragments, linking bonds and locants before multiplication"
                    },
                ),
            ],
        },
        alternative,
    )))
}
pub(super) fn parse(text: &str) -> Result<Option<ChemicalGraphV1>, E> {
    if let Some(prefix) = text
        .strip_suffix("methanediamine")
        .and_then(|s| s.strip_prefix("N,N'-"))
    {
        let source = format!("N1,N1'-{prefix}methane-1,1-diamine");
        return Ok(organic_parser::parse_organic_name(&source)?.map(|p| p.graph));
    }
    let Some((sites, base)) = text.split_once("-methylenedi") else {
        return Ok(None);
    };
    if !sites.starts_with('N') {
        return Ok(None);
    }
    let parent = base
        .strip_prefix('(')
        .and_then(|s| s.strip_suffix(')'))
        .unwrap_or(base);
    if !parent.ends_with("amine") {
        return Ok(None);
    }
    let Some(p) = organic_parser::parse_organic_name(parent)? else {
        return Ok(None);
    };
    if !p.ast.nitrogen_children.is_empty() || !p.ast.prefixes.is_empty() {
        return Ok(None);
    }
    let n = match p.principal_group {
        Some(Group::Amine { nitrogen, .. }) if sites == "N,N'" => nitrogen,
        Some(Group::Polyamine { sites: slots }) => {
            let Some((a, b)) = sites.split_once(',') else {
                return Ok(None);
            };
            let Some(i) = a
                .strip_prefix('N')
                .and_then(|s| s.parse::<usize>().ok())
                .filter(|i| *i > 0 && *i <= p.ast.carbons)
            else {
                return Ok(None);
            };
            if b != format!("N{i}'") {
                return Ok(None);
            }
            let matches = slots
                .iter()
                .filter(|(c, _)| *c == p.graph.atoms[i - 1].id)
                .collect::<Vec<_>>();
            let [(_, n)] = matches.as_slice() else {
                return Err(invalid(
                    "bridge requires one actual N at each designated carrier",
                ));
            };
            n.clone()
        }
        _ => return Ok(None),
    };
    plan::check_mapped_atom_budget(p.graph.atoms.len() * 2 + 1)?;
    let mut builder = Builder::default();
    let center = builder.add(6, 2);
    for _ in 0..2 {
        let mut copy = std::collections::BTreeMap::new();
        for a in &p.graph.atoms {
            let h = if a.id == n { 1 } else { a.implicit_hydrogens };
            copy.insert(a.id.clone(), builder.add(a.atomic_number, h));
        }
        for b in &p.graph.bonds {
            builder.join(copy[&b.atoms[0]], copy[&b.atoms[1]], b.kind);
        }
        builder.join(center, copy[&n], BondKind::Single);
    }
    Ok(Some(builder.finish()?))
}
