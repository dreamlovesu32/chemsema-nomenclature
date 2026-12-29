//! P-66.1.1.3.4/P-25.3.3. N-phenyl sulfonamides with a naphthalene parent.
//! A primed site belongs to the rooted child, never to the fused periphery.
use super::{
    ester_owner::ester_assembly::attach_fragments,
    general::NameDesignation as D,
    halogen,
    naphthalene::{neighbors, numberings},
    organic_parser::{MononuclearSubstituentAst, OrganicPrefixAst, carbon_child_ast_graph},
    plan, rooted_residue,
};
use crate::{
    NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId, graph::*,
};
use std::collections::BTreeSet;

fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}
fn halo(word: &str) -> Option<u8> {
    halogen::carbon_halogen_prefixes()
        .find(|(_, w)| *w == word)
        .map(|p| p.0)
}
fn best(paths: &[Vec<String>], s: &str, sub: &str) -> Option<(usize, usize)> {
    paths
        .iter()
        .filter_map(|p| {
            Some((
                p.iter().position(|x| x == s)? + 1,
                p.iter().position(|x| x == sub)? + 1,
            ))
        })
        .min()
}
pub(crate) fn name(g: &ChemicalGraphV1) -> Result<Option<NamingResult>, NamingFailure> {
    if !g.atoms.iter().any(|a| a.atomic_number == 16) || !super::ester_owner::closed(g) {
        return Ok(None);
    }
    let by_z = |z| {
        g.atoms
            .iter()
            .filter(move |a| a.atomic_number == z)
            .collect::<Vec<_>>()
    };
    let (ss, nn) = (by_z(16), by_z(7));
    let ([s], [n]) = (ss.as_slice(), nn.as_slice()) else {
        return Ok(None);
    };
    let (s, n) = (*s, *n);
    if n.implicit_hydrogens != 1
        || s.implicit_hydrogens != 0
        || by_z(6).len() != 16
        || by_z(8).len() != 2
    {
        return Ok(None);
    }
    let atom = |id: &str| g.atoms.iter().find(|a| a.id == id).unwrap();
    let linked = |id: &str, z, k| {
        neighbors(g, id)
            .filter(|(a, b)| atom(a).atomic_number == z && *b == k)
            .map(|x| x.0.to_owned())
            .collect::<Vec<_>>()
    };
    let (a, b) = (
        linked(&s.id, 6, BondKind::Single),
        linked(&n.id, 6, BondKind::Single),
    );
    let ([port], [root]) = (a.as_slice(), b.as_slice()) else {
        return Ok(None);
    };
    if neighbors(g, &s.id).count() != 4
        || neighbors(g, &n.id).count() != 2
        || linked(&s.id, 8, BondKind::Double).len() != 2
        || linked(&s.id, 7, BondKind::Single) != [n.id.clone()]
    {
        return Ok(None);
    }
    let all = g
        .atoms
        .iter()
        .map(|a| a.id.clone())
        .collect::<BTreeSet<_>>();
    let parent = rooted_residue::component(g, port, &s.id, &all);
    let child = rooted_residue::component(g, root, &n.id, &all);
    // Two complete disjoint ring residues plus S, N and both oxo
    // atoms must account for the whole graph.
    if parent.len() != 11
        || child.len() != 7
        || !parent.is_disjoint(&child)
        || parent.len() + child.len() + 4 != all.len()
    {
        return Ok(None);
    }
    let ids = parent
        .iter()
        .filter(|x| atom(x).atomic_number == 6)
        .cloned()
        .collect::<BTreeSet<_>>();
    let Some(x) = parent.difference(&ids).next() else {
        return Ok(None);
    };
    let Some((_, word)) =
        halogen::carbon_halogen_prefixes().find(|(z, _)| *z == atom(x).atomic_number)
    else {
        return Ok(None);
    };
    let sites = linked(x, 6, BondKind::Single);
    let [site] = sites.as_slice() else {
        return Ok(None);
    };
    let Some((a, b)) = best(&numberings(g, &ids), port, site) else {
        return Ok(None);
    };
    if a == b
        || !child
            .iter()
            .any(|i| halogen::carbon_halogen_prefixes().any(|(z, _)| z == atom(i).atomic_number))
    {
        return Ok(None);
    }
    let Some(residue) = rooted_residue::carbon_child(g, &n.id, root, &child, 0)? else {
        return Ok(None);
    };
    let plan::SubstituentStructure::CarbonRing {
        aromatic: true,
        ref atoms,
        ..
    } = residue.structure
    else {
        return Ok(None);
    };
    if atoms.len() != 6 {
        return Ok(None);
    }
    let unit = plan::residue_branch_word(&residue)?;
    let prefixes = if super::preferred::compare_iupac_alphanumerical_names(word, &unit).is_lt() {
        format!("{b}-{word}-N-({unit})")
    } else {
        format!("N-({unit})-{b}-{word}")
    };
    Ok(Some(NamingResult {
        name: format!("{prefixes}naphthalene-{a}-sulfonamide"),
        kind: NameKind::Preferred,
        language: NamingLanguage::English,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        warnings: vec![],
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-66.1.1.3.4".into(),
            source_section: "P-66.1.1.3.4".into(),
            summary: format!(
                "numbered the N-phenyl residue at {root} separately from the fused parent S site {port} and halogen carrier {site}"
            ),
        }],
    }))
}

fn bounded(text: &str, limit: usize, qualified: &mut bool) -> Result<usize, NamingFailure> {
    let i = text
        .parse::<usize>()
        .map_err(|_| invalid("invalid aromatic position"))?;
    if !(1..=limit).contains(&i) {
        return Err(invalid("aromatic locant outside available positions"));
    }
    *qualified &= i.to_string() == text;
    Ok(i)
}
pub(super) fn source(name: &str) -> Result<Option<(ChemicalGraphV1, Option<D>)>, NamingFailure> {
    let Some((prefix, tail)) = name.rsplit_once("naphthalene-") else {
        return Ok(None);
    };
    let mut qualified = true;
    let mut primed = None;
    let (a, b, c, parent, child, d) = if let Some(a) = tail.strip_suffix("-sulfonanilide") {
        let Some((locants, word)) = prefix.split_once("-di") else {
            return Ok(None);
        };
        let Some((first, second)) = locants.split_once(',') else {
            return Ok(None);
        };
        let (prime, b, prime_first) = if first.ends_with(['′', '\'']) {
            (first, second, true)
        } else {
            (second, first, false)
        };
        let Some(c) = prime.strip_suffix(['′', '\'']) else {
            return Ok(None);
        };
        qualified &= prime.ends_with('′');
        primed = Some(prime_first);
        (a, b, c, word, word, D::GeneralSystematic)
    } else if let Some(a) = tail.strip_suffix("-sulfonamide") {
        let (left, right, child_first) = if let Some((r, l)) =
            prefix.strip_prefix("N-(").and_then(|x| x.split_once(")-"))
        {
            (l, r, true)
        } else if let Some((l, r)) = prefix.strip_suffix(')').and_then(|x| x.split_once("-N-(")) {
            (l, r, false)
        } else {
            return Ok(None);
        };
        let Some((b, word)) = left.split_once('-') else {
            return Ok(None);
        };
        let Some((c, other)) = right.strip_suffix("phenyl").and_then(|s| s.split_once('-')) else {
            return Ok(None);
        };
        qualified &= child_first
            == super::preferred::compare_iupac_alphanumerical_names(right, word).is_lt();
        (a, b, c, word, other, D::Preferred)
    } else {
        return Ok(None);
    };
    let (Some(x), Some(y)) = (halo(parent), halo(child)) else {
        return Ok(None);
    };
    let a = bounded(a, 8, &mut qualified)?;
    let b = bounded(b, 8, &mut qualified)?;
    let c = bounded(c, 6, &mut qualified)?;
    if let Some(first) = primed {
        qualified &= first == (c < b);
    }
    if a == b || c == 1 {
        return Err(invalid("overlapping ring attachments"));
    }
    let base = super::p25_fused_parents::p25_component_graph("naphthalene").map_err(invalid)?;
    let paths = numberings(&base, &base.atoms.iter().map(|a| a.id.clone()).collect());
    let p = paths
        .first()
        .ok_or_else(|| invalid("missing fused parent numbering"))?;
    qualified &= best(&paths, &p[a - 1], &p[b - 1]) == Some((a, b)) && c <= 4;
    let (mut group, root) = carbon_child_ast_graph(&MononuclearSubstituentAst::CarbonRing {
        carbons: 6,
        aromatic: true, parent_multiple_bonds:vec![],
        prefixes: vec![OrganicPrefixAst::Halogen {
            locant: c,
            atomic_number: y,
        }],
    })?;
    for (id, z, h, other, kind) in [
        ("amide-N", 7, 1, root.as_str(), BondKind::Single),
        ("sulfur", 16, 0, "amide-N", BondKind::Single),
        ("oxo1", 8, 0, "sulfur", BondKind::Double),
        ("oxo2", 8, 0, "sulfur", BondKind::Double),
    ] {
        group.atoms.push(AtomV1 {
            id: id.into(),
            atomic_number: z,
            isotope: None,
            formal_charge: 0,
            implicit_hydrogens: h,
            radical: RadicalState::None,
        });
        group.components[0].atoms.push(id.into());
        group.bonds.push(BondV1 {
            id: format!("link-{id}"),
            atoms: [other.into(), id.into()],
            kind,
            dative_direction: None,
        });
    }
    let id = "halogen".to_owned();
    let one = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: vec![AtomV1 {
            id: id.clone(),
            atomic_number: x,
            isotope: None,
            formal_charge: 0,
            implicit_hydrogens: 0,
            radical: RadicalState::None,
        }],
        components: vec![ComponentV1 {
            id: "substituent".into(),
            atoms: vec![id.clone()],
            count: 1,
        }],
        bonds: vec![],
        assumptions: vec![],
        stereo: vec![],
    };
    let graph = attach_fragments(
        &base,
        &[&p[a - 1], &p[b - 1]],
        &[(group, "sulfur".into()), (one, id)],
        &[0, 1],
    )?;
    Ok(Some((graph, qualified.then_some(d))))
}
