//! P-66.1.1.3.5/P-51.3.1. Two identical saturated cyclic primary
//! carboxamides connected by an alpha,omega-alkanediylbis(azanediyl).
use super::{
    alkane::{alkane_parent_name, parse_alkane_root},
    ester_owner::{closed, ester_assembly::Builder},
    general::NameDesignation as D,
    naphthalene::neighbors,
    plan::carbon_chain,
    rooted_residue::component,
};
use crate::{
    NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
    chemistry::{FunctionalOccurrence, functional_occurrences, simple_carbon_cycle},
    graph::*,
};
use BondKind::{Double, Single};
use std::collections::BTreeSet;

pub(crate) fn prohibited(name: &str) -> bool {
    matches!(
        name,
        "3-chloropropionamide"
            | "4-chloro-N,N-dimethylbutyramide"
            | "2-chloronicotinamide"
            | "salicylamide"
    )
}
fn invalid(s: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput { message: s.into() }
}
struct Port {
    ring: Vec<String>,
    bridge_site: usize,
    nitrogen: String,
}
fn port(g: &ChemicalGraphV1, group: &(&str, &str, &str), all: &BTreeSet<String>) -> Option<Port> {
    let (c, o, n) = *group;
    let atom = |id: &str| g.atoms.iter().find(|a| a.id == id).unwrap();
    let root = neighbors(g, c)
        .find(|(id, k)| atom(id).atomic_number == 6 && *k == Single)?
        .0;
    if neighbors(g, c).count() != 3
        || atom(c).implicit_hydrogens != 0
        || neighbors(g, o).count() != 1
        || atom(o).implicit_hydrogens != 0
        || !neighbors(g, c).any(|x| x == (n, Single))
    {
        return None;
    }
    let carbons = component(g, root, c, all);
    let mut ring = simple_carbon_cycle(g, &carbons).ok()??;
    if ring.len() != carbons.len() || !(3..=20).contains(&ring.len()) {
        return None;
    }
    let start = ring.iter().position(|x| x == root)?;
    ring.rotate_left(start);
    let mut port = None;
    for (i, id) in ring.iter().enumerate() {
        let outside = neighbors(g, id)
            .filter(|(x, _)| !carbons.contains(*x))
            .collect::<Vec<_>>();
        if neighbors(g, id).count() != 2 + outside.len() {
            return None;
        }
        match (atom(id).implicit_hydrogens, i, outside.as_slice()) {
            (1, 0, [(x, Single)]) if *x == c => (),
            (2, _, []) => (),
            (1, _, [(x, Single)])
                if atom(x).atomic_number == 7
                    && atom(x).implicit_hydrogens == 1
                    && port.is_none()
                    && neighbors(g, x).count() == 2 =>
            {
                port = Some((i, x.to_string()))
            }
            _ => return None,
        }
    }
    let (mut i, nitrogen) = port?;
    if i > ring.len() - i {
        i = ring.len() - i;
        ring[1..].reverse()
    }
    Some(Port {
        ring,
        bridge_site: i + 1,
        nitrogen,
    })
}
pub(crate) fn name(g: &ChemicalGraphV1) -> Result<Option<NamingResult>, NamingFailure> {
    if g.atoms.len() + 1 != g.bonds.len()
        || !(16..=68).contains(&g.atoms.len())
        || g.atoms.iter().filter(|a| a.atomic_number == 7).count() != 4
        || !closed(g)
    {
        return Ok(None);
    }
    let facts = functional_occurrences(g).map_err(invalid)?;
    let amides = facts
        .iter()
        .filter_map(|f| {
            if let FunctionalOccurrence::PrimaryCarboxamide {
                carbon,
                oxygen,
                nitrogen,
            } = f
            {
                Some((carbon.as_str(), oxygen.as_str(), nitrogen.as_str()))
            } else {
                None
            }
        })
        .collect::<Vec<_>>();
    let [a, b] = amides.as_slice() else {
        return Ok(None);
    };
    if g.bonds.iter().any(|bond| {
        bond.kind != Single
            && !(bond.kind == Double
                && [a, b]
                    .iter()
                    .any(|x| bond.atoms.iter().all(|u| u == x.0 || u == x.1)))
    }) {
        return Ok(None);
    }
    let mut carbons = g
        .atoms
        .iter()
        .filter(|a| a.atomic_number == 6)
        .map(|a| a.id.clone())
        .collect::<BTreeSet<_>>();
    let (Some(left), Some(right)) = (port(g, a, &carbons), port(g, b, &carbons)) else {
        return Ok(None);
    };
    let i = left.bridge_site;
    let n = left.ring.len();
    if i != right.bridge_site || n != right.ring.len() || left.nitrogen == right.nitrogen {
        return Ok(None);
    }
    for id in left
        .ring
        .iter()
        .chain(&right.ring)
        .map(String::as_str)
        .chain([a.0, b.0])
    {
        if !carbons.remove(id) {
            return Ok(None);
        }
    }
    let k = carbons.len();
    if !(2..=20).contains(&k)
        || g.atoms.len() != 2 * n + 8 + k
        || g.atoms
            .iter()
            .any(|a| carbons.contains(&a.id) && a.implicit_hydrogens != 2)
    {
        return Ok(None);
    }
    let Some(chain) = carbon_chain(g, &carbons, false) else {
        return Ok(None);
    };
    let ends = [&chain[0], &chain[k - 1]];
    if ![&left, &right]
        .iter()
        .all(|p| neighbors(g, &p.nitrogen).any(|(x, _)| ends.iter().any(|e| x == e.as_str())))
    {
        return Ok(None);
    }
    let (Some(core), Some(parent)) = (alkane_parent_name(k), alkane_parent_name(n)) else {
        return Ok(None);
    };
    Ok(Some(NamingResult {
        name: format!("{i},{i}′-[{core}-1,{k}-diylbis(azanediyl)]di(cyclo{parent}-1-carboxamide)"),
        kind: NameKind::Preferred,
        language: NamingLanguage::English,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        warnings: vec![],
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.multiplied-amide".into(),
            source_section: "P-66.1.1.3.5/P-51.3.1/P-15.3".into(),
            summary: format!(
                "Equivalent carboxamide rings {:?} and {:?}, N sites {} and {} connected by {chain:?}",
                left.ring, right.ring, left.nitrogen, right.nitrogen
            ),
        }],
    }))
}
pub(super) fn source(name: &str) -> Result<Option<(ChemicalGraphV1, Option<D>)>, NamingFailure> {
    let Some((prefix, root)) = name
        .strip_suffix("ane-1-carboxamide)")
        .and_then(|s| s.split_once("-diylbis(azanediyl)]di(cyclo"))
    else {
        return Ok(None);
    };
    let Some((sites, core)) = prefix.split_once("′-[") else {
        return Ok(None);
    };
    let Some((l, r)) = sites.split_once(',') else {
        return Ok(None);
    };
    let Some((stem, end)) = core.split_once("ane-1,") else {
        return Ok(None);
    };
    let (Some(k @ 2..=20), Some(n @ 3..=20)) = (parse_alkane_root(stem), parse_alkane_root(root))
    else {
        return Ok(None);
    };
    let Ok(i) = l.parse::<usize>() else {
        return Ok(None);
    };
    if i < 2 || i > n || l != i.to_string() || l != r || end != k.to_string() {
        return Err(invalid("inconsistent amide parent or bridge positions"));
    }
    let mut b = Builder::default();
    let chain = (0..k).map(|_| b.add(6, 2)).collect::<Vec<_>>();
    for w in chain.windows(2) {
        b.join(w[0], w[1], Single)
    }
    for end in [chain[0], chain[k - 1]] {
        let ring = (1..=n)
            .map(|j| b.add(6, if j == 1 || j == i { 1 } else { 2 }))
            .collect::<Vec<_>>();
        for j in 0..n {
            b.join(ring[j], ring[(j + 1) % n], Single)
        }
        let c = b.carbonyl();
        let nh2 = b.add(7, 2);
        let nh = b.add(7, 1);
        b.join(c, nh2, Single);
        b.join(c, ring[0], Single);
        b.join(nh, ring[i - 1], Single);
        b.join(nh, end, Single);
    }
    Ok(Some((
        b.finish()?,
        (i <= n / 2 + 1).then_some(D::Preferred),
    )))
}
