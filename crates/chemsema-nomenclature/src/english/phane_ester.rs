//! P-26, P-52.2.5.1, P-65.6.3.3.4.4. Linear benzena phanes.
//! Each physical six-cycle is a node. Bridges retain their atom IDs.
use super::ester_assembly::{EsterComponents, EsterCut};
use super::*;
use crate::english::{
    advanced::{
        Amplificant, PhaneParentName, PrimeLocant, ReplacementPrefix, SimplifiedPhaneSkeleton,
    },
    alkane, orthography, plan, preferred as pref,
};
use std::collections::BTreeMap;
const SECTION: &str = "P-65.6.3.3.4.4/P-26/P-52.2.5.1";

#[derive(Debug, Clone, PartialEq, Eq)]
enum Node {
    Ring(Vec<String>),
    Carbon(String),
    Oxygen(String),
    Carbonyl(String),
}
#[derive(Debug, Clone, PartialEq, Eq)]
enum Term {
    Phenyl,
    Alkyl(usize),
}
#[derive(Debug, Clone, PartialEq, Eq)]
struct Parent {
    length: usize,
    rings: BTreeMap<usize, Vec<usize>>,
    oxa: Vec<usize>,
    oxo: Vec<usize>,
    suffix: Vec<(usize, usize)>,
    term: Term,
}
#[derive(Debug, Clone)]
pub struct PhaneEsterPlan {
    graph: ChemicalGraphV1,
    path: Vec<Node>,
    parent: Parent,
    ports: Vec<String>,
}
fn eligible(nodes: usize, count: usize) -> bool {
    pref::p52_2_5_phane_name_decision(pref::P5225PhaneProfile {
        cyclic: false,
        nodes,
        rings_or_ring_systems: count,
        terminal_rings_or_ring_systems: 2,
        mancude_ring_or_system_present: true,
        rings_not_ortho_or_peri_fused_to_phane_ring: 0,
    }) == pref::P5225PhaneNameDecision::LinearPhanePin
}
fn numbers(values: &[usize]) -> String {
    values
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",")
}
impl Parent {
    fn hydride(&self) -> PhaneParentName {
        // P26.3.2.1: collect all equal attachment sets, including
        // nonconsecutive terminal rings, before applying the multiplier.
        let mut grouped = Vec::<(Vec<usize>, Vec<usize>)>::new();
        for (&n, values) in &self.rings {
            if let Some((_, v)) = grouped.iter_mut().find(|(k, _)| k == values) {
                v.push(n);
            } else {
                grouped.push((values.clone(), vec![n]));
            }
        }
        let mut attachments = Vec::new();
        let mut superatoms = Vec::new();
        for (a, indices) in grouped {
            for i in indices {
                superatoms.push(i);
                attachments.push(a.clone());
            }
        }
        PhaneParentName {
            skeleton: SimplifiedPhaneSkeleton::Acyclic(self.length),
            amplificants: vec![Amplificant {
                prefix: "benzena".into(),
                superatoms,
                attachments,
                seniority: 0,
            }],
            replacements: self
                .oxa
                .iter()
                .map(|&number| ReplacementPrefix {
                    prefix: "oxa".into(),
                    locant: PrimeLocant {
                        number,
                        letter: None,
                        primes: 0,
                    },
                })
                .collect(),
        }
    }
    fn name(&self) -> Result<String, NamingFailure> {
        let head = match self.term {
            Term::Phenyl => "phenyl".into(),
            Term::Alkyl(n) => {
                let w = format!("{}yl", plan::carbon_root(n)?);
                let word = if multiplied_simple_enclosure(&w) {
                    enclose(&w)
                } else {
                    w
                };
                format!("di{word}")
            }
        };
        let prefix = alkane::prefix_multiplier(self.oxo.len(), false)
            .ok_or_else(|| failure("oxo multiplier"))?;
        let suffix = alkane::prefix_multiplier(self.suffix.len(), false)
            .ok_or_else(|| failure("carboxylate multiplier"))?;
        let labels = self
            .suffix
            .iter()
            .map(|(i, k)| format!("{i}{}", orthography::superscript_number(*k)))
            .collect::<Vec<_>>()
            .join(",");
        let parent = self.hydride().render().map_err(|m| failure(&m))?;
        Ok(format!(
            "{head} {}-{prefix}oxo-{parent}-{labels}-{suffix}carboxylate",
            numbers(&self.oxo)
        ))
    }
}
impl PhaneEsterPlan {
    pub fn graph(&self) -> &ChemicalGraphV1 {
        &self.graph
    }
    pub(super) fn mapping_decision(&self) -> RuleDecision {
        trace(
            SECTION,
            &format!(
                "mapped {} physical rings to {} ordered nodes; terminal ester oxygens {:?}",
                self.parent.rings.len(),
                self.path.len(),
                self.ports
            ),
        )
    }
    pub fn render(&self, kind: NameKind) -> Result<NamingResult, NamingFailure> {
        if kind == NameKind::Retained {
            return Err(failure("functional phane ester is not retained"));
        }
        let mut n = result(self.parent.name()?, NameKind::Preferred, SECTION);
        n.decisions.push(self.mapping_decision());
        Ok(n)
    }
}

// P26.4.1.2: the nearest direction fixes the second locant.
// The para case has equivalent directions, with no third substitution.
fn map_ring(cycle: &[String], from: &str, to: Option<&str>) -> Option<(Vec<String>, usize)> {
    let mut ids = cycle.to_vec();
    let start = ids.iter().position(|id| id == from)?;
    ids.rotate_left(start);
    let Some(to) = to else {
        return Some((ids, 1));
    };
    let distance = ids.iter().position(|id| id == to)?;
    if distance == 0 {
        return None;
    }
    if distance > 3 {
        ids[1..].reverse();
    }
    Some((ids, distance.min(6 - distance) + 1))
}
fn physical_ring(g: &ChemicalGraphV1, ids: &BTreeSet<String>) -> Option<Vec<String>> {
    if ids.len() != 6 {
        return None;
    }
    let ring = crate::chemistry::simple_carbon_cycle(g, ids).ok()??;
    if ring.len() != 6
        || g.bonds
            .iter()
            .any(|b| b.atoms.iter().all(|a| ids.contains(a)) && b.kind != BondKind::Aromatic)
    {
        return None;
    }
    Some(ring)
}
fn neighbours<'a>(g: &'a ChemicalGraphV1, id: &str, exclude: &str) -> Option<&'a AtomV1> {
    let mut iter = adjacent(g, id)
        .into_iter()
        .filter(|(n, _)| n.id != exclude && n.atomic_number == 6);
    let (n, BondKind::Single) = iter.next()? else {
        return None;
    };
    iter.next().is_none().then_some(n)
}

// Distinguish two repeating bridge families by actual ester cuts.
// Direct O-C(=O) bridges lead from a free phenoxy end to the suffix.
// Dicarbonyl bridges surround an alkylene dioxy segment.
fn acid_ring(g: &ChemicalGraphV1, parts: &EsterComponents, index: usize) -> Option<Vec<String>> {
    let mut ids = parts.components[index].clone();
    for s in &parts.sites {
        if s.acid_component == index {
            ids.remove(&s.carbon);
            ids.remove(&s.oxo);
        }
        if s.alcohol_component == index {
            ids.remove(&s.oxygen);
        }
    }
    physical_ring(g, &ids)
}
fn alcohol_path(g: &ChemicalGraphV1, parts: &EsterComponents, s: &EsterCut) -> Option<Vec<String>> {
    let ids = &parts.components[s.alcohol_component];
    let mut previous = &s.oxygen;
    let mut current = &s.organyl;
    let mut path = Vec::new();
    while path.len() < ids.len() {
        let a = g.atoms.iter().find(|a| &a.id == current)?;
        if a.atomic_number == 8 {
            break;
        }
        if a.atomic_number != 6 || !ids.contains(current) {
            return None;
        }
        path.push(current.clone());
        let mut next = adjacent(g, current)
            .into_iter()
            .filter(|(n, _)| &n.id != previous);
        let Some((n, kind)) = next.next() else {
            break;
        };
        if kind != BondKind::Single {
            return None;
        }
        if next.next().is_some() {
            return None;
        }
        previous = current;
        current = &n.id;
    }
    if path.is_empty()
        || path.len()
            + parts
                .sites
                .iter()
                .filter(|t| t.alcohol_component == s.alcohol_component)
                .count()
            != ids.len()
    {
        return None;
    }
    Some(path)
}
fn order_key(
    p: &Parent,
) -> (
    Vec<usize>,
    Vec<Vec<usize>>,
    Vec<usize>,
    Vec<(usize, usize)>,
    Vec<usize>,
) {
    (
        p.rings.keys().copied().collect(),
        p.rings.values().cloned().collect(),
        p.oxa.clone(),
        p.suffix.clone(),
        p.oxo.clone(),
    )
}
fn candidate(
    g: &ChemicalGraphV1,
    parts: &EsterComponents,
    start: &EsterCut,
    term: Term,
) -> Option<(Parent, Vec<Node>, Vec<String>)> {
    let mut incoming = start;
    let mut nodes = Vec::new();
    let mut rings = BTreeMap::new();
    let mut suffix = Vec::new();
    let mut ports = vec![start.oxygen.clone()];
    let mut seen = BTreeSet::new();
    loop {
        let index = incoming.acid_component;
        if !seen.insert(index) {
            return None;
        }
        let cycle = acid_ring(g, parts, index)?;
        let via = &neighbours(g, &incoming.carbon, &incoming.oxygen)?.id;
        let i = nodes.len() + 1;
        let first = i == 1;
        match term {
            Term::Phenyl => {
                let next = parts.sites.iter().find(|s| s.alcohol_component == index);
                let (ids, locant) = if first {
                    map_ring(&cycle, &next?.organyl, Some(via))?
                } else {
                    map_ring(&cycle, via, next.map(|s| s.organyl.as_str()))?
                };
                if first {
                    suffix.push((i, locant));
                }
                rings.insert(
                    i,
                    if first || next.is_none() {
                        vec![1]
                    } else {
                        vec![1, locant]
                    },
                );
                nodes.push(Node::Ring(ids));
                let Some(s) = next else {
                    break;
                };
                nodes.extend([
                    Node::Oxygen(s.oxygen.clone()),
                    Node::Carbonyl(s.carbon.clone()),
                ]);
                incoming = s;
            }
            Term::Alkyl(k) => {
                let next = parts
                    .sites
                    .iter()
                    .find(|s| s.acid_component == index && s.carbon != incoming.carbon)?;
                let out = &neighbours(g, &next.carbon, &next.oxygen)?.id;
                let other = parts.sites.iter().find(|s| {
                    s.alcohol_component == next.alcohol_component && s.oxygen != next.oxygen
                });
                let (ids, locant) = if first {
                    map_ring(&cycle, out, Some(via))?
                } else {
                    map_ring(&cycle, via, Some(out))?
                };
                rings.insert(
                    i,
                    if first || other.is_none() {
                        vec![1]
                    } else {
                        vec![1, locant]
                    },
                );
                nodes.push(Node::Ring(ids));
                if first || other.is_none() {
                    suffix.push((i, locant));
                }
                let path = alcohol_path(g, parts, next)?;
                let Some(other) = other else {
                    if path.len() != k {
                        return None;
                    }
                    ports.push(next.oxygen.clone());
                    break;
                };
                if path.last() != Some(&other.organyl) {
                    return None;
                }
                nodes.extend([
                    Node::Carbonyl(next.carbon.clone()),
                    Node::Oxygen(next.oxygen.clone()),
                ]);
                nodes.extend(path.into_iter().map(Node::Carbon));
                nodes.extend([
                    Node::Oxygen(other.oxygen.clone()),
                    Node::Carbonyl(other.carbon.clone()),
                ]);
                incoming = other;
            }
        }
    }
    // Every ester must belong to a visited ring. A branched component
    // may not disappear from the selected path.
    let per_ring = if term == Term::Phenyl { 1 } else { 2 };
    if seen.len() * per_ring != parts.sites.len() {
        return None;
    }
    if !eligible(nodes.len(), rings.len()) {
        return None;
    }
    let mut oxa = Vec::new();
    let mut oxo = Vec::new();
    for (i, node) in nodes.iter().enumerate() {
        match node {
            Node::Oxygen(_) => oxa.push(i + 1),
            Node::Carbonyl(_) => oxo.push(i + 1),
            _ => {}
        }
    }
    Some((
        Parent {
            length: nodes.len(),
            rings,
            oxa,
            oxo,
            suffix,
            term,
        },
        nodes,
        ports,
    ))
}

pub fn plan_phane_ester(
    original: &ChemicalGraphV1,
) -> Result<Option<PhaneEsterPlan>, NamingFailure> {
    if original.bonds.len() < original.atoms.len() + 3
        || !closed(original)
        || original
            .atoms
            .iter()
            .any(|a| !matches!(a.atomic_number, 6 | 8))
    {
        return Ok(None);
    }
    let g =
        &crate::chemistry::normalized_benzene_representation(original).map_err(|m| invalid(&m))?;
    let facts = crate::chemistry::functional_occurrences(g).map_err(|m| invalid(&m))?;
    let Some(parts) = EsterComponents::from_facts(g, &facts)? else {
        return Ok(None);
    };
    if parts.components.len() != parts.sites.len() + 1 || parts.sites.len() < 4 {
        return Ok(None);
    }
    plan::check_mapped_atom_budget(g.atoms.len())?;
    let leaves = parts
        .sites
        .iter()
        .filter(|s| {
            parts
                .sites
                .iter()
                .filter(|t| {
                    t.alcohol_component == s.alcohol_component
                        || t.acid_component == s.alcohol_component
                })
                .count()
                == 1
        })
        .collect::<Vec<_>>();
    let chosen = match leaves.as_slice() {
        [start]
            if parts.polyacid_ports().is_empty()
                && acid_ring(g, &parts, start.alcohol_component).is_some() =>
        {
            candidate(g, &parts, start, Term::Phenyl)
        }
        [a, b]
            if parts.independent_acid_alcohol_tree()
                && parts.polyacid_ports().len() * 2 == parts.sites.len()
                && parts.polyacid_ports().values().all(|v| v.len() == 2) =>
        {
            let Some(k) = alcohol_path(g, &parts, a).map(|v| v.len()) else {
                return Ok(None);
            };
            let (Some(left), Some(right)) = (
                candidate(g, &parts, a, Term::Alkyl(k)),
                candidate(g, &parts, b, Term::Alkyl(k)),
            ) else {
                return Ok(None);
            };
            if order_key(&left.0) <= order_key(&right.0) {
                Some(left)
            } else {
                Some(right)
            }
        }
        _ => None,
    };
    let Some((parent, path, ports)) = chosen else {
        return Ok(None);
    };
    // The supported linear domain contains one repeated attachment
    // pattern on the internal amplificants and equal bridge lengths.
    let sizes = parent.rings.keys().copied().collect::<Vec<_>>();
    if !sizes.windows(3).all(|p| p[1] - p[0] == p[2] - p[1])
        || !parent
            .rings
            .values()
            .filter(|v| v.len() > 1)
            .all(|a| a == &parent.rings[&sizes[1]])
        || parent.suffix.len() != ports.len()
    {
        return Ok(None);
    }
    Ok(Some(PhaneEsterPlan {
        graph: original.clone(),
        parent,
        path,
        ports,
    }))
}

#[path = "phane_ester_source.rs"]
mod source;
pub(crate) use source::analyze_source;
