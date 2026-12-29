//! P-26, P-52.2.5.1, P-65.6.3.3.4.4. Linear carbocyclic phanes.
//! Each isolated carbon cycle is a node. Bridges retain their atom IDs.
use super::ester_assembly::{
    carbon_ring, diol_path, map_ring, neighbours, EsterComponents, EsterCut,
};
use super::*;
use crate::english::{
    advanced::{
        Amplificant, PhaneParentName, PrimeLocant, ReplacementPrefix, SimplifiedPhaneSkeleton,
    },
    alkane, orthography, plan, preferred as pref,
};
use std::collections::BTreeMap;
const SECTION: &str = "P-65.6.3.3.4.4/P-26/P-52.2.5.1/P-52.2.5.3";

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
    Diester,
}
#[derive(Debug, Clone, PartialEq, Eq)]
struct Ring {
    prefix: String,
    sites: Vec<usize>,
}
#[derive(Debug, Clone, PartialEq, Eq)]
struct Parent {
    length: usize,
    rings: BTreeMap<usize, Ring>,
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
    terminals: Option<super::ester_assembly::TerminalPair>,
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
fn composite((i, k): (usize, usize)) -> String {
    format!("{i}{}", orthography::superscript_number(k))
}
impl Parent {
    // In the isolated monocyclic path domain the full parent map
    // (including local acid sites) determines reflection symmetry.
    fn reflected(&self) -> Self {
        let mirror = |i: usize| self.length + 1 - i;
        Self {
            length: self.length,
            rings: self
                .rings
                .iter()
                .map(|(&i, v)| (mirror(i), v.clone()))
                .collect(),
            oxa: self.oxa.iter().rev().map(|&i| mirror(i)).collect(),
            oxo: self.oxo.iter().rev().map(|&i| mirror(i)).collect(),
            suffix: self
                .suffix
                .iter()
                .rev()
                .map(|&(i, k)| (mirror(i), k))
                .collect(),
            term: self.term.clone(),
        }
    }
    fn symmetric_acid(&self) -> bool {
        order_key(self) == order_key(&self.reflected())
    }

    fn hydride(&self) -> PhaneParentName {
        // P26.3.2.1: collect all equal attachment sets, including
        // nonconsecutive terminal rings, before applying the multiplier.
        let mut amplificants: Vec<Amplificant> = Vec::new();
        for (&n, ring) in &self.rings {
            let index = amplificants
                .iter()
                .position(|a| a.prefix == ring.prefix)
                .unwrap_or_else(|| {
                    amplificants.push(Amplificant {
                        prefix: ring.prefix.clone(),
                        superatoms: vec![],
                        attachments: vec![],
                        seniority: 0,
                    });
                    amplificants.len() - 1
                });
            let amp = &mut amplificants[index];
            let offset = amp
                .attachments
                .iter()
                .rposition(|a| a == &ring.sites)
                .map_or(amp.attachments.len(), |i| i + 1);
            amp.superatoms.insert(offset, n);
            amp.attachments.insert(offset, ring.sites.clone());
        }
        PhaneParentName {
            skeleton: SimplifiedPhaneSkeleton::Acyclic(self.length),
            amplificants,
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
    fn name(&self, head: &str) -> Result<String, NamingFailure> {
        let prefix = alkane::prefix_multiplier(self.oxo.len(), false)
            .ok_or_else(|| failure("oxo multiplier"))?;
        let suffix = alkane::prefix_multiplier(self.suffix.len(), false)
            .ok_or_else(|| failure("carboxylate multiplier"))?;
        let labels = self
            .suffix
            .iter()
            .copied()
            .map(composite)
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
        let head = if let Some(pair) = &self.terminals {
            let labels = (!pair.identical && !self.parent.symmetric_acid()).then(|| {
                [
                    composite(self.parent.suffix[0]),
                    composite(self.parent.suffix[1]),
                ]
            });
            pair.words(labels)?
        } else {
            "phenyl".into()
        };
        let mut n = result(self.parent.name(&head)?, NameKind::Preferred, SECTION);
        n.decisions.push(self.mapping_decision());
        Ok(n)
    }
}

// P26.4.1.2: the nearest direction fixes the second locant.
// The para case has equivalent directions, with no third substitution.
// Distinguish two repeating bridge families by actual ester cuts.
// Direct O-C(=O) bridges lead from a free phenoxy end to the suffix.
// Dicarbonyl bridges surround an alkylene dioxy segment.
fn component_ring(
    g: &ChemicalGraphV1,
    parts: &EsterComponents,
    index: usize,
) -> Option<(Vec<String>, String)> {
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
    let (ids, aromatic) = carbon_ring(g, &ids)?;
    let prefix = if aromatic {
        "benzena".into()
    } else {
        format!("cyclo{}ana", alkane::alkane_root(ids.len())?)
    };
    Some((ids, prefix))
}
// P26.4.1.1, P26.4.2.2 and P26.5.4.1. Superatom positions precede
// amplificant seniority and attachment sets, which precede skeletal oxygen positions.
// Compare the carboxylate suffix before the remaining oxo prefixes.
fn order_key(
    p: &Parent,
) -> (
    Vec<usize>,
    Vec<Vec<usize>>,
    Vec<Vec<usize>>,
    Vec<usize>,
    Vec<(usize, usize)>,
    Vec<usize>,
) {
    // P26.4.1.3: minimize positions by senior amplificant first,
    // keeping all occurrences together before considering the next.
    let mut groups: Vec<(&str, Vec<usize>)> = Vec::new();
    for (&n, ring) in &p.rings {
        if let Some((_, sites)) = groups.iter_mut().find(|(s, _)| *s == ring.prefix) {
            sites.push(n);
        } else {
            groups.push((&ring.prefix, vec![n]));
        }
    }
    groups.sort_by(|a, b| crate::english::advanced::compare_phane_amplificant_prefixes(a.0, b.0));
    (
        p.rings.keys().copied().collect(),
        groups.into_iter().map(|(_, sites)| sites).collect(),
        p.rings.values().map(|r| r.sites.clone()).collect(),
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
        let (cycle, prefix) = component_ring(g, parts, index)?;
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
                    Ring {
                        prefix,
                        sites: if first || next.is_none() {
                            vec![1]
                        } else {
                            vec![1, locant]
                        },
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
            Term::Diester => {
                let next = parts
                    .sites
                    .iter()
                    .find(|s| s.acid_component == index && s.carbon != incoming.carbon)?;
                let out = &neighbours(g, &next.carbon, &next.oxygen)?.id;
                let mut others = parts.sites.iter().filter(|s| {
                    s.alcohol_component == next.alcohol_component && s.oxygen != next.oxygen
                });
                let other = others.next();
                if others.next().is_some() {
                    return None;
                }
                let (ids, locant) = if first {
                    map_ring(&cycle, out, Some(via))?
                } else {
                    map_ring(&cycle, via, Some(out))?
                };
                rings.insert(
                    i,
                    Ring {
                        prefix,
                        sites: if first || other.is_none() {
                            vec![1]
                        } else {
                            vec![1, locant]
                        },
                    },
                );
                nodes.push(Node::Ring(ids));
                if first || other.is_none() {
                    suffix.push((i, locant));
                }
                let Some(other) = other else {
                    ports.push(next.oxygen.clone());
                    break;
                };
                nodes.extend([
                    Node::Carbonyl(next.carbon.clone()),
                    Node::Oxygen(next.oxygen.clone()),
                ]);
                // Each diol has exactly two oriented ester connections.
                // A ring bridge contributes one superatom and two
                // local attachment positions to the simplified skeleton.
                if let Some((cycle, prefix)) = component_ring(g, parts, next.alcohol_component) {
                    let (ids, local) = map_ring(&cycle, &next.organyl, Some(&other.organyl))?;
                    rings.insert(
                        nodes.len() + 1,
                        Ring {
                            prefix,
                            sites: vec![1, local],
                        },
                    );
                    nodes.push(Node::Ring(ids));
                } else {
                    let path = diol_path(g, parts, next, other)?;
                    nodes.extend(path.into_iter().map(|a| {
                        if a.atomic_number == 8 {
                            Node::Oxygen(a.id.clone())
                        } else {
                            Node::Carbon(a.id.clone())
                        }
                    }));
                }
                nodes.extend([
                    Node::Oxygen(other.oxygen.clone()),
                    Node::Carbonyl(other.carbon.clone()),
                ]);
                incoming = other;
            }
        }
    }
    // Every acid site must belong to a visited ring. A branched component
    // may not disappear from the selected path.
    let sites_per_acid = if term == Term::Phenyl { 1 } else { 2 };
    if seen.len() * sites_per_acid != parts.sites.len() {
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

// A monoester path starts at the unique suffix. Numbering can run
// from the opposite end when the inner rings have unlike connections.
// Reverse the physical nodes and remap each internal ring so its first
// attachment still faces the lower numbered node (P26.3.2.2).
fn orient_monoester(parent: &mut Parent, path: &mut [Node]) -> Option<()> {
    let reverse = parent.reflected();
    if order_key(&reverse) < order_key(parent) {
        for (&i, locants) in &parent.rings {
            if let [1, k] = locants.sites.as_slice() {
                let Node::Ring(ids) = &mut path[i - 1] else {
                    return None;
                };
                *ids = map_ring(ids, &ids[k - 1], Some(&ids[0]))?.0;
            }
        }
        path.reverse();
        *parent = reverse;
    }
    Some(())
}

// P52.2.5.3. For a linear chain of cyclic dicarboxylates,
// an unhandled ring system inside a diol still contributes at
// least one ring. A fused system is counted once. Do not fall
// through to a lower method when the linear threshold is proved.
fn requires_phane(g: &ChemicalGraphV1, parts: &EsterComponents) -> bool {
    let acids = parts.polyacid_ports();
    if acids.len() < 2 || acids.keys().any(|&i| component_ring(g, parts, i).is_none()) {
        return false;
    }
    let mut alcohols = BTreeMap::<usize, Vec<&String>>::new();
    for site in &parts.sites {
        alcohols
            .entry(site.alcohol_component)
            .or_default()
            .push(&site.organyl);
    }
    if alcohols.values().any(|ends| ends.len() > 2) {
        return false;
    }
    let mut rings = acids.len();
    let Ok(blocks) = crate::chemistry::biconnected_atom_blocks(g) else {
        return false;
    };
    for (index, ends) in &alcohols {
        if let [from, to] = ends.as_slice() {
            // A pendant ring or a substituted bridge also requires
            // prefix analysis. Restrict this guard to a whole block
            // between the two terminal ester oxygens.
            let ids = &parts.components[*index];
            if from != to
                && blocks.iter().any(|block| {
                    block.len() + 2 == ids.len()
                        && block.iter().all(|&i| ids.contains(&g.atoms[i].id))
                        && block.iter().any(|&i| &g.atoms[i].id == *from)
                        && block.iter().any(|&i| &g.atoms[i].id == *to)
                })
            {
                rings += 1;
            }
        }
    }
    // Each connection between consecutive acid rings has at least
    // two ester oxygens and two carbonyl carbons.
    eligible(rings + 4 * (acids.len() - 1), rings)
}

pub fn plan_phane_ester(
    original: &ChemicalGraphV1,
) -> Result<Option<PhaneEsterPlan>, NamingFailure> {
    if original.bonds.len() < original.atoms.len() + 3
        || !closed(original)
        || original
            .atoms
            .iter()
            .any(|a| !matches!(a.atomic_number, 6 | 7 | 8 | 9 | 17 | 35 | 53))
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
                && component_ring(g, &parts, start.alcohol_component)
                    .is_some_and(|(_, p)| p == "benzena") =>
        {
            candidate(g, &parts, start, Term::Phenyl)
        }
        [a, b]
            if parts.independent_acid_alcohol_tree()
                && parts.polyacid_ports().len() * 2 == parts.sites.len()
                && parts.polyacid_ports().values().all(|v| v.len() == 2) =>
        {
            let (Some(left), Some(right)) = (
                candidate(g, &parts, a, Term::Diester),
                candidate(g, &parts, b, Term::Diester),
            ) else {
                if requires_phane(g, &parts) {
                    return Err(NamingFailure::Unresolved {
                        message:
                            "linear phane ester requires an additional ring or bridge operation"
                                .into(),
                        rule_area: SECTION.into(),
                        causes: vec![],
                    });
                }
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
    let Some((mut parent, mut path, ports)) = chosen else {
        return Ok(None);
    };
    if parent.suffix.len() != ports.len()
        || (parent.term == Term::Phenyl && orient_monoester(&mut parent, &mut path).is_none())
    {
        return Ok(None);
    }
    let terminals = if parent.term == Term::Diester {
        let ends = ports
            .iter()
            .filter_map(|o| leaves.iter().copied().find(|s| s.oxygen == *o))
            .collect::<Vec<_>>();
        if ends.len() != 2 || ends[0].oxygen == ends[1].oxygen {
            return Ok(None);
        }
        let Some(pair) = super::ester_assembly::TerminalPair::on_linear_phane(
            g,
            &parts,
            &ends,
            parent.rings.len(),
        )?
        else {
            return Ok(None);
        };
        Some(pair)
    } else {
        None
    };
    Ok(Some(PhaneEsterPlan {
        terminals,
        graph: original.clone(),
        parent,
        path,
        ports,
    }))
}

#[path = "phane_ester_source.rs"]
mod source;
pub(crate) use source::analyze_source;
