//! P-25.2.1/P-64.2.1.3/P-64.3.1: retained parent plus mapped carbonyl and added indicated hydrogen.
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleSetId, graph::*};
use std::collections::BTreeSet;

#[derive(Clone)]
struct Plan {
    parent: &'static str,
    carbon_locant: usize,
    hydrogen_locant: usize,
    graph: ChemicalGraphV1,
    variants: Vec<ChemicalGraphV1>,
}
impl Plan {
    fn name(&self) -> String {
        format!(
            "{}-{}({}H)-one",
            self.parent.trim_end_matches('e'),
            self.carbon_locant,
            self.hydrogen_locant
        )
    }
    fn result(&self) -> NamingResult {
        use super::super::plan::decision;
        let mut decisions = vec![
            decision(
                "P-25.2.1",
                "mapped the retained fused nitrogen parent and its fusion atoms",
            ),
            decision(
                "P-59.2.2",
                "kept fixed parent numbering before locating carbonyl and hydrogen",
            ),
            decision(
                "P-58.2.2",
                "located the added indicated hydrogen by the residual double bonds",
            ),
            decision(
                "P-64.2.1",
                "expressed the ketonic carbonyl by a locanted one suffix",
            ),
        ];
        if self.hydrogen_locant == if self.parent == "quinoline" { 1 } else { 2 } {
            decisions.push(decision(
                "P-64.3.1",
                "located the carbonyl beside the retained ring nitrogen",
            ));
        }
        NamingResult {
            name: self.name(),
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions,
            warnings: vec![],
        }
    }
}
fn invalid(message: String) -> NamingFailure {
    NamingFailure::InvalidInput { message }
}
// Retained parents and their operation plans are immutable across calls.
fn plans() -> Result<&'static [Plan], NamingFailure> {
    static PLANS: std::sync::OnceLock<Result<Vec<Plan>, NamingFailure>> =
        std::sync::OnceLock::new();
    PLANS
        .get_or_init(build_plans)
        .as_ref()
        .map(Vec::as_slice)
        .map_err(Clone::clone)
}
fn build_plans() -> Result<Vec<Plan>, NamingFailure> {
    let mut plans = Vec::new();
    for (parent, h_locant) in [("quinoline", 1), ("isoquinoline", 2)] {
        let source = crate::english::p25_fused_parents::parse_p25_fused_parent(parent)?.graph;
        let n = source
            .atoms
            .iter()
            .position(|a| a.atomic_number == 7)
            .ok_or_else(|| invalid("retained parent lacks N".into()))?;
        let adjacency = (0..source.atoms.len())
            .map(|i| {
                source
                    .bonds
                    .iter()
                    .filter(|b| b.atoms.contains(&source.atoms[i].id))
                    .map(|b| {
                        source
                            .atoms
                            .iter()
                            .position(|a| {
                                a.id == *b
                                    .atoms
                                    .iter()
                                    .find(|id| *id != &source.atoms[i].id)
                                    .unwrap()
                            })
                            .unwrap()
                    })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let mut sites = Vec::new();
        for &c in adjacency[n]
            .iter()
            .filter(|&&i| source.atoms[i].atomic_number == 6 && adjacency[i].len() == 2)
        {
            // P-25.2.1: quinoline N1 has one nonfusion C neighbor (2).
            // Isoquinoline N2 neighbors C1 beside the fusion and ordinary C3.
            let c_locant = if h_locant == 1 {
                2
            } else if adjacency[c]
                .iter()
                .any(|&j| j != n && adjacency[j].len() == 3)
            {
                1
            } else {
                3
            };
            sites.push((c, c_locant, n, h_locant));
        }
        // P-59.2.2.2, P-58.2.2. Follow the quinoline perimeter from N1
        // toward C2, skipping the fusion edge. Fused positions 4a and 8a
        // are not numbered carbonyl or added-H sites in this operation.
        if parent == "quinoline" {
            let mut path = vec![n];
            while path.len() < source.atoms.len() {
                let current = *path.last().unwrap();
                let mut next = adjacency[current].iter().copied().filter(|&i| {
                    !path.contains(&i)
                        && !(adjacency[i].len() == 3
                            && (current == n || adjacency[current].len() == 3))
                });
                let Some(i) = next.next() else {
                    return Err(invalid("incomplete quinoline perimeter".into()));
                };
                if next.next().is_some() {
                    return Err(invalid("nonunique quinoline perimeter".into()));
                }
                path.push(i);
            }
            for c in 5..=8 {
                for h in 2..=4 {
                    sites.push((path[c], c, path[h - 1], h));
                }
            }
        }
        for (c, c_locant, added, h_locant) in sites {
            let mut graph = source.clone();
            graph.atoms[added].implicit_hydrogens += 1;
            graph.atoms[c].implicit_hydrogens = 0;
            for bond in &mut graph.bonds {
                bond.kind = BondKind::Single;
            }
            let oxygen = "fused-carbonyl:oxygen".to_owned();
            graph.atoms.push(AtomV1 {
                id: oxygen.clone(),
                atomic_number: 8,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 0,
            });
            graph.bonds.push(BondV1 {
                id: "fused-carbonyl:double".into(),
                atoms: [graph.atoms[c].id.clone(), oxygen.clone()],
                kind: BondKind::Double,
                dative_direction: None,
            });
            graph.components[0].atoms.push(oxygen);
            // P-14.1/P-64.3.1: every other parent carbon needs exactly one
            // additional bond order. All valid matchings are internal resonance
            // representatives, never a nomenclature tie broken by traversal order.
            fn matching(
                left: BTreeSet<usize>,
                adj: &[Vec<usize>],
                pairs: &mut Vec<(usize, usize)>,
                out: &mut Vec<Vec<(usize, usize)>>,
            ) {
                let Some(&i) = left.iter().next() else {
                    out.push(pairs.clone());
                    return;
                };
                for &j in &adj[i] {
                    if !left.contains(&j) {
                        continue;
                    }
                    let mut rest = left.clone();
                    rest.remove(&i);
                    rest.remove(&j);
                    pairs.push((i, j));
                    matching(rest, adj, pairs, out);
                    pairs.pop();
                }
            }
            let remaining = (0..source.atoms.len())
                .filter(|&i| i != added && i != c)
                .collect();
            let mut pairs = Vec::new();
            matching(remaining, &adjacency, &mut vec![], &mut pairs);
            let mut variants = Vec::new();
            for pairs in pairs {
                let mut candidate = graph.clone();
                for (i, j) in pairs {
                    let a = &source.atoms[i].id;
                    let b = &source.atoms[j].id;
                    candidate
                        .bonds
                        .iter_mut()
                        .find(|e| e.atoms.contains(a) && e.atoms.contains(b))
                        .unwrap()
                        .kind = BondKind::Double;
                }
                candidate.validate().map_err(invalid)?;
                // P-22/P-25: accept the independently encoded aromatic representation
                // only for this same proved parent operation and exact atom attributes.
                variants.push(candidate.clone());
                // A ring with an actual CH2 at the added-H site cannot be
                // replaced by an all-aromatic representation.
                if added != n {
                    continue;
                }
                let carbons = candidate
                    .atoms
                    .iter()
                    .filter(|a| a.atomic_number == 6)
                    .map(|a| a.id.clone())
                    .collect();
                if let Some(cycle) =
                    crate::chemistry::simple_carbon_cycle(&candidate, &carbons).map_err(invalid)?
                {
                    let core = cycle.into_iter().collect::<BTreeSet<_>>();
                    if candidate
                        .bonds
                        .iter()
                        .filter(|b| {
                            b.atoms.iter().all(|id| core.contains(id)) && b.kind == BondKind::Double
                        })
                        .count()
                        == 3
                    {
                        let mut aromatic = candidate.clone();
                        for b in &mut aromatic.bonds {
                            if b.atoms.iter().all(|id| core.contains(id)) {
                                b.kind = BondKind::Aromatic;
                            }
                        }
                        variants.push(aromatic);
                    }
                }
                let mut aromatic = candidate;
                for b in &mut aromatic.bonds {
                    if b.atoms
                        .iter()
                        .all(|id| source.atoms.iter().any(|a| &a.id == id))
                    {
                        b.kind = BondKind::Aromatic;
                    }
                }
                variants.push(aromatic);
            }
            if variants.is_empty() && added != n {
                continue;
            }
            let Some(graph) = variants.first().cloned() else {
                return Err(invalid(
                    "retained carbonyl operation has no valence-consistent matching".into(),
                ));
            };
            plans.push(Plan {
                parent,
                carbon_locant: c_locant,
                hydrogen_locant: h_locant,
                graph,
                variants,
            });
        }
    }
    Ok(plans)
}
// P-12.4/P-14.3: written digits survive construction as independent
// source properties. Normalization of a number never grants PIN to 01/02.
fn source_shape(name: &str) -> Option<(&str, usize, usize, bool)> {
    let stem = name.strip_suffix("-one")?;
    let (parent, sites) = stem.rsplit_once('-')?;
    let (carbon, h) = sites.split_once('(')?;
    let h = h.strip_suffix("H)")?;
    if !matches!(parent, "quinolin" | "isoquinolin") {
        return None;
    }
    let c = carbon.parse::<usize>().ok()?;
    let n = h.parse::<usize>().ok()?;
    Some((
        parent,
        c,
        n,
        c > 0 && n > 0 && c.to_string() == carbon && n.to_string() == h,
    ))
}
pub(super) fn source_section(name: &str) -> Option<&'static str> {
    source_shape(name)?;
    Some("P-64.2.1")
}
pub(crate) fn designation(name: &str) -> Option<Option<crate::english::general::NameDesignation>> {
    let (parent, c, n, qualified) = source_shape(name)?;
    let found = plans().ok()?.iter().any(|p| {
        p.parent.trim_end_matches('e') == parent && p.carbon_locant == c && p.hydrogen_locant == n
    });
    Some((qualified && found).then_some(crate::english::general::NameDesignation::Preferred))
}
pub(crate) fn parse(name: &str) -> Result<Option<(ChemicalGraphV1, NamingResult)>, NamingFailure> {
    let Some((parent, c, n, _)) = source_shape(name) else {
        return Ok(None);
    };
    for p in plans()? {
        if p.parent.trim_end_matches('e') == parent
            && p.carbon_locant == c
            && p.hydrogen_locant == n
        {
            return Ok(Some((p.graph.clone(), p.result())));
        }
    }
    Ok(None)
}
pub(crate) fn name(g: &ChemicalGraphV1) -> Result<Option<NamingResult>, NamingFailure> {
    // The retained two-ring parent has10 skeletal atoms/11 edges; CO
    // adds one O/edge. Exact isomorphism below remains the chemical proof.
    if g.atoms.len() != 11
        || g.bonds.len() != 12
        || g.atoms.iter().filter(|a| a.atomic_number == 6).count() != 9
        || g.atoms
            .iter()
            .filter(|a| a.atomic_number == 7 && a.implicit_hydrogens <= 1)
            .count()
            != 1
        || g.atoms.iter().filter(|a| a.atomic_number == 8).count() != 1
    {
        return Ok(None);
    }
    for p in plans()? {
        for candidate in &p.variants {
            if g.is_isomorphic_to(candidate).map_err(invalid)? {
                return Ok(Some(p.result()));
            }
        }
    }
    Ok(None)
}
