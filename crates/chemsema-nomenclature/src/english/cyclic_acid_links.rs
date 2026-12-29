//! P-45.1/P-51.3: two like saturated cyclic carboxylic acid parents.
//! Compare both physical junctions before deciding whether to multiply.
use super::{
    ester_assembly::{Builder, carbon_ring, map_ring, neighbours},
    *,
};
use crate::english::{alkane::parse_alkane_root, plan::carbon_root, preferred, rooted_residue};

#[derive(Clone, Copy, Debug, PartialEq)]
enum Link {
    Methylene,
    Oxy,
}
impl Link {
    fn word(self, multiplied: bool) -> &'static str {
        match (self, multiplied) {
            (Self::Methylene, true) => "methylene",
            (Self::Methylene, false) => "methyl",
            (Self::Oxy, _) => "oxy",
        }
    }
}

struct Arm {
    ring: Vec<String>,
    locant: usize,
}
struct Pair {
    arms: [Arm; 2],
    bridge: String,
    link: Link,
}

fn perceive(g: &ChemicalGraphV1) -> Result<Option<Pair>, NamingFailure> {
    use crate::chemistry::FunctionalOccurrence as F;
    if g.bonds.len() != g.atoms.len() + 1
        || !closed(g)
        || g.atoms.iter().any(|a| !matches!(a.atomic_number, 6 | 8))
        || g.bonds
            .iter()
            .filter(|b| b.kind != BondKind::Single)
            .count()
            != 2
    {
        return Ok(None);
    }
    let facts = crate::chemistry::functional_occurrences(g).map_err(|m| invalid(&m))?;
    let acids = facts
        .iter()
        .filter_map(|f| match f {
            F::Carboxyl {
                carbon, hydroxy, ..
            } => Some((carbon, hydroxy)),
            _ => None,
        })
        .collect::<Vec<_>>();
    let [(c1, o1), (c2, o2)] = acids.as_slice() else {
        return Ok(None);
    };
    let (Some(a), Some(b)) = (neighbours(g, c1, o1), neighbours(g, c2, o2)) else {
        return Ok(None);
    };
    let link = match g.atoms.iter().filter(|a| a.atomic_number == 8).count() {
        4 => Link::Methylene,
        5 => Link::Oxy,
        _ => return Ok(None),
    };
    let skeleton = g
        .atoms
        .iter()
        .filter(|a| a.atomic_number == 6 && a.id != **c1 && a.id != **c2)
        .map(|a| a.id.clone())
        .collect::<BTreeSet<_>>();
    // A single bridge between two CH ring junctions. Cutting a ring
    // methylene cannot leave two disjoint, complete monocyclic components.
    for center in g.atoms.iter().filter(|x| match link {
        Link::Methylene => x.atomic_number == 6 && x.implicit_hydrogens == 2,
        Link::Oxy => x.atomic_number == 8 && x.implicit_hydrogens == 0,
    }) {
        let edges = adjacent(g, &center.id);
        if edges.len() != 2
            || !edges.iter().all(|(x, k)| {
                *k == BondKind::Single && x.atomic_number == 6 && x.implicit_hydrogens == 1
            })
        {
            continue;
        }
        let left = rooted_residue::component(g, &a.id, &center.id, &skeleton);
        if left.contains(&b.id) {
            continue;
        }
        let right = rooted_residue::component(g, &b.id, &center.id, &skeleton);
        if left.len() != right.len() || left.len() + right.len() + 7 != g.atoms.len() {
            continue;
        }
        let arm = |ids: &BTreeSet<String>, acid_root: &str| {
            let (cycle, false) = carbon_ring(g, ids)? else {
                return None;
            };
            let end = edges.iter().find(|(x, _)| ids.contains(&x.id))?.0;
            let (ring, locant) = map_ring(&cycle, acid_root, Some(&end.id))?;
            Some(Arm { ring, locant })
        };
        if let (Some(x), Some(y)) = (arm(&left, &a.id), arm(&right, &b.id)) {
            return Ok(Some(Pair {
                arms: [x, y],
                bridge: center.id.clone(),
                link,
            }));
        }
    }
    Ok(None)
}

impl Pair {
    fn select(&self, g: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
        let [x, y] = &self.arms;
        let (a, b) = (x.locant.min(y.locant), x.locant.max(y.locant));
        let root = carbon_root(x.ring.len())?;
        let locants = [x.locant.to_string(), y.locant.to_string()];
        let eligibility = preferred::p45_1_single_center_eligibility(
            g,
            &self.bridge,
            &[&locants[0], &locants[1]],
        )
        .map_err(|m| invalid(&m))?;
        let multiply = preferred::p51_3_1_multiplicative_criteria_met(eligibility.into());
        if multiply != (a == b) {
            return Err(failure(
                "cyclic acid attachment and complete parent comparisons disagree",
            ));
        }
        let mut decisions = vec![trace(
            "P-45.1.1",
            &format!(
                "bridge {} joins numbered acid ring atoms {} and {}",
                self.bridge,
                x.ring[x.locant - 1],
                y.ring[y.locant - 1]
            ),
        )];
        let parent = format!("cyclo{root}ane-1-carboxylic acid");
        let name = if multiply {
            decisions.push(trace(
                "P-51.3.1",
                "identical cyclic acid arms have identical linkage and suffix locants",
            ));
            // Preserve the established public prime styles of the P-51 and P-65 examples.
            let prime = if self.link == Link::Oxy { "'" } else { "′" };
            format!("{a},{b}{prime}-{}di({parent})", self.link.word(true))
        } else {
            decisions.push(trace(
                "P-51.3.3",
                "unequal ring attachment locants require substitutive preference",
            ));
            decisions.push(trace(
                "P-45.2.2",
                "selected the lower prefix locant after equal acid suffix locants",
            ));
            format!(
                "{a}-[({b}-carboxycyclo{root}yl){}]{parent}",
                self.link.word(false)
            )
        };
        decisions.push(trace(
            "P-65.1.2.2.2",
            "both carboxyl carbons are external to their numbered rings",
        ));
        Ok(NamingResult {
            name,
            kind: NameKind::Preferred,
            language: NamingLanguage::English,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions,
            warnings: vec![],
        })
    }
}

pub(crate) fn name(g: &ChemicalGraphV1) -> Result<Option<NamingResult>, NamingFailure> {
    perceive(g)?.map(|p| p.select(g)).transpose()
}

// P-15.3/P-51.3.3: nonidentical attachment locants disqualify a
// multiplicative PIN but still denote a specific molecular graph.
pub(in crate::english) fn read(
    word: &str,
) -> Result<Option<(ChemicalGraphV1, Option<D>, NamingResult)>, NamingFailure> {
    let Some(body) = word
        .strip_suffix(')')
        .unwrap_or(word)
        .strip_suffix("ane-1-carboxylic acid")
    else {
        return Ok(None);
    };
    let Some((head, root)) = body.rsplit_once("cyclo") else {
        return Ok(None);
    };
    let Some(n) = parse_alkane_root(root).filter(|n| (3..=255).contains(n)) else {
        return Ok(None);
    };
    let multiplied = word.ends_with(')');
    let (first, second, link) = if multiplied {
        let Some((pair, connector)) = head.strip_suffix("di(").and_then(|s| s.split_once('-'))
        else {
            return Ok(None);
        };
        let Some((a, b)) = pair
            .strip_suffix(['′', '\''])
            .and_then(|s| s.split_once(','))
        else {
            return Ok(None);
        };
        let link = match connector {
            "methylene" => Link::Methylene,
            "oxy" => Link::Oxy,
            _ => return Ok(None),
        };
        (a, b, link)
    } else {
        let Some((a, child)) = head.split_once("-[(") else {
            return Ok(None);
        };
        let Some((b, child)) = child.split_once("-carboxycyclo") else {
            return Ok(None);
        };
        let Some(rest) = child.strip_prefix(root) else {
            return Ok(None);
        };
        let link = match rest {
            "yl)methyl]" => Link::Methylene,
            "yl)oxy]" => Link::Oxy,
            _ => return Ok(None),
        };
        (a, b, link)
    };
    let (Ok(a), Ok(b)) = (first.parse::<usize>(), second.parse::<usize>()) else {
        return Ok(None);
    };
    let mut build = Builder::default();
    let center = if link == Link::Oxy {
        build.add(8, 0)
    } else {
        build.add(6, 2)
    };
    for junction in [a, b] {
        let ring = build.saturated_ring(n, &[1, junction])?;
        let carbon = build.carbonyl();
        build.carboxyl_port(carbon)?;
        build.join(carbon, ring[0], BondKind::Single);
        build.join(center, ring[junction - 1], BondKind::Single);
    }
    let graph = build.finish()?;
    let Some(selected) = name(&graph)? else {
        return Ok(None);
    };
    let syntax = ordinary_locant_spelling(first, a)
        && ordinary_locant_spelling(second, b)
        && a <= n / 2 + 1
        && b <= n / 2 + 1
        && a <= b;
    let designation = syntax.then_some(if multiplied == (a == b) {
        D::Preferred
    } else {
        D::GeneralSystematic
    });
    Ok(Some((graph, designation, selected)))
}
