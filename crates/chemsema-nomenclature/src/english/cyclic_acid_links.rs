//! P-45.1/P-51.3: linked rings with external acid or nitrile suffixes.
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
    Azanediyl,
}
impl Link {
    fn word(self, multiplied: bool) -> &'static str {
        match (self, multiplied) {
            (Self::Methylene, true) => "methylene",
            (Self::Methylene, false) => "methyl",
            (Self::Oxy, _) => "oxy",
            (Self::Azanediyl, true) => "azanediyl",
            (Self::Azanediyl, false) => "anilino",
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

// P-62.2.5.1 / P-66.5: two benzonitrile parents. Keep both
// nitrile carbons external when numbering the two complete cycles.
fn aromatic_nitrile_pair(g: &ChemicalGraphV1) -> Result<Option<Pair>, NamingFailure> {
    if !closed(g)
        || g.bonds.len() != g.atoms.len() + 1
        || g.atoms.iter().any(|a| !matches!(a.atomic_number, 6 | 7))
    {
        return Ok(None);
    }
    let facts = crate::chemistry::functional_occurrences(g).map_err(|m| invalid(&m))?;
    let nitriles = facts
        .iter()
        .filter_map(|f| match f {
            crate::chemistry::FunctionalOccurrence::Nitrile { carbon, nitrogen } => {
                Some((carbon, nitrogen))
            }
            _ => None,
        })
        .collect::<Vec<_>>();
    let [(c1, n1), (c2, n2)] = nitriles.as_slice() else {
        return Ok(None);
    };
    let ns = g
        .atoms
        .iter()
        .filter(|a| a.atomic_number == 7 && a.id != **n1 && a.id != **n2)
        .collect::<Vec<_>>();
    let [bridge] = ns.as_slice() else {
        return Ok(None);
    };
    let edges = adjacent(g, &bridge.id);
    if bridge.implicit_hydrogens != 1
        || edges.len() != 2
        || edges
            .iter()
            .any(|(a, k)| a.atomic_number != 6 || *k != BondKind::Single)
    {
        return Ok(None);
    }
    let core = g
        .atoms
        .iter()
        .filter(|a| a.atomic_number == 6 && a.id != **c1 && a.id != **c2)
        .map(|a| a.id.clone())
        .collect::<BTreeSet<_>>();
    let arm = |c: &str, n: &str| {
        let root = neighbours(g, c, n)?;
        let ids = rooted_residue::component(g, &root.id, &bridge.id, &core);
        let cycle = crate::english::plan::benzene_cycle(g, &ids, &root.id)?;
        let end = edges.iter().find(|(a, _)| ids.contains(&a.id))?.0;
        let (ring, locant) = map_ring(&cycle, &root.id, Some(&end.id))?;
        Some(Arm { ring, locant })
    };
    let (Some(a), Some(b)) = (arm(c1, n1), arm(c2, n2)) else {
        return Ok(None);
    };
    if a.ring.len() + b.ring.len() != core.len() || a.ring.iter().any(|x| b.ring.contains(x)) {
        return Ok(None);
    }
    Ok(Some(Pair {
        arms: [a, b],
        bridge: bridge.id.clone(),
        link: Link::Azanediyl,
    }))
}
pub(crate) fn nitrile_name(g: &ChemicalGraphV1) -> Result<Option<NamingResult>, NamingFailure> {
    if !g.bonds.iter().any(|b| b.kind == BondKind::Triple) {
        return Ok(None);
    }
    let Some(pair) = aromatic_nitrile_pair(g)? else {
        return Ok(None);
    };
    let normalized =
        crate::chemistry::normalized_benzene_representation(g).map_err(|m| invalid(&m))?;
    pair.select(&normalized).map(Some)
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
        Link::Azanediyl => false,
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
                "ring attachment and complete parent comparisons disagree",
            ));
        }
        let mut decisions = vec![crate::english::plan::decision(
            "P-45.1.1",
            &format!(
                "bridge {} joins numbered parent ring atoms {} and {}",
                self.bridge,
                x.ring[x.locant - 1],
                y.ring[y.locant - 1]
            ),
        )];
        if self.link == Link::Azanediyl {
            // P-62.2.3: anilino is the preferred prefix where the two
            // parent junctions differ. P-45.2.2 lowers the first locant.
            let name = if multiply {
                format!("{a},{b}'-azanediyldibenzonitrile")
            } else {
                format!("{a}-({b}-cyanoanilino)benzonitrile")
            };
            decisions.push(RuleDecision{rule_id:"en.iupac2013.p62.2.5.multiplicative-nomenclature".into(),source_section:"P-62.2.5".into(),
               summary:if multiply{"P-51.3.1: equivalent benzonitrile arms have matching NH junctions"}else{"P-51.3.3/P-45.2.2/P-62.2.3: the lower junction locant selects the benzonitrile parent with a cyanoanilino prefix"}.into()});
            return Ok(NamingResult {
                name,
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions,
                warnings: vec![],
            });
        }
        let parent = format!("cyclo{root}ane-1-carboxylic acid");
        let name = if multiply {
            decisions.push(crate::english::plan::decision(
                "P-51.3.1",
                "identical cyclic acid arms have identical linkage and suffix locants",
            ));
            // Preserve the established public prime styles of the P-51 and P-65 examples.
            let prime = if self.link == Link::Oxy { "'" } else { "′" };
            format!("{a},{b}{prime}-{}di({parent})", self.link.word(true))
        } else {
            decisions.push(crate::english::plan::decision(
                "P-51.3.3",
                "unequal ring attachment locants require substitutive preference",
            ));
            decisions.push(crate::english::plan::decision(
                "P-45.2.2",
                "selected the lower prefix locant after equal acid suffix locants",
            ));
            format!(
                "{a}-[({b}-carboxycyclo{root}yl){}]{parent}",
                self.link.word(false)
            )
        };
        decisions.push(RuleDecision{rule_id:"en.iupac2013.p-65.1.2.2".into(),source_section:"P-65.1.2.2.2".into(),summary:"both carboxyl carbons are external to their numbered rings".into()});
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

// P-15.3, P-62.2.3/.5.1. Both explicit substitutive spellings
// identify a ring attachment and a cyano position relative to NH.
pub(crate) fn nitrile_read(
    word: &str,
) -> Result<Option<(ChemicalGraphV1, Option<D>, NamingResult)>, NamingFailure> {
    let Some(body) = word.strip_suffix("benzonitrile") else {
        return Ok(None);
    };
    let (first, second, multiplied, anilino) = if let Some(ls) = body.strip_suffix("-azanediyldi") {
        let Some((a, b)) = ls
            .strip_suffix(['′', char::from(39)])
            .and_then(|s| s.split_once(','))
        else {
            return Ok(None);
        };
        (a, b, true, false)
    } else if let Some((a, b)) = body
        .strip_suffix("-cyanoanilino)")
        .and_then(|s| s.split_once("-("))
    {
        (a, b, false, true)
    } else if let Some((a, b)) = body
        .strip_suffix("-cyanophenyl)amino]")
        .and_then(|s| s.split_once("-[("))
    {
        (a, b, false, false)
    } else {
        return Ok(None);
    };
    let (Ok(a), Ok(b)) = (first.parse::<usize>(), second.parse::<usize>()) else {
        return Ok(None);
    };
    let mut builder = Builder::default();
    let bridge = builder.add(7, 1);
    for l in [a, b] {
        let ring = builder.benzene(&[1, l])?;
        let c = builder.add(6, 0);
        let n = builder.add(7, 0);
        builder.join(c, n, BondKind::Triple);
        builder.join(ring[0], c, BondKind::Single);
        builder.join(ring[l - 1], bridge, BondKind::Single);
    }
    let graph = builder.finish()?;
    let selected = nitrile_name(&graph)?.ok_or_else(|| invalid("unbound benzonitrile arms"))?;
    let syntax = ordinary_locant_spelling(first, a)
        && ordinary_locant_spelling(second, b)
        && a <= b
        && b <= 4;
    let d = syntax.then_some(if (multiplied && a == b) || (anilino && a < b) {
        D::Preferred
    } else {
        D::GeneralSystematic
    });
    Ok(Some((graph, d, selected)))
}
