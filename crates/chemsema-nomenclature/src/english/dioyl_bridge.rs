//! P-15.3.1.2.2 and P-65.6.3.3.2.2. A central dioyl group
//! joins two outer diacids via ring units. Select the senior paths
//! before choosing the multiplicative or substitutive construction.
use super::ester_assembly::{
    map_ring, physical_ring, Builder, EsterComponents, EsterCut, TerminalPair,
};
use super::*;
use crate::english::{alkane, plan};
const SECTION: &str = "P-65.6.3.3.2.2.1/P-15.3.1.2.2.4/P-51.3.1";
#[derive(Debug, Clone)]
struct Side {
    ring: Vec<String>,
    aromatic: bool,
    link: usize,
    acid: Vec<String>,
    terminal: EsterCut,
}
#[derive(Debug, Clone)]
pub struct DioylBridgePlan {
    terminals: TerminalPair,
    graph: ChemicalGraphV1,
    center: Vec<String>,
    sides: [Side; 2],
}
impl Side {
    fn same_link(&self, other: &Self) -> bool {
        self.link == other.link
            && self.aromatic == other.aromatic
            && self.ring.len() == other.ring.len()
    }
}
fn acid_path(
    g: &ChemicalGraphV1,
    parts: &EsterComponents,
    a: &EsterCut,
    b: &EsterCut,
) -> Option<Vec<String>> {
    if a.acid_component != b.acid_component || a.carbon == b.carbon {
        return None;
    }
    let ids = &parts.components[a.acid_component];
    let mut path = vec![a.carbon.clone()];
    let mut previous = None;
    while path.len() < ids.len() {
        let id = path.last()?;
        if id == &b.carbon {
            break;
        }
        let mut neighbours = adjacent(g, id)
            .into_iter()
            .filter(|(n, _)| n.atomic_number == 6 && Some(&n.id) != previous.as_ref());
        let (n, BondKind::Single) = neighbours.next()? else {
            return None;
        };
        if neighbours.next().is_some() {
            return None;
        }
        previous = Some(id.clone());
        path.push(n.id.clone());
    }
    (path.len() >= 2 && path.len() + 2 == ids.len() && path.last() == Some(&b.carbon))
        .then_some(path)
}
fn side(g: &ChemicalGraphV1, parts: &EsterComponents, center: &EsterCut) -> Option<Side> {
    let inner = parts
        .sites
        .iter()
        .find(|s| s.alcohol_component == center.alcohol_component && s.carbon != center.carbon)?;
    let terminal = parts
        .sites
        .iter()
        .find(|s| s.acid_component == inner.acid_component && s.carbon != inner.carbon)?;
    let mut ids = parts.components[center.alcohol_component].clone();
    ids.remove(&center.oxygen);
    ids.remove(&inner.oxygen);
    let (cycle, aromatic) = if let Some(ring) = physical_ring(g, &ids) {
        (ring, true)
    } else {
        let ring = crate::chemistry::simple_carbon_cycle(g, &ids).ok()??;
        if ring.len() != ids.len()
            || g.bonds
                .iter()
                .any(|b| b.atoms.iter().all(|id| ids.contains(id)) && b.kind != BondKind::Single)
        {
            return None;
        }
        (ring, false)
    };
    let (ring, link) = map_ring(&cycle, &inner.organyl, Some(&center.organyl))?;
    let acid = acid_path(g, parts, inner, terminal)?;
    Some(Side {
        ring,
        aromatic,
        link,
        acid,
        terminal: terminal.clone(),
    })
}
struct ThreeAcids {
    index: usize,
    center: Vec<String>,
    sides: [Side; 2],
}

fn mapped_acids(
    g: &ChemicalGraphV1,
    parts: &EsterComponents,
) -> Result<Option<ThreeAcids>, NamingFailure> {
    if parts.sites.len() != 6
        || !(g.atoms.len() + 1..=g.atoms.len() + 3).contains(&g.bonds.len())
        || !parts.independent_acid_alcohol_tree()
    {
        return Ok(None);
    }
    let ports = parts.polyacid_ports();
    if ports.len() != 3 || ports.values().any(|v| v.len() != 2) {
        return Ok(None);
    }
    let degree = |i| {
        parts
            .sites
            .iter()
            .filter(|s| s.alcohol_component == i)
            .count()
    };
    if parts.sites.iter().any(|s| degree(s.alcohol_component) > 2) {
        return Ok(None);
    }
    let Some(mid) = ports
        .values()
        .find(|v| v.iter().all(|s| degree(s.alcohol_component) == 2))
    else {
        return Ok(None);
    };
    plan::check_mapped_atom_budget(g.atoms.len())?;
    let normalized =
        crate::chemistry::normalized_benzene_representation(g).map_err(|m| invalid(&m))?;
    let Some(center) = acid_path(&normalized, parts, mid[0], mid[1]) else {
        return Ok(None);
    };
    let (Some(a), Some(b)) = (
        side(&normalized, parts, mid[0]),
        side(&normalized, parts, mid[1]),
    ) else {
        return Ok(None);
    };
    if g.bonds.len() == g.atoms.len() + 3 {
        super::ester_assembly::TerminalPair::map(g, parts, &[&a.terminal, &b.terminal])?;
        return Ok(None);
    }
    Ok(Some(ThreeAcids {
        index: mid[0].acid_component,
        center,
        sides: [a, b],
    }))
}

// P44.3.2/P51.3.1. Each adjacent pair of senior diacids
// shares one diol. Return the excluded acid and terminal alcohol
// for each such choice. Equivalent outer arms instead use the
// full concatenated bridge (P65.6.3.3.2.2.1).
pub(super) fn adjacent_pairs(
    g: &ChemicalGraphV1,
    parts: &EsterComponents,
) -> Result<Vec<(usize, usize)>, NamingFailure> {
    let Some(ThreeAcids {
        center,
        sides: [a, b],
        ..
    }) = mapped_acids(g, parts)?
    else {
        return Ok(Vec::new());
    };
    let length = center.len();
    if a.acid.len() > length
        || b.acid.len() > length
        || a.same_link(&b) && a.acid.len() == b.acid.len()
    {
        return Ok(Vec::new());
    }
    Ok([(&a, &b), (&b, &a)]
        .into_iter()
        .filter(|(included, _)| included.acid.len() == length)
        .map(|(_, other)| {
            (
                other.terminal.acid_component,
                other.terminal.alcohol_component,
            )
        })
        .collect())
}

pub(super) fn select(
    g: &ChemicalGraphV1,
    parts: &EsterComponents,
    facts: &[crate::chemistry::FunctionalOccurrence],
) -> Result<Option<EsterOwnerConstruction>, NamingFailure> {
    let Some(ThreeAcids {
        index,
        center,
        sides: [a, b],
    }) = mapped_acids(g, parts)?
    else {
        return Ok(None);
    };
    // P44.1.1, P44.3.2, P65.6.3.3.4.2: each acid offers two
    // suffix sites. Rank the three actual carbon paths before asking
    // whether two senior parents can multiply (P51.3.1).
    let lengths = [center.len(), a.acid.len(), b.acid.len()];
    let longest = lengths[0].max(lengths[1]).max(lengths[2]);
    if a.same_link(&b) && lengths[1] == longest && lengths[2] == longest {
        let Some(terminals) = TerminalPair::map(g, parts, &[&a.terminal, &b.terminal])? else {
            return Err(failure("additional terminal group operation required"));
        };
        return Ok(Some(EsterOwnerConstruction::DioylBridge(DioylBridgePlan {
            terminals,
            graph: g.clone(),
            center,
            sides: [a, b],
        })));
    }
    if lengths[1] == lengths[2] && lengths[0] < longest {
        // P15.3.1.2.2.3/P51.3.3: unlike ring arms cannot
        // concatenate. Only the two outer acids remain tied.
        return Ok(carboxylic_polyester::compare_diacid_finalists(
            g,
            parts,
            facts,
            a.terminal.acid_component,
            b.terminal.acid_component,
        )?
        .map(EsterOwnerConstruction::CarboxylicPolyester));
    }
    let components = [index, a.terminal.acid_component, b.terminal.acid_component];
    let mut seniors = components
        .into_iter()
        .zip(lengths)
        .filter_map(|(component, len)| (len == longest).then_some(component));
    let Some(principal) = seniors.next() else {
        return Err(invalid("missing mapped senior diacid"));
    };
    if seniors.next().is_some() {
        // The same adjacent-pair owner must also select the result
        // when the source used a subordinate carboxylate spelling.
        return super::polyester_network::plan_network(g);
    }
    Ok(
        carboxylic_polyester::map_polyacid(g, parts, facts, principal, Some("P-44.3.2"))?
            .map(EsterOwnerConstruction::CarboxylicPolyester),
    )
}
impl DioylBridgePlan {
    pub fn graph(&self) -> &ChemicalGraphV1 {
        &self.graph
    }
    pub(super) fn mapping_decision(&self) -> RuleDecision {
        trace(
            SECTION,
            &format!(
                "mapped central dioyl {:?}, paired ring positions and terminal diacids {:?}",
                self.center,
                self.sides.each_ref().map(|s| (
                    &s.ring[0],
                    &s.ring[s.link - 1],
                    &s.acid,
                    &s.terminal.oxygen
                ))
            ),
        )
    }
    pub fn render(&self, kind: NameKind) -> Result<NamingResult, NamingFailure> {
        if kind == NameKind::Retained {
            return Err(failure("no retained dioyl bridge name"));
        }
        let a = &self.sides[0];
        let head = self.terminals.words(None)?;
        let center = dioyl_word(self.center.len())?;
        let acid = diacid_word(a.acid.len())?;
        let acid = if multiplied_simple_enclosure(&acid) {
            enclose(&acid)
        } else {
            acid
        };
        let unit = if a.aromatic {
            format!("oxy-{},1-phenylene", a.link)
        } else {
            format!(
                "oxycyclo{}ane-{},1-diyl",
                plan::carbon_root(a.ring.len())?,
                a.link
            )
        };
        let mut n = result(
            format!("{head} {center}bis({unit})di{acid}"),
            NameKind::Preferred,
            SECTION,
        );
        if self.center.len() == 2 || a.acid.len() == 2 {
            n.decisions.push(trace(
                "P-65.1.1.1/P-65.1.7.2.1",
                "two adjacent carbonyls retain oxalyl as a bridge or oxalate as an acid component",
            ));
        }
        if self.center.len() != a.acid.len() {
            n.decisions.push(trace("P-44.3.2/P-51.3.1", "both outer diacids are longer than the central dioyl path and have equivalent linking groups"));
        }
        n.decisions.push(self.mapping_decision());
        Ok(n)
    }
}
struct Written {
    saturated: Option<usize>,
    center: usize,
    acid: usize,
    link: usize,
}
// P-65.1.1.1 and P-65.1.7.2.1. Oxalyl is the two-port
// residue, distinct from the one-port oxalo prefix.
fn dioyl_word(n: usize) -> Result<String, NamingFailure> {
    Ok(if n == 2 {
        "oxalyl".into()
    } else {
        format!("{}anedioyl", plan::carbon_root(n)?)
    })
}

fn diacid_word(n: usize) -> Result<String, NamingFailure> {
    Ok(if n == 2 {
        "oxalate".into()
    } else {
        format!("{}anedioate", plan::carbon_root(n)?)
    })
}

pub(super) fn dioyl_length(word: &str) -> Result<Option<usize>, NamingFailure> {
    if word == "oxalyl" {
        return Ok(Some(2));
    }
    word.strip_suffix("dioyl").map(diacid).transpose()
}

fn diacid(base: &str) -> Result<usize, NamingFailure> {
    base.strip_suffix("ane")
        .and_then(alkane::parse_alkane_root)
        .filter(|n| *n >= 2)
        .ok_or_else(|| failure("straight-chain dioyl or diacid required"))
}
impl Written {
    fn build(&self) -> Result<(ChemicalGraphV1, Vec<(String, String, String)>), NamingFailure> {
        plan::check_mapped_atom_budget(
            self.center + 2 * (self.acid + self.saturated.unwrap_or(6)) + 12,
        )?;
        let mut g = Builder::default();
        let mut ports = Vec::new();
        let core = g.diacid_chain(self.center);
        for end in core {
            let ring = if let Some(size) = self.saturated {
                let ids = (1..=size)
                    .map(|i| g.add(6, if i == 1 || i == self.link { 1 } else { 2 }))
                    .collect::<Vec<_>>();
                for i in 0..size {
                    g.join(ids[i], ids[(i + 1) % size], BondKind::Single);
                }
                ids
            } else {
                g.benzene(&[1, self.link])?
            };
            let [near, far] = g.diacid_chain(self.acid);
            for (a, b) in [(end, ring[self.link - 1]), (near, ring[0])] {
                let o = g.add(8, 0);
                g.join(a, o, BondKind::Single);
                g.join(o, b, BondKind::Single);
            }
            ports.push(g.carboxyl_port(far)?);
        }
        Ok((g.finish()?, ports))
    }
}
pub(super) fn analyze_source(name: &str) -> Result<Option<OwnerSource>, NamingFailure> {
    let Some((head, body)) = name.split_once("bis(oxy") else {
        return Ok(None);
    };
    let (groups, base) = head.rsplit_once(' ').unwrap_or(("", head));
    let Some(center) = dioyl_length(base)? else {
        return Ok(None);
    };
    let (saturated, labels, tail) = if let Some(unit) = body.strip_prefix("cyclo") {
        let Some((root, rest)) = unit.split_once("ane-") else {
            return Ok(None);
        };
        let Some(size) = alkane::parse_alkane_root(root).filter(|n| *n >= 3) else {
            return Err(invalid("invalid cycloalkane bridge"));
        };
        let Some((labels, tail)) = rest.split_once("-diyl)") else {
            return Ok(None);
        };
        (Some(size), labels, tail)
    } else if let Some((labels, tail)) = body
        .strip_prefix('-')
        .and_then(|s| s.split_once("-phenylene)"))
    {
        (None, labels, tail)
    } else {
        return Ok(None);
    };
    let size = saturated.unwrap_or(6);
    let (left, right) = labels
        .split_once(',')
        .ok_or_else(|| invalid("need both ring locants"))?;
    let site = |v: &str| {
        v.parse::<usize>()
            .ok()
            .filter(|k| (1..=size).contains(k))
            .ok_or_else(|| invalid("invalid ring locant"))
    };
    let (x, y) = (site(left)?, site(right)?);
    if x == y {
        return Err(invalid("repeated ring locant"));
    }
    let link = 1 + x.abs_diff(y).min(size - x.abs_diff(y));
    let mut syntax = ordinary_locant_spelling(left, link)
        && right == "1"
        && (base == dioyl_word(center)? || base == "ethanedioyl");
    let (repeated, acid) = if groups.is_empty() {
        let Some((inside, rest, mark)) = crate::english::orthography::split_source_enclosure(
            tail.strip_prefix(" bis")
                .ok_or_else(|| invalid("missing multiplier"))?,
        )
        .map_err(|m| invalid(&m))?
        else {
            return Ok(None);
        };
        if !rest.is_empty() {
            return Err(invalid("trailing multiplied acid input"));
        }
        syntax &= mark == plan::derived_residue_marks(inside).0;
        let (alcohol, acid) = inside
            .split_once(' ')
            .ok_or_else(|| invalid("missing multiplied ester"))?;
        (Some(alcohol), acid)
    } else {
        let raw = tail
            .strip_prefix("di")
            .ok_or_else(|| invalid("missing multiplied acid"))?;
        let unit = raw
            .strip_prefix('(')
            .and_then(|s| s.strip_suffix(')'))
            .unwrap_or(raw);
        syntax &= (unit != raw) == multiplied_simple_enclosure(unit);
        (None, unit)
    };
    let n = if acid == "oxalate" {
        2
    } else {
        diacid(
            acid.strip_suffix("dioate")
                .ok_or_else(|| invalid("missing acid suffix"))?,
        )?
    };
    syntax &= acid == diacid_word(n)? || acid == "ethanedioate";
    let (reference, ports) = Written {
        saturated,
        center,
        acid: n,
        link,
    }
    .build()?;
    let (graph, d) = if let Some(word) = repeated {
        let Some((unit, count, _, q, _)) = super::polyester_network::organyl(word)? else {
            return Ok(None);
        };
        if count != 1 {
            return Err(invalid("one organyl per repeated diacid required"));
        }
        syntax &= q;
        (
            super::ester_assembly::attach(&reference, &ports, &[unit], &[0, 0])?,
            D::GeneralSystematic,
        )
    } else {
        let Some(w) = carboxylic_polyester::allocate_organyls(groups, &reference, &ports, &[1, 2])?
        else {
            return Ok(None);
        };
        syntax &= w.syntax && !w.explicit;
        (
            w.graph,
            if w.general {
                D::GeneralSystematic
            } else {
                D::Preferred
            },
        )
    };
    // A shorter pair can form a multiplicative source, but the
    // senior central diacid owns the substitutive preferred name.
    let d = if center > n || base == "ethanedioyl" || acid == "ethanedioate" {
        D::GeneralSystematic
    } else {
        d
    };
    let (construction, selected) = match select_carboxylic(&graph) {
        Ok(Some(p)) => {
            let selected = p.render(NameKind::Preferred);
            (Some(p), selected)
        }
        Ok(None) => (None, Err(failure("unresolved dioyl bridge selection"))),
        Err(e @ (NamingFailure::Unsupported { .. } | NamingFailure::Unresolved { .. })) => {
            (None, Err(e))
        }
        Err(e) => return Err(e),
    };
    Ok(Some(OwnerSource {
        family: EsterOwnerFamily::DioylBridge,
        graph,
        construction,
        designation: (syntax && selected.is_ok()).then_some(d),
        selected,
        section: SECTION,
    }))
}
