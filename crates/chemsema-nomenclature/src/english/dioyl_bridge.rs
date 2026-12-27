//! P-15.3.1.2.2 and P-65.6.3.3.2.2. A central dioyl group
//! connects two equivalent diacids via a pair of oxyphenylene groups.
use super::ester_assembly::{
    alcohol_path, map_ring, physical_ring, Builder, EsterComponents, EsterCut,
};
use super::*;
use crate::english::{alkane, plan};
const SECTION: &str = "P-65.6.3.3.2.2.1/P-15.3.1.2.2.4/P-51.3.1";
#[derive(Debug, Clone)]
struct Side {
    ring: Vec<String>,
    link: usize,
    acid: Vec<String>,
    alkyl: Vec<String>,
    terminal: EsterCut,
}
#[derive(Debug, Clone)]
pub struct DioylBridgePlan {
    graph: ChemicalGraphV1,
    center: Vec<String>,
    sides: [Side; 2],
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
    (path.len() >= 3 && path.len() + 2 == ids.len() && path.last() == Some(&b.carbon))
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
    let cycle = physical_ring(g, &ids)?;
    let (ring, link) = map_ring(&cycle, &inner.organyl, Some(&center.organyl))?;
    let acid = acid_path(g, parts, inner, terminal)?;
    let alkyl = alcohol_path(g, parts, terminal)?;
    Some(Side {
        ring,
        link,
        acid,
        alkyl,
        terminal: terminal.clone(),
    })
}
pub(super) fn select(
    g: &ChemicalGraphV1,
    parts: &EsterComponents,
) -> Result<Option<DioylBridgePlan>, NamingFailure> {
    if parts.sites.len() != 6
        || g.bonds.len() != g.atoms.len() + 1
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
    // For unlike dicarboxylate lengths a seniority comparison is still required.
    if a.link != b.link || a.acid.len() != b.acid.len() || a.acid.len() != center.len() {
        return Err(failure(
            "nonequivalent bridge arms or distinct diacid lengths need a separate method comparison",
        ));
    }
    Ok(Some(DioylBridgePlan {
        graph: g.clone(),
        center,
        sides: [a, b],
    }))
}
impl DioylBridgePlan {
    pub fn graph(&self) -> &ChemicalGraphV1 {
        &self.graph
    }
    pub(super) fn mapping_decision(&self) -> RuleDecision {
        trace(
            SECTION,
            &format!(
                "mapped central dioyl {:?}, paired phenylene positions and terminal diacids {:?}",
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
        let [a, b] = &self.sides;
        let head = super::multiplied_benzoate::alcohol_words(a.alkyl.len(), b.alkyl.len())?;
        let center = plan::carbon_root(self.center.len())?;
        let acid = plan::carbon_root(a.acid.len())?;
        let mut n = result(
            format!(
                "{head} {center}anedioylbis(oxy-{},1-phenylene)di{acid}anedioate",
                a.link
            ),
            NameKind::Preferred,
            SECTION,
        );
        n.decisions.push(self.mapping_decision());
        Ok(n)
    }
}
struct Written {
    center: usize,
    acid: usize,
    link: usize,
    ends: [usize; 2],
}
fn diacid(base: &str) -> Result<usize, NamingFailure> {
    base.strip_suffix("ane")
        .and_then(alkane::parse_alkane_root)
        .filter(|n| *n >= 3)
        .ok_or_else(|| failure("straight-chain dioyl or diacid required"))
}
impl Written {
    fn build(&self) -> Result<ChemicalGraphV1, NamingFailure> {
        plan::check_mapped_atom_budget(
            self.center + 2 * self.acid + 12 + 12 + self.ends.iter().sum::<usize>(),
        )?;
        let mut g = Builder::default();
        let core = g.diacid_chain(self.center);
        for (end, n) in core.into_iter().zip(self.ends) {
            let ring = g.benzene(&[1, self.link])?;
            let [near, far] = g.diacid_chain(self.acid);
            for (a, b) in [(end, ring[self.link - 1]), (near, ring[0])] {
                let o = g.add(8, 0);
                g.join(a, o, BondKind::Single);
                g.join(o, b, BondKind::Single);
            }
            g.ester_alkyl(far, n);
        }
        g.finish()
    }
}
pub(super) fn analyze_source(name: &str) -> Result<Option<OwnerSource>, NamingFailure> {
    let Some((head, body)) = name.split_once("dioylbis(oxy-") else {
        return Ok(None);
    };
    let Some((labels, tail)) = body.split_once("-phenylene)") else {
        return Ok(None);
    };
    let (groups, base) = head.rsplit_once(' ').unwrap_or(("", head));
    let center = diacid(base)?;
    let (left, right) = labels
        .split_once(',')
        .ok_or_else(|| invalid("need both phenylene locants"))?;
    let site = |v: &str| {
        v.parse::<usize>()
            .ok()
            .filter(|k| (1..=6).contains(k))
            .ok_or_else(|| invalid("invalid phenylene locant"))
    };
    let (x, y) = (site(left)?, site(right)?);
    if x == y {
        return Err(invalid("repeated phenylene locant"));
    }
    let link = 1 + x.abs_diff(y).min(6 - x.abs_diff(y));
    let mut syntax = ordinary_locant_spelling(left, link)
        && right == "1"
        && base == format!("{}ane", plan::carbon_root(center)?);
    let (ends, acid, d) = if groups.is_empty() {
        let (alcohol, acid) = tail
            .strip_prefix(" bis(")
            .and_then(|s| s.strip_suffix("dioate)"))
            .and_then(|s| s.split_once(' '))
            .ok_or_else(|| invalid("missing multiplied ester"))?;
        (
            [super::multiplied_benzoate::length(alcohol)?; 2],
            acid,
            D::GeneralSystematic,
        )
    } else {
        let acid = tail
            .strip_prefix("di")
            .and_then(|s| s.strip_suffix("dioate"))
            .ok_or_else(|| invalid("missing multiplied acid"))?;
        let ns = super::multiplied_benzoate::parse_alcohols(groups)?;
        syntax &= groups == super::multiplied_benzoate::alcohol_words(ns[0], ns[1])?;
        (ns, acid, D::Preferred)
    };
    let n = diacid(acid)?;
    syntax &= acid == format!("{}ane", plan::carbon_root(n)?);
    let graph = Written {
        center,
        acid: n,
        link,
        ends,
    }
    .build()?;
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
