//! P-31.2.3.1, P-61.5 and P-65.6.3.3.2.1. Number a partially
//! hydrogenated pyridine from N, retaining two external ester sites.
use super::ester_assembly::{map_ring, Builder, EsterComponents, TerminalPair};
use super::*;
use crate::english::{p61_prefix, plan};
const SECTION: &str = "P-65.6.3.3.2.1/P-31.2.3.1/P-61.5.1/P-61.5.2/P-14.5";
#[derive(Debug, Clone, PartialEq, Eq)]
struct Pattern {
    methyl: bool,
    phenyl: Option<Option<usize>>,
}
#[derive(Debug, Clone)]
pub struct HydropyridinePlan {
    graph: ChemicalGraphV1,
    ring: Vec<String>,
    sites: Vec<String>,
    aryl: Vec<String>,
    pattern: Pattern,
    terminals: TerminalPair,
}
impl HydropyridinePlan {
    pub fn graph(&self) -> &ChemicalGraphV1 {
        &self.graph
    }
    pub(super) fn mapping_decision(&self) -> RuleDecision {
        trace(SECTION,&format!("N-first 1,4-dihydro ring {:?}, 3,5-carbonyls {:?}, separately numbered 4-aryl {:?}",self.ring,self.sites,self.aryl))
    }
    pub fn render(&self, kind: NameKind) -> Result<NamingResult, NamingFailure> {
        if kind == NameKind::Retained {
            return Err(failure("no retained complete hydropyridine diester"));
        }
        let h = self.terminals.words(None)?;
        let mut prefixes = Vec::new();
        if self.pattern.methyl {
            prefixes.push("2,6-dimethyl".to_owned());
        }
        match self.pattern.phenyl {
            Some(Some(k)) => prefixes.push(format!("4-({k}-nitrophenyl)")),
            Some(None) => prefixes.push("4-phenyl".to_owned()),
            None => (),
        }
        prefixes.push("1,4-dihydropyridine-3,5-dicarboxylate".into());
        let mut n = result(
            format!("{h} {}", prefixes.join("-")),
            NameKind::Preferred,
            SECTION,
        );
        n.decisions.push(self.mapping_decision());
        Ok(n)
    }
}
fn extra<'a>(g: &'a ChemicalGraphV1, ring: &[String], i: usize) -> Option<Option<&'a AtomV1>> {
    let mut out = adjacent(g, &ring[i])
        .into_iter()
        .filter(|(a, _)| !ring.contains(&a.id));
    let Some((a, k)) = out.next() else {
        return Some(None);
    };
    (k == BondKind::Single && out.next().is_none()).then_some(Some(a))
}
fn ring_path(g: &ChemicalGraphV1, n: &AtomV1) -> Option<Vec<String>> {
    let ns = adjacent(g, &n.id);
    if ns.len() != 2
        || ns
            .iter()
            .any(|(a, k)| a.atomic_number != 6 || *k != BondKind::Single)
    {
        return None;
    }
    // Walk both unsaturated arms from N. Their shared saturated
    // neighbour fixes position 4 even with a Kekule phenyl attached.
    let beta = |alpha: &AtomV1| {
        let mut links = adjacent(g, &alpha.id)
            .into_iter()
            .filter(|(a, k)| a.atomic_number == 6 && *k == BondKind::Double);
        let id = links.next()?.0.id.clone();
        links.next().is_none().then_some(id)
    };
    let (left, right) = (beta(ns[0].0)?, beta(ns[1].0)?);
    let mut common = adjacent(g, &left).into_iter().filter(|(a, k)| {
        a.atomic_number == 6
            && *k == BondKind::Single
            && adjacent(g, &right)
                .iter()
                .any(|(b, k)| b.id == a.id && *k == BondKind::Single)
    });
    let center = common.next()?.0;
    if common.next().is_some()
        || adjacent(g, &center.id)
            .iter()
            .any(|(_, k)| *k != BondKind::Single)
    {
        return None;
    }
    let path = vec![
        n.id.clone(),
        ns[0].0.id.clone(),
        left,
        center.id.clone(),
        right,
        ns[1].0.id.clone(),
    ];
    (path.iter().collect::<BTreeSet<_>>().len() == 6).then_some(path)
}
pub(super) fn select(g: &ChemicalGraphV1) -> Result<Option<HydropyridinePlan>, NamingFailure> {
    if g.components.len() != 1
        || g.components[0].count != 1
        || !g.stereo.is_empty()
        || g.bonds.len() < g.atoms.len()
        || g.bonds.len() > g.atoms.len() + 3
        || g.atoms.iter().any(|a| {
            a.isotope.is_some()
                || a.radical != RadicalState::None
                || !matches!(a.atomic_number, 6 | 7 | 8 | 9 | 17 | 35 | 53)
        })
        || !g.free_valence_topology().is_ok_and(|f| f.sites.is_empty())
    {
        return Ok(None);
    }
    let mut ns = g
        .atoms
        .iter()
        .filter(|a| a.atomic_number == 7 && a.formal_charge == 0 && a.implicit_hydrogens == 1);
    let Some(n) = ns.next() else {
        return Ok(None);
    };
    if ns.next().is_some() {
        return Ok(None);
    }
    let facts = crate::chemistry::functional_occurrences(g).map_err(|m| invalid(&m))?;
    let Some(parts) = EsterComponents::from_facts(g, &facts)? else {
        return Ok(None);
    };
    let [a, b] = parts.sites.as_slice() else {
        return Ok(None);
    };
    if !parts.independent_acid_alcohol_tree()
        || a.acid_component != b.acid_component
        || a.alcohol_component == b.alcohol_component
    {
        return Ok(None);
    }
    plan::check_mapped_atom_budget(g.atoms.len())?;
    let Some(ring) = ring_path(g, n) else {
        return Ok(None);
    };
    let (Some(Some(c3)), Some(Some(c5))) = (extra(g, &ring, 2), extra(g, &ring, 4)) else {
        return Ok(None);
    };
    if BTreeSet::from([&c3.id, &c5.id]) != BTreeSet::from([&a.carbon, &b.carbon]) {
        return Ok(None);
    }
    let methyl = match (extra(g, &ring, 1), extra(g, &ring, 5)) {
        (Some(None), Some(None)) => false,
        (Some(Some(l)), Some(Some(r)))
            if l.atomic_number == 6
                && r.atomic_number == 6
                && l.implicit_hydrogens == 3
                && r.implicit_hydrogens == 3 =>
        {
            true
        }
        _ => return Ok(None),
    };
    let nitro = p61_prefix::carbon_nitro_sites(g)?;
    let mut aryl = Vec::new();
    let phenyl = match extra(g, &ring, 3) {
        Some(Some(root)) if root.atomic_number == 6 => {
            let ids = crate::english::rooted_residue::component(
                g,
                &root.id,
                &ring[3],
                &parts.components[a.acid_component],
            );
            let carbons = g
                .atoms
                .iter()
                .filter(|a| a.atomic_number == 6 && ids.contains(&a.id))
                .map(|a| a.id.clone())
                .collect::<BTreeSet<_>>();
            if carbons.len() != 6 {
                return Ok(None);
            }
            let Some(cycle) =
                crate::chemistry::simple_carbon_cycle(g, &carbons).map_err(|m| invalid(&m))?
            else {
                return Ok(None);
            };
            if cycle.len() != 6 {
                return Ok(None);
            }
            let aromatic = cycle.iter().all(|id| {
                adjacent(g, id)
                    .iter()
                    .filter(|(a, _)| carbons.contains(&a.id))
                    .all(|(_, k)| *k == BondKind::Aromatic)
            });
            let alternating = cycle.iter().all(|id| {
                let bonds = adjacent(g, id);
                let mut kinds = bonds
                    .iter()
                    .filter(|(a, _)| carbons.contains(&a.id))
                    .map(|(_, k)| *k);
                kinds.clone().any(|k| k == BondKind::Double) && kinds.any(|k| k == BondKind::Single)
            });
            if !aromatic && !alternating {
                return Ok(None);
            }
            let target = match nitro.as_slice() {
                [] => None,
                [(id, atoms)] if atoms.iter().all(|a| ids.contains(a)) => Some(id.as_str()),
                _ => return Ok(None),
            };
            let Some((order, k)) = map_ring(&cycle, &root.id, target) else {
                return Ok(None);
            };
            aryl = order;
            Some(target.map(|_| k))
        }
        Some(None) if nitro.is_empty() => None,
        _ => return Ok(None),
    };
    let core = &parts.components[a.acid_component];
    if g.bonds
        .iter()
        .filter(|b| b.atoms.iter().all(|id| core.contains(id)))
        .count()
        != core.len() + usize::from(phenyl.is_some())
    {
        return Ok(None);
    }
    let size = 6 + 4 + 2 * usize::from(methyl) + aryl.len() + 3 * nitro.len();
    if parts.components[a.acid_component].len() != size
        || g.atoms
            .iter()
            .any(|a| a.formal_charge != 0 && !nitro.iter().any(|(_, ids)| ids.contains(&a.id)))
    {
        return Ok(None);
    }
    // The two equal alpha substituents and the single para site
    // leave 3 and 5 equivalent on the acid before esterification.
    let Some(terminals) = TerminalPair::map(g, &parts, &[a, b])? else {
        return Ok(None);
    };
    Ok(Some(HydropyridinePlan {
        terminals,
        graph: g.clone(),
        ring,
        sites: vec![c3.id.clone(), c5.id.clone()],
        aryl,
        pattern: Pattern { methyl, phenyl },
    }))
}
impl Pattern {
    fn build(&self) -> Result<(ChemicalGraphV1, Vec<(String, String, String)>), NamingFailure> {
        plan::check_mapped_atom_budget(
            12 + 2 * usize::from(self.methyl)
                + self.phenyl.map_or(0, |v| 6 + 3 * usize::from(v.is_some())),
        )?;
        let mut b = Builder::default();
        let mut ports = Vec::new();
        let mut r = vec![b.add(7, 1)];
        for h in [
            u8::from(!self.methyl),
            0,
            if self.phenyl.is_some() { 1 } else { 2 },
            0,
            u8::from(!self.methyl),
        ] {
            r.push(b.add(6, h));
        }
        for i in 0..6 {
            b.join(
                r[i],
                r[(i + 1) % 6],
                if i == 1 || i == 4 {
                    BondKind::Double
                } else {
                    BondKind::Single
                },
            );
        }
        for pos in [2, 4] {
            let c = b.carbonyl();
            b.join(r[pos], c, BondKind::Single);
            ports.push(b.carboxyl_port(c)?);
        }
        if self.methyl {
            for pos in [1, 5] {
                let c = b.add(6, 3);
                b.join(r[pos], c, BondKind::Single);
            }
        }
        let mut nitro = None;
        if let Some(site) = self.phenyl {
            let aryl = b.benzene(&[1])?;
            b.join(r[3], aryl[0], BondKind::Single);
            nitro = site.map(|i| aryl[i - 1]);
        }
        let g = b.finish()?;
        if let Some(i) = nitro {
            return Ok((p61_prefix::append_nitro(g, i)?, ports));
        }
        Ok((g, ports))
    }
}
pub(super) fn analyze_source(name: &str) -> Result<Option<OwnerSource>, NamingFailure> {
    let Some(base) = name.strip_suffix("1,4-dihydropyridine-3,5-dicarboxylate") else {
        return Ok(None);
    };
    let Some((head, rest)) = base.rsplit_once(' ') else {
        return Ok(None);
    };
    let mut syntax = true;
    let (rest, methyl) = rest
        .strip_prefix("2,6-dimethyl-")
        .map_or((rest, false), |s| (s, true));
    let phenyl = match rest {
        "" => None,
        "4-phenyl-" => Some(None),
        _ => {
            let Some(pos) = rest
                .strip_prefix("4-(")
                .and_then(|s| s.strip_suffix("-nitrophenyl)-"))
            else {
                return Ok(None);
            };
            let i = pos
                .parse::<usize>()
                .ok()
                .filter(|k| (2..=6).contains(k))
                .ok_or_else(|| invalid("nitrophenyl site must be distinct from its attachment"))?;
            syntax &= ordinary_locant_spelling(pos, i);
            Some(Some(i))
        }
    };
    let written = Pattern { methyl, phenyl };
    let (reference, ports) = written.build()?;
    let Some(w) = carboxylic_polyester::allocate_organyls(head, &reference, &ports, &[3, 5])?
    else {
        return Ok(None);
    };
    syntax &= w.syntax && !w.explicit;
    let graph = w.graph;
    let plan = match select(&graph) {
        Ok(Some(plan)) => plan,
        Ok(None) => return Err(failure("hydropyridine ring does not match written roles")),
        Err(e @ NamingFailure::Unresolved { .. }) => {
            return Ok(Some(OwnerSource {
                family: EsterOwnerFamily::Hydropyridine,
                graph,
                construction: None,
                designation: None,
                selected: Err(e),
                section: SECTION,
            }))
        }
        Err(e) => return Err(e),
    };
    syntax &= plan.pattern == written;
    let selected = plan.render(NameKind::Preferred);
    Ok(Some(OwnerSource {
        family: EsterOwnerFamily::Hydropyridine,
        graph,
        construction: Some(EsterOwnerConstruction::Hydropyridine(plan)),
        designation: (syntax && selected.is_ok()).then_some(if w.general {
            D::GeneralSystematic
        } else {
            D::Preferred
        }),
        selected,
        section: SECTION,
    }))
}
