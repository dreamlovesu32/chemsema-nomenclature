//! P-51.3.1 and P-65.6.3.3.2.2. Distinguish the acid symmetry
//! from the alcohol identity. Keep the bridge and both physical rings.
use super::ester_assembly::{
    map_ring, neighbours, physical_ring, EsterComponents, EsterCut, TerminalPair,
};
use super::*;
use crate::english::halogen::carbon_halogen_prefixes;
const SECTION: &str = "P-65.6.3.3.2.2/P-15.3.2/P-51.3.1/P-14.5";
#[derive(Clone, Debug)]
struct Arm {
    ring: Vec<String>,
    link: usize,
    halo: Option<(usize, u8)>,
    site: EsterCut,
}
#[derive(Clone, Debug)]
pub(super) struct Bridge {
    oxygen: String,
    arms: [Arm; 2],
    terminals: TerminalPair,
}
#[derive(Clone, Debug)]
pub struct MultipliedBenzoatePlan {
    graph: ChemicalGraphV1,
    bridge: Bridge,
}
impl Bridge {
    pub(super) fn symmetric(&self) -> bool {
        self.arms[0].link == self.arms[1].link && self.arms[0].halo == self.arms[1].halo
    }
}
fn arm(g: &ChemicalGraphV1, s: &EsterCut, bridge: &str) -> Option<Arm> {
    let root = &neighbours(g, &s.carbon, &s.oxygen)?.id;
    let mut ids = BTreeSet::new();
    let mut stack = vec![root];
    while let Some(v) = stack.pop() {
        if !ids.insert(v.clone()) {
            continue;
        }
        if ids.len() > 6 {
            return None;
        }
        stack.extend(
            adjacent(g, v)
                .into_iter()
                .filter(|(a, k)| a.atomic_number == 6 && *k == BondKind::Aromatic)
                .map(|(a, _)| &a.id),
        );
    }
    let cycle = physical_ring(g, &ids)?;
    let link = adjacent(g, bridge)
        .into_iter()
        .find(|(a, k)| ids.contains(&a.id) && *k == BondKind::Single)?
        .0;
    let (mut ring, loc) = map_ring(&cycle, root, Some(&link.id))?;
    let mut halo = None;
    for (i, id) in ring.iter().enumerate() {
        for (a, k) in adjacent(g, id) {
            if ids.contains(&a.id) || a.id == s.carbon || a.id == bridge {
                continue;
            }
            if halo.is_some()
                || k != BondKind::Single
                || !matches!(a.atomic_number, 9 | 17 | 35 | 53)
            {
                return None;
            }
            halo = Some((i + 1, a.atomic_number));
        }
    }
    // P15.3.1.3: the linking group has the lower locant.
    // A para link leaves reflection free for the other prefix.
    if let Some((pos, z)) = halo {
        if loc == 4 && pos > 4 {
            ring[1..].reverse();
            halo = Some((8 - pos, z));
        }
    }
    Some(Arm {
        ring,
        link: loc,
        halo,
        site: s.clone(),
    })
}
pub(super) fn classify(
    g: &ChemicalGraphV1,
    parts: &EsterComponents,
) -> Result<Option<Bridge>, NamingFailure> {
    let [a, b] = parts.sites.as_slice() else {
        return Ok(None);
    };
    if a.acid_component != b.acid_component
        || parts.components.len() != 3
        || !parts.independent_acid_alcohol_tree()
        || !(g.atoms.len() + 1..=g.atoms.len() + 3).contains(&g.bonds.len())
    {
        return Ok(None);
    }
    let ids = &parts.components[a.acid_component];
    let mut links = g
        .atoms
        .iter()
        .filter(|x| x.atomic_number == 8 && ids.contains(&x.id) && x.id != a.oxo && x.id != b.oxo);
    let Some(o) = links.next().map(|s| &s.id) else {
        return Ok(None);
    };
    if links.next().is_some() {
        return Ok(None);
    }
    let (Some(left), Some(right)) = (arm(g, a, o), arm(g, b, o)) else {
        return Ok(None);
    };
    if left.ring.iter().any(|id| right.ring.contains(id))
        || ids.len() != 17 + usize::from(left.halo.is_some()) + usize::from(right.halo.is_some())
    {
        return Ok(None);
    }
    let Some(terminals) = TerminalPair::map(g, parts, &[a, b])? else {
        return Ok(None);
    };
    Ok(Some(Bridge {
        terminals,
        oxygen: o.clone(),
        arms: [left, right],
    }))
}
impl MultipliedBenzoatePlan {
    pub fn graph(&self) -> &ChemicalGraphV1 {
        &self.graph
    }
    pub(super) fn mapping_decision(&self) -> RuleDecision {
        trace(SECTION,&format!("bridging O {} joins equivalent benzoate positions {:?}; each ester retains its original alcohol path",self.bridge.oxygen,self.bridge.arms.each_ref().map(|a|(&a.site.carbon,&a.ring[a.link-1],&a.site.organyl))))
    }
    pub fn render(&self, kind: NameKind) -> Result<NamingResult, NamingFailure> {
        if kind == NameKind::Retained {
            return Err(failure("no retained complete multiplied ester"));
        }
        let a = &self.bridge.arms[0];
        let head = self.bridge.terminals.words(None)?;
        let k = a.link;
        let parent = if let Some((pos, z)) = a.halo {
            let (_, prefix) = carbon_halogen_prefixes()
                .find(|&(atom, _)| atom == z)
                .ok_or_else(|| invalid("unknown benzoate halogen"))?;
            format!("oxybis({pos}-{prefix}benzoate)")
        } else {
            "oxydibenzoate".to_owned()
        };
        let mut n = result(
            format!("{head} {k},{k}′-{parent}"),
            NameKind::Preferred,
            SECTION,
        );
        if a.halo.is_some() {
            n.decisions.push(trace(
                "P-15.3.2.4.1/P-61.3.1",
                "identical halogen and positions on both mapped benzoate rings",
            ));
        }
        n.decisions.push(self.mapping_decision());
        Ok(n)
    }
}
pub(super) fn multiplied(original: &ChemicalGraphV1, bridge: Bridge) -> MultipliedBenzoatePlan {
    MultipliedBenzoatePlan {
        graph: original.clone(),
        bridge,
    }
}
fn position(word: &str) -> Result<usize, NamingFailure> {
    word.parse::<usize>()
        .ok()
        .filter(|n| (2..=6).contains(n))
        .ok_or_else(|| invalid("benzoate ring position must lie between 2 and 6"))
}
struct Written {
    links: [usize; 2],
    halos: [Option<(usize, u8)>; 2],
}
impl Written {
    fn build(&self) -> Result<(ChemicalGraphV1, Vec<(String, String, String)>), NamingFailure> {
        let mut b = ester_assembly::Builder::default();
        let mut ports = Vec::new();
        let bridge = b.add(8, 0);
        for (i, k) in self.links.into_iter().enumerate() {
            let mut sites = vec![1, k];
            if let Some((pos, _)) = self.halos[i] {
                sites.push(pos);
            }
            let ring = b.benzene(&sites)?;
            b.join(bridge, ring[k - 1], BondKind::Single);
            if let Some((pos, z)) = self.halos[i] {
                let atom = b.add(z, 0);
                b.join(atom, ring[pos - 1], BondKind::Single);
            }
            let c = b.carbonyl();
            b.join(c, ring[0], BondKind::Single);
            ports.push(b.carboxyl_port(c)?);
        }
        Ok((b.finish()?, ports))
    }
}
pub(super) fn analyze_source(name: &str) -> Result<Option<OwnerSource>, NamingFailure> {
    let mut enclosure_ok = true;
    let (before, group, repeated) = if let Some(s) = name.strip_suffix("-oxydibenzoate") {
        (s, None, None)
    } else if let Some((s, raw)) = name.split_once("-oxybis") {
        let Some((inner, tail, mark)) =
            crate::english::orthography::split_source_enclosure(raw).map_err(|m| invalid(&m))?
        else {
            return Ok(None);
        };
        if !tail.is_empty() {
            return Ok(None);
        }
        let Some(body) = inner.strip_suffix("benzoate") else {
            return Ok(None);
        };
        enclosure_ok = mark == crate::english::plan::derived_residue_marks(inner).0;
        if let Some(w) = body.strip_suffix(' ') {
            (s, Some(w), None)
        } else {
            let Some((pos, prefix)) = body.split_once('-') else {
                return Ok(None);
            };
            let Some((z, _)) = carbon_halogen_prefixes().find(|&(_, w)| w == prefix) else {
                return Ok(None);
            };
            (s, None, Some((pos, z)))
        }
    } else {
        return Ok(None);
    };
    let (head, locants) = before.rsplit_once(' ').unwrap_or(("", before));
    let (outer, locants) = carbon_halogen_prefixes()
        .find_map(|(z, prefix)| {
            locants
                .split_once(&format!("-{prefix}-"))
                .map(|(pos, rest)| (Some((pos, z)), rest))
        })
        .unwrap_or((None, locants));
    let (a, b) = locants
        .split_once(',')
        .ok_or_else(|| invalid("two bridge locants required"))?;
    let b = b
        .strip_suffix('′')
        .ok_or_else(|| invalid("second benzoate requires a prime"))?;
    let links = [position(a)?, position(b)?];
    let mut syntax = enclosure_ok
        && ordinary_locant_spelling(a, links[0])
        && ordinary_locant_spelling(b, links[1])
        && links.iter().all(|&k| k <= 4);
    if outer.is_some() && repeated.is_some() {
        return Err(invalid("overlapping substituted benzoate scopes"));
    }
    let mut halos = [None; 2];
    if let Some((pos, z)) = repeated.or(outer) {
        let n = position(pos)?;
        syntax &= ordinary_locant_spelling(pos, n);
        halos[0] = Some((n, z));
        if repeated.is_some() {
            halos[1] = halos[0];
        }
    }
    // P15.3.2.4, P65.6.3.3.2.2. Reflect the complete ring about
    // position 1, never the bridge and halogen independently.
    for (k, halo) in links.into_iter().zip(halos) {
        if let Some((pos, _)) = halo {
            if k == pos {
                return Err(invalid("bridge and halogen occupy the same position"));
            }
            syntax &= k != 4 || pos < 4;
        }
    }
    let equivalent = (links[0] == links[1] && halos[0] == halos[1])
        || (links[0] == 8 - links[1] && halos[0] == halos[1].map(|(n, z)| (8 - n, z)));
    syntax &= if equivalent {
        links[0] == links[1] && halos[0] == halos[1]
    } else {
        repeated.is_none() && (outer.is_some() || links[0] < links[1])
    };
    let (reference, ports) = Written { links, halos }.build()?;
    // P15.3.2.1. Prime marks identify repeated parents. Convert
    // the two external positions to port indices only after checking
    // the entire label. Internal locants stay inside their organyl.
    let (graph, d) = if let Some(w) = group {
        if !head.is_empty() || outer.is_some() {
            return Err(invalid("duplicate alcohol groups"));
        }
        let Some((unit, count, _, q, _)) = super::polyester_network::organyl(w)? else {
            return Ok(None);
        };
        if count != 1 {
            return Err(invalid("one organyl per repeated unit required"));
        }
        syntax &= equivalent && q;
        (
            ester_assembly::attach(&reference, &ports, &[unit], &[0, 0])?,
            D::GeneralSystematic,
        )
    } else {
        let mut mapped = Vec::new();
        for token in head.split(' ') {
            if let Some(word) = token.strip_prefix("1′-") {
                mapped.push(format!("2-{word}"));
            } else if token.starts_with(|x: char| x.is_ascii_digit()) && !token.starts_with("1-") {
                return Err(invalid("invalid benzoate ester position"));
            } else {
                mapped.push(token.to_owned());
            }
        }
        let Some(w) = carboxylic_polyester::allocate_organyls(
            &mapped.join(" "),
            &reference,
            &ports,
            &[1, 2],
        )?
        else {
            return Ok(None);
        };
        syntax &= w.syntax && (!w.explicit || !equivalent && w.all_explicit);
        (
            w.graph,
            if equivalent && !w.general {
                D::Preferred
            } else {
                D::GeneralSystematic
            },
        )
    };
    let construction = match select_carboxylic(&graph) {
        Ok(c) => c,
        Err(e @ (NamingFailure::Unsupported { .. } | NamingFailure::Unresolved { .. })) => {
            return Ok(Some(OwnerSource {
                family: EsterOwnerFamily::MultipliedBenzoate,
                graph,
                construction: None,
                designation: None,
                selected: Err(e),
                section: SECTION,
            }))
        }
        Err(e) => return Err(e),
    };
    let selected = construction
        .as_ref()
        .ok_or_else(|| failure("unresolved multiplied acid comparison"))
        .and_then(|p| p.render(NameKind::Preferred));
    Ok(Some(OwnerSource {
        family: EsterOwnerFamily::MultipliedBenzoate,
        designation: (syntax && selected.is_ok()).then_some(d),
        graph,
        construction,
        selected,
        section: SECTION,
    }))
}
