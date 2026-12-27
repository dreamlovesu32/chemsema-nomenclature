//! P-51.3.1 and P-65.6.3.3.2.2. Distinguish the acid symmetry
//! from the alcohol identity. Keep the bridge and both physical rings.
use super::ester_assembly::{
    alcohol_path, map_ring, neighbours, physical_ring, EsterComponents, EsterCut,
};
use super::*;
use crate::english::{alkane, halogen::carbon_halogen_prefixes, plan, preferred};
const SECTION: &str = "P-65.6.3.3.2.2/P-15.3.2/P-51.3.1/P-14.5";
#[derive(Clone, Debug)]
struct Arm {
    ring: Vec<String>,
    link: usize,
    halo: Option<(usize, u8)>,
    alkyl: Vec<String>,
    site: EsterCut,
}
#[derive(Clone, Debug)]
pub(super) struct Bridge {
    oxygen: String,
    arms: [Arm; 2],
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
fn arm(g: &ChemicalGraphV1, parts: &EsterComponents, s: &EsterCut, bridge: &str) -> Option<Arm> {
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
        alkyl: alcohol_path(g, parts, s)?,
        site: s.clone(),
    })
}
pub(super) fn classify(g: &ChemicalGraphV1, parts: &EsterComponents) -> Option<Bridge> {
    let [a, b] = parts.sites.as_slice() else {
        return None;
    };
    if a.acid_component != b.acid_component
        || parts.components.len() != 3
        || !parts.independent_acid_alcohol_tree()
        || g.bonds.len() != g.atoms.len() + 1
    {
        return None;
    }
    let ids = &parts.components[a.acid_component];
    let mut links = g
        .atoms
        .iter()
        .filter(|x| x.atomic_number == 8 && ids.contains(&x.id) && x.id != a.oxo && x.id != b.oxo);
    let o = &links.next()?.id;
    if links.next().is_some() {
        return None;
    }
    let left = arm(g, parts, a, o)?;
    let right = arm(g, parts, b, o)?;
    if left.ring.iter().any(|id| right.ring.contains(id))
        || ids.len() != 17 + usize::from(left.halo.is_some()) + usize::from(right.halo.is_some())
    {
        return None;
    }
    Some(Bridge {
        oxygen: o.clone(),
        arms: [left, right],
    })
}
fn alkyl(n: usize) -> Result<String, NamingFailure> {
    Ok(format!("{}yl", plan::carbon_root(n)?))
}
impl MultipliedBenzoatePlan {
    pub fn graph(&self) -> &ChemicalGraphV1 {
        &self.graph
    }
    pub(super) fn mapping_decision(&self) -> RuleDecision {
        trace(SECTION,&format!("bridging O {} joins equivalent benzoate positions {:?}; each ester retains its original alcohol path",self.bridge.oxygen,self.bridge.arms.each_ref().map(|a|(&a.site.carbon,&a.ring[a.link-1],&a.alkyl))))
    }
    pub fn render(&self, kind: NameKind) -> Result<NamingResult, NamingFailure> {
        if kind == NameKind::Retained {
            return Err(failure("no retained complete multiplied ester"));
        }
        let [a, b] = &self.bridge.arms;
        let head = alcohol_words(a.alkyl.len(), b.alkyl.len())?;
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
pub(super) fn alcohol_words(a: usize, b: usize) -> Result<String, NamingFailure> {
    let x = alkyl(a)?;
    if a == b {
        return Ok(format!(
            "di{}",
            if multiplied_simple_enclosure(&x) {
                enclose(&x)
            } else {
                x
            }
        ));
    }
    let mut names = [x, alkyl(b)?];
    names.sort_by(|a, b| preferred::compare_iupac_alphanumerical_names(a, b));
    Ok(names.join(" "))
}
pub(super) fn multiplied(original: &ChemicalGraphV1, bridge: Bridge) -> MultipliedBenzoatePlan {
    MultipliedBenzoatePlan {
        graph: original.clone(),
        bridge,
    }
}
pub(super) fn length(word: &str) -> Result<usize, NamingFailure> {
    let n = word
        .strip_suffix("yl")
        .and_then(alkane::parse_alkane_root)
        .filter(|n| *n > 0)
        .ok_or_else(|| failure("unreviewed terminal alcohol on a multiplied acid"))?;
    if alkyl(n)? != word {
        return Err(failure("noncanonical alkyl root"));
    }
    Ok(n)
}
fn position(word: &str) -> Result<usize, NamingFailure> {
    word.parse::<usize>()
        .ok()
        .filter(|n| (2..=6).contains(n))
        .ok_or_else(|| invalid("benzoate ring position must lie between 2 and 6"))
}
struct Written {
    links: [usize; 2],
    alcohols: [usize; 2],
    halos: [Option<(usize, u8)>; 2],
}
impl Written {
    fn build(&self) -> Result<ChemicalGraphV1, NamingFailure> {
        plan::check_mapped_atom_budget(
            19 + self.alcohols[0] + self.alcohols[1] + self.halos.iter().flatten().count(),
        )?;
        let mut b = ester_assembly::Builder::default();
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
            b.ester_alkyl(c, self.alcohols[i]);
        }
        b.finish()
    }
}
pub(super) fn analyze_source(name: &str) -> Result<Option<OwnerSource>, NamingFailure> {
    let (before, group, repeated) = if let Some(s) = name.strip_suffix("-oxydibenzoate") {
        (s, None, None)
    } else if let Some((s, body)) = name
        .strip_suffix("benzoate)")
        .and_then(|v| v.split_once("-oxybis("))
    {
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
    let mut syntax = ordinary_locant_spelling(a, links[0])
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
    let (alcohols, d) = if let Some(w) = group {
        if !head.is_empty() || outer.is_some() {
            return Err(invalid("duplicate alcohol groups"));
        }
        syntax &= equivalent;
        ([length(w)?; 2], D::GeneralSystematic)
    } else if head.starts_with("1-") || head.starts_with("1′-") {
        let [one, two] = head.split(' ').collect::<Vec<_>>()[..] else {
            return Err(invalid("two numbered alcohol groups required"));
        };
        let parse = |word: &str| -> Result<(usize, usize), NamingFailure> {
            let (l, w) = word
                .split_once('-')
                .ok_or_else(|| invalid("missing ester position"))?;
            let i = match l {
                "1" => 0,
                "1′" => 1,
                _ => return Err(invalid("invalid ester locant")),
            };
            Ok((i, length(w)?))
        };
        let (i, x) = parse(one)?;
        let (j, y) = parse(two)?;
        if i == j {
            return Err(invalid("both alcohols assigned to one site"));
        }
        let mut ns = [0; 2];
        ns[i] = x;
        ns[j] = y;
        syntax &= !equivalent
            && x != y
            && preferred::compare_iupac_alphanumerical_names(&alkyl(x)?, &alkyl(y)?).is_lt();
        (ns, D::GeneralSystematic)
    } else {
        let ns = parse_alcohols(head)?;
        if ns[0] != ns[1] && !equivalent {
            return Err(NamingFailure::Ambiguous {
                message: "unequal benzoate positions need alcohol locants".into(),
            });
        }
        syntax &= head == alcohol_words(ns[0], ns[1])?;
        (
            ns,
            if equivalent {
                D::Preferred
            } else {
                D::GeneralSystematic
            },
        )
    };
    let graph = Written {
        links,
        alcohols,
        halos,
    }
    .build()?;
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

pub(super) fn parse_alcohols(head: &str) -> Result<[usize; 2], NamingFailure> {
    let ns = if let Some((x, y)) = head.split_once(' ') {
        [length(x)?, length(y)?]
    } else {
        let w = head
            .strip_prefix("di")
            .ok_or_else(|| invalid("missing alcohol multiplier"))?;
        [length(
            w.strip_prefix('(')
                .and_then(|v| v.strip_suffix(')'))
                .unwrap_or(w),
        )?; 2]
    };
    Ok(ns)
}
