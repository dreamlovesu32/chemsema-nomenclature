//! P-51.3.1 and P-65.6.3.3.2.2. Distinguish the acid symmetry
//! from the alcohol identity. Keep the bridge and both physical rings.
use super::ester_assembly::{
    alcohol_path, map_ring, neighbours, physical_ring, EsterComponents, EsterCut,
};
use super::*;
use crate::english::{alkane, plan, preferred};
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
        self.arms[0].link == self.arms[1].link && self.arms.iter().all(|a| a.halo.is_none())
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
    let (ring, loc) = map_ring(&cycle, root, Some(&link.id))?;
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
    if (left.halo.is_some() && right.halo.is_some())
        || left.ring.iter().any(|id| right.ring.contains(id))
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
        let mut n = result(
            format!("{head} {k},{k}′-oxydibenzoate"),
            NameKind::Preferred,
            SECTION,
        );
        n.decisions.push(self.mapping_decision());
        Ok(n)
    }
}
fn alcohol_words(a: usize, b: usize) -> Result<String, NamingFailure> {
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
fn length(word: &str) -> Result<usize, NamingFailure> {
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
    chlorine: Option<usize>,
}
impl Written {
    fn build(&self) -> Result<ChemicalGraphV1, NamingFailure> {
        plan::check_mapped_atom_budget(
            19 + self.alcohols[0] + self.alcohols[1] + usize::from(self.chlorine.is_some()),
        )?;
        let mut b = ester_assembly::Builder::default();
        let bridge = b.add(8, 0);
        for (i, k) in self.links.into_iter().enumerate() {
            let mut sites = vec![1, k];
            if i == 0 {
                sites.extend(self.chlorine);
            }
            let ring = b.benzene(&sites)?;
            b.join(bridge, ring[k - 1], BondKind::Single);
            if let (0, Some(pos)) = (i, self.chlorine) {
                let cl = b.add(17, 0);
                b.join(cl, ring[pos - 1], BondKind::Single);
            }
            let c = b.carbonyl();
            b.join(c, ring[0], BondKind::Single);
            let mut last = b.add(8, 0);
            b.join(c, last, BondKind::Single);
            for j in 1..=self.alcohols[i] {
                let next = b.add(6, if j == self.alcohols[i] { 3 } else { 2 });
                b.join(last, next, BondKind::Single);
                last = next;
            }
        }
        let components = vec![ComponentV1 {
            id: "acid".into(),
            atoms: b.atoms.iter().map(|a| a.id.clone()).collect(),
            count: 1,
        }];
        let g = ChemicalGraphV1 {
            schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
            atoms: b.atoms,
            bonds: b.bonds,
            components,
            stereo: vec![],
            assumptions: vec![],
        };
        crate::engine::validate_public_graph_semantics(&g)?;
        Ok(g)
    }
}
pub(super) fn analyze_source(name: &str) -> Result<Option<OwnerSource>, NamingFailure> {
    let (before, group) = if let Some(s) = name.strip_suffix("-oxydibenzoate") {
        (s, None)
    } else if let Some((s, x)) = name
        .strip_suffix(" benzoate)")
        .and_then(|v| v.split_once("-oxybis("))
    {
        (s, Some(x))
    } else {
        return Ok(None);
    };
    let (head, locants) = before.rsplit_once(' ').unwrap_or(("", before));
    let (chloro, locants) = match locants.split_once("-chloro-") {
        Some((pos, rest)) => (Some(pos), rest),
        None => (None, locants),
    };
    let (a, b) = locants
        .split_once(',')
        .ok_or_else(|| invalid("two bridge locants required"))?;
    let b = b
        .strip_suffix('′')
        .ok_or_else(|| invalid("second benzoate requires a prime"))?;
    let links = [position(a)?, position(b)?];
    let mut syntax = ordinary_locant_spelling(a, links[0])
        && ordinary_locant_spelling(b, links[1])
        && links[0] == links[1]
        && links[0] <= 4;
    let mut chlorine = None;
    let (alcohols, d) = if let Some(w) = group {
        if !head.is_empty() || chloro.is_some() {
            return Err(invalid("duplicate alcohol groups"));
        }
        ([length(w)?; 2], D::GeneralSystematic)
    } else if let Some(pos) = chloro {
        let [one, two] = head.split(' ').collect::<Vec<_>>()[..] else {
            return Err(failure(
                "need two numbered alcohol groups on the substituted acid",
            ));
        };
        let n = position(pos)?;
        if !ordinary_locant_spelling(pos, n) {
            syntax = false;
        }
        chlorine = Some(n);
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
        syntax &= preferred::compare_iupac_alphanumerical_names(&alkyl(x)?, &alkyl(y)?).is_lt()
            && (links[0] != 4 || n < 4);
        (ns, D::GeneralSystematic)
    } else {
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
        if ns[0] != ns[1] && links[0].min(8 - links[0]) != links[1].min(8 - links[1]) {
            return Err(NamingFailure::Ambiguous {
                message: "unequal benzoate positions need alcohol locants".into(),
            });
        }
        syntax &= head == alcohol_words(ns[0], ns[1])?;
        (ns, D::Preferred)
    };
    let graph = Written {
        links,
        alcohols,
        chlorine,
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
