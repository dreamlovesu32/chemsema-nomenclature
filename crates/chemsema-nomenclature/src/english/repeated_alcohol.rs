//! P-59.2.1.3, P-51.3.1. Separated alcohol parents retain their own
//! suffix numbering. Rank attachment positions only after suffix sites.
use super::*;
use crate::english::{
    alkane,
    ester_owner::{closed, ester_assembly::Builder},
    general::{self, NameDesignation as D},
    organic_parser, preferred, rooted_residue,
};
use crate::{NameInput, NameParseResult};

#[derive(Debug, Clone, PartialEq, Eq)]
enum Link {
    Ring {
        size: usize,
        second: usize,
        aromatic: bool,
        oxy: bool,
    },
    Single(u8, usize),
}
impl Link {
    fn count(&self) -> usize {
        match self {
            Self::Single(_, count) => *count,
            _ => 2,
        }
    }
    fn text(&self) -> Result<String, NamingFailure> {
        Ok(match *self {
            Self::Single(8, 2) => "oxy".into(),
            Self::Single(16, 2) => "sulfanediyl".into(),
            Self::Single(7, 2) => "azanediyl".into(),
            Self::Single(7, 3) => "nitrilo".into(),
            Self::Ring {
                size,
                second,
                aromatic,
                oxy,
            } => {
                let center = if aromatic {
                    format!("1,{second}-phenylene")
                } else {
                    format!("cyclo{}ane-1,{second}-diyl", carbon_root(size)?)
                };
                if oxy {
                    format!("[{center}bis(oxy)]")
                } else {
                    format!("({center})")
                }
            }
            _ => return Err(unsupported("unmapped alcohol bridge")),
        })
    }
}
#[derive(Debug, Clone, PartialEq, Eq)]
struct Arm {
    path: Vec<String>,
    position: usize,
    sites: Vec<usize>,
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct Repeat {
    center: Vec<String>,
    link: Link,
    arms: Vec<Arm>,
}
fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}
fn arm(
    g: &ChemicalGraphV1,
    root: &str,
    allowed: &BTreeSet<String>,
    groups: &[GroupAssignment],
) -> Option<Arm> {
    let ids = rooted_residue::component(g, root, "", allowed);
    let mut path = chain(g, &ids)?;
    let mut position = path.iter().position(|c| c == root)? + 1;
    let mut sites = groups
        .iter()
        .filter_map(|h| path.iter().position(|c| c == &h.parent_atom).map(|i| i + 1))
        .collect::<Vec<_>>();
    if sites.is_empty() {
        return None;
    }
    sites.sort_unstable();
    let n = path.len();
    let reversed = sites.iter().rev().map(|l| n + 1 - l).collect::<Vec<_>>();
    if (&reversed, n + 1 - position) < (&sites, position) {
        sites = reversed;
        position = n + 1 - position;
        path.reverse();
    }
    Some(Arm {
        path,
        position,
        sites,
    })
}

fn center(
    g: &ChemicalGraphV1,
    cs: &BTreeSet<String>,
    oh: &BTreeSet<String>,
) -> Result<Option<(Link, Vec<String>)>, NamingFailure> {
    let extra = g
        .atoms
        .iter()
        .filter(|a| a.atomic_number != 6 && !oh.contains(&a.id))
        .collect::<Vec<_>>();
    if g.bonds.len() + 1 == g.atoms.len() {
        let [a] = extra.as_slice() else {
            return Ok(None);
        };
        let k = neighbors(g, &a.id).len();
        if !matches!(
            (a.atomic_number, a.implicit_hydrogens, k),
            (8 | 16, 0, 2) | (7, 1, 2) | (7, 0, 3)
        ) {
            return Ok(None);
        }
        return Ok(Some((Link::Single(a.atomic_number, k), vec![a.id.clone()])));
    }
    if g.bonds.len() != g.atoms.len() {
        return Ok(None);
    }
    let Some(mut ring) = crate::chemistry::simple_carbon_cycle(g, cs).map_err(invalid)? else {
        return Ok(None);
    };
    let size = ring.len();
    let core = ring.iter().cloned().collect::<BTreeSet<_>>();
    let aromatic = benzene_cycle(g, &core, &ring[0]).is_some();
    if !aromatic && g.bonds.iter().any(|b| b.kind != BondKind::Single) {
        return Ok(None);
    }
    let mut exits = vec![];
    for (i, c) in ring.iter().enumerate() {
        for (to, k) in neighbors(g, c) {
            if core.contains(to) {
                continue;
            }
            if k != BondKind::Single || oh.contains(to) {
                return Ok(None);
            }
            exits.push((i, to));
        }
    }
    let [(a, x), (b, y)] = exits[..] else {
        return Ok(None);
    };
    if a == b || x == y {
        return Ok(None);
    }
    let oxy = !extra.is_empty();
    if oxy {
        if extra.len() != 2
            || !extra.iter().all(|o| {
                o.atomic_number == 8
                    && o.implicit_hydrogens == 0
                    && [x, y].contains(&o.id.as_str())
                    && neighbors(g, &o.id).len() == 2
            })
        {
            return Ok(None);
        }
        ring.extend([x.to_owned(), y.to_owned()]);
    }
    Ok(Some((
        Link::Ring {
            size,
            second: 1 + (b - a).min(size - (b - a)),
            aromatic,
            oxy,
        },
        ring,
    )))
}

pub(super) fn select(g: &ChemicalGraphV1) -> Result<Option<NameConstructionPlan>, NamingFailure> {
    let oh = g
        .atoms
        .iter()
        .filter(|a| a.atomic_number == 8 && a.implicit_hydrogens == 1)
        .map(|a| a.id.clone())
        .collect::<BTreeSet<_>>();
    if oh.len() < 2
        || !g
            .atoms
            .iter()
            .all(|a| matches!(a.atomic_number, 6 | 7 | 8 | 16))
        || !closed(g)
    {
        return Ok(None);
    }
    if g.atoms.len() > MAPPED_ATOM_BUDGET {
        return Ok(None);
    }
    let mut cs = g
        .atoms
        .iter()
        .filter(|a| a.atomic_number == 6)
        .map(|a| a.id.clone())
        .collect::<BTreeSet<_>>();
    let Some((link, center)) = center(g, &cs, &oh)? else {
        return Ok(None);
    };
    let Some(groups) = alcohol_reference_groups(g, &oh)? else {
        return Ok(None);
    };
    cs.retain(|id| !center.contains(id));
    let mut arms = vec![];
    for c in &center {
        for (id, k) in neighbors(g, c) {
            if center.iter().any(|x| x == id) {
                continue;
            }
            if k != BondKind::Single || !cs.contains(id) {
                return Ok(None);
            }
            let Some(part) = arm(g, id, &cs, &groups) else {
                return Ok(None);
            };
            for a in &part.path {
                cs.remove(a);
            }
            arms.push(part);
        }
    }
    if !cs.is_empty()
        || arms.len() != link.count()
        || arms.iter().map(|a| a.sites.len()).sum::<usize>() != oh.len()
    {
        return Ok(None);
    }
    // All nonaromatic carbons are saturated. Check the supplied H
    // inventory before interpreting the arms as fully substituted alkanes.
    for a in &g.atoms {
        let bonds = neighbors(g, &a.id);
        let expected = match a.atomic_number {
            6 => 8,
            7 => 6,
            8 | 16 => 4,
            _ => return Ok(None),
        };
        let used = 2 * usize::from(a.implicit_hydrogens)
            + bonds
                .iter()
                .map(|(_, k)| match k {
                    BondKind::Single => 2,
                    BondKind::Double => 4,
                    BondKind::Aromatic => 3,
                    _ => 100,
                })
                .sum::<usize>();
        if used != expected {
            return Err(invalid(
                "alcohol bridge atom valence or implicit hydrogen count disagrees with its bonds",
            ));
        }
    }
    let first = &arms[0];
    if arms.iter().any(|a| {
        a.position != first.position || a.sites != first.sites || a.path.len() != first.path.len()
    }) {
        return Ok(None);
    }
    let locant = first.position.to_string();
    let eligibility = preferred::p45_1_center_subgraph_eligibility(
        g,
        &center.iter().map(String::as_str).collect::<Vec<_>>(),
        &vec![locant.as_str(); arms.len()],
    )
    .map_err(invalid)?;
    if !preferred::p51_3_1_multiplicative_criteria_met(eligibility.into()) {
        return Ok(None);
    }
    let numbering = arms
        .iter()
        .flat_map(|a| {
            a.path.iter().enumerate().map(|(i, c)| AtomLocant {
                atom: c.clone(),
                locant: Locant::Arabic(i + 1),
            })
        })
        .collect();
    let structure = MappedNamePlan {
        graph: g.clone(),
        family: ParentFamily::SaturatedCarbonChain,
        numbering,
        groups,
        substituents: vec![],
        selection: SelectionState::SymmetryEquivalent {
            candidates: arms.len(),
        },
        parent_steps: vec![],
        preferred_issues: vec![],
        p45_general_maps: vec![],
        repeated_alcohol: Some(Repeat { center, link, arms }),
    };
    Ok(Some(NameConstructionPlan {
        structure: Some(structure),
        stereodescriptors: vec![],
        prefixes: vec![],
        parent: String::new(),
        unsaturation: None,
        suffix: None,
    }))
}
impl Repeat {
    pub(super) fn arm_maps(&self) -> impl Iterator<Item = (&[String], usize)> + '_ {
        self.arms.iter().map(|a| (a.path.as_slice(), a.position))
    }

    pub(super) fn render(&self, p: &MappedNamePlan) -> Result<NamingResult, NamingFailure> {
        let first = &self.arms[0];
        let n = first.path.len();
        let mut local = p.clone();
        local.numbering.truncate(n);
        local.groups.retain(|h| first.path.contains(&h.parent_atom));
        local.repeated_alcohol = None;
        let mut result = hydroxy_parent::render(&local)?;
        if n == 2 && first.sites.len() == 1 {
            result.name = format!("ethan-{}-ol", first.sites[0]);
        }
        let ls = self
            .arms
            .iter()
            .enumerate()
            .map(|(i, a)| format!("{}{}", a.position, "′".repeat(i)))
            .collect::<Vec<_>>();
        result.name = general::form_multiplicative_name(&general::MultiplicativeName {
            attachment_locants: &ls.iter().map(String::as_str).collect::<Vec<_>>(),
            linking_group: &self.link.text()?,
            identical_parent_count: self.arms.len(),
            identical_parent_name: &result.name,
            parent_is_mononuclear_hydride: n == 1,
            parent_needs_enclosure: n > 1,
            multiplier_style: general::MultiplicativeMultiplierStyle::Basic,
        })
        .map_err(invalid)?;
        result.decisions.extend([
            decision(
                "P-45.1.1",
                "verified all rooted alcohol parents and their bonds beyond the central group",
            ),
            decision(
                "P-51.3.1",
                "matched all hydroxyl and attachment locants before selecting multiplication",
            ),
            decision(
                "P-59.2.1",
                "applied P-59.2.1.3 to separated chains before choosing a single chain",
            ),
        ]);
        Ok(result)
    }
}

// P-15.3.1.3. Parse the link and the repeated unit separately. Local
// positions are claims about the source, independent of PIN selection.
struct Source {
    link: Link,
    positions: Vec<usize>,
    n: usize,
    sites: Vec<usize>,
    spelling: bool,
}
impl Link {
    fn parse(word: &str) -> Option<Self> {
        match word {
            "oxy" => return Some(Self::Single(8, 2)),
            "sulfanediyl" | "thio" => return Some(Self::Single(16, 2)),
            "azanediyl" => return Some(Self::Single(7, 2)),
            "nitrilo" => return Some(Self::Single(7, 3)),
            _ => (),
        }
        let (body, oxy) = if let Some(w) = word
            .strip_prefix('[')
            .and_then(|s| s.strip_suffix("bis(oxy)]"))
        {
            (w, true)
        } else {
            (word.strip_prefix('(')?.strip_suffix(')')?, false)
        };
        let (size, second, aromatic) = if let Some(s) = body
            .strip_prefix("1,")
            .and_then(|s| s.strip_suffix("-phenylene"))
        {
            (6, s.parse().ok()?, true)
        } else {
            let (root, s) = body
                .strip_prefix("cyclo")?
                .strip_suffix("-diyl")?
                .split_once("ane-1,")?;
            (alkane::parse_alkane_root(root)?, s.parse().ok()?, false)
        };
        Some(Self::Ring {
            size,
            second,
            aromatic,
            oxy,
        })
    }
    fn build(&self, b: &mut Builder) -> Result<Vec<usize>, NamingFailure> {
        match *self {
            Self::Single(z, k) => Ok(vec![b.add(z, u8::from(z == 7 && k == 2)); k]),
            Self::Ring {
                size,
                second,
                aromatic,
                oxy,
            } => {
                check_mapped_atom_budget(size)?;
                let ring = if aromatic {
                    b.benzene(&[1, second])?
                } else {
                    b.saturated_ring(size, &[1, second])?
                };
                let mut ends = vec![ring[0], ring[second - 1]];
                if oxy {
                    for c in &mut ends {
                        let o = b.add(8, 0);
                        b.join(*c, o, BondKind::Single);
                        *c = o;
                    }
                }
                Ok(ends)
            }
        }
    }
}
impl Source {
    fn parse(word: &str) -> Result<Option<Self>, NamingFailure> {
        if !word.ends_with("ol)") && !word.ends_with("ol") {
            return Ok(None);
        }
        let word = word.replace(char::from(39), "′").replace('″', "′′");
        let (head, parent, wrapped) = if let Some(w) = word.strip_suffix("ol)") {
            let Some((h, p)) = w.rsplit_once('(') else {
                return Ok(None);
            };
            (h, format!("{p}ol"), true)
        } else if let Some((head, suffix)) = word
            .rsplit_once("methan")
            .filter(|(_, s)| s.ends_with("ol"))
        {
            // P-15.3.2.1: an unlocanted parent may have several OH
            // groups on its only carbon. Parse the suffix below.
            (head, format!("methan{suffix}"), false)
        } else {
            return Ok(None);
        };
        let (head, count) = if let Some(h) = head.strip_suffix("di") {
            (h, 2)
        } else if let Some(h) = head.strip_suffix("tri") {
            (h, 3)
        } else {
            return Ok(None);
        };
        let (ls, connector) = if head.starts_with(|c: char| c.is_ascii_digit()) {
            let Some((ls, c)) = head.split_once('-') else {
                return Ok(None);
            };
            (Some(ls), c)
        } else {
            (None, head)
        };
        let Some(link) = Link::parse(connector) else {
            return Ok(None);
        };
        if link.count() != count {
            return Err(invalid(
                "multiplicity conflicts with alcohol bridge valence",
            ));
        }
        let Some((n, sites, mut spelling)) = organic_parser::repeated_alcohol_tokens(&parent)?
        else {
            return Ok(None);
        };
        check_mapped_atom_budget(
            (n + sites.len()) * count
                + match link {
                    Link::Single(..) => 1,
                    Link::Ring { size, oxy, .. } => size + 2 * usize::from(oxy),
                },
        )?;
        spelling &= wrapped == (n > 1) && (connector == link.text()? || connector == "thio");
        if let Link::Ring { size, second, .. } = link {
            spelling &= second <= size / 2 + 1;
        }
        let positions = if let Some(ls) = ls {
            spelling &= n > 1;
            let mut positions = vec![];
            for (i, l) in ls.split(',').enumerate() {
                let number = l.trim_end_matches('′');
                let pos = number
                    .parse::<usize>()
                    .map_err(|_| invalid("expected an alcohol attachment locant"))?;
                if !(1..=n).contains(&pos) {
                    return Err(invalid("attachment outside alcohol parent"));
                }
                spelling &= number == pos.to_string() && l[number.len()..].chars().count() == i;
                positions.push(pos);
            }
            if positions.len() != count {
                return Err(invalid("missing alcohol attachment sites"));
            }
            positions
        } else if n == 1 {
            vec![1; count]
        } else {
            return Err(invalid("alcohol parent link requires locants"));
        };
        Ok(Some(Self {
            link,
            n,
            sites,
            positions,
            spelling,
        }))
    }
    fn build(&self) -> Result<ChemicalGraphV1, NamingFailure> {
        let mut b = Builder::default();
        for (base, &position) in self.link.build(&mut b)?.into_iter().zip(&self.positions) {
            let mut previous = None;
            for i in 1..=self.n {
                let k = self.sites.iter().filter(|&&x| x == i).count();
                let valence =
                    k + usize::from(i == position) + usize::from(i > 1) + usize::from(i < self.n);
                if valence > 4 {
                    return Err(invalid("overoccupied repeated alcohol carbon"));
                }
                let c = b.add(6, (4 - valence) as u8);
                if i == position {
                    b.join(base, c, BondKind::Single);
                }
                if let Some(last) = previous {
                    b.join(last, c, BondKind::Single);
                }
                previous = Some(c);
                for _ in 0..k {
                    let o = b.add(8, 1);
                    b.join(c, o, BondKind::Single);
                }
            }
        }
        b.finish()
    }
}
fn interpret(
    word: &str,
) -> Result<Option<(ChemicalGraphV1, Option<D>, Option<MappedNamePlan>)>, NamingFailure> {
    let Some(source) = Source::parse(word)? else {
        return Ok(None);
    };
    let graph = source.build()?;
    let p = select(&graph)?.and_then(|p| p.structure);
    let mut designation = None;
    if let Some(r) = p.as_ref().and_then(|p| p.repeated_alcohol.as_ref()) {
        if source.spelling
            && r.arms
                .iter()
                .zip(&source.positions)
                .all(|(a, pos)| a.sites == source.sites && a.position == *pos)
        {
            designation = Some(if word.contains("thio") {
                D::GeneralSystematic
            } else {
                D::Preferred
            });
        }
    }
    Ok(Some((graph, designation, p)))
}
fn preferred_result(
    graph: &ChemicalGraphV1,
    p: Option<MappedNamePlan>,
) -> Result<NamingResult, NamingFailure> {
    match p {
        Some(p) => p.render(),
        None => plan_organic_graph(graph)
            .and_then(|p| {
                p.and_then(|p| p.structure)
                    .ok_or_else(|| unsupported("unresolved alcohol parent comparison"))
            })
            .and_then(|p| p.render()),
    }
}
pub(crate) fn designation(word: &str) -> Option<Option<D>> {
    match interpret(word) {
        Ok(Some((_, d, _))) => Some(d),
        Ok(None) => None,
        Err(_) => Some(None),
    }
}
pub(crate) fn parse_public(
    input: &NameInput,
    evidence: &mut Option<crate::name_analysis::NameEvidence>,
) -> Result<Option<NameParseResult>, NamingFailure> {
    let Some((graph, d, p)) = interpret(&input.name)? else {
        return Ok(None);
    };
    let chosen = preferred_result(&graph, p);
    let mut proof = crate::name_analysis::NameEvidence::from_selection(
        &input.name,
        d,
        Some(false),
        &chosen,
        "P-15.3.1.3/P-45.1.1/P-51.3.1/P-59.2.1.3",
    );
    if d.is_none() {
        proof.supplied.qualification_issue = Some(unsupported(
            "unproved repeated OH, locant or bridge spelling",
        ));
    }
    proof.supplied.check(input.kind)?;
    *evidence = Some(proof);
    let (canonical_name, kind, decisions, warnings) = chosen.map_or_else(
        |e| {
            (
                input.name.clone(),
                NameKind::Systematic,
                vec![],
                vec![format!("{e:?}")],
            )
        },
        |n| (n.name, n.kind, n.decisions, n.warnings),
    );
    Ok(Some(NameParseResult {
        graph,
        canonical_name,
        kind,
        decisions,
        warnings,
        language: NamingLanguage::English,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
    }))
}
