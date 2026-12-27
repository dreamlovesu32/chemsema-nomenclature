//! P-66.1.1.3.5. Primary exocyclic amides. A ring is rooted at the
//! carbonyl bond for discovery only. The retained hydride fixes its N sites.
use super::{
    alkane::{Substituent, group_substituents, prefix_multiplier, render_prefix_groups},
    ester_owner::{closed, ester_assembly::Builder},
    general::NameDesignation as D,
    halogen::carbon_halogen_prefixes,
    heteromonocycles::AZINES,
    naphthalene::neighbors,
    plan::carbon_attachments_numbering_key,
};
use crate::{
    NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
    chemistry::{FunctionalOccurrence, functional_occurrences},
    graph::*,
};
use BondKind::{Aromatic, Double, Single};
use std::collections::BTreeSet;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Arm {
    Amide,
    Leaf(u8),
    Pyridyl(usize),
}
impl Arm {
    fn prefix(self, i: usize) -> Option<Substituent> {
        let base_name = match self {
            Self::Amide => return None,
            Self::Leaf(z) => match z {
                6 => "methyl",
                7 => "amino",
                8 => "hydroxy",
                _ => carbon_halogen_prefixes().find(|x| x.0 == z)?.1,
            }
            .to_owned(),
            Self::Pyridyl(p) => format!("pyridin-{p}-yl"),
        };
        Some(Substituent {
            locant: i,
            alphabet_key: base_name.clone(),
            base_name,
            complex: matches!(self, Self::Pyridyl(_)),
        })
    }
}
#[derive(Clone, Copy, Debug)]
struct Ring {
    sites: [Option<Arm>; 6],
    nitrogen: [bool; 6],
}
impl Ring {
    fn orientations(&self) -> impl Iterator<Item = ([usize; 6], Self)> + '_ {
        (0..6).flat_map(move |start| {
            [1, 5].map(move |step| {
                let order = std::array::from_fn(|i| (start + step * i) % 6);
                (
                    order,
                    Self {
                        sites: order.map(|i| self.sites[i]),
                        nitrogen: order.map(|i| self.nitrogen[i]),
                    },
                )
            })
        })
    }
    fn parent(&self) -> Option<&'static str> {
        if !self.nitrogen.contains(&true) {
            return Some("benzene");
        }
        AZINES
            .iter()
            .find(|(_, n)| (0..6).all(|i| self.nitrogen[i] == n.contains(&i)))
            .map(|x| x.0)
    }
    fn suffix(&self) -> Vec<usize> {
        (0..6)
            .filter(|&i| self.sites[i] == Some(Arm::Amide))
            .map(|i| i + 1)
            .collect()
    }
    fn prefixes(&self) -> Vec<Substituent> {
        self.sites
            .iter()
            .enumerate()
            .filter_map(|(i, x)| x.as_ref()?.prefix(i + 1))
            .collect()
    }
    fn key(&self) -> (Vec<usize>, Vec<usize>, Vec<usize>) {
        carbon_attachments_numbering_key(&self.suffix(), &self.prefixes())
    }
    fn selected(&self) -> Option<([usize; 6], Self)> {
        self.orientations()
            .filter(|(_, r)| r.parent().is_some())
            .min_by_key(|(_, r)| r.key())
    }
    fn supported(&self) -> bool {
        let n = self.suffix().len();
        let pyridyl = self
            .sites
            .iter()
            .flatten()
            .filter(|a| matches!(a, Arm::Pyridyl(_)))
            .count();
        let benzene = !self.nitrogen.contains(&true);
        // P-44: no competing heterocyclic suffix parent or multiple linked residues.
        (n == 1 || benzene && n == 2)
            && (pyridyl == 0 || benzene && n == 1 && pyridyl == 1)
            && (!benzene || !self.prefixes().is_empty())
    }
    fn word(&self) -> Option<String> {
        let parent = self.parent()?;
        let prefix = render_prefix_groups(&group_substituents(&self.prefixes()))?;
        let base = match (parent, self.suffix().as_slice()) {
            ("benzene", [1]) => "benzamide".into(),
            ("benzene", [a, b]) => format!("benzene-{a},{b}-dicarboxamide"),
            (_, [a]) if parent != "benzene" => format!("{parent}-{a}-carboxamide"),
            _ => return None,
        };
        Some(format!("{prefix}{base}"))
    }
}
fn invalid(s: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput { message: s.into() }
}

// The physical six-cycle must close with six aromatic or alternating
// edges. An isolated pyridyl child has one external bond at its root.
fn cycle<'a>(g: &'a ChemicalGraphV1, start: &'a str, except: &str) -> Option<[&'a str; 6]> {
    fn extend<'a>(g: &'a ChemicalGraphV1, path: &mut Vec<&'a str>, except: &str) -> bool {
        let last = *path.last().unwrap();
        let links = neighbors(g, last).collect::<Vec<_>>();
        if !(2..=3).contains(&links.len()) {
            return false;
        }
        if path.len() == 6 {
            return links.iter().any(|x| x.0 == path[0]);
        }
        for (x, _) in links {
            if x != except && !path.contains(&x) {
                path.push(x);
                if extend(g, path, except) {
                    return true;
                }
                path.pop();
            }
        }
        false
    }
    let mut path = vec![start];
    if !extend(g, &mut path, except) {
        return None;
    }
    let mut orders = Vec::new();
    for i in 0..6 {
        let inside = neighbors(g, path[i])
            .filter(|(id, _)| path.contains(id))
            .collect::<Vec<_>>();
        if inside.len() != 2 {
            return None;
        }
        orders.push(inside.iter().find(|x| x.0 == path[(i + 1) % 6])?.1);
    }
    (orders == [Aromatic; 6]
        || orders == [Single, Double, Single, Double, Single, Double]
        || orders == [Double, Single, Double, Single, Double, Single])
    .then(|| path.try_into().unwrap())
}
fn identify(g: &ChemicalGraphV1, groups: &[(&str, &str, &str)]) -> Option<(Ring, [String; 6])> {
    let atom = |id: &str| g.atoms.iter().find(|a| a.id == id).unwrap();
    let (c, _, _) = *groups.first()?;
    let start = neighbors(g, c)
        .find(|(a, b)| *b == Single && atom(a).atomic_number == 6)?
        .0;
    let path = cycle(g, start, c)?;
    let mut covered = BTreeSet::from(path);
    let mut ring = Ring {
        sites: [None; 6],
        nitrogen: [false; 6],
    };
    for (i, &id) in path.iter().enumerate() {
        let a = atom(id);
        let outside = neighbors(g, id)
            .filter(|(x, _)| !path.contains(x))
            .collect::<Vec<_>>();
        match (a.atomic_number, a.implicit_hydrogens, outside.as_slice()) {
            (7, 0, []) => ring.nitrogen[i] = true,
            (6, 1, []) => (),
            (6, 0, [(x, Single)]) => {
                let x = *x;
                let b = atom(x);
                let arm = if let Some(&(_, o, n)) = groups.iter().find(|p| p.0 == x) {
                    if b.implicit_hydrogens != 0
                        || neighbors(g, x).count() != 3
                        || atom(o).implicit_hydrogens != 0
                        || neighbors(g, o).count() != 1
                        || ![x, o, n].into_iter().all(|u| covered.insert(u))
                    {
                        return None;
                    }
                    Arm::Amide
                } else if neighbors(g, x).count() == 1 {
                    let z = b.atomic_number;
                    let h = match z {
                        6 => 3,
                        7 => 2,
                        8 => 1,
                        _ if carbon_halogen_prefixes().any(|p| p.0 == z) => 0,
                        _ => return None,
                    };
                    if b.implicit_hydrogens != h || !covered.insert(x) {
                        return None;
                    }
                    Arm::Leaf(z)
                } else {
                    let child = cycle(g, x, id)?;
                    let mut pos = None;
                    for (j, &u) in child.iter().enumerate() {
                        if !covered.insert(u) || neighbors(g, u).count() != 2 + usize::from(j == 0)
                        {
                            return None;
                        }
                        match (atom(u).atomic_number, atom(u).implicit_hydrogens, j == 0) {
                            (6, 0, true) | (6, 1, false) => (),
                            (7, 0, false) if pos.is_none() => pos = Some(1 + j.min(6 - j)),
                            _ => return None,
                        }
                    }
                    Arm::Pyridyl(pos?)
                };
                ring.sites[i] = Some(arm);
            }
            _ => return None,
        }
    }
    (covered.len() == g.atoms.len() && ring.supported()).then(|| (ring, path.map(str::to_owned)))
}
pub(crate) fn name(g: &ChemicalGraphV1) -> Result<Option<NamingResult>, NamingFailure> {
    if !(9..=21).contains(&g.atoms.len())
        || !(g.bonds.len() == g.atoms.len() || g.bonds.len() == g.atoms.len() + 1)
        || !g
            .atoms
            .iter()
            .any(|a| a.atomic_number == 7 && a.implicit_hydrogens == 2)
        || !closed(g)
    {
        return Ok(None);
    }
    let facts = functional_occurrences(g).map_err(invalid)?;
    let groups = facts
        .iter()
        .filter_map(|f| {
            if let FunctionalOccurrence::PrimaryCarboxamide {
                carbon,
                oxygen,
                nitrogen,
            } = f
            {
                Some((carbon.as_str(), oxygen.as_str(), nitrogen.as_str()))
            } else {
                None
            }
        })
        .collect::<Vec<_>>();
    let Some((ring, path)) = identify(g, &groups) else {
        return Ok(None);
    };
    let Some((order, r)) = ring.selected() else {
        return Ok(None);
    };
    let Some(name) = r.word() else {
        return Ok(None);
    };
    let ids = order.map(|i| &path[i]);
    Ok(Some(NamingResult {
        name,
        kind: NameKind::Preferred,
        language: NamingLanguage::English,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        warnings: vec![],
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-66.1.1.3.5".into(),
            source_section: "P-66.1.1.3.5/P-22.2.1/P-14.4".into(),
            summary: format!(
                "Numbered ring {ids:?} with exocyclic C,O,N sites {groups:?} and attachments {:?}",
                r.sites
            ),
        }],
    }))
}

// P-66.1.1.3.5 inverse. Construct the numbered parent and branches
// directly, without calling a name generator to decide interpretability.
impl Ring {
    fn add(&mut self, i: usize, arm: Arm) -> Result<(), NamingFailure> {
        if !(1..=6).contains(&i) || self.nitrogen[i - 1] || self.sites[i - 1].replace(arm).is_some()
        {
            return Err(invalid("occupied or nonexistent aryl carbon"));
        }
        Ok(())
    }
    fn graph(&self) -> Result<ChemicalGraphV1, NamingFailure> {
        let mut b = Builder::default();
        let ids = std::array::from_fn::<_, 6, _>(|i| {
            b.add(
                if self.nitrogen[i] { 7 } else { 6 },
                u8::from(!self.nitrogen[i] && self.sites[i].is_none()),
            )
        });
        for i in 0..6 {
            b.join(ids[i], ids[(i + 1) % 6], Aromatic);
            let Some(arm) = self.sites[i] else { continue };
            let root = match arm {
                Arm::Amide => {
                    let c = b.carbonyl();
                    let n = b.add(7, 2);
                    b.join(c, n, Single);
                    c
                }
                Arm::Leaf(z) => b.add(
                    z,
                    match z {
                        6 => 3,
                        7 => 2,
                        8 => 1,
                        _ => 0,
                    },
                ),
                Arm::Pyridyl(n) => {
                    let child = std::array::from_fn::<_, 6, _>(|j| {
                        b.add(if j == 0 { 7 } else { 6 }, u8::from(j != 0 && j + 1 != n))
                    });
                    for j in 0..6 {
                        b.join(child[j], child[(j + 1) % 6], Aromatic)
                    }
                    child[n - 1]
                }
            };
            b.join(ids[i], root, Single);
        }
        b.finish()
    }
}
fn position(w: &str) -> Option<usize> {
    match w.as_bytes() {
        [n @ b'1'..=b'6'] => Some((n - b'0') as usize),
        _ => None,
    }
}
fn read_prefixes(mut text: &str, r: &mut Ring) -> Result<Option<bool>, NamingFailure> {
    let mut general = false;
    let mut previous = None;
    while !text.is_empty() {
        let Some((left, rest)) = text.split_once('-') else {
            return Ok(None);
        };
        if left.len() > 11 {
            return Ok(None);
        }
        let Some(sites) = left.split(',').map(position).collect::<Option<Vec<_>>>() else {
            return Ok(None);
        };
        let Some(mult) = prefix_multiplier(sites.len(), false) else {
            return Ok(None);
        };
        let Some(unit) = rest.strip_prefix(&mult) else {
            return Ok(None);
        };
        let (arm, next) =
            if let Some((word, tail)) = unit.strip_prefix('(').and_then(|s| s.split_once(')')) {
                if sites.len() != 1 {
                    return Ok(None);
                }
                let n = if let Some(i) = word
                    .strip_prefix("pyridin-")
                    .and_then(|s| s.strip_suffix("-yl"))
                {
                    position(i)
                } else if let Some(i) = word.strip_suffix("-pyridyl") {
                    general = true;
                    position(i)
                } else {
                    return Ok(None);
                };
                let Some(p @ 2..=4) = n else { return Ok(None) };
                (Arm::Pyridyl(p), tail)
            } else {
                let Some((z, tail)) = [(6, "methyl"), (7, "amino"), (8, "hydroxy")]
                    .into_iter()
                    .chain(carbon_halogen_prefixes())
                    .find_map(|(z, w)| unit.strip_prefix(w).map(|t| (z, t)))
                else {
                    return Ok(None);
                };
                (Arm::Leaf(z), tail)
            };
        let Some(p) = arm.prefix(1) else {
            return Ok(None);
        };
        if previous.as_ref().is_some_and(|w: &String| {
            !super::preferred::compare_iupac_alphanumerical_names(w, &p.alphabet_key).is_lt()
        }) || sites.windows(2).any(|a| a[0] >= a[1])
        {
            return Ok(None);
        }
        previous = Some(p.alphabet_key);
        for i in sites {
            r.add(i, arm)?
        }
        if next.is_empty() {
            break;
        }
        let Some(t) = next.strip_prefix('-').filter(|t| !t.is_empty()) else {
            return Ok(None);
        };
        text = t;
    }
    Ok(Some(general))
}
pub(crate) fn source(name: &str) -> Result<Option<(ChemicalGraphV1, Option<D>)>, NamingFailure> {
    if !name.ends_with("amide") || name.len() > 160 {
        return Ok(None);
    }
    let mut r = Ring {
        sites: [None; 6],
        nitrogen: [false; 6],
    };
    let mut general = false;
    let prefix = if let Some(p) = name.strip_suffix("benzamide") {
        r.add(1, Arm::Amide)?;
        p
    } else if let Some((p, loc)) = name
        .strip_suffix("-dicarboxamide")
        .and_then(|w| w.rsplit_once("benzene-"))
    {
        let Some((a, b)) = loc
            .split_once(',')
            .and_then(|(a, b)| Some((position(a)?, position(b)?)))
        else {
            return Ok(None);
        };
        if a >= b {
            return Ok(None);
        }
        r.add(a, Arm::Amide)?;
        r.add(b, Arm::Amide)?;
        p
    } else if let Some(p) = name.strip_suffix("phthalamide") {
        if p.ends_with("iso") || p.ends_with("tere") {
            return Ok(None);
        }
        general = true;
        r.add(1, Arm::Amide)?;
        r.add(2, Arm::Amide)?;
        p
    } else if let Some((stem, loc)) = name
        .strip_suffix("-carboxamide")
        .and_then(|x| x.rsplit_once('-'))
    {
        let Some((p, ns)) = AZINES
            .iter()
            .find_map(|(parent, n)| stem.strip_suffix(parent).map(|x| (x, *n)))
        else {
            return Ok(None);
        };
        let Some(i) = position(loc) else {
            return Ok(None);
        };
        for &j in ns {
            r.nitrogen[j] = true
        }
        r.add(i, Arm::Amide)?;
        p
    } else {
        return Ok(None);
    };
    let Some(alias) = read_prefixes(prefix, &mut r)? else {
        return Ok(None);
    };
    if !r.supported() {
        return Ok(None);
    }
    let qualified = r.selected().is_some_and(|(_, best)| best.key() == r.key());
    Ok(Some((
        r.graph()?,
        qualified.then_some(if general || alias {
            D::GeneralSystematic
        } else {
            D::Preferred
        }),
    )))
}
