//! P-45.1 and P-51.3/.5. Repeated acetic acid parents on a single
//! aromatic or terminal dinitrilo centre. Only complete decompositions enter.
use super::{
    alkane,
    ester_owner::{closed, ester_assembly::Builder},
    general::NameDesignation as D,
    n_parent_link as links,
    preferred::*,
};
use crate::{
    NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId, graph::*,
};
use BondKind::Single;
use std::collections::BTreeSet;
fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}
#[derive(Clone, Debug, PartialEq, Eq)]
enum Center {
    Ring { size: usize, sites: Vec<usize> },
    Nitrilo,
    Dinitrilo(usize),
    // P-65.1.2.4: two equivalent acid roots at one N. The third
    // carboxymethyl and the hydroxyalkyl are ligands on the other N.
    AminoLink { bridge: usize, arm: Hydroxyalkyl },
}
#[derive(Clone, Debug, PartialEq, Eq)]
struct Hydroxyalkyl {
    length: usize,
    site: usize,
}
impl Hydroxyalkyl {
    fn source(word: &str) -> Result<Option<Self>, NamingFailure> {
        use super::organic_parser::{
            MononuclearSubstituentAst, OrganicPrefixAst, parse_carbon_residue_word,
        };
        let Some(child) = parse_carbon_residue_word(word)? else {
            return Ok(None);
        };
        let MononuclearSubstituentAst::Hydrocarbyl {
            carbons,
            attachment_locant: 1,
            order: FreeValenceOrderV1::Single,
            prefixes,
            parent_multiple_bonds,
        } = child.unit
        else {
            return Ok(None);
        };
        let [OrganicPrefixAst::Hydroxy { locant }] = prefixes.as_slice() else {
            return Ok(None);
        };
        Ok(
            (parent_multiple_bonds.is_empty() && (1..=carbons).contains(locant)).then_some(Self {
                length: carbons,
                site: *locant,
            }),
        )
    }
    fn word(&self) -> Result<String, NamingFailure> {
        let alk = alkane::alkane_root(self.length).ok_or_else(|| invalid("invalid N arm"))?;
        let loc = if self.length == 1 {
            String::new()
        } else {
            format!("{}-", self.site)
        };
        Ok(format!("{loc}hydroxy{alk}yl"))
    }
}
fn amino_scope() -> NamingFailure {
    super::general::preferred_name_domain_issue(
        super::general::PreferredNameDomain::NaturalProductWithoutSelectedPin,
    )
    .expect("P-100 defers amino acid parent selection")
}
impl Center {
    fn amino(&self) -> bool {
        !matches!(self, Self::Ring { .. })
    }
    fn source_count(&self) -> usize {
        if matches!(self, Self::AminoLink { .. }) {
            3
        } else {
            self.count()
        }
    }
    fn check_budget(&self) -> Result<(), NamingFailure> {
        let atoms = match self {
            Self::Ring { .. } => return Ok(()),
            Self::Nitrilo => 13,
            Self::Dinitrilo(n) => n + 18,
            Self::AminoLink { bridge, arm } => bridge + arm.length + 15,
        };
        super::plan::check_mapped_atom_budget(atoms)?;
        Ok(())
    }
}
impl Center {
    fn count(&self) -> usize {
        match self {
            Self::Ring { sites, .. } => sites.len(),
            Self::Nitrilo => 3,
            Self::Dinitrilo(_) => 4,
            Self::AminoLink { .. } => 2,
        }
    }
    fn words(&self) -> Result<(String, String), NamingFailure> {
        match self {
            Self::Ring { size, sites } => {
                let r = if *size == 6 { "benzene" } else { "naphthalene" };
                let l = sites
                    .iter()
                    .map(usize::to_string)
                    .collect::<Vec<_>>()
                    .join(",");
                let m = super::fundamentals::basic_numerical_term(sites.len()).map_err(invalid)?;
                let link = if *size == 6 && sites.len() == 2 {
                    format!("{l}-phenylene")
                } else {
                    format!("{r}-{l}-{m}yl")
                };
                Ok((link, format!("{r}-{l}-{m}acetic acid")))
            }
            Self::AminoLink { bridge, arm } => {
                let root =
                    alkane::alkane_root(*bridge).ok_or_else(|| invalid("invalid amino bridge"))?;
                let hydroxy = arm.word()?;
                let chain = format!("{root}ane-1,{bridge}-diyl");
                let ligands = format!("(carboxymethyl)({hydroxy})amino");
                let link = format!("{{{bridge}-[{ligands}]{root}yl}}azanediyl");
                let alternative =
                    format!("N-(carboxymethyl)-N′-({hydroxy})-N,N′-({chain})diglycine");
                Ok((link, alternative))
            }
            Self::Nitrilo => Ok(("nitrilo".into(), "N,N-bis(carboxymethyl)glycine".into())),
            Self::Dinitrilo(n) => {
                let alk = alkane::alkane_parent_name(*n)
                    .ok_or_else(|| invalid("invalid alkane bridge"))?;
                let chain = format!("{alk}-1,{n}-diyl");
                Ok((
                    format!("{chain}dinitrilo"),
                    format!("N,N′-({chain})bis[N-(carboxymethyl)glycine]"),
                ))
            }
        }
    }
    fn build(&self) -> Result<ChemicalGraphV1, NamingFailure> {
        let mut b = Builder::default();
        let ends = match self {
            Self::Nitrilo => vec![b.add(7, 0); 3],
            Self::Ring { size, sites } => {
                let ids = if *size == 6 {
                    b.benzene(sites)?
                } else {
                    // 1–4, 4a, 5–8, 8a around the perimeter, plus the fusion bond.
                    let mut perimeter = Vec::new();
                    let mut ids = Vec::new();
                    for i in 0..10 {
                        let fused = i == 4 || i == 9;
                        let c = b.add(6, u8::from(!fused && !sites.contains(&(ids.len() + 1))));
                        if !fused {
                            ids.push(c);
                        }
                        perimeter.push(c);
                    }
                    for i in 0..10 {
                        b.join(perimeter[i], perimeter[(i + 1) % 10], BondKind::Aromatic);
                    }
                    b.join(perimeter[4], perimeter[9], BondKind::Aromatic);
                    ids
                };
                sites.iter().map(|i| ids[i - 1]).collect()
            }
            Self::Dinitrilo(n) | Self::AminoLink { bridge: n, .. } => {
                let a = b.add(7, 0);
                let mut tail = a;
                for _ in 0..*n {
                    let c = b.add(6, 2);
                    b.join(tail, c, Single);
                    tail = c;
                }
                let z = b.add(7, 0);
                b.join(tail, z, Single);
                if let Self::AminoLink { arm, .. } = self {
                    let mut head = z;
                    for i in 1..=arm.length {
                        let h = 2 + u8::from(i == arm.length) - u8::from(i == arm.site);
                        let c = b.add(6, h);
                        b.join(head, c, Single);
                        if i == arm.site {
                            let o = b.add(8, 1);
                            b.join(c, o, Single);
                        }
                        head = c;
                    }
                    vec![a, a, z]
                } else {
                    vec![a, a, z, z]
                }
            }
        };
        for site in ends {
            let c = b.add(6, 2);
            let acid = b.carbonyl();
            b.join(site, c, Single);
            b.join(c, acid, Single);
            b.carboxyl_port(acid)?;
        }
        b.finish()
    }
}
fn identify(
    g: &ChemicalGraphV1,
    ids: &BTreeSet<String>,
    ports: &[P451ParentBoundary],
) -> Option<Center> {
    let ends = ports
        .iter()
        .map(|p| p.central_atom.as_str())
        .collect::<Vec<_>>();
    let atoms = g
        .atoms
        .iter()
        .filter(|a| ids.contains(&a.id))
        .collect::<Vec<_>>();
    if atoms.iter().all(|a| a.atomic_number == 6) {
        let numbered = match ids.len() {
            6 => {
                let cycle = super::plan::benzene_cycle(g, ids, ids.first()?)?;
                let mut out = Vec::new();
                for i in 0..6 {
                    let mut path = cycle.clone();
                    path.rotate_left(i);
                    out.push(path.clone());
                    path.reverse();
                    out.push(path);
                }
                out
            }
            10 => super::naphthalene::numberings(g, ids),
            _ => return None,
        };
        if ends.iter().collect::<BTreeSet<_>>().len() != ends.len() {
            return None;
        }
        let slots = numbered.first()?;
        if atoms.iter().any(|a| {
            a.implicit_hydrogens
                != u8::from(slots.contains(&a.id) && !ends.contains(&a.id.as_str()))
        }) {
            return None;
        }
        let sites = numbered
            .iter()
            .filter_map(|p| {
                let mut s = ends
                    .iter()
                    .map(|id| p.iter().position(|a| a == id).map(|i| i + 1))
                    .collect::<Option<Vec<_>>>()?;
                s.sort();
                Some(s)
            })
            .min()?;
        return Some(Center::Ring {
            size: ids.len(),
            sites,
        });
    }
    None
}

// P-45.1.2/P-65.1.2.4. Follow the actual chain between the nitrogen
// atoms. Only the two equivalent arms on the first N are repeated
// parents when the other site carries a hydroxyalkyl group.
fn nitrogen_center(
    g: &ChemicalGraphV1,
    ids: &BTreeSet<String>,
    ports: &[P451ParentBoundary],
) -> Result<Option<(Center, String)>, NamingFailure> {
    use super::naphthalene::neighbors;
    use super::plan::SubstituentStructure as S;
    if !matches!(ports.len(), 3 | 4) {
        return Ok(None);
    }
    let mut ns = g
        .atoms
        .iter()
        .filter(|a| ids.contains(&a.id) && a.atomic_number == 7)
        .collect::<Vec<_>>();
    let arms = |n: &str| ports.iter().filter(|p| p.central_atom == n).count();
    ns.sort_by_key(|n| std::cmp::Reverse(arms(&n.id)));
    // P-62.2.5.1: three independently bound acetic acid arms
    // exhaust the three single bonds on one neutral N.
    if let [n] = ns.as_slice()
        && ids.len() == 1
        && arms(&n.id) == 3
        && ports.len() == 3
        && n.implicit_hydrogens == 0
        && neighbors(g, &n.id).count() == 3
    {
        return Ok(Some((Center::Nitrilo, n.id.clone())));
    }
    let [left, right] = ns.as_slice() else {
        return Ok(None);
    };
    if arms(&left.id) != 2
        || arms(&right.id) != ports.len() - 2
        || ns
            .iter()
            .any(|n| n.implicit_hydrogens != 0 || neighbors(g, &n.id).count() != 3)
        || g.bonds
            .iter()
            .any(|b| b.kind != Single && b.atoms.iter().any(|id| ids.contains(id)))
    {
        return Ok(None);
    }
    let mut tail = left.id.as_str();
    let mut path = BTreeSet::from([left.id.clone()]);
    while tail != right.id {
        let mut next =
            neighbors(g, tail).filter(|(id, _)| ids.contains(*id) && !path.contains(*id));
        let Some((id, _)) = next.next() else {
            return Ok(None);
        };
        if next.next().is_some() {
            return Ok(None);
        }
        if id != right.id
            && !g.atoms.iter().any(|a| {
                a.id == id
                    && a.atomic_number == 6
                    && a.implicit_hydrogens == 2
                    && neighbors(g, id).count() == 2
            })
        {
            return Ok(None);
        }
        path.insert(id.to_string());
        tail = id;
    }
    let bridge = path.len() - 2;
    if bridge < 2 {
        return Ok(None);
    }
    let rest = ids.difference(&path).cloned().collect::<BTreeSet<_>>();
    if ports.len() == 4 {
        return Ok(rest
            .is_empty()
            .then(|| (Center::Dinitrilo(bridge), left.id.clone())));
    }
    let Some((root, _)) = neighbors(g, &right.id).find(|(id, _)| rest.contains(*id)) else {
        return Ok(None);
    };
    super::plan::check_mapped_atom_budget(g.atoms.len())?;
    let Some(child) = super::rooted_residue::carbon_child(g, &right.id, root, &rest, 0)? else {
        return Ok(None);
    };
    let S::Hydrocarbyl {
        atoms,
        parent_multiple_bonds,
        order: FreeValenceOrderV1::Single,
        branches,
    } = &child.structure
    else {
        return Ok(None);
    };
    let [oh] = branches.as_slice() else {
        return Ok(None);
    };
    if !matches!(oh.structure, S::Hydroxy { .. })
        || !parent_multiple_bonds.is_empty()
        || atoms.len() + 1 != rest.len()
        || atoms[0] != root
    {
        return Ok(None);
    }
    let site = atoms
        .iter()
        .position(|id| *id == oh.parent_atom)
        .ok_or_else(|| invalid("missing hydroxy site"))?
        + 1;
    let arm = Hydroxyalkyl {
        length: atoms.len(),
        site,
    };
    Ok(Some((Center::AminoLink { bridge, arm }, left.id.clone())))
}
fn decision(id: &str, section: &str, summary: &str) -> RuleDecision {
    RuleDecision {
        rule_id: format!("en.iupac2013.{id}"),
        source_section: section.into(),
        summary: summary.into(),
    }
}
fn select(
    center: &Center,
    parents: &[links::AcidParentPort],
    facts: P513MultiplicativeUseProfile,
) -> Result<NamingResult, NamingFailure> {
    let (link, alternative) = center.words()?;
    let rendered = links::multiplied_acid_name(parents, &link, !matches!(center, Center::Nitrilo))?;
    // Preserve the established public glyphs for these two families.
    let name = match center {
        Center::Nitrilo | Center::Ring { .. } => rendered.replace('′', "'"),
        Center::Dinitrilo(_) | Center::AminoLink { .. } => {
            rendered.replace("′′′", "‴").replace("′′", "″")
        }
    };
    let count = parents.len();
    let mut decisions = vec![decision(
        "p-45.1.2",
        "P-45.1.2",
        "verified the complete repeated acid parents and their numbered attachment sites",
    )];
    use super::p51_conjunctive_examples::profile;
    use P51BaseNomenclature::{Conjunctive, Substitutive};
    let mut preferred = profile(&name, Substitutive, Some(facts), true);
    let other = match center {
        Center::Ring { .. } => {
            decisions.push(decision(
                "p-51.5",
                "P-51.5",
                "compared the conjunctive ring name with the eligible multiplied acid construction",
            ));
            profile(&alternative, Conjunctive, Some(facts), false)
        }
        Center::AminoLink { .. } => {
            // The two substituted glycine units differ. P-51.3.1 does
            // not admit them as identically substituted repeated parents.
            decisions.push(decision("p-65.1.2.4","P-65.1.2.4/P-51.3.1/P-16.5.4",
              "kept the unlike N ligands in the connecting group and multiplied the two equivalent acetic acid arms"));
            let mut unequal = facts;
            unequal.symmetrically_substituted_units = false;
            profile(&alternative, Substitutive, Some(unequal), true)
        }
        Center::Nitrilo => {
            decisions.push(decision(
                "p-62.2.5",
                "P-62.2.5",
                "retained the three equivalent acetic acid ports on one trivalent nitrogen",
            ));
            profile(&alternative, Substitutive, Some(facts), false)
        }
        Center::Dinitrilo(_) => {
            decisions.push(decision(
                "p-65.1.2.4",
                "P-65.1.2.4/P-15.3.2.1",
                "assigned two acetic acid parents to each terminal nitrogen",
            ));
            let choice = |word: &str, n| P5132MultiplicityChoiceProfile {
                name: word.into(),
                total_identical_parent_occurrences: count,
                multiplied_parent_occurrences: n,
                distances_to_central_unit: vec![],
                all_occurrences_connected_to_one_multiplicative_group: true,
                selected_parent_class_rank: 1,
                competing_component_class_rank: None,
            };
            preferred.multiplicative_choice = Some(choice(&name, count));
            // Applicability belongs to the whole graph. Only the number
            // expressed by each construction varies (P-51.3.2.1).
            let mut glycine = profile(&alternative, Substitutive, Some(facts), true);
            glycine.multiplicative_choice = Some(choice(&alternative, 2));
            glycine
        }
    };
    let choices = [other, preferred]
        .into_iter()
        .filter(|p| {
            !p.uses_multiplicative_nomenclature
                || p.multiplicative
                    .is_some_and(p51_3_1_multiplicative_criteria_met)
        })
        .collect::<Vec<_>>();
    let unresolved = |message: String| NamingFailure::Unresolved {
        message,
        rule_area: "P-51.3.2.1/P-51.5".into(),
        causes: vec![],
    };
    let selected = select_p51_preferred_construction(&choices).map_err(unresolved)?;
    if selected.name != name {
        return Err(unresolved("inconsistent repeated acid selection".into()));
    }
    if count > 2 {
        decisions.push(decision(
            "p-51.3.2.1",
            "P-51.3.2.1",
            &format!("all {count} identical acid parents are expressed on one connecting group"),
        ));
    }
    if center.amino() {
        decisions.push(decision("p-100","P-100/P-103.2.3/P-12.1",
        "selected the systematic construction locally, leaving the overall glycine derivative PIN unassigned"));
    }
    Ok(NamingResult {
        name,
        kind: if center.amino() {
            NameKind::Systematic
        } else {
            NameKind::Preferred
        },
        language: NamingLanguage::English,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: if center.amino() {
            vec![format!("{:?}", amino_scope())]
        } else {
            vec![]
        },
    })
}
pub(crate) fn name(
    g: &ChemicalGraphV1,
    request: NameKind,
) -> Result<Option<NamingResult>, NamingFailure> {
    if g.atoms.len() < 13 || g.atoms.iter().any(|a| !matches!(a.atomic_number, 6..=8)) || !closed(g)
    {
        return Ok(None);
    }
    let oxy = g.atoms.iter().filter(|a| a.atomic_number == 8).count();
    if !matches!(oxy, 4 | 6 | 7 | 8) {
        return Ok(None);
    }
    let mut ports = Vec::new();
    let mut arms = Vec::new();
    let mut center_ids = g
        .atoms
        .iter()
        .map(|a| a.id.clone())
        .collect::<BTreeSet<_>>();
    for f in crate::chemistry::functional_occurrences(g).map_err(invalid)? {
        let crate::chemistry::FunctionalOccurrence::Carboxyl {
            carbon,
            oxo,
            hydroxy,
        } = f
        else {
            continue;
        };
        let Some((root, Single)) = super::naphthalene::neighbors(g, &carbon).find(|(id, _)| {
            g.atoms
                .iter()
                .any(|a| a.id == *id && a.atomic_number == 6 && a.implicit_hydrogens == 2)
        }) else {
            return Ok(None);
        };
        let outside = super::naphthalene::neighbors(g, root)
            .filter(|(id, _)| *id != carbon)
            .collect::<Vec<_>>();
        let [(central, Single)] = outside.as_slice() else {
            return Ok(None);
        };
        for id in [carbon.as_str(), oxo.as_str(), hydroxy.as_str(), root] {
            if !center_ids.remove(id) {
                return Ok(None);
            }
        }
        arms.push([carbon.clone(), oxo, hydroxy, root.to_owned()]);
        ports.push(P451ParentBoundary {
            root: root.to_owned(),
            central_atom: central.to_string(),
        });
    }
    if ports.len() * 2 + usize::from(oxy == 7) != oxy {
        return Ok(None);
    }
    // Identify the entire residual centre first. Unrelated polyacids
    // do not enter the bridge search or consume this plan's budget.
    if !ports.iter().all(|p| center_ids.contains(&p.central_atom)) {
        return Ok(None);
    }
    let center = if let Some(ring) = identify(g, &center_ids, &ports) {
        ring
    } else if let Some((n, first)) = nitrogen_center(g, &center_ids, &ports)? {
        if n.count() == 2 {
            let Some(i) = ports.iter().position(|p| p.central_atom != first) else {
                return Ok(None);
            };
            ports.remove(i);
            center_ids.extend(arms.remove(i));
        }
        n
    } else {
        return Ok(None);
    };
    super::plan::check_mapped_atom_budget(g.atoms.len())?;
    let groups = std::slice::from_ref(&ports);
    for d in p45_1_repeated_parents_at_port_groups(g, groups).map_err(invalid)? {
        if d.occurrence_atom_ids.len() != ports.len()
            || d.occurrence_atom_ids.iter().any(|o| o.len() != 4)
        {
            continue;
        }
        if d.center_atom_ids.iter().cloned().collect::<BTreeSet<_>>() != center_ids {
            continue;
        }
        let Some((parents, facts)) = links::eligible_acid_ports(g, &d)? else {
            continue;
        };
        if parents
            .iter()
            .any(|p| p.parent.numbering().len() != 2 || p.parent.numbering()[1].atom != p.root)
        {
            continue;
        }
        let selected = select(&center, &parents, facts)?;
        if center.amino() {
            if request == NameKind::Preferred {
                return Err(amino_scope());
            }
            if request == NameKind::Retained && center == Center::Dinitrilo(2) {
                return super::p65_retained_acids::name_p65_1_1_retained_general(g).map(Some);
            }
        }
        return Ok(Some(selected));
    }
    Ok(None)
}

fn chain(word: &str) -> Option<Center> {
    let stem = word.strip_suffix("-diyl")?;
    let (alk, loc) = stem.split_once('-')?;
    let n = alkane::parse_alkane_root(alk.strip_suffix("ane")?)?;
    (n >= 2 && loc == format!("1,{n}")).then_some(Center::Dinitrilo(n))
}
fn ring(word: &str, count: usize, conjunctive: bool) -> Option<Center> {
    let (size, list) = if let Some(l) = word.strip_suffix("-phenylene") {
        if conjunctive || count != 2 {
            return None;
        }
        (6, l)
    } else {
        let (r, tail) = word.split_once('-')?;
        let size = match r {
            "benzene" => 6,
            "naphthalene" => 10,
            _ => return None,
        };
        let l = if conjunctive {
            tail
        } else {
            let (l, m) = tail.split_once('-')?;
            if super::fundamentals::parse_basic_numerical_term(m.strip_suffix("yl")?).ok()? != count
            {
                return None;
            }
            l
        };
        (size, l)
    };
    let sites = list
        .split(',')
        .map(|l| l.parse::<usize>().ok())
        .collect::<Option<Vec<_>>>()?;
    let limit = if size == 6 { 6 } else { 8 };
    if sites.len() != count
        || sites.iter().any(|i| !(1..=limit).contains(i))
        || sites.iter().collect::<BTreeSet<_>>().len() != count
    {
        return None;
    }
    Some(Center::Ring { size, sites })
}
// P-16.5.4 and P-65.1.2.4. Consume two distinct N locants, or
// the actual length and terminal attachment of the nested aminoalkyl.
// Never enumerate graphs to recover the written hydroxy position.
fn amino_syntax(word: &str) -> Result<Option<Center>, NamingFailure> {
    let (bridge, arm) = if let Some(body) = word
        .strip_prefix("N-(carboxymethyl)-N′-(")
        .and_then(|w| w.strip_suffix(")diglycine"))
    {
        let Some((arm, link)) = body.split_once(")-N,N′-(") else {
            return Ok(None);
        };
        let Some(Center::Dinitrilo(n)) = chain(link) else {
            return Ok(None);
        };
        (n, arm)
    } else if let Some(body) = word
        .strip_prefix("2,2′-({")
        .and_then(|w| w.strip_suffix("yl}azanediyl)diacetic acid"))
    {
        let Some((site, body)) = body.split_once("-[(carboxymethyl)(") else {
            return Ok(None);
        };
        let Some((arm, alk)) = body.split_once(")amino]") else {
            return Ok(None);
        };
        let Some(n) = alkane::parse_alkane_root(alk) else {
            return Ok(None);
        };
        if n < 2 || site != n.to_string() {
            return Ok(None);
        }
        (n, arm)
    } else {
        return Ok(None);
    };
    Ok(Hydroxyalkyl::source(arm)?.map(|arm| Center::AminoLink { bridge, arm }))
}
fn syntax(word: &str) -> Option<Center> {
    if let Some(link) = word
        .strip_prefix("N,N′-(")
        .and_then(|w| w.strip_suffix(")bis[N-(carboxymethyl)glycine]"))
    {
        return chain(link);
    }
    if let Some(ls) = word.strip_suffix("-nitrilotriacetic acid") {
        let positions = ls.split(',').collect::<Vec<_>>();
        return (positions.len() == 3
            && positions.iter().enumerate().all(|(i, s)| {
                s.strip_prefix('2')
                    .and_then(|rest| super::orthography::parse_primes(rest).ok())
                    == Some(i)
            }))
        .then_some(Center::Nitrilo);
    }
    let body = word.strip_suffix("acetic acid")?;
    if let Some((loc, rest)) = body.split_once("-(") {
        let (link, m) = rest.split_once(')')?;
        let count = super::fundamentals::parse_basic_numerical_term(m).ok()?;
        if !(2..=4).contains(&count) || loc.split(',').count() != count {
            return None;
        }
        for (i, l) in loc.split(',').enumerate() {
            if super::orthography::parse_primes(l.strip_prefix('2')?).ok()? != i {
                return None;
            }
        }
        if let Some(bridge) = link.strip_suffix("dinitrilo") {
            return if count == 4 { chain(bridge) } else { None };
        }
        ring(link, count, false)
    } else {
        let (base, m) = body.rsplit_once('-')?;
        let count = super::fundamentals::parse_basic_numerical_term(m).ok()?;
        if !(2..=4).contains(&count) {
            return None;
        }
        ring(base, count, true)
    }
}
fn primes(w: &str) -> String {
    w.replace('\'', "′").replace('″', "′′").replace('‴', "′′′")
}
pub(crate) fn read(
    word: &str,
) -> Result<
    Option<(
        ChemicalGraphV1,
        Option<D>,
        Result<NamingResult, NamingFailure>,
        usize,
    )>,
    NamingFailure,
> {
    if !word.ends_with("acetic acid")
        && !word.ends_with("glycine]")
        && !word.ends_with(")diglycine")
    {
        return Ok(None);
    }
    let normalized = primes(word);
    let retained = word == "ethylenediaminetetraacetic acid";
    let center = if retained {
        Center::Dinitrilo(2)
    } else if let Some(c) = amino_syntax(&normalized)? {
        c
    } else if let Some(c) = syntax(&normalized) {
        c
    } else {
        return Ok(None);
    };
    center.check_budget()?;
    let graph = center.build()?;
    let selected = name(&graph, NameKind::Systematic)?
        .ok_or_else(|| invalid("missing repeated parent center"))?;
    // Qualify both constructions independently of the overall PIN.
    let designation = if retained {
        super::general::retained_acid_designation(word)
    } else if center.amino() {
        (normalized == primes(&selected.name) || normalized == center.words()?.1)
            .then_some(D::GeneralSystematic)
    } else if normalized == primes(&selected.name) {
        Some(D::Preferred)
    } else if normalized == center.words()?.1 {
        let canonical = syntax(&primes(&selected.name))
            .ok_or_else(|| invalid("invalid selected acid sites"))?;
        (canonical == center).then_some(D::GeneralSystematic)
    } else {
        None
    };
    let pin = if center.amino() {
        Err(amino_scope())
    } else {
        Ok(selected)
    };
    Ok(Some((graph, designation, pin, center.source_count())))
}
