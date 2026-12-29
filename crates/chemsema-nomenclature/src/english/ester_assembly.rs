//! P-65.6.3.3/P-14.3: original ester components and direct attachment constraints.
use super::*;
use std::collections::BTreeMap;
const SECTION: &str = "P-65.6.3.3/P-14.3/P-16";
#[derive(Debug, Clone)]
pub(crate) struct EsterCut {
    pub carbon: String,
    pub oxo: String,
    pub oxygen: String,
    pub organyl: String,
    pub acid_component: usize,
    pub alcohol_component: usize,
}
#[derive(Debug, Clone)]
pub(crate) struct EsterComponents {
    pub sites: Vec<EsterCut>,
    pub components: Vec<BTreeSet<String>>,
    // Carbon-bound prefixes, including P63.2.2 bridges proved
    // internal to one independently rooted terminal alcohol.
    pub(super) prefix_atoms: BTreeMap<String, &'static str>,
}
// P-44.3.2: both original carboxyl carbons must terminate the whole
// unbranched carbon path. The component also contains two oxo atoms.
pub(super) fn acid_path(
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
// P-15.3.1.2.2/P-44.3.2. Trace from the alcohol oxygen to
// the physical ring. The path excludes the ring carbon and is ordered
// outwards. An empty path means direct attachment to the ring.
pub(super) fn alcohol_arm(
    g: &ChemicalGraphV1,
    oxygen: &str,
    end: &str,
    core: &BTreeSet<String>,
    outside: &mut BTreeSet<String>,
) -> Option<(String, Vec<String>)> {
    walk_arm(g, oxygen, end, core, outside, false)
}
fn walk_arm(
    g: &ChemicalGraphV1,
    oxygen: &str,
    end: &str,
    core: &BTreeSet<String>,
    outside: &mut BTreeSet<String>,
    allow_halo: bool,
) -> Option<(String, Vec<String>)> {
    let mut previous = oxygen;
    let mut current = end;
    let mut path = Vec::new();
    while !core.contains(current) {
        let atom = g.atoms.iter().find(|a| a.id == current)?;
        if atom.atomic_number != 6 || !outside.insert(current.to_owned()) {
            return None;
        }
        let mut next = Vec::new();
        let mut hydrogens = 2u8;
        for (a, k) in adjacent(g, current) {
            if a.id == previous {
                continue;
            }
            if allow_halo && matches!(a.atomic_number, 9 | 17 | 35 | 53) {
                if k != BondKind::Single
                    || adjacent(g, &a.id).len() != 1
                    || !outside.insert(a.id.clone())
                {
                    return None;
                }
                hydrogens = hydrogens.checked_sub(1)?;
            } else {
                next.push((a, k));
            }
        }
        if atom.implicit_hydrogens != hydrogens {
            return None;
        }
        let mut next = next.into_iter();
        let (n, BondKind::Single) = next.next()? else {
            return None;
        };
        if next.next().is_some() {
            return None;
        }
        path.push(current.to_owned());
        previous = current;
        current = &n.id;
    }
    path.reverse();
    Some((current.to_owned(), path))
}
// P-45.5 (PDF417): only complete, already tied candidates may
// enter this comparison. No raw string ordering or storage fallback.
pub(super) fn preferred_finalist<T>(
    g: &ChemicalGraphV1,
    left: T,
    right: T,
    render: impl Fn(&T) -> Result<NamingResult, NamingFailure>,
) -> Result<T, NamingFailure> {
    if super::super::plan::p45_5_simple_domain(g) {
        let l = render(&left)?;
        let r = render(&right)?;
        match super::super::preferred::compare_iupac_alphanumerical_names(&l.name, &r.name) {
            std::cmp::Ordering::Less => return Ok(left),
            std::cmp::Ordering::Greater => return Ok(right),
            std::cmp::Ordering::Equal => {}
        }
    }
    Err(NamingFailure::Unresolved {
        message: "ester parent maps remain tied or require another earlier criterion".into(),
        rule_area: "P-45.3/P-45.4/P-45.5".into(),
        causes: vec![],
    })
}

#[derive(Debug, Clone)]
pub(crate) struct CompoundArm {
    pub central: String,
    pub path: Vec<String>,
    pub oxygen: String,
    pub halogens: Vec<ArmHalogen>,
}
#[derive(Debug, Clone)]
pub(crate) struct ArmHalogen {
    pub locant: usize,
    pub element: u8,
    pub atom: String,
}
impl CompoundArm {
    // In a multiplied arm, locant 1 is the end facing the ester.
    pub(super) fn equivalent_path(&self, other: &Self) -> bool {
        self.path.len() == other.path.len()
            && self
                .halogens
                .iter()
                .map(|h| (h.locant, h.element))
                .eq(other.halogens.iter().map(|h| (h.locant, h.element)))
    }
}
#[derive(Debug, Clone)]
pub(crate) enum Bridge {
    Oxy,
    DioxyChain(Vec<String>),
    Azanediyl,
    Alkyl(Vec<String>),
    Nitroso { nitrogen: String, oxygen: String },
}
// Shared by multiplication and parent selection. Both paths must terminate
// on one heteroatom, and every remaining atom must belong to its modifier.
pub(super) fn alcohol_bridge(
    g: &ChemicalGraphV1,
    oxygens: &BTreeSet<String>,
) -> Result<Option<(Bridge, [CompoundArm; 2])>, NamingFailure> {
    if oxygens.len() != 2 || g.bonds.len() + 1 != g.atoms.len() {
        return Ok(None);
    }
    let mut core = BTreeSet::new();
    for atom in &g.atoms {
        if !oxygens.contains(&atom.id) && matches!(atom.atomic_number, 7 | 8) {
            core.insert(atom.id.clone());
        }
    }
    if core.is_empty() {
        return Ok(None);
    }
    let mut seen = oxygens.clone();
    let mut arms = Vec::new();
    for o in oxygens {
        let links = adjacent(g, o);
        let [(end, BondKind::Single)] = links.as_slice() else {
            return Ok(None);
        };
        let Some((central, path)) = walk_arm(g, o, &end.id, &core, &mut seen, true) else {
            return Ok(None);
        };
        if path.is_empty() {
            return Ok(None);
        }
        let mut halogens = Vec::new();
        for (i, c) in path.iter().rev().enumerate() {
            for (a, _) in adjacent(g, c) {
                if matches!(a.atomic_number, 9 | 17 | 35 | 53) {
                    halogens.push(ArmHalogen {
                        locant: i + 1,
                        element: a.atomic_number,
                        atom: a.id.clone(),
                    });
                }
            }
        }
        halogens.sort_by_key(|h| (h.locant, h.element));
        if !halogens.is_empty() && path.len() < 2 {
            return Ok(None);
        }
        arms.push(CompoundArm {
            halogens,
            central,
            path,
            oxygen: o.clone(),
        });
    }
    if arms[0].central != arms[1].central {
        if arms.iter().any(|a| !a.halogens.is_empty()) {
            return Ok(None);
        }
        // P-15.3.1.2.2.4: two equivalent oxyalkylene arms can
        // flank a saturated central chain. No O-O bond or extra unit.
        let left = &arms[0].central;
        let right = &arms[1].central;
        if core.len() != 2
            || arms[0].path.len() != arms[1].path.len()
            || g.atoms
                .iter()
                .filter(|a| core.contains(&a.id))
                .any(|a| a.atomic_number != 8 || a.implicit_hydrogens != 0)
        {
            return Ok(None);
        }
        let Some((first, BondKind::Single)) = adjacent(g, left)
            .into_iter()
            .find(|(a, _)| !seen.contains(&a.id))
        else {
            return Ok(None);
        };
        seen.extend(core);
        let Some((_, mut middle)) = alcohol_arm(
            g,
            left,
            &first.id,
            &BTreeSet::from([right.clone()]),
            &mut seen,
        ) else {
            return Ok(None);
        };
        if middle.is_empty() || seen.len() != g.atoms.len() {
            return Ok(None);
        }
        middle.reverse();
        return Ok(Some((
            Bridge::DioxyChain(middle),
            arms.try_into()
                .map_err(|_| invalid("expected two ether arms"))?,
        )));
    }
    let atom = arms[0].central.clone();
    seen.insert(atom.clone());
    let bridge = g
        .atoms
        .iter()
        .find(|a| a.id == atom)
        .ok_or_else(|| invalid("missing bridge atom"))?;
    let rest = adjacent(g, &atom)
        .into_iter()
        .filter(|(a, _)| !seen.contains(&a.id))
        .collect::<Vec<_>>();
    let group = match (
        bridge.atomic_number,
        bridge.implicit_hydrogens,
        rest.as_slice(),
    ) {
        (8, 0, []) => Bridge::Oxy,
        (7, 1, []) => Bridge::Azanediyl,
        (7, 0, [(n, BondKind::Single)]) if n.atomic_number == 7 => {
            let Some(o) = crate::chemistry::nitroso_oxygen(g, &atom, &n.id) else {
                return Ok(None);
            };
            seen.extend([n.id.clone(), o.into()]);
            Bridge::Nitroso {
                nitrogen: n.id.clone(),
                oxygen: o.into(),
            }
        }
        (7, 0, [(c, BondKind::Single)]) if c.atomic_number == 6 => {
            let mut path = Vec::new();
            let mut current = *c;
            loop {
                if current.atomic_number != 6 || !seen.insert(current.id.clone()) {
                    return Ok(None);
                }
                path.push(current.id.clone());
                let next = adjacent(g, &current.id)
                    .into_iter()
                    .filter(|(n, _)| !seen.contains(&n.id))
                    .collect::<Vec<_>>();
                match next.as_slice() {
                    [] if current.implicit_hydrogens == 3 => break,
                    [(child, BondKind::Single)] if current.implicit_hydrogens == 2 => {
                        current = *child
                    }
                    _ => return Ok(None),
                }
            }
            Bridge::Alkyl(path)
        }
        _ => return Ok(None),
    };
    if seen.len() != g.atoms.len() {
        return Ok(None);
    }
    Ok(Some((
        group,
        arms.try_into()
            .map_err(|_| invalid("expected two alcohol arms"))?,
    )))
}
pub(super) enum AlcoholChoice<'a> {
    Selected(&'a EsterCut),
    AcrossBridge(&'a EsterCut, &'static str),
    Finalists(&'a EsterCut, &'a EsterCut),
}
impl EsterComponents {
    // P-65.6.3.3.4.2/P-44.1.2.2/P-44.3.2. Two monoacids
    // on a single hydrocarbon ring with unequal unbranched alcohol arms.
    // A direct ring attachment outranks a chain. For two chains the
    // longer one wins. Equal arms retain multiplication when unique.
    pub(super) fn senior_alcohol_site(
        &self,
        g: &ChemicalGraphV1,
    ) -> Result<Option<AlcoholChoice<'_>>, NamingFailure> {
        let [a, b] = self.sites.as_slice() else {
            return Ok(None);
        };
        if self.components.len() != 3
            || a.alcohol_component != b.alcohol_component
            || a.acid_component == b.acid_component
            || !self.independent_acid_alcohol_tree()
        {
            return Ok(None);
        }
        let ids = &self.components[a.alcohol_component];
        // P-44.1.1 then P-44.3.2. Both candidate chains carry one
        // alcohol attachment. An alkyl on N carries none.
        if g.bonds.len() + 1 == g.atoms.len() {
            let oxygens = BTreeSet::from([a.oxygen.clone(), b.oxygen.clone()]);
            let reference = self.alcohol_reference(g, a.alcohol_component)?;
            let Some((group, [x, y])) = alcohol_bridge(&reference, &oxygens)? else {
                return Ok(None);
            };
            // At equal length each path has one ether prefix at the
            // far end. P45.2.1 compares the remaining prefix counts,
            // P45.2.2 their sorted locants. A distinct tie is not symmetry.
            if x.path.len() == y.path.len() && !x.equivalent_path(&y) {
                use crate::rules::{DecisionCriterion, rule_record, run_decision_program};
                let criteria: [DecisionCriterion<CompoundArm>; 2] = [
                    DecisionCriterion {
                        rule_id: "en.iupac2013.p45.2.1",
                        compare: |a, b| b.halogens.len().cmp(&a.halogens.len()),
                    },
                    DecisionCriterion {
                        rule_id: "en.iupac2013.p45.2.2",
                        compare: |a, b| {
                            a.halogens
                                .iter()
                                .map(|h| h.locant)
                                .cmp(b.halogens.iter().map(|h| h.locant))
                        },
                    },
                ];
                let arms = [x, y];
                let outcome = run_decision_program(&arms, &criteria)
                    .map_err(|message| NamingFailure::Internal { message })?;
                let [winner] = outcome.winners.as_slice() else {
                    return Ok(Some(AlcoholChoice::Finalists(a, b)));
                };
                let rule = outcome
                    .steps
                    .last()
                    .and_then(|s| rule_record(s.rule_id))
                    .ok_or_else(|| invalid("missing arm criterion"))?
                    .source_section;
                return Ok(Some(AlcoholChoice::AcrossBridge(
                    if winner.oxygen == a.oxygen { a } else { b },
                    rule,
                )));
            }
            let longer = match x.path.len().cmp(&y.path.len()) {
                std::cmp::Ordering::Equal => return Ok(None),
                std::cmp::Ordering::Greater => x,
                std::cmp::Ordering::Less => y,
            };
            let rule = match group {
                Bridge::DioxyChain(_) => return Ok(None),
                Bridge::Oxy => "P-65.6.3.3.4.2/P-44.3.2/P-63.2.2",
                Bridge::Nitroso { .. } => "P-65.6.3.3.4.2/P-44.3.2/P-61.5.2",
                _ => "P-65.6.3.3.4.2/P-44.3.2/P-62.2",
            };
            return Ok(Some(AlcoholChoice::AcrossBridge(
                if longer.oxygen == a.oxygen { a } else { b },
                rule,
            )));
        }
        if g.bonds.len() != g.atoms.len() {
            return Ok(None);
        }
        let carbons = g
            .atoms
            .iter()
            .filter(|x| ids.contains(&x.id) && x.atomic_number == 6)
            .map(|x| x.id.clone())
            .collect::<BTreeSet<_>>();
        let Some(ring) =
            crate::chemistry::simple_carbon_cycle(g, &carbons).map_err(|m| invalid(&m))?
        else {
            return Ok(None);
        };
        let core = ring.iter().cloned().collect::<BTreeSet<_>>();
        // Keep ring-bound halogens in the comparison view. Other
        // unclassified atoms cannot be ignored by this operation.
        if g.atoms.iter().filter(|atom| ids.contains(&atom.id)).any(|atom| {
            atom.atomic_number != 6 && atom.id != a.oxygen && atom.id != b.oxygen
                && !(matches!(atom.atomic_number,9|17|35|53)
                    && matches!(adjacent(g,&atom.id).as_slice(),[(n,BondKind::Single)] if core.contains(&n.id)))
        }) {return Ok(None);}
        if super::super::plan::benzene_cycle(g, &core, &ring[0]).is_none()
            && g.bonds.iter().any(|bond| {
                bond.atoms.iter().all(|id| core.contains(id)) && bond.kind != BondKind::Single
            })
        {
            return Ok(None);
        }
        let mut outside = BTreeSet::new();
        let Some((_, x)) = alcohol_arm(g, &a.oxygen, &a.organyl, &core, &mut outside) else {
            return Ok(None);
        };
        let Some((_, y)) = alcohol_arm(g, &b.oxygen, &b.organyl, &core, &mut outside) else {
            return Ok(None);
        };
        let (x, y) = (x.len(), y.len());
        if (x == 0 && y == 0) || outside.len() + core.len() != carbons.len() {
            return Ok(None);
        }
        // P65.6.3.3.4.2 places the ring/chain comparison on the
        // alcoholic component. A different alkanoate at the other end
        // cannot shorten an arm or remove a direct ring attachment.
        let (left, l) = fragment(g, &self.components[a.acid_component], &a.carbon);
        let (right, r) = fragment(g, &self.components[b.acid_component], &b.carbon);
        let identical = same_rooted_component(&left, &l, &right, &r)?;
        if !identical {
            for site in [a, b] {
                let ids = &self.components[site.acid_component];
                if g.atoms
                    .iter()
                    .filter(|atom| ids.contains(&atom.id) && atom.id != site.oxo)
                    .any(|atom| {
                        atom.atomic_number != 6
                            || adjacent(g, &atom.id)
                                .iter()
                                .any(|(n, k)| n.id != site.oxo && *k != BondKind::Single)
                    })
                {
                    return Ok(None);
                }
            }
        }
        if x == y {
            if identical {
                return Ok(None);
            }
            let reference = self.alcohol_reference(g, a.alcohol_component)?;
            let reference = crate::chemistry::normalized_benzene_representation(&reference)
                .map_err(|m| invalid(&m))?;
            if same_rooted_component(&reference, &a.oxygen, &reference, &b.oxygen)? {
                return Ok(None);
            }
            // P45.2: both acyclic alcohol parents have one ring prefix
            // at the same locant. Neither arm can be suppressed before
            // comparison of the complete P45.5 candidates.
            return Ok(Some(AlcoholChoice::Finalists(a, b)));
        }
        Ok(Some(AlcoholChoice::Selected(
            if x == 0 || y != 0 && x > y { a } else { b },
        )))
    }
    // P44.1.1/P65.6.3.3.4.2: distinguish the actual multiport acid
    // candidates from peripheral monoacids. Keep every original cut.
    pub(super) fn polyacid_ports(&self) -> BTreeMap<usize, Vec<&EsterCut>> {
        let mut ports = BTreeMap::new();
        for site in &self.sites {
            ports
                .entry(site.acid_component)
                .or_insert_with(Vec::new)
                .push(site);
        }
        ports.retain(|_, sites| sites.len() > 1);
        ports
    }
    // P-44.1.1/P-65.6.3.3.4.2. Each extra ester cut must join
    // a main alcohol to its own terminal component. Its direction
    // determines whether it contributes acyloxy or an esterified
    // carboxyl group. No extra acid can be another polyacid.
    pub(super) fn terminal_ester_branches(
        &self,
        principal: usize,
        alcohols: &BTreeSet<usize>,
    ) -> bool {
        if self.components.len() != self.sites.len() + 1 || alcohols.contains(&principal) {
            return false;
        }
        let mut leaves = BTreeSet::new();
        let mut junctions = BTreeSet::new();
        for s in self.sites.iter().filter(|s| s.acid_component != principal) {
            let leaf = match (
                alcohols.contains(&s.acid_component),
                alcohols.contains(&s.alcohol_component),
            ) {
                (true, false) if junctions.insert(s.acid_component) => s.alcohol_component,
                (false, true) => s.acid_component,
                _ => return false,
            };
            if leaf == principal || !leaves.insert(leaf) {
                return false;
            }
        }
        !junctions.is_empty() && leaves.len() + alcohols.len() + 1 == self.components.len()
    }
    // Only a tree with distinct acid and alcohol components can be
    // reduced by folding pendant monoacids into their alcohol-side residue.
    pub(super) fn independent_acid_alcohol_tree(&self) -> bool {
        let acids = self
            .sites
            .iter()
            .map(|s| s.acid_component)
            .collect::<BTreeSet<_>>();
        let alcohols = self
            .sites
            .iter()
            .map(|s| s.alcohol_component)
            .collect::<BTreeSet<_>>();
        self.components.len() == self.sites.len() + 1
            && acids.is_disjoint(&alcohols)
            && acids.len() + alcohols.len() == self.components.len()
    }

    // P-65.6.3.3: cut every actual C(acyl)-O(alcohol) connection once.
    // The component graph preserves all original atoms and can distinguish
    // one-acid, one-alcohol and genuinely cyclic/multi-component operations.
    pub(crate) fn from_facts(
        g: &ChemicalGraphV1,
        facts: &[crate::chemistry::FunctionalOccurrence],
    ) -> Result<Option<Self>, NamingFailure> {
        Self::decompose(g, facts, 2..)
    }

    pub(super) fn monoester(
        g: &ChemicalGraphV1,
        facts: &[crate::chemistry::FunctionalOccurrence],
    ) -> Result<Option<Self>, NamingFailure> {
        Self::decompose(g, facts, 1..=1)
    }

    fn decompose(
        g: &ChemicalGraphV1,
        facts: &[crate::chemistry::FunctionalOccurrence],
        count: impl std::ops::RangeBounds<usize>,
    ) -> Result<Option<Self>, NamingFailure> {
        let sites = facts
            .iter()
            .filter_map(|f| {
                if let crate::chemistry::FunctionalOccurrence::Ester {
                    carbon,
                    oxo,
                    oxygen,
                    organyl,
                } = f
                {
                    Some((carbon.clone(), oxo.clone(), oxygen.clone(), organyl.clone()))
                } else {
                    None
                }
            })
            .collect::<Vec<_>>();
        if !count.contains(&sites.len()) {
            return Ok(None);
        }
        let cuts = sites
            .iter()
            .map(|(c, _, o, _)| BTreeSet::from([c.clone(), o.clone()]))
            .collect::<BTreeSet<_>>();
        let mut neighbours = g
            .atoms
            .iter()
            .map(|a| (a.id.clone(), Vec::new()))
            .collect::<BTreeMap<_, _>>();
        for b in &g.bonds {
            if !cuts.contains(&b.atoms.iter().cloned().collect::<BTreeSet<_>>()) {
                neighbours
                    .get_mut(&b.atoms[0])
                    .unwrap()
                    .push(b.atoms[1].clone());
                neighbours
                    .get_mut(&b.atoms[1])
                    .unwrap()
                    .push(b.atoms[0].clone());
            }
        }
        let mut remaining = g
            .atoms
            .iter()
            .map(|a| a.id.clone())
            .collect::<BTreeSet<_>>();
        let mut components = Vec::new();
        let mut owner = BTreeMap::new();
        while let Some(root) = remaining.first().cloned() {
            let mut todo = vec![root];
            let mut component = BTreeSet::new();
            while let Some(id) = todo.pop() {
                if remaining.remove(&id) {
                    todo.extend(neighbours[&id].iter().cloned());
                    owner.insert(id.clone(), components.len());
                    component.insert(id);
                }
            }
            components.push(component);
        }
        let sites: Vec<EsterCut> = sites
            .into_iter()
            .map(|(carbon, oxo, oxygen, organyl)| EsterCut {
                acid_component: owner[&carbon],
                alcohol_component: owner[&oxygen],
                carbon,
                oxo,
                oxygen,
                organyl,
            })
            .collect();
        let mut prefix_atoms = BTreeMap::new();
        let mut alcohol_sites = vec![0usize; components.len()];
        let mut acid_ports = vec![0usize; components.len()];
        for site in &sites {
            alcohol_sites[site.alcohol_component] += 1;
            acid_ports[site.acid_component] += 1;
        }
        let carbons = g
            .atoms
            .iter()
            .filter(|a| a.atomic_number == 6)
            .map(|a| a.id.as_str())
            .collect::<BTreeSet<_>>();
        // P51.4.1.1/.3: the ester oxygen is part of the principal
        // group. Check each terminal residue independently. A bridge
        // between ester sites belongs to the skeleton, never this set.
        let mut ethers = vec![Vec::new(); components.len()];
        for fact in facts {
            if let crate::chemistry::FunctionalOccurrence::DivalentChalcogenBridge {
                chalcogen,
                carbons: pair,
            } = fact
            {
                let i = owner[chalcogen];
                if alcohol_sites[i] == 1
                    && acid_ports[i] == 0
                    && pair.iter().all(|id| owner[id] == i)
                    && g.atoms
                        .iter()
                        .any(|a| a.id == *chalcogen && a.atomic_number == 8)
                {
                    ethers[i].push(chalcogen.clone());
                }
            }
        }
        for (i, bridges) in ethers.into_iter().enumerate() {
            if bridges.is_empty() {
                continue;
            }
            // Every C-O-C contributes a separate heterounit. Below
            // four even the longest path cannot require replacement.
            // Longer chains must be unbranched for the replacement plan.
            // Keep mixed heteroatom and cyclic cases for their own plans.
            let ids = &components[i];
            if (bridges.len() < 4
                || (ids.iter().all(|id| neighbours[id].len() <= 2)
                    && g.atoms.iter().filter(|a| ids.contains(&a.id)).all(|a| {
                        a.atomic_number == 6
                            || (a.atomic_number == 8
                                && (bridges.contains(&a.id)
                                    || sites.iter().any(|s| s.oxygen == a.id)))
                    })
                    && g.bonds
                        .iter()
                        .filter(|b| b.atoms.iter().all(|id| ids.contains(id)))
                        .all(|b| b.kind == BondKind::Single)))
                && g.atoms
                    .iter()
                    .filter(|a| ids.contains(&a.id))
                    .all(|a| matches!(a.atomic_number, 6 | 8 | 9 | 17 | 35 | 53))
                && neighbours
                    .iter()
                    .filter(|(id, _)| ids.contains(*id))
                    .map(|(_, ns)| ns.len())
                    .sum::<usize>()
                    == 2 * (ids.len() - 1)
            {
                let rule = if bridges.len() < 4 {
                    "P-63.2.2"
                } else {
                    "P-51.4.1/P-29.3.2"
                };
                for oxygen in bridges {
                    prefix_atoms.insert(oxygen, rule);
                }
            }
        }
        for fact in facts {
            use crate::chemistry::FunctionalOccurrence as F;
            let (carbon, atom, rule) = match fact {
                F::Hydroxy { carbon, oxygen } => (carbon, oxygen, "P-63.1.4"),
                F::Amino {
                    attached_atom,
                    nitrogen,
                } => (attached_atom, nitrogen, "P-62.2.3"),
                F::Halogen { carbon, atom, .. } => (carbon, atom, "P-61.3.1"),
                _ => continue,
            };
            let index = owner[carbon];
            // Polyacids and hydroxy-acid junctions may retain free prefixes.
            // A monoacid embedded in a terminal acyloxy child retains
            // its own qualification. Amino acids need the P103 comparison.
            let eligible = match (alcohol_sites[index] > 0, acid_ports[index]) {
                (true, 0) => true,
                (false, 2..) | (true, 1) => !matches!(fact, F::Amino { .. }),
                _ => false,
            };
            if eligible && owner[atom] == index && carbons.contains(carbon.as_str()) {
                prefix_atoms.insert(atom.clone(), rule);
            }
        }
        Ok(Some(Self {
            sites,
            components,
            prefix_atoms,
        }))
    }
    // P65.1/P65.6: a private acid reference restores each actual ester
    // oxygen as OH. That oxygen also belongs to its own alcohol reference;
    // these views are not disjoint pieces of the original molecule.
    pub(crate) fn acid_reference(
        &self,
        g: &ChemicalGraphV1,
        index: usize,
    ) -> Result<ChemicalGraphV1, NamingFailure> {
        let ids = &self.components[index];
        let (mut f, _) = fragment(g, ids, "");
        f.assumptions.clear();
        for site in self.sites.iter().filter(|s| s.acid_component == index) {
            let mut oxygen = g
                .atoms
                .iter()
                .find(|a| a.id == site.oxygen)
                .ok_or_else(|| invalid("actual acid port oxygen missing"))?
                .clone();
            oxygen.implicit_hydrogens = 1;
            if f.atoms.iter().any(|a| a.id == oxygen.id) {
                return Err(invalid("acid reference has overlapping ester oxygen roles"));
            }
            f.atoms.push(oxygen);
            let bond = g
                .bonds
                .iter()
                .find(|b| b.atoms.contains(&site.carbon) && b.atoms.contains(&site.oxygen))
                .ok_or_else(|| invalid("actual acid port bond missing"))?;
            f.bonds.push(bond.clone());
        }
        f.components[0].atoms = f.atoms.iter().map(|a| a.id.clone()).collect();
        crate::engine::validate_public_graph_semantics(&f)?;
        Ok(f)
    }
    // This private hydrolysis reference caps only the severed oxygen bond.
    // It is not substituted for the original whole graph in qualification.
    pub(super) fn alcohol_reference(
        &self,
        g: &ChemicalGraphV1,
        index: usize,
    ) -> Result<ChemicalGraphV1, NamingFailure> {
        let ids = &self.components[index];
        let mut f = g.clone();
        f.atoms.retain(|a| ids.contains(&a.id));
        f.bonds.retain(|b| b.atoms.iter().all(|a| ids.contains(a)));
        f.components = vec![ComponentV1 {
            id: "alcohol-reference".into(),
            atoms: ids.iter().cloned().collect(),
            count: 1,
        }];
        f.assumptions.clear();
        for site in self.sites.iter().filter(|s| s.alcohol_component == index) {
            let a = f.atoms.iter_mut().find(|a| a.id == site.oxygen).unwrap();
            a.implicit_hydrogens = a
                .implicit_hydrogens
                .checked_add(1)
                .ok_or_else(|| invalid("ester oxygen H overflow"))?;
        }
        f.validate().map_err(|m| invalid(&m))?;
        Ok(f)
    }
}
// The marked root is a chemical attachment role, not an external label.
pub(in crate::english) fn same_rooted_component(
    a: &ChemicalGraphV1,
    ar: &str,
    b: &ChemicalGraphV1,
    br: &str,
) -> Result<bool, NamingFailure> {
    a.is_isomorphic_to_with_atom_colors(
        b,
        &[(ar.to_owned(), 1)].into_iter().collect(),
        &[(br.to_owned(), 1)].into_iter().collect(),
    )
    .map_err(|m| invalid(&m))
}
// P16/P65.6.3.3: a written group corresponds to one chemical
// class even when aliases produce different citation words or locants.
pub(super) fn distinct_written_groups(
    fragments: &[(ChemicalGraphV1, String)],
) -> Result<bool, NamingFailure> {
    for (i, (g, root)) in fragments.iter().enumerate() {
        for (other, other_root) in &fragments[..i] {
            if same_rooted_component(g, root, other, other_root)? {
                return Ok(false);
            }
        }
    }
    Ok(true)
}
pub(in crate::english) fn fragment(
    g: &ChemicalGraphV1,
    ids: &BTreeSet<String>,
    root: &str,
) -> (ChemicalGraphV1, String) {
    let mut f = g.clone();
    f.atoms.retain(|a| ids.contains(&a.id));
    f.bonds.retain(|b| b.atoms.iter().all(|a| ids.contains(a)));
    f.components = vec![ComponentV1 {
        id: "rooted-organyl".into(),
        atoms: f.atoms.iter().map(|a| a.id.clone()).collect(),
        count: 1,
    }];
    (f, root.into())
}
pub(super) fn attach(
    base: &ChemicalGraphV1,
    sites: &[(String, String, String)],
    fragments: &[(ChemicalGraphV1, String)],
    assignment: &[usize],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let ports = sites.iter().map(|s| s.2.as_str()).collect::<Vec<_>>();
    attach_fragments(base, &ports, fragments, assignment)
}

// P-29/P-65.6. Both an O-H port and an aromatic C-H port become a
// single bond. A source fragment can also carry an already open root.
pub(in crate::english) fn attach_fragments(
    base: &ChemicalGraphV1,
    ports: &[&str],
    fragments: &[(ChemicalGraphV1, String)],
    assignment: &[usize],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut g = base.clone();
    let mut used = g
        .atoms
        .iter()
        .map(|a| a.id.clone())
        .collect::<BTreeSet<_>>();
    let mut bonds = g
        .bonds
        .iter()
        .map(|b| b.id.clone())
        .collect::<BTreeSet<_>>();
    let mut serial = 0usize;
    // P-12/P-14: temporary identifiers have no chemical meaning. Avoid
    // all supplied IDs rather than restricting the caller's ID vocabulary.
    let mut next_bond = || {
        let mut i = bonds.len();
        while bonds.contains(&format!("ester-bond-{i}")) {
            i += 1;
        }
        let id = format!("ester-bond-{i}");
        bonds.insert(id.clone());
        id
    };
    for (i, &unit) in assignment.iter().enumerate() {
        let port = ports[i];
        g.atoms
            .iter_mut()
            .find(|a| a.id == port)
            .ok_or_else(|| invalid("absent attachment port"))?
            .implicit_hydrogens = 0;
        let (f, root) = &fragments[unit];
        let mut map = BTreeMap::new();
        for a in &f.atoms {
            while used.contains(&format!("ester-child-{serial}")) {
                serial += 1;
            }
            let id = format!("ester-child-{serial}");
            serial += 1;
            used.insert(id.clone());
            map.insert(a.id.clone(), id.clone());
            g.atoms.push(AtomV1 { id, ..a.clone() });
        }
        if !f.stereo.is_empty() {
            f.validate().map_err(|m| invalid(&m))?;
        }
        for b in &f.bonds {
            let new_id = next_bond();
            for element in &f.stereo {
                let StereoElementV1::DoubleBond {
                    bond,
                    left_reference,
                    right_reference,
                    relation,
                    ..
                } = element
                else {
                    return Err(failure("unmapped stereochemistry on ester child"));
                };
                if bond == &b.id {
                    g.stereo.push(StereoElementV1::DoubleBond {
                        id: format!("ester-geometry-{}", g.stereo.len()),
                        bond: new_id.clone(),
                        left_reference: map[left_reference].clone(),
                        right_reference: map[right_reference].clone(),
                        relation: *relation,
                    });
                }
            }
            g.bonds.push(BondV1 {
                id: new_id,
                atoms: b.atoms.clone().map(|a| map[&a].clone()),
                ..b.clone()
            });
        }
        g.bonds.push(BondV1 {
            id: next_bond(),
            atoms: [port.into(), map[root].clone()],
            kind: BondKind::Single,
            dative_direction: None,
        });
    }
    super::super::plan::check_mapped_atom_budget(g.atoms.len())?;
    g.components[0].atoms = g.atoms.iter().map(|a| a.id.clone()).collect();
    crate::engine::validate_public_graph_semantics(&g)?;
    Ok(g)
}

// P-14.3.3/P-65.6.3.3.2.1: omitted positions denote one structure
// only if all permitted allocations are chemically equivalent. This direct
// constraint interpreter does not enumerate names or call a name generator.
pub(in crate::english) fn allocate(
    base: &ChemicalGraphV1,
    sites: &[(String, String, String)],
    positions: &[usize],
    fragments: &[(ChemicalGraphV1, String)],
    bindings: &[(usize, Option<usize>)],
) -> Result<(ChemicalGraphV1, bool), NamingFailure> {
    let mut classes = Vec::<(usize, Option<usize>, usize)>::new();
    for &(unit, locant) in bindings {
        let mut found = None;
        for (i, (other, l, _)) in classes.iter().enumerate() {
            if *l == locant {
                let (a, ar) = &fragments[unit];
                let (b, br) = &fragments[*other];
                if same_rooted_component(a, ar, b, br)? {
                    found = Some(i);
                    break;
                }
            }
        }
        if let Some(i) = found {
            classes[i].2 += 1;
        } else {
            classes.push((unit, locant, 1));
        }
    }
    struct Search<'a> {
        base: &'a ChemicalGraphV1,
        sites: &'a [(String, String, String)],
        positions: &'a [usize],
        fragments: &'a [(ChemicalGraphV1, String)],
        first: Option<ChemicalGraphV1>,
        ambiguous: bool,
        visited: usize,
    }
    fn walk(
        s: &mut Search<'_>,
        classes: &mut [(usize, Option<usize>, usize)],
        assignment: &mut Vec<usize>,
    ) -> Result<(), NamingFailure> {
        if s.ambiguous {
            return Ok(());
        }
        s.visited += 1;
        if s.visited > 4096 {
            return Err(NamingFailure::ResourceLimit {
                resource: "ester source allocation search nodes".into(),
                limit: 4096,
                actual: s.visited,
                rule_area: SECTION.into(),
            });
        }
        if assignment.len() == s.sites.len() {
            let g = attach(s.base, s.sites, s.fragments, assignment)?;
            if let Some(first) = &s.first {
                s.ambiguous = !first.is_isomorphic_to(&g).map_err(|m| invalid(&m))?;
            } else {
                s.first = Some(g);
            }
            return Ok(());
        }
        for i in 0..classes.len() {
            let (unit, locant, count) = classes[i];
            if count == 0 || locant.is_some_and(|l| l != s.positions[assignment.len()]) {
                continue;
            }
            classes[i].2 -= 1;
            assignment.push(unit);
            walk(s, classes, assignment)?;
            assignment.pop();
            classes[i].2 += 1;
        }
        Ok(())
    }
    let mut search = Search {
        base,
        sites,
        positions,
        fragments,
        first: None,
        ambiguous: false,
        visited: 0,
    };
    walk(&mut search, &mut classes, &mut Vec::new())?;
    Ok((
        search.first.ok_or_else(|| {
            invalid("organyl counts/locants cannot be assigned to the written acid suffix sites")
        })?,
        search.ambiguous,
    ))
}

// P44.1.1 is already tied on two mapped carboxyl sites. Only
// compare prefixes after the applicable carbon-parent criteria. If two capped
// acid parents are identical, all keys tie and P51.3 stays with network.
pub(in crate::english) enum DiacidChoice {
    Selected(usize, &'static str),
    Finalists(usize, usize),
}
pub(in crate::english) struct AcidParentCandidate {
    pub(in crate::english) component: usize,
    ring: bool,
    ring_double_bonds: usize,
    suffixes: Vec<usize>,
    length: usize,
    multiple: Vec<usize>,
    double: Vec<usize>,
    prefixes: Vec<usize>,
    cited: Vec<usize>,
}
// P-44/P-45: acid component ranking is independent of what
// replaces each OH. No ester or anhydride arm participates here.
impl AcidParentCandidate {
    pub(in crate::english) fn from_parent(
        i: usize,
        parent: &crate::english::plan::MappedNamePlan,
        sites: [&str; 2],
    ) -> Result<Option<Self>, NamingFailure> {
        // P44.1.1: a ring may carry the carboxyl carbons outside
        // the numbered hydride. Both must be actual suffix sites.
        if matches!(
            parent.parent_family(),
            crate::english::plan::ParentFamily::BenzeneParent
                | crate::english::plan::ParentFamily::SaturatedCarbonRing
        ) {
            let actual = parent
                .groups()
                .iter()
                .filter(|a| a.role == crate::english::plan::GroupRole::PrincipalAcid)
                .filter_map(|a| match &a.occurrence {
                    crate::chemistry::FunctionalOccurrence::Carboxyl { carbon, .. } => {
                        Some(carbon.as_str())
                    }
                    _ => None,
                })
                .collect::<BTreeSet<_>>();
            if actual.len() != 2
                || !sites.iter().all(|s| actual.contains(*s))
                || parent.preferred_issue().is_some()
            {
                return Ok(None);
            }
            let mut positions = Vec::new();
            for group in parent
                .groups()
                .iter()
                .filter(|a| a.role == crate::english::plan::GroupRole::PrincipalAcid)
            {
                let Some(l) = parent
                    .numbering()
                    .iter()
                    .position(|a| a.atom == group.parent_atom)
                else {
                    return Ok(None);
                };
                positions.push(l + 1);
            }
            positions.sort_unstable();
            let benzene =
                parent.parent_family() == crate::english::plan::ParentFamily::BenzeneParent;
            let (prefixes, cited) = parent.prefix_locant_key();
            return Ok(Some(AcidParentCandidate {
                component: i,
                ring: true,
                length: parent.numbering().len(),
                // Benzene has three formal double bonds regardless of
                // Kekule phase. They carry no ene ending locants.
                ring_double_bonds: if benzene { 3 } else { 0 },
                suffixes: positions,
                multiple: vec![],
                double: vec![],
                prefixes,
                cited,
            }));
        }
        if !matches!(
            parent.parent_family(),
            crate::english::plan::ParentFamily::SaturatedCarbonChain
                | crate::english::plan::ParentFamily::UnsaturatedCarbonChain
        ) || parent.preferred_issue().is_some()
        {
            return Ok(None);
        }
        let path = parent.numbering();
        if path.len() < 2
            || sites[0] == sites[1]
            || !sites
                .iter()
                .all(|s| *s == path[0].atom || *s == path[path.len() - 1].atom)
        {
            return Ok(None);
        }
        Ok(Some(Self::chain(i,parent,vec![1,path.len()])))
    }

    // P-44.1.1 is tied before entry. Each monoacid projection keeps
    // every other ester on its actual side of the selected C-O cut.
    pub(super) fn monoacid_chain(i:usize,parent:&crate::english::plan::MappedNamePlan,site:&str)->Option<Self> {
        use crate::english::plan::{GroupRole,ParentFamily};
        if !matches!(parent.parent_family(),ParentFamily::SaturatedCarbonChain|ParentFamily::UnsaturatedCarbonChain)
            || parent.numbering().first()?.atom!=site
            || parent.groups().iter().filter(|a|a.role==GroupRole::PrincipalAcid).count()!=1 {return None;}
        Some(Self::chain(i,parent,vec![1]))
    }

    fn chain(i:usize,parent:&crate::english::plan::MappedNamePlan,suffixes:Vec<usize>)->Self {
        let bonds = parent.parent_multiple_bonds();
        let (prefixes, cited) = parent.prefix_locant_key();
        Self {
            component: i,
            ring: false,
            ring_double_bonds: 0,
            suffixes,
            length: parent.numbering().len(),
            multiple: bonds.iter().map(|(l, _)| *l).collect(),
            double: bonds
                .iter()
                .filter(|(_, k)| *k == BondKind::Double)
                .map(|(l, _)| *l)
                .collect(),
            prefixes,
            cited,
        }
    }
}
// P-45.1 lies between skeletal and substituent comparisons. Preserve
// all tied structures until the caller has tested multiplication.
pub(in crate::english) fn rank_acid_parents(
    candidates: &[AcidParentCandidate],
    include_prefixes: bool,
) -> Result<crate::rules::DecisionOutcome<'_, AcidParentCandidate>, NamingFailure> {
    use crate::rules::{DecisionCriterion, run_decision_program};
    let criteria: [DecisionCriterion<AcidParentCandidate>; 10] = [
        DecisionCriterion {
            rule_id: "en.iupac2013.p-52.2.8",
            compare: |a, b| b.ring.cmp(&a.ring),
        },
        DecisionCriterion {
            rule_id: "en.iupac2013.p-44.2.1.6",
            compare: |a, b| {
                if a.ring {
                    b.length.cmp(&a.length)
                } else {
                    std::cmp::Ordering::Equal
                }
            },
        },
        DecisionCriterion {
            rule_id: "en.iupac2013.p44.3.2",
            compare: |a, b| {
                if a.ring {
                    std::cmp::Ordering::Equal
                } else {
                    b.length.cmp(&a.length)
                }
            },
        },
        DecisionCriterion {
            rule_id: "en.iupac2013.p44.4.1.1",
            compare: |a, b| {
                (b.multiple.len() + b.ring_double_bonds)
                    .cmp(&(a.multiple.len() + a.ring_double_bonds))
            },
        },
        DecisionCriterion {
            rule_id: "en.iupac2013.p44.4.1.2",
            compare: |a, b| b.double.len().cmp(&a.double.len()),
        },
        DecisionCriterion {
            rule_id: "en.iupac2013.p-44.4.1.8",
            compare: |a, b| a.suffixes.cmp(&b.suffixes),
        },
        DecisionCriterion {
            rule_id: "en.iupac2013.p-44.4.1.10",
            compare: |a, b| {
                a.multiple
                    .cmp(&b.multiple)
                    .then_with(|| a.double.cmp(&b.double))
            },
        },
        DecisionCriterion {
            rule_id: "en.iupac2013.p45.2.1",
            compare: |a, b| b.prefixes.len().cmp(&a.prefixes.len()),
        },
        DecisionCriterion {
            rule_id: "en.iupac2013.p45.2.2",
            compare: |a, b| a.prefixes.cmp(&b.prefixes),
        },
        DecisionCriterion {
            rule_id: "en.iupac2013.p45.2.3",
            compare: |a, b| a.cited.cmp(&b.cited),
        },
    ];
    let active = if include_prefixes {
        &criteria[..]
    } else {
        &criteria[..7]
    };
    run_decision_program(candidates, active).map_err(|message| NamingFailure::Internal { message })
}

pub(in crate::english) fn acid_parent_section(
    step: &crate::rules::DecisionStep,
) -> Result<&'static str, NamingFailure> {
    use crate::rules::rule_record;
    let section = if step.rule_id == "en.iupac2013.p-44.4.1.10" {
        "P-44.4.1.10.1"
    } else {
        rule_record(step.rule_id)
            .ok_or_else(|| invalid("unknown acid parent criterion"))?
            .source_section
    };
    Ok(section)
}

pub(in crate::english) fn decide_diacid(
    candidates: &[AcidParentCandidate],
) -> Result<Option<DiacidChoice>, NamingFailure> {
    let outcome = rank_acid_parents(candidates, true)?;
    let [winner] = outcome.winners.as_slice() else {
        return Ok(None);
    };
    let step = outcome
        .steps
        .last()
        .ok_or_else(|| invalid("missing diacid criterion"))?;
    Ok(Some(DiacidChoice::Selected(
        winner.component,
        acid_parent_section(step)?,
    )))
}

impl EsterComponents {
    // P51.4.1, P52.2.5.1, P65.6.3.3.4. Two terminal ester
    // oxygens belong to the characteristic groups. At most three internal
    // heterounits remain. Count independent rings on the actual
    // cut components, excluding fused/bridged systems and linear phanes.
    pub(super) fn simple_diacid_network(
        &self,
        g: &ChemicalGraphV1,
        center: usize,
    ) -> Result<bool, NamingFailure> {
        if self.sites.len() != 4
            || self.components.len() != 5
            || !self.independent_acid_alcohol_tree()
        {
            return Ok(false);
        }
        self.simple_carbon_components(g, Some(center))
    }

    pub(super) fn simple_carbon_components(
        &self,
        g: &ChemicalGraphV1,
        bridge: Option<usize>,
    ) -> Result<bool, NamingFailure> {
        // P51.4.1: in a two-diacid star, two internal ester
        // oxygens and one central ether leave the physical chain
        // below the four-unit threshold. Do not exempt terminal
        // or multiple ether oxygens on the basis of total O count.
        let mut central_ether = None;
        if let Some(index) = bridge {
            if self.sites.len() == 4
                && self.components.len() == 5
                && self.polyacid_ports().len() == 2
                && self.independent_acid_alcohol_tree()
            {
                let oxygens = self
                    .sites
                    .iter()
                    .filter(|s| s.alcohol_component == index)
                    .map(|s| s.oxygen.clone())
                    .collect::<BTreeSet<_>>();
                if oxygens.len() == 2
                    && g.atoms.iter().any(|a| {
                        self.components[index].contains(&a.id)
                            && a.atomic_number == 8
                            && !oxygens.contains(&a.id)
                    })
                {
                    let reference = self.alcohol_reference(g, index)?;
                    if let Some((Bridge::Oxy, [left, _])) = alcohol_bridge(&reference, &oxygens)? {
                        central_ether = Some(left.central);
                    }
                }
            }
        }
        if g.bonds.len() > g.atoms.len() + 2
            || !crate::english::plan::p45_5_simple_domain(g)
            || g.atoms.iter().any(|a| {
                a.atomic_number != 6
                    && central_ether.as_ref() != Some(&a.id)
                    && !self.prefix_atoms.contains_key(&a.id)
                    && !self.sites.iter().any(|s| s.oxo == a.id || s.oxygen == a.id)
            })
        {
            return Ok(false);
        }
        for (index, ids) in self.components.iter().enumerate() {
            let internal = || {
                g.bonds
                    .iter()
                    .filter(|b| b.atoms.iter().all(|id| ids.contains(id)))
            };
            let edges = internal().count();
            // Each component is connected by construction. P15.3 permits
            // a substituted saturated bridge even with inequivalent ends.
            if edges + 1 == ids.len() {
                if Some(index) == bridge
                    && (ids.len() < 4 || internal().any(|b| b.kind != BondKind::Single))
                {
                    return Ok(false);
                }
                continue;
            }
            if edges != ids.len() {
                return Ok(false);
            }
            let carbons = g
                .atoms
                .iter()
                .filter(|a| a.atomic_number == 6 && ids.contains(&a.id))
                .map(|a| a.id.clone())
                .collect::<BTreeSet<_>>();
            let Some(ring) =
                crate::chemistry::simple_carbon_cycle(g, &carbons).map_err(|m| invalid(&m))?
            else {
                return Ok(false);
            };
            let core = ring.iter().cloned().collect::<BTreeSet<_>>();
            if Some(index) == bridge
                && (core != carbons
                    || ids
                        .iter()
                        .filter(|id| !self.prefix_atoms.contains_key(*id))
                        .count()
                        != core.len()
                            + self
                                .sites
                                .iter()
                                .filter(|s| s.alcohol_component == index)
                                .count())
            {
                return Ok(false);
            }
            if internal()
                .any(|b| b.atoms.iter().all(|id| core.contains(id)) && b.kind != BondKind::Single)
                && super::super::plan::benzene_cycle(g, &core, &ring[0]).is_none()
            {
                return Ok(false);
            }
        }
        Ok(true)
    }
    pub(super) fn senior_diacid(
        &self,
        g: &ChemicalGraphV1,
    ) -> Result<Option<DiacidChoice>, NamingFailure> {
        if self.sites.len() != 4 {
            return Ok(None);
        }
        let acids = self.polyacid_ports();
        if acids.len() != 2 || acids.values().any(|p| p.len() != 2) {
            return Ok(None);
        }
        let mut roles = BTreeMap::<usize, usize>::new();
        for s in &self.sites {
            *roles.entry(s.alcohol_component).or_default() += 1;
        }
        let centers = roles
            .iter()
            .filter(|(_, n)| **n == 2)
            .map(|(i, _)| *i)
            .collect::<Vec<_>>();
        let [center] = centers.as_slice() else {
            return Ok(None);
        };
        if !self.simple_diacid_network(g, *center)? {
            return Ok(None);
        }
        let mut candidates = Vec::new();

        for (&i, sites) in &acids {
            if sites
                .iter()
                .filter(|s| s.alcohol_component == *center)
                .count()
                != 1
            {
                return Ok(None);
            }
            // P44.1.1, P44.3.2. The number of skeleton atoms in the
            // selected path excludes every pendant branch. The two
            // ester carbons must be the ends of that same path.
            let reference = self.acid_reference(g, i)?;
            let Some(parent) =
                crate::english::plan::plan_organic_graph(&reference)?.and_then(|p| p.structure)
            else {
                return Ok(None);
            };
            let Some(candidate) =
                AcidParentCandidate::from_parent(i, &parent, [&sites[0].carbon, &sites[1].carbon])?
            else {
                return Ok(None);
            };
            candidates.push(candidate);
        }
        let [a, b] = candidates.as_slice() else {
            return Ok(None);
        };
        if let Some(selected) = decide_diacid(&candidates)? {
            return Ok(Some(selected));
        }
        // P51.3.1/.3: even isomorphic acids cannot multiply when
        // the bridge occupies inequivalent ports. Compare the whole
        // acid with its actual bridge attachment marked. Equal rooted
        // references still require a unique terminal allocation.
        // Match aromatic and Kekule forms before coloring the port.
        // Only the comparison views change, never the mapped input.
        let normalized =
            crate::chemistry::normalized_benzene_representation(g).map_err(|m| invalid(&m))?;
        let left = self.acid_reference(&normalized, a.component)?;
        let right = self.acid_reference(&normalized, b.component)?;
        let bridge_port = |index: usize| {
            acids[&index]
                .iter()
                .find(|site| site.alcohol_component == *center)
                .map(|site| site.carbon.as_str())
                .ok_or_else(|| invalid("diacid candidate lost its bridge port"))
        };
        if same_rooted_component(
            &left,
            bridge_port(a.component)?,
            &right,
            bridge_port(b.component)?,
        )? {
            // P65.6.3.3.4.1 requires a complete allocation. With
            // two arms there are exactly two permutations. Compare
            // complete allocations, including any other free OH sites.
            // Otherwise the leading alcohol list cannot say which
            // alcohol belongs to which end. P65.6.3.3.4.2 then needs
            // both full substitutive candidates.
            let arm = |index: usize| -> Result<_, NamingFailure> {
                let inner = acids[&index]
                    .iter()
                    .find(|s| s.alcohol_component == *center)
                    .ok_or_else(|| invalid("missing central attachment"))?;
                let outer = acids[&index]
                    .iter()
                    .find(|s| s.alcohol_component != *center)
                    .ok_or_else(|| invalid("missing terminal attachment"))?;
                let ids = self.components[index]
                    .union(&self.components[outer.alcohol_component])
                    .cloned()
                    .collect::<BTreeSet<_>>();
                Ok((
                    (
                        inner.organyl.clone(),
                        inner.organyl.clone(),
                        inner.oxygen.clone(),
                    ),
                    fragment(&normalized, &ids, &inner.carbon),
                ))
            };
            let (site_a, arm_a) = arm(a.component)?;
            let (site_b, arm_b) = arm(b.component)?;
            let alcohol = self.alcohol_reference(&normalized, *center)?;
            let oxygens = BTreeSet::from([site_a.2.clone(), site_b.2.clone()]);
            // P51.3.1: unique terminal allocation does not certify two
            // equal paths from an oxygen centre to the repeated acids.
            let unequal_ether = matches!(alcohol_bridge(&alcohol,&oxygens)?,
                Some((Bridge::Oxy,[x,y])) if !x.equivalent_path(&y));
            let (_, ambiguous) = allocate(
                &alcohol,
                &[site_a, site_b],
                &[0, 0],
                &[arm_a, arm_b],
                &[(0, None), (1, None)],
            )?;

            if ambiguous || unequal_ether {
                return Ok(Some(DiacidChoice::Finalists(a.component, b.component)));
            }
            return Ok(None);
        }
        Ok(Some(DiacidChoice::Finalists(a.component, b.component)))
    }
}

// P65.6.3.3.2.1 and P14.5. Keep the suffix map paired with
// each terminal group while sorting by the unlocanted organyl.
#[derive(Debug, Clone)]
pub(super) struct TerminalPair {
    pub(super) children: [SubstituentAttachment; 2],
    pub(super) identical: bool,
}
impl TerminalPair {
    pub(super) fn map(
        g: &ChemicalGraphV1,
        parts: &EsterComponents,
        endpoints: &[&EsterCut],
    ) -> Result<Option<Self>, NamingFailure> {
        Self::map_checked(g, parts, endpoints, None)
    }

    // P-52.2.5.1/.3, P-65.6.3.3.4.4: a complete linear phane
    // owner has already qualified its parent without either terminal.
    pub(super) fn on_linear_phane(
        g: &ChemicalGraphV1,
        parts: &EsterComponents,
        endpoints: &[&EsterCut],
        parent_rings: usize,
    ) -> Result<Option<Self>, NamingFailure> {
        Self::map_checked(g, parts, endpoints, Some(parent_rings))
    }

    fn map_checked(
        g: &ChemicalGraphV1,
        parts: &EsterComponents,
        endpoints: &[&EsterCut],
        phane_rings: Option<usize>,
    ) -> Result<Option<Self>, NamingFailure> {
        let mut arms = Vec::new();
        let mut roots = Vec::new();
        let mut terminal_rings = 0;
        for endpoint in endpoints {
            let mut allowed = parts.components[endpoint.alcohol_component].clone();
            allowed.remove(&endpoint.oxygen);
            if g.atoms.iter().any(|a| {
                allowed.contains(&a.id)
                    && a.atomic_number != 6
                    && !parts.prefix_atoms.contains_key(&a.id)
            }) {
                return Ok(None);
            }
            let Some(arm) = crate::english::rooted_residue::carbon_child(
                g,
                &endpoint.oxygen,
                &endpoint.organyl,
                &allowed,
                0,
            )?
            else {
                return Ok(None);
            };
            // Count only connected, isolated monocyclic residues with
            // the oxygen attached directly to a physical ring atom.
            let edges = g
                .bonds
                .iter()
                .filter(|b| b.atoms.iter().all(|id| allowed.contains(id)))
                .count();
            let covered = match &arm.structure {
                SubstituentStructure::Hydrocarbyl {
                    order: FreeValenceOrderV1::Single,
                    ..
                } => edges + 1 == allowed.len(),
                SubstituentStructure::Phenyl { .. } | SubstituentStructure::CarbonRing { .. }
                    if edges == allowed.len() =>
                {
                    terminal_rings += 1;
                    let carbons = g
                        .atoms
                        .iter()
                        .filter(|a| a.atomic_number == 6 && allowed.contains(&a.id))
                        .map(|a| a.id.clone())
                        .collect::<BTreeSet<_>>();
                    crate::chemistry::simple_carbon_cycle(g, &carbons)
                        .map_err(|m| invalid(&m))?
                        .is_some_and(|c| c.contains(&endpoint.organyl))
                }
                _ => false,
            };
            if !covered {
                return Ok(None);
            }
            roots.push(fragment(g, &allowed, &endpoint.organyl));
            arms.push(arm);
        }
        let assigned = phane_rings
            .is_some_and(|n| n >= 4 && g.bonds.len() + 1 == g.atoms.len() + n + terminal_rings);
        if terminal_rings > 0 && g.bonds.len() >= g.atoms.len() + 3 && !assigned {
            return Err(NamingFailure::Unresolved {
                message:
                    "cyclic alcohols require a whole-structure comparison with phane nomenclature"
                        .into(),
                rule_area: "P-52.2.5.1/P-65.6.3.3.4.4".into(),
                causes: vec![],
            });
        }
        let terminals: [SubstituentAttachment; 2] = arms
            .try_into()
            .map_err(|_| invalid("expected two ester terminals"))?;
        let identical = !distinct_written_groups(&roots)?;
        Ok(Some(Self {
            children: terminals,
            identical,
        }))
    }
    pub(super) fn words(&self, labels: Option<[String; 2]>) -> Result<String, NamingFailure> {
        use crate::english::{plan, preferred as pref};
        let mut entries = Vec::new();
        for (locant, child) in self.children.iter().enumerate() {
            if let Some(issue) = plan::substituent_preferred_issue(child) {
                return Err(issue);
            }
            entries.push((super::replacement::terminal_word(child)?, child, locant));
        }
        entries.sort_by(|a, b| pref::compare_iupac_alphanumerical_names(&a.0, &b.0));
        Ok(if self.identical {
            multiplied_organyl_word(&entries[0].0, entries[0].1, 2)?
        } else {
            let mut words = Vec::new();
            for (word, child, pos) in entries {
                let body = multiplied_organyl_word(&word, child, 1)?;
                words.push(if let Some(ls) = &labels {
                    format!("{}-{body}", ls[pos])
                } else {
                    body
                });
            }
            words.join(" ")
        })
    }
}

// Physical ring and alcohol maps shared by phanes and multiplied acids.
pub(super) fn map_ring(
    cycle: &[String],
    from: &str,
    to: Option<&str>,
) -> Option<(Vec<String>, usize)> {
    let mut ids = cycle.to_vec();
    let start = ids.iter().position(|id| id == from)?;
    ids.rotate_left(start);
    let Some(to) = to else {
        return Some((ids, 1));
    };
    let distance = ids.iter().position(|id| id == to)?;
    if distance == 0 {
        return None;
    }
    if distance > ids.len() / 2 {
        ids[1..].reverse();
    }
    Some((ids, distance.min(cycle.len() - distance) + 1))
}
// The isolated component must be the entire cycle. A side chain
// pruned by simple_carbon_cycle must never disappear in a ring node.
pub(super) fn carbon_ring(
    g: &ChemicalGraphV1,
    ids: &BTreeSet<String>,
) -> Option<(Vec<String>, bool)> {
    if let Some(ring) = physical_ring(g, ids) {
        return Some((ring, true));
    }
    let ring = crate::chemistry::simple_carbon_cycle(g, ids).ok()??;
    if ring.len() != ids.len()
        || g.bonds
            .iter()
            .any(|b| b.atoms.iter().all(|id| ids.contains(id)) && b.kind != BondKind::Single)
    {
        return None;
    }
    Some((ring, false))
}
pub(super) fn physical_ring(g: &ChemicalGraphV1, ids: &BTreeSet<String>) -> Option<Vec<String>> {
    if ids.len() != 6 {
        return None;
    }
    let ring = crate::chemistry::simple_carbon_cycle(g, ids).ok()??;
    if ring.len() != 6
        || g.bonds
            .iter()
            .any(|b| b.atoms.iter().all(|a| ids.contains(a)) && b.kind != BondKind::Aromatic)
    {
        return None;
    }
    Some(ring)
}
pub(super) fn neighbours<'a>(
    g: &'a ChemicalGraphV1,
    id: &str,
    exclude: &str,
) -> Option<&'a AtomV1> {
    let mut iter = adjacent(g, id)
        .into_iter()
        .filter(|(n, _)| n.id != exclude && n.atomic_number == 6);
    let (n, BondKind::Single) = iter.next()? else {
        return None;
    };
    iter.next().is_none().then_some(n)
}

// Exclude only the two cut oxygens. Ether O inside the diol
// remains a physical skeletal node. Every atom must be consumed.
pub(super) fn diol_path<'a>(
    g: &'a ChemicalGraphV1,
    parts: &EsterComponents,
    start: &EsterCut,
    end: &EsterCut,
) -> Option<Vec<&'a AtomV1>> {
    let ids = &parts.components[start.alcohol_component];
    let mut previous = start.oxygen.as_str();
    let mut current = start.organyl.as_str();
    let mut path = Vec::new();
    while path.len() < ids.len() {
        let a = g.atoms.iter().find(|a| a.id == current)?;
        if !ids.contains(current) || !matches!(a.atomic_number, 6 | 8) {
            return None;
        }
        path.push(a);
        let mut next = adjacent(g, current)
            .into_iter()
            .filter(|(n, _)| n.id != previous);
        let (n, BondKind::Single) = next.next()? else {
            return None;
        };
        if next.next().is_some() || a.atomic_number == 8 && n.atomic_number == 8 {
            return None;
        }
        if n.id == end.oxygen {
            return (current == end.organyl && path.len() + 2 == ids.len()).then_some(path);
        }
        previous = current;
        current = &n.id;
    }
    None
}
#[derive(Default)]
pub(in crate::english) struct Builder {
    pub(super) atoms: Vec<AtomV1>,
    pub(super) bonds: Vec<BondV1>,
}
impl Builder {
    pub(in crate::english) fn add(&mut self, z: u8, h: u8) -> usize {
        let i = self.atoms.len();
        self.atoms.push(atom(i, z, h));
        i
    }
    pub(in crate::english) fn join(&mut self, a: usize, b: usize, kind: BondKind) {
        self.bonds.push(BondV1 {
            id: format!("b{}", self.bonds.len()),
            atoms: [self.atoms[a].id.clone(), self.atoms[b].id.clone()],
            kind,
            dative_direction: None,
        });
    }
    pub(in crate::english) fn saturated_ring(
        &mut self,
        size: usize,
        sites: &[usize],
    ) -> Result<Vec<usize>, NamingFailure> {
        if size < 3
            || sites.iter().any(|i| !(1..=size).contains(i))
            || sites.iter().collect::<BTreeSet<_>>().len() != sites.len()
        {
            return Err(invalid("invalid or repeated cycloalkane attachment"));
        }
        let ids = (1..=size)
            .map(|i| self.add(6, 2 - u8::from(sites.contains(&i))))
            .collect::<Vec<_>>();
        for i in 0..size {
            self.join(ids[i], ids[(i + 1) % size], BondKind::Single);
        }
        Ok(ids)
    }
    pub(in crate::english) fn benzene(
        &mut self,
        sites: &[usize],
    ) -> Result<Vec<usize>, NamingFailure> {
        if sites.iter().any(|i| !(1..=6).contains(i))
            || sites.iter().collect::<BTreeSet<_>>().len() != sites.len()
        {
            return Err(invalid("invalid or repeated benzene attachment"));
        }
        let ids = (1..=6)
            .map(|n| self.add(6, u8::from(!sites.contains(&n))))
            .collect::<Vec<_>>();
        for i in 0..6 {
            self.join(ids[i], ids[(i + 1) % 6], BondKind::Aromatic);
        }
        Ok(ids)
    }
    pub(in crate::english) fn carbonyl(&mut self) -> usize {
        self.carbonyl_pair().0
    }
    pub(super) fn carbonyl_pair(&mut self) -> (usize, usize) {
        let c = self.add(6, 0);
        let o = self.add(8, 0);
        self.join(c, o, BondKind::Double);
        (c, o)
    }

    pub(super) fn diacid_chain(&mut self, n: usize) -> [usize; 2] {
        let start = self.carbonyl();
        let mut last = start;
        for _ in 2..n {
            let c = self.add(6, 2);
            self.join(last, c, BondKind::Single);
            last = c;
        }
        let end = self.carbonyl();
        self.join(last, end, BondKind::Single);
        [start, end]
    }
    // Cap this suffix as a carboxylic acid for the common source allocator.
    pub(in crate::english) fn carboxyl_port(
        &mut self,
        c: usize,
    ) -> Result<(String, String, String), NamingFailure> {
        let carbon = self.atoms[c].id.clone();
        let oxo = self
            .bonds
            .iter()
            .find(|b| b.kind == BondKind::Double && b.atoms.contains(&carbon))
            .and_then(|b| b.atoms.iter().find(|id| **id != carbon))
            .cloned()
            .ok_or_else(|| invalid("missing carboxyl carbonyl"))?;
        let o = self.add(8, 1);
        self.join(c, o, BondKind::Single);
        Ok((carbon, oxo, self.atoms[o].id.clone()))
    }

    pub(in crate::english) fn finish(self) -> Result<ChemicalGraphV1, NamingFailure> {
        let components = vec![ComponentV1 {
            id: "acid".into(),
            atoms: self.atoms.iter().map(|a| a.id.clone()).collect(),
            count: 1,
        }];
        let g = ChemicalGraphV1 {
            schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
            atoms: self.atoms,
            bonds: self.bonds,
            components,
            stereo: vec![],
            assumptions: vec![],
        };
        crate::engine::validate_public_graph_semantics(&g)?;
        Ok(g)
    }
}
