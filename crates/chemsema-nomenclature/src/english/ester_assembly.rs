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
    let mut previous = oxygen;
    let mut current = end;
    let mut path = Vec::new();
    while !core.contains(current) {
        let atom = g.atoms.iter().find(|a| a.id == current)?;
        if atom.atomic_number != 6
            || atom.implicit_hydrogens != 2
            || !outside.insert(current.to_owned())
        {
            return None;
        }
        let mut next = adjacent(g, current)
            .into_iter()
            .filter(|(a, _)| a.id != previous);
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

impl EsterComponents {
    // P-65.6.3.3.4.2/P-44.1.2.2/P-44.3.2. Two identical monoacids
    // on a single hydrocarbon ring with unequal unbranched alcohol arms.
    // A direct ring attachment outranks a chain. For two chains the
    // longer one wins; equal chains remain in the concatenated method.
    pub(super) fn senior_alcohol_site(
        &self,
        g: &ChemicalGraphV1,
    ) -> Result<Option<&EsterCut>, NamingFailure> {
        let [a, b] = self.sites.as_slice() else {
            return Ok(None);
        };
        if self.components.len() != 3
            || a.alcohol_component != b.alcohol_component
            || a.acid_component == b.acid_component
            || !self.independent_acid_alcohol_tree()
            || g.bonds.len() != g.atoms.len()
        {
            return Ok(None);
        }
        let ids = &self.components[a.alcohol_component];
        let carbons = g
            .atoms
            .iter()
            .filter(|x| ids.contains(&x.id) && x.atomic_number == 6)
            .map(|x| x.id.clone())
            .collect::<BTreeSet<_>>();
        if carbons.len() + 2 != ids.len() {
            return Ok(None);
        }
        let Some(ring) =
            crate::chemistry::simple_carbon_cycle(g, &carbons).map_err(|m| invalid(&m))?
        else {
            return Ok(None);
        };
        let core = ring.iter().cloned().collect::<BTreeSet<_>>();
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
        if x == y || outside.len() + core.len() != carbons.len() {
            return Ok(None);
        }
        let (left, l) = fragment(g, &self.components[a.acid_component], &a.carbon);
        let (right, r) = fragment(g, &self.components[b.acid_component], &b.carbon);
        if !same_rooted_component(&left, &l, &right, &r)? {
            return Ok(None);
        }
        Ok(Some(if x == 0 || y != 0 && x > y { a } else { b }))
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
    // P-44.1.1/P-65.6.3.3.4.2. A unique senior polyacid may
    // esterify a hydroxy acid that itself bears a terminal organyl.
    // The two roles coincide on the intermediate component, never
    // on the principal acid or a terminal alcohol. Each outer site
    // must end at its own leaf; deeper networks need method selection.
    pub(super) fn terminal_hydroxy_acids(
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
            if !alcohols.contains(&s.acid_component)
                || !junctions.insert(s.acid_component)
                || alcohols.contains(&s.alcohol_component)
                || s.alcohol_component == principal
                || !leaves.insert(s.alcohol_component)
            {
                return false;
            }
        }
        !leaves.is_empty() && leaves.len() + alcohols.len() + 1 == self.components.len()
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
        if sites.len() < 2 {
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
        let sites = sites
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
        Ok(Some(Self { sites, components }))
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
pub(super) fn same_rooted_component(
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
pub(super) fn fragment(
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
pub(super) fn attach_fragments(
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
        for b in &f.bonds {
            g.bonds.push(BondV1 {
                id: next_bond(),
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
pub(super) fn allocate(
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
