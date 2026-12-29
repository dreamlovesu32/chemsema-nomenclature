//! P-62.2.4.1.2–3: saturated carbon chains and benzene parents carrying indexed amine sites.
use super::{amine_plan, ester_owner, plan, rooted_residue};
use crate::{NamingFailure as E, NamingResult, RuleDecision, graph::*};
use std::collections::{BTreeMap, BTreeSet};

fn pending(reason: &str) -> E {
    E::Unresolved {
        message: reason.into(),
        rule_area: "P-44.1/P-45.2/P-62.2.4".into(),
        causes: vec![],
    }
}

// P-16.9.2–3. Project only N locants. Keep the public plain-text spelling
// N3' for the second nitrogen on carbon 3, written N′³ in the book.
pub(super) fn plain(s: &str) -> String {
    let mut out = String::new();
    let mut chars = s.chars().peekable();
    while let Some(c) = chars.next() {
        out.push(c);
        if c != 'N' {
            continue;
        }
        let mut primes = 0;
        while chars.peek() == Some(&'′') {
            chars.next();
            primes += 1;
        }
        while let Some(d) = chars
            .peek()
            .and_then(|c| "⁰¹²³⁴⁵⁶⁷⁸⁹".chars().position(|x| x == *c))
        {
            out.push((b'0' + d as u8) as char);
            chars.next();
        }
        out.push_str(&"'".repeat(primes));
    }
    out
}
struct Candidate {
    parent: plan::MappedNamePlan,
    children: Vec<plan::SubstituentAttachment>,
    map: BTreeMap<String, super::fundamentals::Locant>,
}
impl Candidate {
    fn rank(&self) -> (usize, usize, std::cmp::Reverse<Vec<usize>>, usize) {
        let mut suffix = self
            .parent
            .groups()
            .iter()
            .filter(|p| p.role == plan::GroupRole::PrincipalAmine)
            .map(|p| {
                self.parent
                    .numbering()
                    .iter()
                    .position(|a| a.atom == p.parent_atom)
                    .unwrap()
                    + 1
            })
            .collect::<Vec<_>>();
        suffix.sort_unstable();
        (
            suffix.len(),
            self.parent.numbering().len(),
            std::cmp::Reverse(suffix),
            self.parent.substituents().len() + self.children.len(),
        )
    }
    fn render(self) -> Result<NamingResult, E> {
        let mut r = self
            .parent
            .render_with_n_context(&self.children, None, Some(&self.map))?;
        r.name = plain(&r.name);
        r.decisions.push(RuleDecision{rule_id:"en.iupac2013.p-62.2.4.primary-polyamine-suffix".into(),source_section:"P-62.2.4".into(),summary:format!("P-44.1/P-44.3/P-44.4.1.8/P-45.2.1: selected {} suffix sites and retained {} actual N children under P-16.9.2–3",self.map.len(),self.children.len())});
        Ok(r)
    }
}
pub(crate) fn name(g: &ChemicalGraphV1) -> Result<Option<NamingResult>, E> {
    let ns = g
        .atoms
        .iter()
        .filter(|a| a.atomic_number == 7)
        .collect::<Vec<_>>();
    if ns.len() < 2
        || ns.iter().all(|n| n.implicit_hydrogens == 2)
        || g.atoms.iter().any(|a| !matches!(a.atomic_number, 6 | 7))
        || !ester_owner::closed(g)
    {
        return Ok(None);
    }
    plan::check_mapped_atom_budget(g.atoms.len())?;
    let mut adj = BTreeMap::<String, Vec<String>>::new();
    for b in &g.bonds {
        let [a, z] = &b.atoms;
        adj.entry(a.clone()).or_default().push(z.clone());
        adj.entry(z.clone()).or_default().push(a.clone());
    }
    let mut left = g
        .atoms
        .iter()
        .filter(|a| a.atomic_number == 6)
        .map(|a| a.id.clone())
        .collect::<BTreeSet<_>>();
    if ns.iter().any(|n| {
        adj.get(&n.id)
            .is_none_or(|edges| edges.iter().any(|a| !left.contains(a)))
    }) {
        return Ok(None);
    }
    // P-44.2.1/P-52.2.5: compare like parent families only. Certify
    // each benzene from actual C-C links and exclude N ring closures.
    let cyclic = g.bonds.len() + 1 != g.atoms.len();
    if cyclic {
        let rings = left.len() / 6;
        if rings > 3
            || !left.len().is_multiple_of(6)
            || g.bonds.len() + 1 != g.atoms.len() + rings
            || g.bonds
                .iter()
                .any(|b| b.kind != BondKind::Single && b.atoms.iter().any(|a| !left.contains(a)))
        {
            return Ok(None);
        }
        let mut check = left.clone();
        while let Some(root) = check.first().cloned() {
            let ring = rooted_residue::component(g, &root, "", &check);
            if plan::benzene_cycle(g, &ring, &root).is_none() {
                return Ok(None);
            }
            check.retain(|a| !ring.contains(a));
        }
    } else if g.bonds.iter().any(|b| b.kind != BondKind::Single) {
        return Ok(None);
    }
    // Anchors include the suffix N atoms. A six-carbon-only cycle
    // detector cannot normalize this longer anchor vector.
    let normalized;
    let comparison = if cyclic {
        normalized = crate::chemistry::normalized_benzene_representation(g)
            .map_err(|message| E::InvalidInput { message })?;
        &normalized
    } else {
        g
    };
    let mut candidates = Vec::new();
    while let Some(root) = left.first().cloned() {
        let carbons = rooted_residue::component(g, &root, "", &left);
        if carbons.is_empty() {
            return Err(pending("invalid carbon component"));
        }
        left.retain(|a| !carbons.contains(a));
        let sites = ns
            .iter()
            .filter_map(|n| {
                adj[&n.id]
                    .iter()
                    .find(|c| carbons.contains(*c))
                    .map(|c| (c, &n.id))
            })
            .collect::<Vec<_>>();
        if sites.len() < 2 {
            continue;
        }
        // Other mononuclear assignments require P-16.9 prime-only
        // locants and comparison with the separate bridge owner.
        if carbons.len() == 1 {
            return Err(pending(
                "mononuclear polyamine assignment outside the proved bridge domain",
            ));
        }
        // Beyond three N, admit simple polyamines only. An additional N
        // outside that parent may require multiplication or aza replacement.
        if ns.len() > 3 && sites.len() != ns.len() {
            continue;
        }
        let mut reference = g.clone();
        let mut covered = carbons.clone();
        let mut children = Vec::new();
        for (c, n) in &sites {
            let (units, atoms) = amine_plan::subordinate_amino_children(g, n, c)?
                .ok_or_else(|| pending("unrepresented complete N residue"))?;
            if !covered.is_disjoint(&atoms) {
                return Err(pending("overlapping N residues"));
            }
            covered.extend(atoms);
            children.extend(units);
        }
        if covered.len() != g.atoms.len() {
            return Err(pending("unaccounted atoms outside the carbon component"));
        }
        let mut keep = carbons;
        keep.extend(sites.iter().map(|(_, n)| (*n).clone()));
        reference.atoms.retain(|a| keep.contains(&a.id));
        reference.components[0].atoms.retain(|id| keep.contains(id));
        reference
            .bonds
            .retain(|b| b.atoms.iter().all(|a| keep.contains(a)));
        for a in &mut reference.atoms {
            if a.atomic_number == 7 {
                a.implicit_hydrogens = 2;
            }
        }
        let parent = plan::plan_organic_graph(&reference)?
            .and_then(|p| p.structure)
            .ok_or_else(|| pending("missing primary polyamine carbon parent"))?;
        if parent
            .groups()
            .iter()
            .filter(|p| p.role == plan::GroupRole::PrincipalAmine)
            .count()
            != sites.len()
        {
            return Err(pending(
                "a nitrogen outside the suffix path still needs a mapped child",
            ));
        }
        let (parent, map) = parent.with_suffix_n_numbering(comparison, &children)?;
        candidates.push(Candidate {
            parent,
            children,
            map,
        });
    }
    candidates.sort_by_key(Candidate::rank);
    let Some(best) = candidates.pop() else {
        return Ok(None);
    };
    for other in candidates
        .iter()
        .rev()
        .take_while(|c| c.rank() == best.rank())
    {
        if !rooted_residue::numbered_graph_equivalent(
            comparison,
            &best.parent.amide_numbering_anchors(&best.map),
            &other.parent.amide_numbering_anchors(&other.map),
        ) {
            return Err(pending(
                "nonequivalent polyamine parents tied after P-45.2.1",
            ));
        }
    }
    best.render().map(Some)
}
