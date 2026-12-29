//! P-68.3.1.1.1.1/.3. Functional-parent alternatives on the actual
//! N and O sites, after P-41 assigned the senior amine. O-only, acyl,
//! and higher characteristic groups retain their own operations.
use super::*;
use crate::english::{
    alkane, amine_plan::MappedAminePlan, ester_owner::ester_assembly::Builder,
    general::NameDesignation, plan, preferred, rooted_residue,
};

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Site {
    N,
    O,
}
#[derive(Clone, Copy)]
enum Group {
    Alkyl(usize),
    Phenyl,
}
impl Group {
    fn parse(s: &str) -> Option<Self> {
        if s == "phenyl" {
            return Some(Self::Phenyl);
        }
        alkane::parse_alkane_root(s.strip_suffix("yl")?).map(Self::Alkyl)
    }
    fn size(self) -> usize {
        match self {
            Self::Alkyl(n) => n,
            Self::Phenyl => 6,
        }
    }
    fn attach(self, b: &mut Builder, mut site: usize) -> Result<(), NamingFailure> {
        match self {
            Self::Phenyl => {
                let c = b.benzene(&[1])?[0];
                b.join(site, c, BondKind::Single);
            }
            Self::Alkyl(n) => {
                for i in 0..n {
                    let c = b.add(6, if i + 1 == n { 3 } else { 2 });
                    b.join(site, c, BondKind::Single);
                    site = c;
                }
            }
        }
        Ok(())
    }
}
fn order(a: &(&str, Site), b: &(&str, Site)) -> std::cmp::Ordering {
    preferred::compare_iupac_alphanumerical_names(a.0, b.0).then(a.1.cmp(&b.1))
}
// P-16.3.4(c,d): di(decyl) must not collapse into didecyl,
// and tri(decyl) must remain distinct from a single tridecyl.
fn needs_frame(word: &str, count: usize) -> bool {
    count > 1
        && (word.starts_with("dec")
            || crate::english::orthography::begins_with_multiplicative_prefix(word))
}
pub(in crate::english) fn hydroxylamine_alternative(
    p: &MappedAminePlan,
) -> Result<Option<String>, NamingFailure> {
    let g = p.graph();
    let n = p.nitrogen();
    let Some(o) = p
        .nitrogen_children()
        .iter()
        .find_map(|c| match &c.structure {
            plan::SubstituentStructure::Hydroxy { oxygen } => Some(oxygen.as_str()),
            plan::SubstituentStructure::ChalcogenEther {
                atomic_number: 8, ..
            } => Some(c.attachment_atom.as_str()),
            _ => None,
        })
    else {
        return Ok(None);
    };
    let all = g
        .atoms
        .iter()
        .map(|a| a.id.clone())
        .collect::<BTreeSet<_>>();
    let mut seen = BTreeSet::from([n.to_string(), o.to_string()]);
    let mut parts = Vec::new();
    for (site, carrier, other) in [(Site::N, n, o), (Site::O, o, n)] {
        for (id, k) in adjacent(g, carrier) {
            if id == other {
                continue;
            }
            if k != BondKind::Single {
                return Ok(None);
            }
            let ids = rooted_residue::component(g, id, carrier, &all);
            if !seen.is_disjoint(&ids)
                || g.atoms
                    .iter()
                    .any(|a| ids.contains(&a.id) && a.atomic_number != 6)
            {
                return Ok(None);
            }
            let Some(child) = rooted_residue::carbon_child(g, carrier, id, &ids, 0)? else {
                return Ok(None);
            };
            let word = plan::residue_branch_word(&child)?;
            if !Group::parse(&word).is_some_and(|u| u.size() == ids.len()) {
                return Ok(None);
            }
            seen.extend(ids);
            parts.push((word, site));
        }
    }
    if seen != all || !parts.iter().any(|(_, s)| *s == Site::N) {
        return Ok(None);
    }
    let mut parts = parts
        .iter()
        .map(|(w, s)| (w.as_str(), *s))
        .collect::<Vec<_>>();
    parts.sort_by(order);
    let mut groups = vec![];
    for chunk in parts.chunk_by(|a, b| a.0 == b.0) {
        let locants = chunk
            .iter()
            .map(|(_, s)| if *s == Site::N { "N" } else { "O" })
            .collect::<Vec<_>>()
            .join(",");
        let mult = match chunk.len() {
            1 => "",
            2 => "di",
            3 => "tri",
            _ => return Ok(None),
        };
        let word = chunk[0].0;
        let token = if needs_frame(word, chunk.len()) {
            format!("({word})")
        } else {
            word.to_string()
        };
        groups.push(format!("{locants}-{mult}{token}"));
    }
    Ok(Some(format!("{}hydroxylamine", groups.join("-"))))
}

pub(super) fn parse(name: &str) -> Result<Option<ParsedLink>, NamingFailure> {
    let Some(body) = name.strip_suffix("hydroxylamine") else {
        return Ok(None);
    };
    if !body.starts_with('N') && !body.contains("-N") && !body.starts_with("O,N") {
        return Ok(None);
    }
    let mut tokens = body.split('-');
    let mut entries = Vec::new();
    let mut qualified = true;
    let mut words = BTreeSet::new();
    while let Some(sites) = tokens.next() {
        let Some(word) = tokens.next() else {
            return Ok(None);
        };
        let Some(sites) = sites
            .split(',')
            .map(|s| match s {
                "N" => Some(Site::N),
                "O" => Some(Site::O),
                _ => None,
            })
            .collect::<Option<Vec<_>>>()
        else {
            return Ok(None);
        };
        let word = match sites.len() {
            1 => Some(word),
            2 => word.strip_prefix("di"),
            3 => word.strip_prefix("tri"),
            _ => None,
        };
        let Some(word) = word else {
            return Ok(None);
        };
        let inside = word.strip_prefix('(').and_then(|s| s.strip_suffix(')'));
        let word = inside.unwrap_or(word);
        qualified &= inside.is_some() == needs_frame(word, sites.len());
        let Some(group) = Group::parse(word) else {
            return Ok(None);
        };
        qualified &= words.insert(word);
        for site in sites {
            entries.push((word, site, group));
        }
        if entries.len() > 3 {
            return Err(invalid("too many hydroxylamine attachments"));
        }
    }
    let ns = entries.iter().filter(|e| e.1 == Site::N).count();
    let os = entries.len() - ns;
    if ns == 0 {
        return Ok(None);
    }
    if ns > 2 || os > 1 {
        return Err(invalid("hydroxylamine locants exceed N/O capacity"));
    }
    qualified &= entries
        .windows(2)
        .all(|w| !order(&(w[0].0, w[0].1), &(w[1].0, w[1].1)).is_gt());
    plan::check_mapped_atom_budget(2 + entries.iter().map(|e| e.2.size()).sum::<usize>())?;
    let mut b = Builder::default();
    let n = b.add(7, 2 - ns as u8);
    let o = b.add(8, 1 - os as u8);
    b.join(n, o, BondKind::Single);
    for (_, site, group) in entries {
        group.attach(&mut b, if site == Site::N { n } else { o })?;
    }
    let graph = b.finish()?;
    let selected = crate::english::amine_plan::plan_neutral_amine_graph(&graph)
        .and_then(|p| p.ok_or_else(|| unsupported("unresolved N-substituted hydroxylamine parent")))
        .and_then(|p| p.render());
    Ok(Some(ParsedLink {
        section: if os == 0 {
            "P-68.3.1.1.1.1"
        } else {
            "P-68.3.1.1.1.3"
        },
        graph,
        designation: qualified.then_some(NameDesignation::GeneralSystematic),
        selected,
    }))
}
