//! P-65.5.2.1/.4. One senior acyl class and a carbon-bound cyanoacyl
//! prefix on the same benzene. Retain the actual ligand and both roots.
use super::{AcylLeavingClass as Class, invalid, result, unsupported};
use crate::english::{
    acid_replacement::Source,
    acyl_class_plan::acyl_class_occurrences,
    alkane::{Substituent, group_substituents, render_prefix_groups},
    ester_owner::ester_assembly::Builder,
    plan,
};
use crate::{NameKind, NamingFailure as Error, NamingResult, graph::*};

#[derive(Clone, Copy)]
struct Sites {
    cyano: usize,
    methyl: Option<usize>,
}
impl Sites {
    fn reverse(self) -> Self {
        Self {
            cyano: 8 - self.cyano,
            methyl: self.methyl.map(|n| 8 - n),
        }
    }
    fn groups(self, thio: bool, compound: bool) -> Vec<Substituent> {
        let word = match (thio, compound) {
            (true, true) => "cyanocarbonothioyl",
            (true, false) => "carbonocyanidothioyl",
            (false, true) => "cyanocarbonyl",
            (false, false) => "carbonocyanidoyl",
        };
        let mut v = vec![Substituent {
            locant: self.cyano,
            base_name: word.into(),
            alphabet_key: word.into(),
            complex: compound,
        }];
        if let Some(locant) = self.methyl {
            v.push(Substituent {
                locant,
                base_name: "methyl".into(),
                alphabet_key: "methyl".into(),
                complex: false,
            });
        }
        v
    }
    fn lowest(self, thio: bool) -> bool {
        let key = |v: Self| plan::carbon_attachment_numbering_key(1, &v.groups(thio, false));
        key(self) <= key(self.reverse())
    }
}

// P-65.5.2.1: halides senior to cyanide. For the isocyanate branch
// the actual acetyl/thioyl comparison is the one specified on p.611.
fn admitted(class: Class, spacer: bool, thio: bool) -> bool {
    class.is_halide() || (class == Class::Isocyanate && spacer && thio)
}

pub(super) fn name(g: &ChemicalGraphV1, kind: NameKind) -> Result<Option<NamingResult>, Error> {
    if !crate::english::ester_owner::closed(g)
        || !g.bonds.iter().any(|b| b.kind == BondKind::Triple)
        || !g.atoms.iter().any(|a| a.atomic_number == 8)
    {
        return Ok(None);
    }
    let Some(ring) = crate::chemistry::benzene_core_atoms(g).map_err(invalid)? else {
        return Ok(None);
    };
    let mut view = g.clone();
    for a in &mut view.atoms {
        if a.atomic_number == 16
            && a.implicit_hydrogens == 0
            && g.bonds
                .iter()
                .any(|b| b.kind == BondKind::Double && b.atoms.contains(&a.id))
        {
            a.atomic_number = 8;
        }
    }
    let ports = acyl_class_occurrences(&view)?;
    if ports.len() != 2 {
        return Ok(None);
    }
    let Some(child) = ports.iter().find(|p| p.class == Class::Cyanide) else {
        return Ok(None);
    };
    let Some(main) = ports.iter().find(|p| p.class != Class::Cyanide) else {
        return Ok(None);
    };
    let atom = |id: &str| g.atoms.iter().find(|a| a.id == id).unwrap();
    if main.atoms.iter().any(|id| atom(id).atomic_number == 16)
        || atom(&main.carbonyl_oxygen).atomic_number != 8
    {
        return Ok(None);
    }
    let thio = atom(&child.carbonyl_oxygen).atomic_number == 16;
    let adjacent = |id: &str| {
        g.bonds
            .iter()
            .filter(|b| b.kind == BondKind::Single)
            .filter_map(|b| {
                b.atoms
                    .iter()
                    .position(|a| a == id)
                    .map(|i| &b.atoms[1 - i])
            })
            .collect::<Vec<_>>()
    };
    let anchor = |id: &str| adjacent(id).into_iter().find(|id| ring.contains(*id));
    let via = adjacent(&main.carbonyl_carbon).into_iter().find(|id| {
        let a = atom(id);
        a.atomic_number == 6 && a.implicit_hydrogens == 2 && !ring.contains(*id)
    });
    if !admitted(main.class, via.is_some(), thio) {
        return Ok(None);
    }
    let Some(parent) = anchor(via.unwrap_or(&main.carbonyl_carbon)) else {
        return Ok(None);
    };
    let Some(other) = anchor(&child.carbonyl_carbon) else {
        return Ok(None);
    };
    let Some(path) = plan::benzene_cycle(g, &ring, parent) else {
        return Ok(None);
    };
    let mut used = ring.clone();
    for port in &ports {
        for id in port
            .atoms
            .iter()
            .chain([&port.carbonyl_carbon, &port.carbonyl_oxygen])
        {
            if !used.insert(id.clone()) {
                return Ok(None);
            }
        }
    }
    if let Some(id) = via {
        used.insert(id.clone());
    }
    let rest = g
        .atoms
        .iter()
        .filter(|a| !used.contains(&a.id))
        .collect::<Vec<_>>();
    let loc = |id: &String| path.iter().position(|a| a == id).map(|i| i + 1);
    let methyl = match rest.as_slice() {
        [] => None,
        [a] if a.atomic_number == 6 && a.implicit_hydrogens == 3 => {
            let Some(l) = anchor(&a.id).and_then(loc) else {
                return Ok(None);
            };
            Some(l)
        }
        _ => return Ok(None),
    };
    let Some(cyano) = loc(other) else {
        return Ok(None);
    };
    let mut sites = Sites { cyano, methyl };
    if !sites.lowest(thio) {
        sites = sites.reverse();
    }
    let compound = kind == NameKind::Systematic;
    let prefix = render_prefix_groups(&group_substituents(&sites.groups(thio, compound)))
        .ok_or_else(|| unsupported("cyanoacyl prefix grouping"))?;
    let acyl = if via.is_some() {
        let (l, r) = if compound { ("[", "]") } else { ("(", ")") };
        format!("{l}{prefix}phenyl{r}acetyl")
    } else {
        format!("{prefix}benzoyl")
    };
    let word = format!("{acyl} {}", main.class.class_word());
    Ok(Some(result(
        &word,
        if compound {
            NameKind::Systematic
        } else {
            NameKind::Preferred
        },
        if compound { 2 } else { 1 },
    )))
}

pub(super) fn read(name: &str) -> Result<Option<Source>, Error> {
    let Some((word, class)) = name.rsplit_once(' ') else {
        return Ok(None);
    };
    let Some(class) = Class::from_class_word(class) else {
        return Ok(None);
    };
    let (body, spacer, bracket) = if let Some(head) = word.strip_suffix("benzoyl") {
        (head, false, false)
    } else if let Some(head) = word
        .strip_prefix('(')
        .and_then(|s| s.strip_suffix("phenyl)acetyl"))
    {
        (head, true, false)
    } else if let Some(head) = word
        .strip_prefix('[')
        .and_then(|s| s.strip_suffix("phenyl]acetyl"))
    {
        (head, true, true)
    } else {
        return Ok(None);
    };
    let Some((number, tail)) = body.split_once('-') else {
        return Ok(None);
    };
    let Ok(cyano) = number.parse::<usize>() else {
        return Ok(None);
    };
    let (head, methyl, ms) = if let Some(stem) = tail.strip_suffix("-methyl")
        && let Some((head, digits)) = stem.rsplit_once('-')
        && let Ok(site) = digits.parse::<usize>()
    {
        (head, Some(site), digits == site.to_string())
    } else {
        (tail, None, true)
    };
    let (thio, general) = match head {
        "carbonocyanidoyl" => (false, false),
        "carbonocyanidothioyl" => (true, false),
        "(cyanocarbonyl)" => (false, true),
        "(cyanocarbonothioyl)" => (true, true),
        _ => return Ok(None),
    };
    if !admitted(class, spacer, thio) {
        return Ok(None);
    }
    let mut b = Builder::default();
    let mut locants = vec![1, cyano];
    locants.extend(methyl);
    let ring = b.benzene(&locants)?;
    if let Some(n) = methyl {
        let c = b.add(6, 3);
        b.join(c, ring[n - 1], BondKind::Single);
    }
    let start = if spacer {
        let c = b.add(6, 2);
        b.join(c, ring[0], BondKind::Single);
        c
    } else {
        ring[0]
    };
    let main = b.carbonyl();
    b.join(start, main, BondKind::Single);
    if class.is_halide() {
        let x = b.add(class.free_valence_graph()?.atoms[0].atomic_number, 0);
        b.join(main, x, BondKind::Single);
    } else {
        let n = b.add(7, 0);
        let c = b.add(6, 0);
        let o = b.add(8, 0);
        b.join(main, n, BondKind::Single);
        b.join(n, c, BondKind::Double);
        b.join(c, o, BondKind::Double);
    }
    let c = b.add(6, 0);
    let z = b.add(if thio { 16 } else { 8 }, 0);
    let nitrile = b.add(6, 0);
    let n = b.add(7, 0);
    b.join(ring[cyano - 1], c, BondKind::Single);
    b.join(c, z, BondKind::Double);
    b.join(c, nitrile, BondKind::Single);
    b.join(nitrile, n, BondKind::Triple);
    let sites = Sites { cyano, methyl };
    Ok(Some(Source {
        graph: b.finish()?,
        general,
        qualified: ms
            && number == cyano.to_string()
            && sites.lowest(thio)
            && (!spacer || bracket == general),
    }))
}
