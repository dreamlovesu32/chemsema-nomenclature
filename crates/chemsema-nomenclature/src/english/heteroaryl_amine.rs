//! P-62.2.2: carbon-bound secondary amines with two mapped aromatic
//! rings. The cut, retained parent references and ranking are independent.
#[path = "fused_amine_ring.rs"]
mod fused;
use super::{
    amine_plan,
    ester_owner::{closed, ester_assembly::Builder},
    general::NameDesignation as D,
    heteromonocycles as hetero,
    naphthalene::neighbors,
    preferred::{self, P4421RingSeniorityProfile as Profile},
};
use crate::{
    NameInput, NameKind, NameParseResult, NamingFailure as E, NamingLanguage, NamingResult,
    RuleDecision, RuleSetId, graph::*,
};
fn invalid(m: impl Into<String>) -> E {
    E::InvalidInput { message: m.into() }
}
fn trace(section: &str, msg: &str) -> RuleDecision {
    RuleDecision {
        rule_id: format!("en.iupac2013.{}", section.to_ascii_lowercase()),
        source_section: section.into(),
        summary: msg.into(),
    }
}
#[derive(Clone, Copy, PartialEq, Eq)]
enum Parent {
    Benzene,
    Pyridine,
    Pyrrole,
    Furan,
    Thiophene,
    Naphthalene,
    Tetrahydro,
}
impl Parent {
    fn pin(self) -> &'static str {
        match self {
            Self::Benzene => "benzene",
            Self::Pyridine => "pyridine",
            Self::Pyrrole => "1H-pyrrole",
            Self::Furan => "furan",
            Self::Thiophene => "thiophene",
            Self::Naphthalene => "naphthalene",
            Self::Tetrahydro => "5,6,7,8-tetrahydronaphthalene",
        }
    }
    fn stem(self) -> &'static str {
        self.pin().strip_suffix('e').unwrap_or(self.pin())
    }
    fn fused(self) -> bool {
        matches!(self, Self::Naphthalene | Self::Tetrahydro)
    }
    fn size(self) -> usize {
        if self.fused() {
            return 10;
        }
        if matches!(self, Self::Benzene | Self::Pyridine) {
            6
        } else {
            5
        }
    }
    fn element(self) -> u8 {
        match self {
            Self::Benzene | Self::Naphthalene | Self::Tetrahydro => 6,
            Self::Pyridine | Self::Pyrrole => 7,
            Self::Furan => 8,
            Self::Thiophene => 16,
        }
    }
    fn profile(self) -> Profile {
        Profile {
            name: self.pin().into(),
            ring_count: 1 + usize::from(self.fused()),
            skeletal_atoms: self.size(),
            heteroatoms: if self.element() == 6 {
                vec![]
            } else {
                vec![self.element()]
            },
        }
    }
}
const HETERO: [Parent; 4] = [
    Parent::Pyridine,
    Parent::Pyrrole,
    Parent::Furan,
    Parent::Thiophene,
];
#[derive(Clone, Copy, PartialEq, Eq)]
struct Ring {
    family: Parent,
    site: usize,
}
impl Ring {
    fn word(self, suffix: &str) -> String {
        if self.family == Parent::Benzene {
            return if suffix == "yl" { "phenyl" } else { "aniline" }.into();
        }
        format!("{}-{}-{suffix}", self.family.stem(), self.site)
    }
    fn prefix(self) -> String {
        let w = self.word("yl");
        if self.family == Parent::Benzene {
            w
        } else {
            format!("({w})")
        }
    }
    fn append(self, b: &mut Builder, nh: usize) -> Result<(), E> {
        if self.family.fused() {
            return fused::append(self, b, nh);
        }
        if self.family == Parent::Benzene {
            let ring = b.benzene(&[1])?;
            b.join(nh, ring[0], BondKind::Single);
            return Ok(());
        }
        // P-22.2.1 templates are in locant order, including 1H at pyrrole N.
        let g = hetero::parse_retained_heteromonocycle_pin(self.family.pin()).map_err(invalid)?;
        let mut ids = Vec::new();
        for (i, a) in g.atoms.iter().enumerate() {
            let h = a
                .implicit_hydrogens
                .checked_sub(u8::from(i + 1 == self.site))
                .ok_or_else(|| invalid("unavailable ring position"))?;
            ids.push(b.add(a.atomic_number, h));
        }
        for i in 0..ids.len() {
            b.join(ids[i], ids[(i + 1) % ids.len()], BondKind::Aromatic)
        }
        b.join(nh, ids[self.site - 1], BondKind::Single);
        Ok(())
    }
    fn read(text: &str, suffix: &str) -> Option<Self> {
        if (text, suffix) == ("phenyl", "yl") || (text, suffix) == ("aniline", "amine") {
            return Some(Self {
                family: Parent::Benzene,
                site: 1,
            });
        }
        let (stem, num) = text
            .strip_suffix(suffix)?
            .strip_suffix('-')?
            .rsplit_once('-')?;
        let family = HETERO
            .into_iter()
            .chain([Parent::Naphthalene, Parent::Tetrahydro])
            .find(|r| r.stem() == stem)?;
        let site = num.parse::<usize>().ok()?;
        if family.fused() {
            return (1..=2).contains(&site).then_some(Self { family, site });
        }
        (site >= 2 && site <= family.size()).then_some(Self { family, site })
    }
    fn reference(mut g: ChemicalGraphV1, n: &str) -> Result<Option<Self>, E> {
        let Some((id, BondKind::Single)) = neighbors(&g, n).next() else {
            return Ok(None);
        };
        let root = id.to_owned();
        super::acid_replacement::remove_terminal(&mut g, n);
        let a = g.atoms.iter_mut().find(|a| a.id == root).unwrap();
        if a.atomic_number != 6 || a.implicit_hydrogens != 0 {
            return Ok(None);
        }
        a.implicit_hydrogens = 1;
        if g.atoms.len() == 10
            && g.bonds.len() == 11
            && g.atoms.iter().all(|a| a.atomic_number == 6)
        {
            return fused::map(&g, &root);
        }
        if g.atoms.len() != g.bonds.len()
            || g.atoms.iter().any(|a| neighbors(&g, &a.id).count() != 2)
        {
            return Ok(None);
        }
        if crate::chemistry::benzene_core_atoms(&g)
            .map_err(invalid)?
            .is_some()
        {
            return Ok(Some(Self {
                family: Parent::Benzene,
                site: 1,
            }));
        }
        let mut noncarbon = g.atoms.iter().filter(|a| a.atomic_number != 6);
        let Some(a) = noncarbon.next() else {
            return Ok(None);
        };
        if noncarbon.next().is_some() {
            return Ok(None);
        }
        let Some(family) = HETERO
            .into_iter()
            .find(|r| r.element() == a.atomic_number && r.size() == g.atoms.len())
        else {
            return Ok(None);
        };
        let parent = hetero::parse_retained_heteromonocycle_pin(family.pin()).map_err(invalid)?;
        if !crate::chemistry::same_mancude_monocycle_representation(&g, &parent).map_err(invalid)? {
            return Ok(None);
        }
        let mut path = vec![a.id.as_str()];
        while path.last().copied() != Some(root.as_str()) {
            let Some((next, _)) =
                neighbors(&g, path.last().unwrap()).find(|(id, _)| !path.contains(id))
            else {
                return Ok(None);
            };
            path.push(next);
        }
        let d = path.len() - 1;
        Ok(Some(Self {
            family,
            site: 1 + d.min(g.atoms.len() - d),
        }))
    }
}
struct Pair([Ring; 2]);
impl Pair {
    fn map(g: &ChemicalGraphV1) -> Result<Option<Self>, E> {
        if !(11..=21).contains(&g.atoms.len())
            || !(g.atoms.len() + 1..=g.atoms.len() + 3).contains(&g.bonds.len())
            || !closed(g)
        {
            return Ok(None);
        }
        for nh in g
            .atoms
            .iter()
            .filter(|a| a.atomic_number == 7 && a.implicit_hydrogens == 1)
        {
            if neighbors(g, &nh.id).any(|(_, k)| k != BondKind::Single) {
                continue;
            }
            let Some(arms) = amine_plan::primary_references(g, &nh.id) else {
                continue;
            };
            let Ok([left, right]) = <[_; 2]>::try_from(arms) else {
                continue;
            };
            let Some(a) = Ring::reference(left, &nh.id)? else {
                continue;
            };
            let Some(b) = Ring::reference(right, &nh.id)? else {
                continue;
            };
            if a.family == b.family {
                continue;
            }
            return Ok(Some(Self([a, b])));
        }
        Ok(None)
    }
    fn render(&self) -> Result<NamingResult, E> {
        let [a, b] = self.0;
        let profiles = [a.family.profile(), b.family.profile()];
        // P-44.4.1.1: the two P-25 skeletons tie on ring class,
        // fusion, size and heteroatoms. Use the actual mancude pi counts.
        let fused = a.family.fused() && b.family.fused();
        let winner = if fused {
            let bonds = |r: Ring| {
                if r.family == Parent::Naphthalene {
                    5
                } else {
                    3
                }
            };
            &profiles[usize::from(bonds(b) > bonds(a))]
        } else {
            preferred::select_p44_2_1_senior_ring(&profiles).map_err(invalid)?
        };
        let (parent, child) = if winner.name == a.family.pin() {
            (a, b)
        } else {
            (b, a)
        };
        let section = if fused {
            "P-44.4.1.1"
        } else if parent.family.fused() {
            "P-44.2.1.5"
        } else if child.family == Parent::Benzene {
            "P-44.2.1.2"
        } else if profiles[0].has_nitrogen() != profiles[1].has_nitrogen() {
            "P-44.2.1.3"
        } else if !profiles[0].has_nitrogen() {
            "P-44.2.1.4"
        } else {
            "P-44.2.1.6"
        };
        let tail = parent.word("amine");
        let sep = if tail.starts_with(|c: char| c.is_ascii_digit()) {
            "-"
        } else {
            ""
        };
        Ok(NamingResult {
            name: format!("N-{}{sep}{tail}", child.prefix()),
            kind: NameKind::Preferred,
            language: NamingLanguage::English,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            warnings: vec![],
            decisions: vec![
                trace(
                    "P-62.2.2",
                    "compared two complete primary-amine references at the actual NH bonds",
                ),
                trace(
                    section,
                    &format!(
                        "selected {} over {} with carbon attachment at {}",
                        parent.family.pin(),
                        child.family.pin(),
                        parent.site
                    ),
                ),
            ],
        })
    }
}
pub(crate) fn name(g: &ChemicalGraphV1) -> Result<Option<NamingResult>, E> {
    Pair::map(g)?.map(|p| p.render()).transpose()
}
fn residue(s: &str) -> Option<(Ring, &str, bool)> {
    if let Some(t) = s.strip_prefix("phenyl") {
        return Some((Ring::read("phenyl", "yl")?, t, false));
    }
    for (family, lead) in [
        (Parent::Tetrahydro, "(5,6,7,8-tetrahydro-"),
        (Parent::Naphthalene, ""),
    ] {
        if let Some((num, rest)) = s.strip_prefix(lead).and_then(|v| v.split_once("-naphthyl"))
            && let Ok(site @ 1..=2) = num.parse::<usize>()
        {
            let tail = if lead.is_empty() {
                rest
            } else {
                rest.strip_prefix(')')?
            };
            return Some((Ring { family, site }, tail, true));
        }
    }
    // P-29.6.2.3: retained prefixes are general, including the other
    // carbon positions explicitly listed in the table.
    if let Some((num, tail)) = s.split_once('-')
        && let Ok(site) = num.parse::<usize>()
    {
        for (prefix, family) in [
            ("furyl", Parent::Furan),
            ("pyridyl", Parent::Pyridine),
            ("thienyl", Parent::Thiophene),
        ] {
            if let Some(t) = tail.strip_prefix(prefix)
                && (2..=1 + family.size() / 2).contains(&site)
            {
                return Some((Ring { family, site }, t, true));
            }
        }
    }
    let (word, rest, '(') = super::orthography::split_source_enclosure(s).ok()?? else {
        return None;
    };
    Some((Ring::read(word, "yl")?, rest, false))
}
fn read(s: &str) -> Option<(Pair, bool, bool)> {
    if let Some(body) = s.strip_prefix("N-") {
        let (child, tail, alias) = residue(body)?;
        let parent = Ring::read(tail.strip_prefix('-').unwrap_or(tail), "amine")?;
        return Some((Pair([child, parent]), false, !alias));
    }
    let body = s
        .strip_suffix("azane")
        .or_else(|| s.strip_suffix("amine"))?;
    let (a, rest, alias) = residue(body)?;
    let (b, tail, other) = residue(rest.strip_prefix('-').unwrap_or(rest))?;
    if !tail.is_empty() {
        return None;
    }
    let group = |r: Ring, short| {
        if short {
            let stem = match r.family {
                Parent::Naphthalene => "naphthyl",
                Parent::Tetrahydro => return format!("(5,6,7,8-tetrahydro-{}-naphthyl)", r.site),
                Parent::Furan => "furyl",
                Parent::Pyridine => "pyridyl",
                Parent::Thiophene => "thienyl",
                _ => unreachable!(),
            };
            format!("{}-{stem}", r.site)
        } else {
            r.prefix()
        }
    };
    let first = group(a, alias);
    let last = group(b, other);
    let ordered = preferred::compare_iupac_alphanumerical_names(&first, &last).is_lt();
    let sep = if last.starts_with(|c: char| c.is_ascii_digit()) {
        "-"
    } else {
        ""
    };
    let canonical = |r: Ring| r.family == Parent::Benzene || r.site <= 1 + r.family.size() / 2;
    Some((
        Pair([a, b]),
        true,
        ordered && canonical(a) && canonical(b) && format!("{first}{sep}{last}") == body,
    ))
}
pub(crate) fn parse_public(
    input: &NameInput,
    evidence: &mut Option<crate::name_analysis::NameEvidence>,
) -> Result<Option<NameParseResult>, E> {
    let Some((source, general, ok)) = read(&input.name) else {
        return Ok(None);
    };
    let [a, b] = source.0;
    if a.family == b.family {
        return Ok(None);
    }
    let mut builder = Builder::default();
    let n = builder.add(7, 1);
    a.append(&mut builder, n)?;
    b.append(&mut builder, n)?;
    let graph = builder.finish()?;
    crate::engine::validate_public_graph_semantics(&graph)?;
    let mapped = Pair::map(&graph)?.ok_or_else(|| invalid("missing mapped aromatic amine"))?;
    let selected = mapped.render()?;
    let d = if general && ok {
        Some(D::GeneralSystematic)
    } else if input.name == selected.name {
        Some(D::Preferred)
    } else {
        None
    };
    let proof = crate::name_analysis::NameEvidence::from_selection(
        &input.name,
        d,
        Some(false),
        &Ok(selected.clone()),
        "P-62.2.2/P-44.2.1",
    );
    proof.supplied.check(input.kind)?;
    *evidence = Some(proof);
    Ok(Some(NameParseResult {
        graph,
        canonical_name: selected.name,
        kind: selected.kind,
        decisions: selected.decisions,
        warnings: selected.warnings,
        language: selected.language,
        rule_set: selected.rule_set,
    }))
}
