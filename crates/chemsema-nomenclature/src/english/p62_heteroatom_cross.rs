//! P-62.4 / P-67.1.2.6.3 / P-68.5.3. One terminal normal alkyl
//! residue on the amide N. Class and oxidation state precede spelling.
use super::{
    alkane,
    ester_owner::ester_assembly::Builder,
    p61_prefix::{self, P61PrefixGroup as Ligand},
    p68_halogen::amide_stems,
    plan,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleSetId, graph::*};
use BondKind::{Double, Single};

#[derive(Clone, Copy, PartialEq, Eq)]
enum Acid {
    Halogen(u8, u8),
    Nitrous,
    Nitric,
    Dinitro,
}
pub(crate) struct Plan {
    acid: Acid,
    carbons: usize,
}
fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}
impl Acid {
    fn prefix(self) -> Option<String> {
        match self {
            Self::Halogen(z, 0) => super::halogen::carbon_halogen_prefixes()
                .find(|(a, _)| *a == z)
                .map(|(_, w)| w.into()),
            Self::Halogen(z, m) => {
                super::p67_prefixes::halogen_chalcogen_prefix_name(z, &vec![8; m as usize])
            }
            Self::Nitrous => Some("nitroso".into()),
            Self::Nitric => Some("nitro".into()),
            Self::Dinitro => Some("dinitro".into()),
        }
    }
}
impl Plan {
    pub(super) fn is_halogen(&self) -> bool {
        matches!(self.acid, Acid::Halogen(..))
    }
    pub(super) fn preferred(&self) -> Result<String, NamingFailure> {
        let root = plan::carbon_root(self.carbons)?;
        let suffix = match self.acid {
            Acid::Halogen(z, m) => format!(
                "{} amide",
                amide_stems()
                    .find(|&(a, b, _)| (a, b) == (z, m))
                    .ok_or_else(|| invalid("unrecognized halogen acid"))?
                    .2
            ),
            Acid::Nitrous => "nitrous amide".into(),
            Acid::Nitric => "nitramide".into(),
            Acid::Dinitro => "(nitro)nitramide".into(),
        };
        Ok(format!("{root}yl{suffix}"))
    }
    fn general(&self) -> Result<String, NamingFailure> {
        let root = plan::carbon_root(self.carbons)?;
        let sites = if self.acid == Acid::Dinitro {
            "N,N"
        } else {
            "N"
        };
        let l = if self.carbons > 2 { "-1-" } else { "" };
        let prefix = self
            .acid
            .prefix()
            .ok_or_else(|| invalid("missing halogen ligand prefix"))?;
        Ok(format!("{sites}-{prefix}{root}an{l}amine"))
    }
    pub(crate) fn render(&self, kind: NameKind) -> Result<NamingResult, NamingFailure> {
        let name = if kind == NameKind::Systematic {
            self.general()?
        } else {
            self.preferred()?
        };
        let mut decisions = vec![
            plan::decision(
                "P-62.4",
                "applied characteristic-class seniority at the N ligand before considering amine substitution",
            ),
            plan::decision(
                "P-67.1.2.6",
                "retained the N-carried alkyl component and the complete oxoacid amide site",
            ),
        ];
        if self.is_halogen() {
            decisions.push(plan::decision(
                "P-68.5.3",
                "identified the halogen acid by its terminal oxo count",
            ));
        }
        Ok(NamingResult {
            name,
            kind: if kind == NameKind::Systematic {
                kind
            } else {
                NameKind::Preferred
            },
            decisions,
            language: NamingLanguage::English,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            warnings: vec![],
        })
    }
    fn graph(&self) -> Result<ChemicalGraphV1, NamingFailure> {
        let mut b = Builder::default();
        let extra = match self.acid {
            Acid::Halogen(_, m) => 2 + m as usize,
            Acid::Nitrous => 3,
            Acid::Nitric => 4,
            Acid::Dinitro => 7,
        };
        plan::check_mapped_atom_budget(self.carbons + extra)?;
        let n = b.add(7, if self.is_halogen() { 1 } else { 2 });
        let mut prev = n;
        for i in 1..=self.carbons {
            let c = b.add(6, if i == self.carbons { 3 } else { 2 });
            b.join(prev, c, Single);
            prev = c;
        }
        if let Acid::Halogen(z, m) = self.acid {
            let x = b.add(z, 0);
            b.join(n, x, Single);
            for _ in 0..m {
                let o = b.add(8, 0);
                b.join(x, o, Double);
            }
            return b.finish();
        }
        p61_prefix::nitrogen_oxides(
            b.finish()?,
            n,
            if self.acid == Acid::Nitrous {
                Ligand::Nitroso
            } else {
                Ligand::Nitro
            },
            if self.acid == Acid::Dinitro { 2 } else { 1 },
        )
    }
}
pub(crate) fn select(g: &ChemicalGraphV1) -> Result<Option<Plan>, NamingFailure> {
    if g.components.len() != 1
        || g.components[0].count != 1
        || !g.stereo.is_empty()
        || !g.atoms.iter().any(|a| a.atomic_number == 7)
        || !g.atoms.iter().any(|a| a.atomic_number == 6)
        || !g
            .atoms
            .iter()
            .any(|a| matches!(a.atomic_number, 9 | 17 | 35 | 53))
            && g.atoms.iter().filter(|a| a.atomic_number == 7).count() < 2
        || g.atoms
            .iter()
            .any(|a| a.isotope.is_some() || a.radical != RadicalState::None)
    {
        return Ok(None);
    }
    let ix = IndexedGraph::from_chemical_graph(g).map_err(invalid)?;
    let atoms = &ix.atoms;
    for (n, a) in atoms
        .iter()
        .enumerate()
        .filter(|(_, a)| a.atomic_number == 7 && a.formal_charge == 0)
    {
        let edges = &ix.adjacency[n];
        if edges.len() + a.implicit_hydrogens as usize != 3
            || edges.iter().any(|&i| ix.bond_kind(n, i) != Some(Single))
        {
            continue;
        }
        let (cs, others): (Vec<_>, Vec<_>) = edges
            .iter()
            .copied()
            .partition(|&i| atoms[i].atomic_number == 6);
        let [mut c] = cs[..] else {
            continue;
        };
        let mut used = std::collections::BTreeSet::from([n]);
        let mut acid = None;
        for &x in &others {
            let ligand = if let Some((kind, ids)) = p61_prefix::nitrogen_ligand(g, &ix, n, x) {
                used.extend(ids);
                if kind == Ligand::Nitroso {
                    Acid::Nitrous
                } else {
                    Acid::Nitric
                }
            } else {
                let h = &atoms[x];
                if h.implicit_hydrogens != 0 || h.formal_charge != 0 {
                    continue;
                }
                let m = ix.adjacency[x].len() - 1;
                if !amide_stems().any(|(z, k, _)| h.atomic_number == z && k as usize == m) {
                    continue;
                }
                if ix.adjacency[x].iter().any(|&i| {
                    i != n
                        && (atoms[i].atomic_number != 8
                            || atoms[i].formal_charge != 0
                            || atoms[i].implicit_hydrogens != 0
                            || ix.adjacency[i].len() != 1
                            || ix.bond_kind(x, i) != Some(Double))
                }) {
                    continue;
                }
                used.insert(x);
                used.extend(ix.adjacency[x].iter().copied());
                Acid::Halogen(h.atomic_number, m as u8)
            };
            acid = match acid {
                None => Some(ligand),
                Some(Acid::Nitric) if ligand == Acid::Nitric => Some(Acid::Dinitro),
                _ => None,
            };
        }
        let Some(acid) = acid else {
            continue;
        };
        if others.len() != if acid == Acid::Dinitro { 2 } else { 1 } {
            continue;
        }
        let mut previous = n;
        let mut carbons = 0;
        loop {
            let atom = &atoms[c];
            if atom.atomic_number != 6 || atom.formal_charge != 0 || !used.insert(c) {
                break;
            }
            let next = ix.adjacency[c]
                .iter()
                .copied()
                .filter(|&i| i != previous)
                .collect::<Vec<_>>();
            if next.len() > 1
                || atom.implicit_hydrogens as usize + next.len() != 3
                || ix.bond_kind(previous, c) != Some(Single)
            {
                break;
            }
            carbons += 1;
            if next.is_empty() {
                if used.len() == atoms.len() {
                    return Ok(Some(Plan { acid, carbons }));
                }
                break;
            }
            previous = c;
            c = next[0];
        }
    }
    Ok(None)
}
fn grammar(word: &str) -> Option<(Plan, NameKind)> {
    let preferred = |acid, alkyl: &str| {
        Some((
            Plan {
                acid,
                carbons: alkane::parse_alkane_root(alkyl.strip_suffix("yl")?)?,
            },
            NameKind::Preferred,
        ))
    };
    for (s, a) in [
        ("(nitro)nitramide", Acid::Dinitro),
        ("nitramide", Acid::Nitric),
        ("nitrous amide", Acid::Nitrous),
    ] {
        if let Some(w) = word.strip_suffix(s) {
            return preferred(a, w);
        }
    }
    if let Some(body) = word.strip_suffix(" amide") {
        for (z, k, stem) in amide_stems() {
            if let Some(w) = body.strip_suffix(stem)
                && let Some(p) = preferred(Acid::Halogen(z, k), w)
            {
                return Some(p);
            }
        }
    }
    let (sites, body) = word.split_once('-')?;
    if !matches!(sites, "N" | "N,N") {
        return None;
    }
    let (head, explicit) = if let Some(text) = body.strip_suffix("an-1-amine") {
        (text, true)
    } else {
        (body.strip_suffix("anamine")?, false)
    };
    let acids = [Acid::Nitrous, Acid::Nitric, Acid::Dinitro]
        .into_iter()
        .chain(amide_stems().map(|(z, m, _)| Acid::Halogen(z, m)));
    for acid in acids {
        if (sites == "N,N") != (acid == Acid::Dinitro) {
            continue;
        }
        if let Some(prefix) = acid.prefix()
            && let Some(carbons) = head
                .strip_prefix(&prefix)
                .and_then(alkane::parse_alkane_root)
            && (carbons > 2) == explicit
        {
            return Some((Plan { acid, carbons }, NameKind::Systematic));
        }
    }
    None
}
pub(super) fn read(word: &str) -> Result<Option<(ChemicalGraphV1, NamingResult)>, NamingFailure> {
    let Some((plan, kind)) = grammar(word) else {
        return Ok(None);
    };
    Ok(Some((plan.graph()?, plan.render(kind)?)))
}
pub(crate) fn parse_public(
    input: &crate::NameInput,
    evidence: &mut Option<crate::name_analysis::NameEvidence>,
) -> Result<Option<crate::NameParseResult>, NamingFailure> {
    let Some((plan, kind)) = grammar(&input.name) else {
        return Ok(None);
    };
    let graph = plan.graph()?;
    let selection = plan.render(NameKind::Preferred);
    let pin = kind == NameKind::Preferred;
    let designation = if pin {
        super::general::NameDesignation::Preferred
    } else {
        super::general::NameDesignation::GeneralSystematic
    };
    *evidence = Some(crate::name_analysis::NameEvidence::from_selection(
        &input.name,
        Some(designation),
        Some(false),
        &selection,
        "P-62.4/P-67.1.2.6",
    ));
    if input.kind.is_some_and(|k| !designation.satisfies(k)) {
        return Err(invalid("requested designation for N-heteroatom derivative"));
    }
    let named = selection?;
    Ok(Some(crate::NameParseResult {
        graph,
        canonical_name: named.name,
        kind: named.kind,
        decisions: named.decisions,
        warnings: vec![],
        language: named.language,
        rule_set: named.rule_set,
    }))
}
#[cfg(test)]
mod tests {
    use super::*;
    struct SourceName {
        name: &'static str,
        smiles: &'static str,
        kind: NameKind,
    }
    const fn pin(name: &'static str, smiles: &'static str, _: &str) -> SourceName {
        SourceName {
            name,
            smiles,
            kind: NameKind::Preferred,
        }
    }
    const fn general(name: &'static str, smiles: &'static str, _: &str) -> SourceName {
        SourceName {
            name,
            smiles,
            kind: NameKind::Systematic,
        }
    }
    fn source_graph(s: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
        crate::smiles::parse_smiles(s.smiles).map_err(invalid)
    }
    fn name_by_kind(g: &ChemicalGraphV1, k: NameKind) -> Result<NamingResult, NamingFailure> {
        select(g)?.unwrap().render(k)
    }
    const SOURCE_NAMES: &[SourceName] = &[
        pin(
            "ethylhypochlorous amide",
            "CCNCl",
            "P-62.4/P-67.1.2.6/P-68.5.3",
        ),
        general("N-chloroethanamine", "CCNCl", "P-62.4/P-67.1.2.6/P-68.5.3"),
        pin("methylnitrous amide", "CNN=O", "P-62.4/P-67.1.2.6.3"),
        general("N-nitrosomethanamine", "CNN=O", "P-62.4/P-67.1.2.6.3"),
        pin(
            "methyl(nitro)nitramide",
            "CN([N+](=O)[O-])[N+](=O)[O-]",
            "P-62.4/P-67.1.2.6.3",
        ),
        general(
            "N,N-dinitromethanamine",
            "CN([N+](=O)[O-])[N+](=O)[O-]",
            "P-62.4/P-67.1.2.6.3",
        ),
        pin("methylbromous amide", "CNBr=O", "P-62.4/P-67.1.2.6"),
        general("N-bromosylmethanamine", "CNBr=O", "P-62.4/P-67.1.2.6"),
    ];

    use crate::rules::validate_decision_trace;

    #[test]
    fn every_source_name_has_an_actual_graph_and_registered_decision() {
        for source in SOURCE_NAMES {
            let (graph, parsed) = read(source.name).unwrap().unwrap();
            assert!(
                graph
                    .is_isomorphic_to(&source_graph(source).unwrap())
                    .unwrap()
            );
            assert_eq!(parsed.name, source.name);
            assert_eq!(parsed.kind, source.kind);
            validate_decision_trace(&parsed.decisions).unwrap();
            let named = name_by_kind(&graph, source.kind).unwrap();
            assert_eq!(named.name, source.name);
        }
    }

    #[test]
    fn every_general_name_is_isomorphic_to_its_printed_pin() {
        for general in SOURCE_NAMES
            .iter()
            .filter(|source| source.kind == NameKind::Systematic)
        {
            let general_graph = source_graph(general).unwrap();
            let preferred = name_by_kind(&general_graph, NameKind::Preferred).unwrap();
            let preferred_source = SOURCE_NAMES
                .iter()
                .find(|source| source.name == preferred.name)
                .unwrap();
            assert!(
                general_graph
                    .is_isomorphic_to(&source_graph(preferred_source).unwrap())
                    .unwrap()
            );
        }
    }
}
