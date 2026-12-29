use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1, RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P6153AciNitroParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

use super::{
    alkane::parse_alkane_root,
    organic_parser as parser,
    plan::{GroupRole, ParentFamily, carbon_root, check_mapped_atom_budget, plan_organic_graph},
};
use crate::{NameInput, NameParseResult};
const PREFIX: &str = "[hydroxy(oxo)-λ5-azanylidene]";
const GENERAL: &str = "aci-nitro";

#[derive(Clone, Copy)]
enum Parent {
    Alkylidene(usize),
    Acid {
        ring: bool,
        size: usize,
        site: usize,
    },
    Oxide(usize, usize),
}
impl Parent {
    fn words(self) -> Result<(String, String), NamingFailure> {
        Ok(match self {
            Self::Alkylidene(n) => {
                let root = carbon_root(n)?;
                (
                    format!("{root}ylideneazinic acid"),
                    format!("{GENERAL}{root}ane"),
                )
            }
            Self::Acid { ring, size, site } => {
                let root = carbon_root(size)?;
                let parent = if ring {
                    format!("cyclo{root}ane-1-carboxylic acid")
                } else {
                    format!("{root}anoic acid")
                };
                (
                    format!("{site}-{PREFIX}{parent}"),
                    format!("{site}-{GENERAL}{parent}"),
                )
            }
            Self::Oxide(a, b) => {
                let mut alkyls = [
                    format!("{}yl", carbon_root(a)?),
                    format!("{}yl", carbon_root(b)?),
                ];
                alkyls.sort();
                let [left, right] = alkyls;
                let (pin, alt) = if left == right {
                    (format!("N,N-di{left}"), format!("di{left}"))
                } else {
                    (format!("N-{left}-N-{right}"), format!("{left}({right})"))
                };
                (
                    format!("cyano-{pin}methanamine N-oxide"),
                    format!("({alt}azinoyl)acetonitrile"),
                )
            }
        })
    }
    fn named(self, general: bool) -> Result<NamingResult, NamingFailure> {
        let (pin, alt) = self.words()?;
        let summary = match self {
            Self::Oxide(..) => {
                "mapped the cyanomethyl and both N-alkyl arms of a tetracoordinate amine oxide"
            }
            Self::Acid { .. } => {
                "kept the senior carboxylic acid and numbered the carbon double-bonded to the azinic nitrogen"
            }
            Self::Alkylidene(_) => {
                "assigned the terminal carbon double bond to the azinic acid parent"
            }
        };
        let mut named = if general {
            general_result(&alt, summary)
        } else {
            result(&pin, summary)
        };
        if matches!(self, Self::Oxide(..)) {
            named.decisions.push(RuleDecision {
                rule_id: "en.iupac2013.p-62.5.amine-n-oxide".into(),
                source_section: "P-62.5".into(),
                summary: "the complete amine oxide has preference over the azinoyl construction"
                    .into(),
            });
        }
        Ok(named)
    }
}

// P-61.5.3/P-67.1.6: the tautomer has a C=N bond, N–OH and
// N(+)-O(-). A carbon-bound nitro group has a different C-N bond.
struct Site<'a> {
    carbon: &'a AtomV1,
    n: &'a AtomV1,
    o: &'a AtomV1,
    oh: &'a AtomV1,
}
fn site(g: &ChemicalGraphV1) -> Option<Site<'_>> {
    let mut ns = g.atoms.iter().filter(|a| a.atomic_number == 7);
    let n = ns.next()?;
    if ns.next().is_some() || n.formal_charge != 1 || n.implicit_hydrogens != 0 {
        return None;
    }
    let (mut carbon, mut o, mut oh) = (None, None, None);
    for b in g.bonds.iter().filter(|b| b.atoms.contains(&n.id)) {
        let id = b.atoms.iter().find(|id| **id != n.id)?;
        let a = g.atoms.iter().find(|a| a.id == *id)?;
        let target = match (
            b.kind,
            a.atomic_number,
            a.formal_charge,
            a.implicit_hydrogens,
        ) {
            (BondKind::Double, 6, 0, _) => &mut carbon,
            (BondKind::Single, 8, -1, 0) => &mut o,
            (BondKind::Single, 8, 0, 1) => &mut oh,
            _ => return None,
        };
        if target.replace(a).is_some() {
            return None;
        }
    }
    let s = Site {
        carbon: carbon?,
        n,
        o: o?,
        oh: oh?,
    };
    if [s.o, s.oh]
        .iter()
        .any(|a| g.bonds.iter().filter(|b| b.atoms.contains(&a.id)).count() != 1)
    {
        return None;
    }
    Some(s)
}
fn perceive(g: &ChemicalGraphV1) -> Result<Option<Parent>, NamingFailure> {
    if g.components.len() != 1
        || g.components[0].count != 1
        || !g.stereo.is_empty()
        || !g
            .atoms
            .iter()
            .any(|a| a.atomic_number == 7 && a.formal_charge == 1)
        || g.atoms
            .iter()
            .any(|a| a.isotope.is_some() || a.radical != RadicalState::None)
    {
        return Ok(None);
    }
    g.validate().map_err(invalid)?;
    let Some(s) = site(g) else {
        return Ok(normal_dialkylazinoyl_acetonitrile_chains(g)?.map(|(a, b)| Parent::Oxide(a, b)));
    };
    let cut = [s.n.id.as_str(), s.o.id.as_str(), s.oh.id.as_str()];
    if g.atoms.iter().any(|a| {
        !cut.contains(&a.id.as_str()) && (a.formal_charge != 0 || !matches!(a.atomic_number, 6 | 8))
    }) {
        return Ok(None);
    }
    check_mapped_atom_budget(g.atoms.len())?;
    let size = g.atoms.len() - 3;
    if g.atoms.iter().filter(|a| a.atomic_number == 8).count() == 2 {
        if size == 1 {
            return Ok((s.carbon.implicit_hydrogens == 2 && g.bonds.len() == 3)
                .then_some(Parent::Alkylidene(1)));
        }
        if s.carbon.implicit_hydrogens != 1 {
            return Ok(None);
        }
        let tail = g
            .bonds
            .iter()
            .find(|b| {
                b.atoms.contains(&s.carbon.id)
                    && !b.atoms.contains(&s.n.id)
                    && b.kind == BondKind::Single
            })
            .and_then(|b| b.atoms.iter().find(|a| **a != s.carbon.id));
        return Ok(tail
            .and_then(|root| normal_alkyl_chain_from_nitrogen(g, root, &s.carbon.id))
            .filter(|v| v.len() + 1 == size && g.bonds.len() + 1 == g.atoms.len())
            .map(|_| Parent::Alkylidene(size)));
    }
    if g.atoms.iter().filter(|a| a.atomic_number == 8).count() != 4 {
        return Ok(None);
    }
    // Restore the actual two vacancies on an isolated acid reference.
    // No foreign suffix or nested residue may be hidden by this operation.
    let mut acid = g.clone();
    acid.atoms.retain(|a| !cut.contains(&a.id.as_str()));
    acid.components[0]
        .atoms
        .retain(|id| !cut.contains(&id.as_str()));
    acid.bonds
        .retain(|b| !b.atoms.iter().any(|id| cut.contains(&id.as_str())));
    if s.carbon.implicit_hydrogens > 1 {
        return Ok(None);
    }
    acid.atoms
        .iter_mut()
        .find(|a| a.id == s.carbon.id)
        .unwrap()
        .implicit_hydrogens += 2;
    if acid
        .bonds
        .iter()
        .filter(|b| b.kind != BondKind::Single)
        .count()
        != 1
    {
        return Ok(None);
    }
    let Some(p) = plan_organic_graph(&acid)?.and_then(|p| p.structure) else {
        return Ok(None);
    };
    if !p.substituents().is_empty()
        || p.groups().len() != 1
        || p.groups()[0].role != GroupRole::PrincipalAcid
    {
        return Ok(None);
    }
    let ring = match p.parent_family() {
        ParentFamily::SaturatedCarbonRing => true,
        ParentFamily::SaturatedCarbonChain => false,
        _ => return Ok(None),
    };
    let size = p.numbering().len();
    let Some(i) = p.numbering().iter().position(|a| a.atom == s.carbon.id) else {
        return Ok(None);
    };
    let site = if ring { i.min(size - i) + 1 } else { i + 1 };
    if site < 2 || !ring && size < 3 {
        return Ok(None);
    }
    Ok(Some(Parent::Acid { ring, size, site }))
}
pub(crate) fn select(
    g: &ChemicalGraphV1,
    kind: NameKind,
) -> Result<Option<NamingResult>, NamingFailure> {
    perceive(g)?
        .map(|p| p.named(kind == NameKind::Systematic))
        .transpose()
}
pub fn name_p61_5_3_aci_nitro(g: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    select(g, NameKind::Preferred)?
        .ok_or_else(|| unsupported("outside the mapped azinic acid operations"))
}
pub fn name_p67_1_6_general_aci_nitro(g: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    select(g, NameKind::Systematic)?
        .ok_or_else(|| unsupported("outside the mapped general azinic acid operations"))
}
fn acid_graph(ring: bool, size: usize, pos: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    let ast = parser::OrganicNameAst {
        carbonyl_spelling: None,
        source_method: parser::OrganicSourceMethod::Substitutive,
        family: if ring {
            ParentFamily::SaturatedCarbonRing
        } else {
            ParentFamily::SaturatedCarbonChain
        },
        carbons: size,
        parent_multiple_bonds: vec![],
        prefixes: vec![],
        nitrogen_children: vec![],
        principal: if ring {
            parser::OrganicPrincipalAst::Polyacid {
                locants: vec![1],
                external: true,
            }
        } else {
            parser::OrganicPrincipalAst::Acid
        },
        general_form: false,
        unqualified_syntax: false,
    };
    let (mut g, _) = parser::interpret_suffix_parent_ast(&ast)?;
    let c = &mut g.atoms[pos - 1];
    c.implicit_hydrogens = c
        .implicit_hydrogens
        .checked_sub(2)
        .ok_or_else(|| invalid("insufficient H for azanylidene"))?;
    let id = c.id.clone();
    let mut n = atom("aci-n", 7, 0);
    n.formal_charge = 1;
    let mut o = atom("aci-o", 8, 0);
    o.formal_charge = -1;
    g.atoms.extend([n, o, atom("aci-oh", 8, 1)]);
    g.components[0]
        .atoms
        .extend(["aci-n".into(), "aci-o".into(), "aci-oh".into()]);
    g.bonds.extend([
        bond("aci-cn", &id, "aci-n", BondKind::Double),
        bond("aci-no", "aci-n", "aci-o", BondKind::Single),
        bond("aci-noh", "aci-n", "aci-oh", BondKind::Single),
    ]);
    g.validate().map_err(invalid)?;
    Ok(g)
}
fn alkyl(s: &str) -> Option<usize> {
    parse_alkane_root(s.strip_suffix("yl")?)
}
fn oxide(name: &str, general: bool) -> Option<(usize, usize)> {
    let s = if general {
        name.strip_prefix('(')?
            .strip_suffix("azinoyl)acetonitrile")?
    } else {
        name.strip_prefix("cyano-N")?
            .strip_suffix("methanamine N-oxide")?
    };
    if let Some(term) = s.strip_prefix(if general { "di" } else { ",N-di" }) {
        let a = alkyl(term)?;
        return Some((a, a));
    }
    let (a, b) = if general {
        s.strip_suffix(')')?.split_once('(')?
    } else {
        s.strip_prefix('-')?.split_once("-N-")?
    };
    if a >= b {
        return None;
    }
    Some((alkyl(a)?, alkyl(b)?))
}
struct Read {
    graph: ChemicalGraphV1,
    parent: Parent,
    general: bool,
    qualified: bool,
}
fn read(name: &str) -> Result<Option<Read>, NamingFailure> {
    if name.contains("nitroryl") && (name == "hydroxynitroryl" || name.ends_with("acetonitrile")) {
        return Err(invalid("P-67.1.6 rejects nitroryl and hydroxynitroryl"));
    }
    for general in [false, true] {
        if let Some((a, b)) = oxide(name, general) {
            check_mapped_atom_budget(a + b + 5)?;
            return Ok(Some(Read {
                graph: normal_dialkylazinoyl_acetonitrile_graph(a, b),
                parent: Parent::Oxide(a, b),
                general,
                qualified: true,
            }));
        }
        let stem = if general {
            name.strip_prefix(GENERAL)
                .and_then(|w| w.strip_suffix("ane"))
        } else {
            name.strip_suffix("ylideneazinic acid")
        };
        if let Some(n) = stem.and_then(parse_alkane_root) {
            check_mapped_atom_budget(n + 3)?;
            return Ok(Some(Read {
                graph: normal_alkylideneazinic_acid_graph(n),
                parent: Parent::Alkylidene(n),
                general,
                qualified: true,
            }));
        }
        let Some((loc, tail)) = name.split_once('-') else {
            continue;
        };
        let Some(parent) = tail.strip_prefix(if general { GENERAL } else { PREFIX }) else {
            continue;
        };
        let (ring, stem) = if let Some(w) = parent
            .strip_prefix("cyclo")
            .and_then(|w| w.strip_suffix("ane-1-carboxylic acid"))
        {
            (true, w)
        } else if let Some(w) = parent.strip_suffix("anoic acid") {
            (false, w)
        } else {
            continue;
        };
        let Some(size) = parse_alkane_root(stem) else {
            continue;
        };
        if size < 3 {
            continue;
        }
        check_mapped_atom_budget(size + if ring { 6 } else { 5 })?;
        let pos = loc
            .parse::<usize>()
            .map_err(|_| invalid("missing azanylidene locant"))?;
        if !(2..=size).contains(&pos) {
            return Err(invalid(
                "azanylidene locant outside parent or exceeds carbon valence",
            ));
        }
        let site = if ring { pos.min(size + 2 - pos) } else { pos };
        return Ok(Some(Read {
            graph: acid_graph(ring, size, pos)?,
            parent: Parent::Acid { ring, size, site },
            general,
            qualified: loc == site.to_string(),
        }));
    }
    Ok(None)
}
fn direct(name: &str, general: bool) -> Result<P6153AciNitroParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid("empty or nontrimmed azinic source"));
    }
    let r = read(name)?
        .filter(|r| r.general == general && r.qualified)
        .ok_or_else(|| unsupported("unqualified azinic source"))?;
    let n = r.parent.named(general)?;
    Ok(P6153AciNitroParseResult {
        graph: r.graph,
        canonical_name: n.name,
        decisions: n.decisions,
    })
}
pub fn parse_p61_5_3_aci_nitro(name: &str) -> Result<P6153AciNitroParseResult, NamingFailure> {
    direct(name, false)
}
pub fn parse_p67_1_6_general_aci_nitro(
    name: &str,
) -> Result<P6153AciNitroParseResult, NamingFailure> {
    direct(name, true)
}
pub(crate) fn parse_public(
    input: &NameInput,
    evidence: &mut Option<crate::name_analysis::NameEvidence>,
) -> Result<Option<NameParseResult>, NamingFailure> {
    use super::general::NameDesignation as D;
    let Some(r) = read(&input.name)? else {
        return Ok(None);
    };
    let selected = r.parent.named(false);
    let designation = r.qualified.then_some(if r.general {
        D::GeneralSystematic
    } else {
        D::Preferred
    });
    let proof = crate::name_analysis::NameEvidence::from_selection(
        &input.name,
        designation,
        Some(false),
        &selected,
        "P-61.5.3/P-67.1.6",
    );
    proof.supplied.check(input.kind)?;
    *evidence = Some(proof);
    let n = if r.general {
        r.parent.named(true)?
    } else {
        selected?
    };
    Ok(Some(NameParseResult {
        graph: r.graph,
        canonical_name: n.name,
        kind: n.kind,
        language: n.language,
        rule_set: n.rule_set,
        decisions: n.decisions,
        warnings: vec![],
    }))
}
fn normal_alkylideneazinic_acid_graph(carbons: usize) -> ChemicalGraphV1 {
    let mut atoms = (1..=carbons)
        .map(|index| {
            atom(
                &format!("c{index}"),
                6,
                if carbons == 1 {
                    2
                } else if index == 1 {
                    3
                } else if index == carbons {
                    1
                } else {
                    2
                },
            )
        })
        .collect::<Vec<_>>();
    let mut n = atom("n", 7, 0);
    n.formal_charge = 1;
    let mut o = atom("oxo", 8, 0);
    o.formal_charge = -1;
    atoms.extend([n, o, atom("oh", 8, 1)]);
    let mut bonds = (1..carbons)
        .map(|index| {
            bond(
                &format!("cc{index}"),
                &format!("c{index}"),
                &format!("c{}", index + 1),
                BondKind::Single,
            )
        })
        .collect::<Vec<_>>();
    bonds.extend([
        bond("cn", &format!("c{carbons}"), "n", BondKind::Double),
        bond("no", "n", "oxo", BondKind::Single),
        bond("noh", "n", "oh", BondKind::Single),
    ]);
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: (1..=carbons)
                .map(|index| format!("c{index}"))
                .chain(["n".into(), "oxo".into(), "oh".into()])
                .collect(),
            count: 1,
        }],
        assumptions: Vec::new(),
    }
}

fn normal_dialkylazinoyl_acetonitrile_graph(
    left_carbons: usize,
    right_carbons: usize,
) -> ChemicalGraphV1 {
    // P-67.1.6, PDF p. 713: R2N(O)-CH2-CN. The tetracoordinate
    // amine-oxide nitrogen and terminal oxygen use the charge-separated
    // N(+)-O(-) graph; this constructor supplies normal alkyl groups.
    let mut nitrogen = atom("n1", 7, 0);
    nitrogen.formal_charge = 1;
    let mut oxygen = atom("o2", 8, 0);
    oxygen.formal_charge = -1;
    let mut graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: vec![
            nitrogen,
            oxygen,
            atom("linker", 6, 2),
            atom("cyano_c", 6, 0),
            atom("cyano_n", 7, 0),
        ],
        bonds: vec![
            bond("b1", "n1", "o2", BondKind::Single),
            bond("b2", "n1", "linker", BondKind::Single),
            bond("b3", "linker", "cyano_c", BondKind::Single),
            bond("b4", "cyano_c", "cyano_n", BondKind::Triple),
        ],
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: vec![
                "n1".into(),
                "o2".into(),
                "linker".into(),
                "cyano_c".into(),
                "cyano_n".into(),
            ],
            count: 1,
        }],
        assumptions: Vec::new(),
    };
    for (side, carbons) in [("left", left_carbons), ("right", right_carbons)] {
        let mut previous = "n1".to_string();
        for position in 1..=carbons {
            let id = format!("{side}_{position}");
            let hydrogens = if carbons == 1 || position == carbons {
                3
            } else {
                2
            };
            graph.atoms.push(atom(&id, 6, hydrogens));
            graph.bonds.push(bond(
                &format!("{side}_bond_{position}"),
                &previous,
                &id,
                BondKind::Single,
            ));
            graph.components[0].atoms.push(id.clone());
            previous = id;
        }
    }
    graph
}

fn normal_dialkylazinoyl_acetonitrile_chains(
    graph: &ChemicalGraphV1,
) -> Result<Option<(usize, usize)>, NamingFailure> {
    let centers = graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 7 && atom.formal_charge == 1)
        .collect::<Vec<_>>();
    if centers.len() != 1 {
        return Ok(None);
    }
    let center = centers[0];
    let center_bonds = graph
        .bonds
        .iter()
        .filter(|bond| bond.atoms.iter().any(|id| id == &center.id))
        .collect::<Vec<_>>();
    if center.implicit_hydrogens != 0
        || center_bonds.len() != 4
        || center_bonds
            .iter()
            .any(|bond| bond.kind != BondKind::Single)
    {
        return Ok(None);
    }
    let neighbors = center_bonds
        .iter()
        .filter_map(|bond| bond.atoms.iter().find(|id| *id != &center.id))
        .cloned()
        .collect::<Vec<_>>();
    let oxygens = neighbors
        .iter()
        .filter(|id| {
            graph.atoms.iter().any(|atom| {
                atom.id.as_str() == id.as_str()
                    && atom.atomic_number == 8
                    && atom.formal_charge == -1
                    && atom.implicit_hydrogens == 0
            })
        })
        .cloned()
        .collect::<Vec<_>>();
    let carbon_neighbors = neighbors
        .iter()
        .filter(|id| {
            graph
                .atoms
                .iter()
                .any(|atom| atom.id.as_str() == id.as_str() && atom.atomic_number == 6)
        })
        .cloned()
        .collect::<Vec<_>>();
    if oxygens.len() != 1 || carbon_neighbors.len() != 3 {
        return Ok(None);
    }
    let cyanomethyl = carbon_neighbors
        .iter()
        .filter_map(|id| cyanomethyl_tail(graph, id, &center.id).map(|tail| (id.clone(), tail)))
        .collect::<Vec<_>>();
    if cyanomethyl.len() != 1 {
        return Ok(None);
    }
    let (linker, [cyano_c, cyano_n]) = &cyanomethyl[0];
    let alkyl_roots = carbon_neighbors
        .iter()
        .filter(|id| id.as_str() != linker.as_str())
        .collect::<Vec<_>>();
    if alkyl_roots.len() != 2 {
        return Ok(None);
    }
    let Some(left) = normal_alkyl_chain_from_nitrogen(graph, alkyl_roots[0], &center.id) else {
        return Ok(None);
    };
    let Some(right) = normal_alkyl_chain_from_nitrogen(graph, alkyl_roots[1], &center.id) else {
        return Ok(None);
    };
    let consumed = std::iter::once(center.id.clone())
        .chain(std::iter::once(oxygens[0].clone()))
        .chain(std::iter::once(linker.clone()))
        .chain(std::iter::once(cyano_c.clone()))
        .chain(std::iter::once(cyano_n.clone()))
        .chain(left.iter().cloned())
        .chain(right.iter().cloned())
        .collect::<std::collections::HashSet<_>>();
    if consumed.len() != graph.atoms.len() {
        return Ok(None);
    }
    check_mapped_atom_budget(graph.atoms.len())?;
    let mut carbons = [left.len(), right.len()];
    carbons.sort();
    Ok(Some((carbons[0], carbons[1])))
}

fn cyanomethyl_tail(graph: &ChemicalGraphV1, linker: &str, center: &str) -> Option<[String; 2]> {
    let linker_atom = graph.atoms.iter().find(|atom| atom.id == linker)?;
    if linker_atom.atomic_number != 6
        || linker_atom.formal_charge != 0
        || linker_atom.implicit_hydrogens != 2
    {
        return None;
    }
    let outgoing = graph
        .bonds
        .iter()
        .filter(|bond| bond.atoms.iter().any(|id| id == linker))
        .filter_map(|bond| {
            let neighbor = bond.atoms.iter().find(|id| *id != linker)?;
            (neighbor != center).then_some((bond.kind, neighbor.clone()))
        })
        .collect::<Vec<_>>();
    if outgoing.len() != 1 || outgoing[0].0 != BondKind::Single {
        return None;
    }
    let cyano_c = &outgoing[0].1;
    let cyano_atom = graph.atoms.iter().find(|atom| atom.id == *cyano_c)?;
    if cyano_atom.atomic_number != 6
        || cyano_atom.formal_charge != 0
        || cyano_atom.implicit_hydrogens != 0
    {
        return None;
    }
    let cyano_outgoing = graph
        .bonds
        .iter()
        .filter(|bond| bond.atoms.iter().any(|id| id == cyano_c))
        .filter_map(|bond| {
            let neighbor = bond.atoms.iter().find(|id| *id != cyano_c)?;
            (neighbor != linker).then_some((bond.kind, neighbor.clone()))
        })
        .collect::<Vec<_>>();
    if cyano_outgoing.len() != 1 || cyano_outgoing[0].0 != BondKind::Triple {
        return None;
    }
    let cyano_n = &cyano_outgoing[0].1;
    let terminal = graph.atoms.iter().find(|atom| atom.id == *cyano_n)?;
    let terminal_degree = graph
        .bonds
        .iter()
        .filter(|bond| bond.atoms.iter().any(|id| id == cyano_n))
        .count();
    (terminal.atomic_number == 7
        && terminal.formal_charge == 0
        && terminal.implicit_hydrogens == 0
        && terminal_degree == 1)
        .then_some([cyano_c.clone(), cyano_n.clone()])
}

fn normal_alkyl_chain_from_nitrogen(
    graph: &ChemicalGraphV1,
    root: &str,
    center: &str,
) -> Option<Vec<String>> {
    let mut seen = std::collections::BTreeSet::new();
    let mut previous = center.to_string();
    let mut current = root.to_string();
    let mut chain = Vec::new();
    loop {
        if !seen.insert(current.clone()) {
            return None;
        }
        let atom = graph.atoms.iter().find(|atom| atom.id == current)?;
        if atom.atomic_number != 6 || atom.formal_charge != 0 {
            return None;
        }
        chain.push(current.clone());
        let outgoing = graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.iter().any(|id| id == &current))
            .filter_map(|bond| {
                let neighbor = bond.atoms.iter().find(|id| *id != &current)?;
                (neighbor != &previous).then_some((bond.kind, neighbor.clone()))
            })
            .collect::<Vec<_>>();
        if outgoing.len() > 1 || outgoing.iter().any(|(kind, _)| *kind != BondKind::Single) {
            return None;
        }
        let terminal = outgoing.is_empty();
        if atom.implicit_hydrogens != if terminal { 3 } else { 2 } {
            return None;
        }
        let Some((_, next)) = outgoing.into_iter().next() else {
            break;
        };
        previous = current;
        current = next;
    }
    (!chain.is_empty()).then_some(chain)
}

fn atom(id: &str, atomic_number: u8, implicit_hydrogens: u8) -> AtomV1 {
    AtomV1 {
        id: id.into(),
        atomic_number,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens,
    }
}

fn bond(id: &str, a: &str, b: &str, kind: BondKind) -> BondV1 {
    BondV1 {
        id: id.into(),
        atoms: [a.into(), b.into()],
        kind,
        dative_direction: None,
    }
}

fn result(name: &str, summary: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p61.5.3.azinic-acid".into(),
                source_section: "P-61.5.3".into(),
                summary: summary.into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-67.1.6".into(),
                source_section: "P-67.1.6".into(),
                summary: "applied the P-67.1.6 azinic-acid tautomer and azanylidene-prefix rules"
                    .into(),
            },
        ],
        warnings: Vec::new(),
    }
}

fn general_result(name: &str, summary: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Systematic,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p61.5.3.azinic-acid".into(),
                source_section: "P-61.5.3".into(),
                summary: "retained the explicitly permitted general aci-nitro tautomer route"
                    .into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-67.1.6".into(),
                source_section: "P-67.1.6".into(),
                summary: summary.into(),
            },
        ],
        warnings: Vec::new(),
    }
}

fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}

fn unsupported(feature: impl Into<String>) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-61.5.3 first public aci-nitro slice".into(),
    }
}
