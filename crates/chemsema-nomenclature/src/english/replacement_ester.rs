//! P-51.4.1 / P-65.6.3.3.4.3. Linear polyester anion skeleton.
//! Original endpoint ester oxygens are outside the heterounit count.
use super::ester_assembly::{EsterComponents, attach_fragments};
use super::*;
use crate::english::{alkane, plan, preferred as pref};
const SECTION: &str = "P-65.6.3.3.4.3/P-51.4.1";
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
struct Positions {
    oxa: Vec<usize>,
    oxo: Vec<usize>,
}
#[derive(Debug, Clone)]
pub struct ReplacementEsterPlan {
    graph: ChemicalGraphV1,
    chain: Vec<String>,
    ports: [String; 2],
    terminals: super::ester_assembly::TerminalPair,
    locants_required: bool,
    positions: Positions,
}
fn locants(ns: &[usize]) -> String {
    ns.iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",")
}
fn multiplier(n: usize) -> Result<String, NamingFailure> {
    alkane::prefix_multiplier(n, false)
        .ok_or_else(|| failure("replacement multiplicity exceeds numerical vocabulary"))
}
impl ReplacementEsterPlan {
    pub fn graph(&self) -> &ChemicalGraphV1 {
        &self.graph
    }
    pub(super) fn mapping_decision(&self) -> RuleDecision {
        trace(
            SECTION,
            &format!(
                "fixed replacement chain {:?}, terminal alcohol oxygens {:?}, skeletal O positions {:?}, oxo positions {:?}",
                self.chain, self.ports, self.positions.oxa, self.positions.oxo
            ),
        )
    }
    pub fn render(&self, kind: NameKind) -> Result<NamingResult, NamingFailure> {
        if kind == NameKind::Retained {
            return Err(failure("polyoxa ester is not a retained name"));
        }
        let n = self.chain.len();
        let word = self
            .terminals
            .words(self.locants_required.then(|| ["1".into(), n.to_string()]))?;
        let Positions { oxa, oxo } = &self.positions;
        // P65.1.2/P65.6.3.3.4.3: replacement fixes the
        // numbering of both suffix sites even on a pure polyether.
        let prefix = if oxo.is_empty() {
            String::new()
        } else {
            format!("{}-{}oxo-", locants(oxo), multiplier(oxo.len())?)
        };
        let mut named = result(
            format!(
                "{word} {prefix}{}-{}oxa{}ane-1,{n}-dioate",
                locants(oxa),
                multiplier(oxa.len())?,
                plan::carbon_root(n)?
            ),
            NameKind::Preferred,
            SECTION,
        );
        named.decisions.push(trace("P-51.4.1.2/P-65.1.2/P-65.6.3.3.2.1", "numbered the skeletal oxygens before the oxo groups and retained both terminal ester positions"));
        if self.terminals.children.iter().any(polyether) {
            named.decisions.push(trace(
                "P-51.4.1/P-29.3.2",
                "numbered the terminal polyether independently of the replacement acid",
            ));
        }
        named.decisions.push(self.mapping_decision());
        Ok(named)
    }
}

pub fn plan_replacement_ester(
    g: &ChemicalGraphV1,
) -> Result<Option<ReplacementEsterPlan>, NamingFailure> {
    if g.bonds.len() > g.atoms.len() + 1
        || g.atoms.iter().filter(|a| a.atomic_number == 8).count() < 8
        || !closed(g)
        || g.atoms
            .iter()
            .any(|a| !matches!(a.atomic_number, 6 | 7 | 8 | 9 | 17 | 35 | 53))
    {
        return Ok(None);
    }
    let facts = crate::chemistry::functional_occurrences(g).map_err(|m| invalid(&m))?;
    let Some(parts) = EsterComponents::from_facts(g, &facts)? else {
        return Ok(None);
    };
    // P51.4.1 counts heterounits on the actual unbranched path.
    // A diol can supply ether oxygens, and a hydroxy acid can
    // connect consecutive esters in the same direction. Preserve
    // the two suffix sites of a diacid. A monoacid must also be
    // an alcohol-side junction, never a third independent end.
    let ports_by_acid = parts.polyacid_ports();
    let alcohols = parts
        .sites
        .iter()
        .map(|s| s.alcohol_component)
        .collect::<BTreeSet<_>>();
    if ports_by_acid.is_empty()
        || parts.components.len() != parts.sites.len() + 1
        || ports_by_acid.values().any(|v| v.len() != 2)
        || parts.sites.iter().any(|s| {
            !ports_by_acid.contains_key(&s.acid_component) && !alcohols.contains(&s.acid_component)
        })
    {
        return Ok(None);
    }
    plan::check_mapped_atom_budget(g.atoms.len())?;
    let carbonyl = parts
        .sites
        .iter()
        .map(|s| s.oxo.as_str())
        .collect::<BTreeSet<_>>();
    // Remove only the two monovalent alcohol components. Branches
    // on either organyl do not branch the anion skeleton (P51.4.1).
    let acid_ids = parts
        .sites
        .iter()
        .map(|s| s.acid_component)
        .collect::<BTreeSet<_>>();
    let endpoints = parts
        .sites
        .iter()
        .filter(|s| {
            !acid_ids.contains(&s.alcohol_component)
                && parts
                    .sites
                    .iter()
                    .filter(|t| t.alcohol_component == s.alcohol_component)
                    .count()
                    == 1
        })
        .collect::<Vec<_>>();
    let [left, right] = endpoints.as_slice() else {
        return Ok(None);
    };
    let mut ports = [left.oxygen.clone(), right.oxygen.clone()];
    let mut remaining = g
        .atoms
        .iter()
        .filter(|a| {
            !carbonyl.contains(a.id.as_str())
                && !endpoints
                    .iter()
                    .any(|s| parts.components[s.alcohol_component].contains(&a.id))
        })
        .map(|a| a.id.as_str())
        .collect::<BTreeSet<_>>();
    let mut chain = Vec::new();
    let mut current = left.carbon.as_str();
    loop {
        if !remaining.remove(current) {
            return Ok(None);
        }
        let Some(a) = g.atoms.iter().find(|a| a.id == current) else {
            return Ok(None);
        };
        chain.push(a);
        if current == right.carbon {
            break;
        }
        let mut next = adjacent(g, current)
            .into_iter()
            .filter(|(a, _)| remaining.contains(a.id.as_str()));
        let Some((a, BondKind::Single)) = next.next() else {
            return Ok(None);
        };
        if next.next().is_some() {
            return Ok(None);
        }
        current = &a.id;
    }
    if !remaining.is_empty() || chain.len() < 2 {
        return Ok(None);
    }
    let elements = chain.iter().map(|a| a.atomic_number).collect::<Vec<_>>();
    // Only the terminal substituents have N/halogen prefix rules.
    // Never silently turn another skeletal heteroatom into carbon.
    if elements.iter().any(|z| !matches!(z, 6 | 8)) {
        return Ok(None);
    }
    let Some(heterounits) = pref::p51_4_1_heterounit_count_for_chain(&elements) else {
        return Ok(None);
    };
    if !pref::p51_4_1_acyclic_skeletal_replacement_criteria_met(
        pref::P5141AcyclicSkeletalReplacementProfile {
            heterounits,
            unbranched_chain: true,
            contains_carbon: true,
            heteroatoms_part_of_principal_group: false,
            suffix_group_count_preserved: true,
            terminal_atomic_numbers: [elements[0], *elements.last().unwrap()],
        },
    ) {
        return Ok(None);
    }
    // P-51.4.1.2: parent numbering is fixed by replacement atoms
    // before added prefix locants. Equal complete keys imply reflection
    // symmetry of the acid here. P-65.6.3.3.2.1 then omits locants.
    let key = |path: &[&AtomV1]| {
        let mut positions = Positions {
            oxa: vec![],
            oxo: vec![],
        };
        for (i, a) in path.iter().enumerate() {
            if a.atomic_number == 8 {
                positions.oxa.push(i + 1);
            } else if i > 0 && i + 1 < path.len() && parts.sites.iter().any(|s| s.carbon == a.id) {
                positions.oxo.push(i + 1);
            }
        }
        positions
    };
    let mut positions = key(&chain);
    chain.reverse();
    let reverse = key(&chain);
    let Some(mut terminals) = super::ester_assembly::TerminalPair::map(g, &parts, &endpoints)?
    else {
        return Ok(None);
    };
    let identical = terminals.identical;
    let locants_required = !identical && reverse != positions;
    let flip = reverse == positions
        && !identical
        && pref::compare_iupac_alphanumerical_names(
            &terminal_word(&terminals.children[1])?,
            &terminal_word(&terminals.children[0])?,
        )
        .is_lt();
    if reverse < positions || flip {
        positions = reverse;
        ports.reverse();
        terminals.children.reverse();
    } else {
        chain.reverse();
    }
    Ok(Some(ReplacementEsterPlan {
        graph: g.clone(),
        chain: chain.iter().map(|a| a.id.clone()).collect(),
        positions,
        ports,
        terminals,
        locants_required,
    }))
}

#[path = "replacement_ester_source.rs"]
mod source;
pub(super) use source::{analyze_source, written_polyether};

// P29.3.2/P51.4.1.2. Walk the already mapped alcohol from its
// ester-facing free valence. Number oxygen sites before that valence.
fn polyether_path(mut arm: &SubstituentAttachment) -> Option<(usize, Vec<usize>)> {
    let mut n = 0;
    let mut oxygens = Vec::new();
    loop {
        let SubstituentStructure::Hydrocarbyl {
            atoms,
            parent_multiple_bonds,
            order: FreeValenceOrderV1::Single,
            branches,
        } = &arm.structure
        else {
            return None;
        };
        if !parent_multiple_bonds.is_empty() {
            return None;
        }
        let end = if atoms.first()? == &arm.attachment_atom {
            atoms.last()?
        } else if atoms.last()? == &arm.attachment_atom {
            atoms.first()?
        } else {
            return None;
        };
        n += atoms.len();
        let [bridge] = branches.as_slice() else {
            return (branches.is_empty() && oxygens.len() >= 4).then_some((n, oxygens));
        };
        let SubstituentStructure::ChalcogenEther {
            atomic_number: 8,
            child,
            ..
        } = &bridge.structure
        else {
            return None;
        };
        if &bridge.parent_atom != end {
            return None;
        }
        n += 1;
        oxygens.push(n);
        arm = child;
    }
}
pub(super) fn polyether(arm: &SubstituentAttachment) -> bool {
    polyether_path(arm).is_some()
}
pub(super) fn terminal_word(arm: &SubstituentAttachment) -> Result<String, NamingFailure> {
    let Some((n, forward)) = polyether_path(arm) else {
        return plan::residue_branch_word(arm);
    };
    let reverse = forward.iter().rev().map(|i| n + 1 - i).collect::<Vec<_>>();
    let (positions, root) = if reverse < forward {
        (reverse, n)
    } else {
        (forward, 1)
    };
    Ok(format!(
        "{}-{}oxa{}an-{root}-yl",
        locants(&positions),
        multiplier(positions.len())?,
        plan::carbon_root(n)?
    ))
}

// A nested substitutive spelling still gives the original graph.
// P51.4.1 disallows Preferred status for the linear four-ether case.
pub(super) fn nested_polyether(g: &ChemicalGraphV1) -> bool {
    g.atoms
        .iter()
        .filter(|a| a.atomic_number == 8 && a.implicit_hydrogens == 0)
        .count()
        >= 4
        && g.bonds.len() + 1 == g.atoms.len()
        && g.bonds.iter().all(|b| b.kind == BondKind::Single)
        && g.atoms.iter().all(|a| match a.atomic_number {
            6 => adjacent(g, &a.id).len() <= 2,
            8 => {
                adjacent(g, &a.id).len() == 2
                    && adjacent(g, &a.id).iter().all(|(n, _)| n.atomic_number == 6)
            }
            _ => false,
        })
}

// P-15.3.1.2.2.1–4 / P-51.3.1. Each parent contributes C(=O)OH
// and CH2. The linker must account for every other atom on the path.
#[derive(Clone, Copy)]
enum EtherLink {
    Carbon(usize),
    Oxygen(usize),
}
impl EtherLink {
    fn positions(self) -> (usize, Vec<usize>) {
        match self {
            Self::Carbon(n) => (6 + n, vec![3, 4 + n]),
            Self::Oxygen(n) => (7 + 2 * n, vec![3, 4 + n, 5 + 2 * n]),
        }
    }
    fn word(self) -> Result<String, NamingFailure> {
        let n = match self {
            Self::Carbon(n) | Self::Oxygen(n) => n,
        };
        let base = if n == 1 {
            "methylene".to_owned()
        } else {
            let root = plan::carbon_root(n)?;
            // The lower end is nearest the multiplied parent. Only
            // a central component has no directional choice.
            let sites = match self {
                Self::Carbon(_) => format!("1,{n}"),
                Self::Oxygen(_) => format!("{n},1"),
            };
            format!("{root}ane-{sites}-diyl")
        };
        Ok(match self {
            Self::Carbon(_) => format!("{base}bis(oxy)"),
            Self::Oxygen(_) => format!("oxybis({base}oxy)"),
        })
    }
    fn read(word: &str) -> Option<Self> {
        let (stem, outer) = if let Some(stem) = word.strip_suffix("bis(oxy)") {
            (stem, false)
        } else {
            (word.strip_prefix("oxybis(")?.strip_suffix("oxy)")?, true)
        };
        let n = if stem == "methylene" {
            1
        } else {
            let (root, sites) = stem.strip_suffix("-diyl")?.split_once("ane-")?;
            let n = alkane::parse_alkane_root(root)?;
            if n < 2
                || sites
                    != if outer {
                        format!("{n},1")
                    } else {
                        format!("1,{n}")
                    }
            {
                return None;
            }
            n
        };
        Some(if outer {
            Self::Oxygen(n)
        } else {
            Self::Carbon(n)
        })
    }
}
pub(crate) fn multiplied_ether(n: usize, oxa: &[usize]) -> Result<Option<String>, NamingFailure> {
    let link = match oxa {
        [3, _] if n > 6 => EtherLink::Carbon(n - 6),
        [3, _, _] if n > 7 => EtherLink::Oxygen((n - 7) / 2),
        _ => return Ok(None),
    };
    let (length, positions) = link.positions();
    if n != length || oxa != positions {
        return Ok(None);
    }
    Ok(Some(format!("2,2'-[{}]diacetic acid", link.word()?)))
}

pub(in crate::english) use source::free_polyether_acid;
pub(crate) fn free_ether_positions(n: usize, oxa: &[usize], ends: &[usize]) -> bool {
    oxa.len() >= 4
        && oxa[0] > 1
        && oxa[oxa.len() - 1] < n
        && ends
            .iter()
            .all(|&loc| !oxa.contains(&if loc == 1 { 2 } else { n - 1 }))
        && oxa.windows(2).all(|p| p[1] > p[0] + 1)
}
// V3 pp. 431 and 434 mark different suffix spellings PIN for this
// same numbered parent. The exception withholds PIN only for the free acid.
pub(crate) fn acid_locant_conflict(n: usize, oxa: &[usize]) -> bool {
    n == 14 && oxa == [3, 6, 9, 12]
}
