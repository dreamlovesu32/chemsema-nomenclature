//! P-51.4.1 / P-65.6.3.3.4.3. Linear polyester anion skeleton.
//! Original endpoint ester oxygens are outside the heterounit count.
use super::ester_assembly::{attach_fragments, EsterComponents};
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
    terminal_sizes: [usize; 2],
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
        trace(SECTION,&format!("fixed replacement chain {:?}, terminal alcohol oxygens {:?}, skeletal O positions {:?}, oxo positions {:?}",self.chain,self.ports,self.positions.oxa,self.positions.oxo))
    }
    pub fn render(&self, kind: NameKind) -> Result<NamingResult, NamingFailure> {
        if kind == NameKind::Retained {
            return Err(failure("polyoxa ester is not a retained name"));
        }
        let n = self.chain.len();
        let [a, b] = self.terminal_sizes;
        let (left, right) = (
            format!("{}yl", plan::carbon_root(a)?),
            format!("{}yl", plan::carbon_root(b)?),
        );
        let word = if a == b {
            format!(
                "di{}",
                if multiplied_simple_enclosure(&left) {
                    enclose(&left)
                } else {
                    left
                }
            )
        } else {
            let mut ends = [(1, left), (n, right)];
            ends.sort_by(|a, b| pref::compare_iupac_alphanumerical_names(&a.1, &b.1));
            ends.into_iter()
                .map(|(i, w)| {
                    if self.locants_required {
                        format!("{i}-{w}")
                    } else {
                        w
                    }
                })
                .collect::<Vec<_>>()
                .join(" ")
        };
        let Positions { oxa, oxo } = &self.positions;
        let mut named = result(
            format!(
                "{word} {}-{}oxo-{}-{}oxa{}ane-1,{n}-dioate",
                locants(oxo),
                multiplier(oxo.len())?,
                locants(oxa),
                multiplier(oxa.len())?,
                plan::carbon_root(n)?
            ),
            NameKind::Preferred,
            SECTION,
        );
        named.decisions.push(self.mapping_decision());
        Ok(named)
    }
}

pub fn plan_replacement_ester(
    g: &ChemicalGraphV1,
) -> Result<Option<ReplacementEsterPlan>, NamingFailure> {
    if g.bonds.len() + 1 != g.atoms.len()
        || g.atoms.iter().filter(|a| a.atomic_number == 8).count() < 12
        || !closed(g)
        || g.atoms.iter().any(|a| !matches!(a.atomic_number, 6 | 8))
    {
        return Ok(None);
    }
    let facts = crate::chemistry::functional_occurrences(g).map_err(|m| invalid(&m))?;
    let Some(parts) = EsterComponents::from_facts(g, &facts)? else {
        return Ok(None);
    };
    // Non-star chains with at least three diacid units and two
    // linear alcohol leaves. A branched or cyclic method needs separate rules.
    let ports_by_acid = parts.polyacid_ports();
    if parts.sites.len() < 6
        || !parts.independent_acid_alcohol_tree()
        || ports_by_acid.len() * 2 != parts.sites.len()
        || ports_by_acid.values().any(|v| v.len() != 2)
    {
        return Ok(None);
    }
    plan::check_mapped_atom_budget(g.atoms.len())?;
    let acids = parts
        .sites
        .iter()
        .map(|s| s.acid_component)
        .collect::<BTreeSet<_>>();
    if parts
        .sites
        .iter()
        .any(|s| acids.contains(&s.alcohol_component))
    {
        return Ok(None);
    }
    let carbonyl = parts
        .sites
        .iter()
        .map(|s| s.oxo.as_str())
        .collect::<BTreeSet<_>>();
    let mut ends = Vec::new();
    for a in &g.atoms {
        if carbonyl.contains(a.id.as_str()) {
            continue;
        }
        let mut degree = 0;
        for (n, k) in adjacent(g, &a.id) {
            if carbonyl.contains(n.id.as_str()) {
                continue;
            }
            if k != BondKind::Single {
                return Ok(None);
            }
            degree += 1;
        }
        match degree {
            1 if a.atomic_number == 6 && a.implicit_hydrogens == 3 => ends.push(a),
            2 => {}
            _ => return Ok(None),
        }
    }
    if ends.len() != 2 {
        return Ok(None);
    }
    let mut path = vec![ends[0]];
    while let Some((next, _)) = adjacent(g, &path.last().unwrap().id)
        .into_iter()
        .find(|(a, _)| {
            !carbonyl.contains(a.id.as_str()) && path.iter().rev().take(2).all(|x| x.id != a.id)
        })
    {
        if path.len() >= g.atoms.len() {
            return Ok(None);
        }
        path.push(next);
    }
    if path.len() + carbonyl.len() != g.atoms.len() {
        return Ok(None);
    }
    let k = path.iter().take_while(|a| a.atomic_number == 6).count();
    let j = path
        .iter()
        .rev()
        .take_while(|a| a.atomic_number == 6)
        .count();
    if k == 0 || j == 0 || path.len() <= k + j + 3 {
        return Ok(None);
    }
    let mut terminal_sizes = [k, j];
    let mut ports = [path[k].id.clone(), path[path.len() - j - 1].id.clone()];
    let mut chain = path[k + 1..path.len() - j - 1].to_vec();
    for (port, end) in ports.iter().zip([chain[0], *chain.last().unwrap()]) {
        if !parts
            .sites
            .iter()
            .any(|s| s.oxygen == *port && s.carbon == end.id)
        {
            return Ok(None);
        }
    }
    let elements = chain.iter().map(|a| a.atomic_number).collect::<Vec<_>>();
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
    let locants_required = k != j && reverse != positions;
    // Equivalent acid orientations can exchange the actual terminal
    // alcohols. Cite the first organyl at the lower position on that map.
    let flip = reverse == positions
        && k != j
        && pref::compare_iupac_alphanumerical_names(
            &format!("{}yl", plan::carbon_root(j)?),
            &format!("{}yl", plan::carbon_root(k)?),
        )
        .is_lt();
    if reverse < positions || flip {
        positions = reverse;
        ports.reverse();
        terminal_sizes.reverse();
    } else {
        chain.reverse();
    }
    Ok(Some(ReplacementEsterPlan {
        graph: g.clone(),
        chain: chain.iter().map(|a| a.id.clone()).collect(),
        positions,
        ports,
        terminal_sizes,
        locants_required,
    }))
}

#[path = "replacement_ester_source.rs"]
mod source;
pub(super) use source::analyze_source;
