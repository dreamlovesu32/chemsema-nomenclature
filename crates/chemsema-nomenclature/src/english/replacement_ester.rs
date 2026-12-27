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
        let word = super::ester_assembly::terminal_alkyl_words(
            [a, b],
            self.locants_required.then(|| ["1".into(), n.to_string()]),
        )?;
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
        named.decisions.push(self.mapping_decision());
        Ok(named)
    }
}

pub fn plan_replacement_ester(
    g: &ChemicalGraphV1,
) -> Result<Option<ReplacementEsterPlan>, NamingFailure> {
    if g.bonds.len() + 1 != g.atoms.len()
        || g.atoms.iter().filter(|a| a.atomic_number == 8).count() < 8
        || !closed(g)
        || g.atoms.iter().any(|a| !matches!(a.atomic_number, 6 | 8))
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
