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
    terminals: [SubstituentAttachment; 2],
    identical: bool,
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
        let mut entries = Vec::new();
        for (locant, child) in [1, n].into_iter().zip(&self.terminals) {
            if let Some(issue) = plan::substituent_preferred_issue(child) {
                return Err(issue);
            }
            entries.push((plan::residue_branch_word(child)?, child, locant));
        }
        entries.sort_by(|a, b| pref::compare_iupac_alphanumerical_names(&a.0, &b.0));
        let word = if self.identical {
            multiplied_organyl_word(&entries[0].0, entries[0].1, 2)?
        } else {
            let mut words = Vec::new();
            for (word, child, pos) in entries {
                let body = multiplied_organyl_word(&word, child, 1)?;
                words.push(if self.locants_required {
                    format!("{pos}-{body}")
                } else {
                    body
                });
            }
            words.join(" ")
        };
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
    let mut arms = Vec::new();
    let mut roots = Vec::new();
    for endpoint in endpoints {
        let mut allowed = parts.components[endpoint.alcohol_component].clone();
        allowed.remove(&endpoint.oxygen);
        if g.atoms.iter().any(|a| {
            allowed.contains(&a.id)
                && a.atomic_number != 6
                && !parts.prefix_atoms.contains_key(&a.id)
        }) {
            return Ok(None);
        }
        let Some(arm) = crate::english::rooted_residue::carbon_child(
            g,
            &endpoint.oxygen,
            &endpoint.organyl,
            &allowed,
            0,
        )?
        else {
            return Ok(None);
        };
        if !matches!(
            arm.structure,
            SubstituentStructure::Hydrocarbyl {
                order: FreeValenceOrderV1::Single,
                ..
            }
        ) {
            return Ok(None);
        }
        roots.push(super::ester_assembly::fragment(
            g,
            &allowed,
            &endpoint.organyl,
        ));
        arms.push(arm);
    }
    let mut terminals: [SubstituentAttachment; 2] = arms
        .try_into()
        .map_err(|_| invalid("expected two ester terminals"))?;
    let identical = !super::ester_assembly::distinct_written_groups(&roots)?;
    let locants_required = !identical && reverse != positions;
    let flip = reverse == positions
        && !identical
        && pref::compare_iupac_alphanumerical_names(
            &plan::residue_branch_word(&terminals[1])?,
            &plan::residue_branch_word(&terminals[0])?,
        )
        .is_lt();
    if reverse < positions || flip {
        positions = reverse;
        ports.reverse();
        terminals.reverse();
    } else {
        chain.reverse();
    }
    Ok(Some(ReplacementEsterPlan {
        graph: g.clone(),
        chain: chain.iter().map(|a| a.id.clone()).collect(),
        positions,
        ports,
        terminals,
        identical,
        locants_required,
    }))
}

#[path = "replacement_ester_source.rs"]
mod source;
pub(super) use source::analyze_source;
