//! P65.6.3.3.4.1/P15/P29: actual polyol-centred acid/alcohol networks.
use super::ester_assembly::{EsterComponents, allocate, attach, fragment, same_rooted_component};
use super::*;
use crate::english::{
    organic_parser as parser,
    plan::{GroupRole, MappedNamePlan, ParentFamily},
};
const SECTION: &str = "P-65.6.3.3.4.1/P-15.3/P-29/P-16";
fn unresolved(m: &str) -> NamingFailure {
    NamingFailure::Unresolved {
        message: m.into(),
        rule_area: SECTION.into(),
        causes: vec![],
    }
}
#[derive(Debug, Clone)]
pub struct NetworkArm {
    pub central_carbon: String,
    pub central_oxygen: String,
    pub acid_carbon: String,
    pub terminal_carbon: String,
    pub acid: MappedNamePlan,
    pub terminal: SubstituentAttachment,
    outer_locant: Option<usize>,
    acid_class: usize,
}
#[derive(Debug, Clone)]
pub struct EsterNetworkPlan {
    graph: ChemicalGraphV1,
    components: EsterComponents,
    central_index: usize,
    alcohol: AlcoholOrganylPlan,
    numbering: Vec<String>,
    arms: Vec<NetworkArm>,
    terminal_groups: Vec<(usize, usize)>,
    acid_criteria: Vec<&'static str>,
    compared_adjacent: bool,
    central_prefixes: BTreeSet<String>,
    preferred_issue: Option<NamingFailure>,
}
// P-65.6.3.2.2 (V3 PDF 614, BBerrors 11 Dec 2023) retains a
// basic multiplier for the simple methyl propanedioate unit. This
// spelling belongs to the grouped General form only. It says nothing
// about the polyol, the attachment map or the preferred construction.
// P-65.6.3.3.4.1 (28 May 2024) restores bis for methyl butanedioate.
fn grouped_multiplier(count: usize, organyl: &str, anion: &str) -> Result<String, NamingFailure> {
    if count == 2 && organyl == "methyl" && anion == "propanedioate" {
        crate::english::fundamentals::basic_numerical_term(count)
    } else {
        crate::english::fundamentals::complex_numerical_term(count)
    }
    .map_err(|m| invalid(&m))
}
impl EsterNetworkPlan {
    pub fn graph(&self) -> &ChemicalGraphV1 {
        &self.graph
    }
    pub(crate) fn mapping_decision(&self) -> RuleDecision {
        let mut d = trace(
            SECTION,
            &format!(
                "retained {} real components, central component {}, complete alcohol maps and acid/terminal ports {:?}",
                self.components.components.len(),
                self.central_index,
                self.arms
                    .iter()
                    .map(|a| (
                        &a.central_carbon,
                        &a.central_oxygen,
                        &a.acid_carbon,
                        &a.terminal_carbon
                    ))
                    .collect::<Vec<_>>()
            ),
        );
        d.rule_id = "en.iupac2013.p65.ester-network-component-map".into();
        d
    }
    pub fn render(&self, kind: NameKind) -> Result<NamingResult, NamingFailure> {
        if kind == NameKind::Retained {
            return Err(failure(
                "the complete ester network is not a retained parent",
            ));
        }
        let count = self.arms.len();
        let first = &self.arms[0];
        let acid = first.acid.render()?;
        let stem = acid
            .name
            .strip_suffix("ic acid")
            .ok_or_else(|| unresolved("actual network acid lacks its carboxylate operation"))?;
        let anion = format!("{stem}ate");
        let central = self.alcohol.word(
            &self.numbering,
            &self
                .arms
                .iter()
                .map(|a| a.central_carbon.clone())
                .collect::<Vec<_>>(),
        )?;
        // P65.6.3.3.4.1 (erratum 28 May 2024), P16.3.5. Group a
        // complete identical monoester unit, not the already multiplied
        // terminal and anion words. The acyclic acid domain has a single
        // incorporated suffix pair. Ring suffixes retain their numbered
        // hydride inside the multiplied anion.
        let grouped = kind == NameKind::Systematic
            && self.terminal_groups.len() == 1
            && (first.outer_locant.is_some()
                || matches!(
                    first.acid.parent_family(),
                    ParentFamily::SaturatedCarbonChain | ParentFamily::UnsaturatedCarbonChain
                ));
        let name = if grouped {
            let word = super::replacement::terminal_word(&first.terminal)?;
            let unit = multiplied_organyl_word(&word, &first.terminal, 1)?;
            let unit = match first.outer_locant {
                Some(loc) if carboxylic_polyester::has_acyloxy(&first.terminal) => {
                    format!("{loc}-{}", enclose(&unit))
                }
                Some(loc) => format!("{loc}-{unit}"),
                None => unit,
            };
            let term = grouped_multiplier(count, &unit, &anion)?;
            let group = enclose(&format!("{unit} {anion}"));
            format!("{central} {term}{group}")
        } else {
            // P65.6.3.3.4.1: sort before multiplication.
            let mut groups = Vec::new();
            for &(index, n) in &self.terminal_groups {
                let child = &self.arms[index].terminal;
                let word = super::replacement::terminal_word(child)?;
                groups.push((word, child, n));
            }
            groups.sort_by(|a, b| {
                crate::english::preferred::compare_iupac_alphanumerical_names(&a.0, &b.0)
            });
            // P15.3.2.1: number copies in citation order only after
            // allocate_arms has proved the allocation unique up to symmetry.
            let mut copy = 0;
            let terminal = groups
                .into_iter()
                .map(|(word, child, n)| {
                    let mut unit = multiplied_organyl_word(&word, child, n)?;
                    if let Some(loc) = first.outer_locant {
                        if n == 1 && carboxylic_polyester::has_acyloxy(child) {
                            unit = enclose(&unit);
                        }
                        let positions = (copy..copy + n)
                            .map(|i| format!("{loc}{}", "′".repeat(i)))
                            .collect::<Vec<_>>()
                            .join(",");
                        copy += n;
                        unit = format!("{positions}-{unit}");
                    }
                    Ok::<_, NamingFailure>(unit)
                })
                .collect::<Result<Vec<_>, _>>()?
                .join(" ");
            let substituted = !first.acid.suffix_operation_prefix_records().is_empty();
            let multiplier = if substituted {
                crate::english::fundamentals::complex_numerical_term(count)
            } else {
                crate::english::fundamentals::basic_numerical_term(count)
            }
            .map_err(|m| invalid(&m))?;
            let anion = if substituted
                || anion.chars().any(|c| c.is_ascii_digit())
                || multiplied_simple_enclosure(&anion)
            {
                enclose(&anion)
            } else {
                anion
            };
            format!("{terminal} {central} {multiplier}{anion}")
        };
        // Complete realization precedes the optional Preferred choice. A
        // proved General functional-class name survives a pending higher method.
        if kind == NameKind::Preferred {
            if let Some(e) = &self.preferred_issue {
                return Err(e.clone());
            }
        }
        let mut n = result(
            name,
            if grouped || self.preferred_issue.is_some() {
                NameKind::Systematic
            } else {
                NameKind::Preferred
            },
            SECTION,
        );
        if self.preferred_issue.is_none()
            && matches!(
                first.acid.parent_family(),
                ParentFamily::BenzeneParent | ParentFamily::SaturatedCarbonRing
            )
        {
            n.decisions.push(trace("P-65.6.3.3.4.1/P-51.3.1/P-52.2.5.1/P-51.4.1/P-15.3.3.1","equivalent oriented ring acids, fewer than four isolated rings and at most three internal oxygens per path; neither a linear phane nor a replacement chain"));
        }
        if grouped {
            n.decisions.push(trace("P-65.6.3.2.2/P-65.6.3.3.4.1","applied the grouped General multiplier to the monoester unit after mapping both attachments"));
        }
        if let Some(e) = &self.preferred_issue {
            n.warnings.push(format!(
                "General network construction; Preferred method unresolved: {e:?}"
            ));
        }
        if self
            .arms
            .iter()
            .any(|arm| carboxylic_polyester::has_acyloxy(&arm.terminal))
        {
            n.decisions.push(trace("P-65.6.3.3.4.2/P-44.1.1","peripheral esters expressed on complete organyl groups attached to repeated diacid parents"));
        }
        for section in &self.acid_criteria {
            n.decisions.push(trace(section,"compared the mapped parent skeletons of the diacid arms before multiplying identical oriented units"));
        }
        if !self.central_prefixes.is_empty() {
            n.decisions.push(trace("P-65.6.3.3.4.2/P-45.1/P-15.3.3.2.1/P-51.3.2.1/P-45.5",
                &format!("retained {} allocatable acids and the complete acyloxy arms at oxygens {:?}", self.arms.len(), self.central_prefixes)));
        } else if self.compared_adjacent {
            n.decisions.push(trace("P-15.3.3.2.1/P-51.3.1/P-45.5", "inequivalent ring links preclude a shared concatenated bridge; compared both complete adjacent pairs"));
        } else if self.components.polyacid_ports().len() > self.arms.len() {
            n.decisions.push(trace("P-44.3.2/P-51.3.1/P-65.6.3.3.4.1", "multiplied adjacent senior diacids, retaining the shorter diacid and its terminal alcohol on the complete cyclic residue"));
        }
        if let Some(loc) = first.outer_locant {
            n.decisions.push(trace(
                "P-65.6.3.3.2.1/P-65.6.3.3.4.1/P-15.3.2.1/P-51.3.1",
                &format!("each repeated monoester bears its terminal organyl at acid locant {loc}"),
            ));
        }
        for rule in self
            .components
            .prefix_atoms
            .values()
            .copied()
            .collect::<BTreeSet<_>>()
        {
            n.decisions.push(trace(
                &format!("P-41/{rule}/P-65.6.3.3.4.1"),
                "carbon-bound prefix retained on the mapped ester component",
            ));
        }
        n.decisions.extend(self.alcohol.bridge_decision());
        n.decisions.extend(acid.decisions);
        n.decisions.push(self.mapping_decision());
        Ok(n)
    }
}
pub(crate) fn plan_network(
    g: &ChemicalGraphV1,
) -> Result<Option<EsterOwnerConstruction>, NamingFailure> {
    if !closed(g) {
        return Ok(None);
    }
    let facts = crate::chemistry::functional_occurrences(g).map_err(|m| invalid(&m))?;
    if crate::english::plan::principal_functional_class(g, &facts) != Some("esters")
        || !crate::english::acyl_class_plan::acyl_class_occurrences(g)?.is_empty()
    {
        return Ok(None);
    }
    let Some(parts) = EsterComponents::from_facts(g, &facts)? else {
        return Ok(None);
    };
    if !parts.independent_acid_alcohol_tree() {
        return Ok(None);
    }
    let original = g;
    // Preserve original IDs, normalize only certified isolated benzene
    // cycles before comparing rooted ports, complete arms and allocations.
    let normalized =
        crate::chemistry::normalized_benzene_representation(g).map_err(|m| invalid(&m))?;
    let g = &normalized;
    // Different diacid parents on one linear diol or benzenediol cannot
    // multiply. The P44/P52 carboxylate owner keeps the other arm.
    if parts.senior_diacid(g)?.is_some() {
        return Ok(None);
    }
    let choices = super::dioyl_bridge::adjacent_pairs(g, &parts)?;
    if let [left, right] = choices.as_slice() {
        let candidate = |side| {
            mapped_star(original, g, parts.clone(), Some(side))?
                .ok_or_else(|| unresolved("one adjacent diacid pair lacks a complete plan"))
        };
        let mut selected = super::ester_assembly::preferred_finalist(
            g,
            candidate(*left)?,
            candidate(*right)?,
            |p| p.render(NameKind::Preferred),
        )?;
        let EsterOwnerConstruction::Network(ref mut pair) = selected else {
            return Err(unresolved(
                "adjacent acid pair lacks a network construction",
            ));
        };
        pair.compared_adjacent = true;
        return Ok(Some(selected));
    }
    mapped_star(original, g, parts, choices.first().copied())
}

fn mapped_star(
    original: &ChemicalGraphV1,
    g: &ChemicalGraphV1,
    parts: EsterComponents,
    junior: Option<(usize, usize)>,
) -> Result<Option<EsterOwnerConstruction>, NamingFailure> {
    let mut ports = parts.polyacid_ports();
    if let Some((index, _)) = junior {
        ports.remove(&index);
    }
    let acids = ports.keys().copied().collect::<BTreeSet<_>>();
    let alcohols = parts
        .sites
        .iter()
        .filter(|s| junior.is_none_or(|(index, _)| s.acid_component != index))
        .map(|s| s.alcohol_component)
        .collect::<BTreeSet<_>>();
    let count = acids.len();
    // A physical star has one polyvalent alcoholic centre, one independent
    // terminal alcohol per two-port acid, and no hidden or cyclic component.
    if count < 2 || alcohols.len() != count + 1 || ports.values().any(|v| v.len() != 2) {
        return Ok(None);
    }
    let centres = alcohols
        .iter()
        .filter(|i| {
            parts
                .sites
                .iter()
                .filter(|s| s.alcohol_component == **i && acids.contains(&s.acid_component))
                .count()
                > 1
        })
        .copied()
        .collect::<Vec<_>>();
    let [central_index] = centres.as_slice() else {
        return Ok(None);
    };
    let central_index = *central_index;
    if parts
        .sites
        .iter()
        .filter(|s| s.alcohol_component == central_index)
        .count()
        != count
    {
        return Ok(None);
    }
    for i in &acids {
        let sites = parts
            .sites
            .iter()
            .filter(|s| s.acid_component == *i)
            .collect::<Vec<_>>();
        if sites.len() != 2
            || sites[0].carbon == sites[1].carbon
            || sites
                .iter()
                .filter(|s| s.alcohol_component == central_index)
                .count()
                != 1
        {
            return Ok(None);
        }
    }
    crate::english::plan::check_mapped_atom_budget(g.atoms.len())?;
    let reference = parts.alcohol_reference(g, central_index)?;
    let oxygens = parts
        .sites
        .iter()
        .filter(|s| s.alcohol_component == central_index)
        .map(|s| s.oxygen.clone())
        .collect::<BTreeSet<_>>();
    let Some(alcohol) = plan_alcohol_organyl(&reference, &oxygens)? else {
        return Err(unresolved(
            "actual network centre lacks its complete alcohol organyl operation",
        ));
    };
    // P51.4.1: in a star without peripheral monoacids, a path
    // visits at most two arms. Their inner ester oxygens and a certified
    // central ether can supply up to three internal heterounits. Apply the ring and bridge checks to the
    // whole star, including arms outside that path (P52.2.5.1).
    let simple_star =
        parts.sites.len() == 2 * count && parts.simple_carbon_components(g, Some(central_index))?;
    let numbering = alcohol.numbering();
    let mut arms = Vec::new();
    let mut method_issues = Vec::new();
    // Two ether oxygens plus two internal ester oxygens may require
    // a replacement parent. Leave the PIN to the physical path plan.
    if alcohol.compound().is_some_and(|c| c.dioxy_chain()) {
        method_issues.push(unresolved(
            "P-51.4.1: two ether bridges require full replacement comparison",
        ));
    }
    let mut oriented_acids = Vec::new();
    let mut acid_groups = Vec::new();
    let mut fragments = Vec::new();
    let mut terminal_groups: Vec<(usize, usize)> = Vec::new();
    let mut central_sites = Vec::new();
    for index in acids {
        let sites = parts
            .sites
            .iter()
            .filter(|s| s.acid_component == index)
            .collect::<Vec<_>>();
        let inner = *sites
            .iter()
            .find(|s| s.alcohol_component == central_index)
            .unwrap();
        let outer = *sites
            .iter()
            .find(|s| s.alcohol_component != central_index)
            .unwrap();
        let acid_graph = parts.acid_reference(g, index)?;
        // This carbon-parent domain cannot certify an unimplemented heterocyclic,
        // replacement or phane competitor. Do not turn a partial method into PIN.
        if acid_graph
            .atoms
            .iter()
            .any(|a| !matches!(a.atomic_number, 6 | 8 | 9 | 17 | 35 | 53))
        {
            return Err(unresolved(
                "network acid has a further hetero-parent/method obligation",
            ));
        }
        let Some(acid) =
            crate::english::plan::plan_organic_graph(&acid_graph)?.and_then(|p| p.structure)
        else {
            return Err(unresolved(
                "actual network acid lacks a complete mapped parent",
            ));
        };
        // P51.3.1, P16.3.5(e). Substituted cyclic parents may
        // multiply only after proving identical oriented acid graphs
        // and mapped ports below. The bridge may be asymmetric.
        match acid.parent_family() {
            ParentFamily::SaturatedCarbonChain | ParentFamily::UnsaturatedCarbonChain => (),
            ParentFamily::BenzeneParent | ParentFamily::SaturatedCarbonRing if simple_star => (),
            _ => method_issues.push(unresolved(
                "network cyclic acid requires its full parent and higher-method comparison",
            )),
        }
        let actual = acid
            .groups()
            .iter()
            .filter_map(|a| {
                if a.role == GroupRole::PrincipalAcid {
                    if let crate::chemistry::FunctionalOccurrence::Carboxyl { carbon, .. } =
                        &a.occurrence
                    {
                        Some(carbon.clone())
                    } else {
                        None
                    }
                } else {
                    None
                }
            })
            .collect::<BTreeSet<_>>();
        if actual != BTreeSet::from([inner.carbon.clone(), outer.carbon.clone()]) {
            return Err(unresolved(
                "network acid parent does not retain both actual carboxyl ports",
            ));
        }
        let outer_locant =
            if !same_rooted_component(&acid_graph, &inner.carbon, &acid_graph, &outer.carbon)? {
                // P65.6.3.3.2.1: inside a repeated monoester the locant
                // belongs to the acid parent, never the central alcohol.
                let mapped = acid
                    .numbering()
                    .iter()
                    .map(|a| a.atom.clone())
                    .collect::<Vec<_>>();
                let loc = carboxylic_polyester::site_locant(&acid_graph, &mapped, &outer.carbon)?;
                if !simple_star {
                    method_issues.push(unresolved(
                        "oriented arms outside the simple star require a higher-method comparison",
                    ));
                }
                Some(loc)
            } else {
                None
            };
        // Multiplication needs identical acids with identical bridge
        // attachment, not merely equal parent names or carbon counts.
        let oriented = (acid_graph, inner.carbon.clone());
        let acid_class = if let Some(k) = matching_group(&oriented_acids, &acid_groups, &oriented)?
        {
            acid_groups[k].1 += 1;
            k
        } else {
            acid_groups.push((oriented_acids.len(), 1));
            acid_groups.len() - 1
        };
        oriented_acids.push(oriented);
        // P65.6.3.3.4.2: peripheral monoacids are part of the actual
        // terminal organyl. A multiply attached centre was excluded above.
        let mut allowed = parts.components[outer.alcohol_component].clone();
        let mut ester_oxygens = BTreeSet::new();
        for side in parts.sites.iter().filter(|s| {
            s.alcohol_component == outer.alcohol_component && !ports.contains_key(&s.acid_component)
        }) {
            allowed.extend(parts.components[side.acid_component].iter().cloned());
            ester_oxygens.extend([side.oxygen.clone(), side.oxo.clone()]);
        }
        if let Some((acid, end)) = junior {
            if parts
                .sites
                .iter()
                .any(|s| s.acid_component == acid && s.alcohol_component == outer.alcohol_component)
            {
                allowed.extend(parts.components[end].iter().cloned());
                for s in parts.sites.iter().filter(|s| s.acid_component == acid) {
                    ester_oxygens.extend([s.oxygen.clone(), s.oxo.clone()]);
                }
            }
        }
        allowed.remove(&outer.oxygen);
        if g.atoms.iter().filter(|a| allowed.contains(&a.id)).any(|a| {
            !matches!(a.atomic_number, 6 | 9 | 17 | 35 | 53)
                && !ester_oxygens.contains(&a.id)
                && !parts.prefix_atoms.contains_key(&a.id)
        }) {
            return Err(unresolved(
                "terminal network alcohol needs its further functional/replacement operation",
            ));
        }
        let Some(terminal) = crate::english::rooted_residue::carbon_child(
            g,
            &outer.oxygen,
            &outer.organyl,
            &allowed,
            0,
        )?
        else {
            return Err(unresolved(
                "terminal network organyl has no complete rooted plan",
            ));
        };
        if !ester_oxygens.is_empty() && !carboxylic_polyester::has_acyloxy(&terminal) {
            return Err(unresolved(
                "network peripheral acid needs a complete acyloxy organyl map",
            ));
        }
        if !matches!(
            terminal.structure,
            SubstituentStructure::Hydrocarbyl { .. }
                | SubstituentStructure::Phenyl { .. }
                | SubstituentStructure::CarbonRing { .. }
        ) {
            return Err(unresolved(
                "terminal components lack their complete carbon organyl operation",
            ));
        }
        if !simple_star
            && junior.is_none()
            && matches!(
                terminal.structure,
                SubstituentStructure::Phenyl { .. } | SubstituentStructure::CarbonRing { .. }
            )
        {
            method_issues.push(unresolved(
                "cyclic terminal components require the full network higher-method comparison",
            ));
        }
        // A whole rooted arm distinguishes terminal groups within each acid class.
        allowed.insert(outer.oxygen.clone());
        allowed.extend(parts.components[index].iter().cloned());
        let arm = fragment(g, &allowed, &inner.carbon);
        let i = fragments.len();
        if let Some(group) = matching_group(&fragments, &terminal_groups, &arm)? {
            terminal_groups[group].1 += 1;
        } else {
            terminal_groups.push((i, 1));
        }
        fragments.push(arm);
        central_sites.push((
            inner.organyl.clone(),
            inner.organyl.clone(),
            inner.oxygen.clone(),
        ));
        arms.push(NetworkArm {
            central_carbon: inner.organyl.clone(),
            central_oxygen: inner.oxygen.clone(),
            acid_carbon: inner.carbon.clone(),
            terminal_carbon: outer.organyl.clone(),
            acid,
            terminal,
            acid_class,
            outer_locant,
        });
    }
    // Distinct acids cannot be distributed by a single multiplied
    // anion word. Keep each physical arm until parent selection below.
    let different_acids = acid_groups.len() > 1;
    let ambiguous = different_acids
        || terminal_groups.len() > 1
            && allocate_arms(&reference, &central_sites, &fragments, &terminal_groups)?.1;
    // The method and all mapped components must qualify, regardless
    // of the order in which the arms were encountered.
    let preferred_issue = crate::english::general::select_preferred_issue(
        method_issues
            .into_iter()
            .chain(alcohol.parent().and_then(MappedNamePlan::preferred_issue))
            .chain(arms.iter().flat_map(|arm| {
                arm.acid.preferred_issue().into_iter().chain(
                    crate::english::plan::substituent_preferred_issue(&arm.terminal),
                )
            })),
    );
    let mut plan = EsterNetworkPlan {
        graph: original.clone(),
        components: parts,
        central_index,
        alcohol,
        numbering,
        arms,
        terminal_groups,
        acid_criteria: Vec::new(),
        compared_adjacent: false,
        central_prefixes: BTreeSet::new(),
        preferred_issue,
    };
    if !ambiguous {
        return Ok(Some(EsterOwnerConstruction::Network(plan)));
    }
    if simple_star
        && count >= 3
        && junior.is_none()
        && plan.preferred_issue.is_none()
        && plan.alcohol.compound().is_none()
    {
        // P-44 precedes P-45.1, but P-45.2 must wait until
        // we know how many identical parents can actually multiply.
        let mut mandatory = BTreeSet::new();
        if different_acids {
            let all = (0..count).collect::<Vec<_>>();
            let (best, rules) = star_ranking(&plan, &all, false)?;
            mandatory.extend(all.into_iter().filter(|i| !best.contains(i)));
            plan.acid_criteria = rules;
        }
        return partial_star(plan, g, &central_sites, &fragments, mandatory).map(Some);
    }
    Err(unresolved(
        "network terminal allocations require component locants",
    ))
}

fn star_ranking(
    plan: &EsterNetworkPlan,
    indices: &[usize],
    include_prefixes: bool,
) -> Result<(BTreeSet<usize>, Vec<&'static str>), NamingFailure> {
    use super::ester_assembly::{AcidParentCandidate, acid_parent_section, rank_acid_parents};
    let ports = plan.components.polyacid_ports();
    let mut candidates = Vec::new();
    for &i in indices {
        let arm = &plan.arms[i];
        let pair = ports
            .values()
            .find(|sites| sites.iter().any(|s| s.carbon == arm.acid_carbon))
            .ok_or_else(|| invalid("missing mapped acid ports"))?;
        let [left, right] = pair.as_slice() else {
            return Err(invalid("expected two star acid ports"));
        };
        candidates.push(
            AcidParentCandidate::from_parent(i, &arm.acid, [&left.carbon, &right.carbon])?
                .ok_or_else(|| unresolved("incomplete diacid comparison on star"))?,
        );
    }
    let out = rank_acid_parents(&candidates, include_prefixes)?;
    let sections = out
        .steps
        .iter()
        .filter(|s| s.survivors_after < s.survivors_before)
        .map(acid_parent_section)
        .collect::<Result<Vec<_>, _>>()?;
    Ok((out.winners.iter().map(|c| c.component).collect(), sections))
}

// P-15.3.3.2.1/P-51.3.2.1: search by decreasing number of
// multiplied parents. Mark all omitted oxygens together. Two individual
// sites can be equivalent while an adjacent and an opposite pair are not.
// A unique solution at this depth excludes every deeper decomposition.
fn partial_star(
    plan: EsterNetworkPlan,
    g: &ChemicalGraphV1,
    sites: &[(String, String, String)],
    fragments: &[ArmFragment],
    mandatory: BTreeSet<usize>,
) -> Result<EsterOwnerConstruction, NamingFailure> {
    use std::collections::HashMap;
    // A set automorphism can only permute sites in the same orbit.
    // Classify individual oxygens once, then compare entire sets only
    // within the same orbit multiset. Orbit numbers never rank names.
    let mut orbits = Vec::new();
    let mut representatives: Vec<&str> = Vec::new();
    for (_, _, oxygen) in sites {
        let mut class = representatives.len();
        for (i, other) in representatives.iter().enumerate() {
            if same_rooted_component(g, oxygen, g, other)? {
                class = i;
                break;
            }
        }
        if class == representatives.len() {
            representatives.push(oxygen);
        }
        orbits.push(class);
    }
    // P-45.1.1: start each search from one entire oriented class.
    // A mixed subset cannot multiply. Never enumerate all combinations
    // of unlike acid classes just to discard them again.
    let mut by_class = std::collections::BTreeMap::<usize, BTreeSet<usize>>::new();
    for (i, arm) in plan.arms.iter().enumerate() {
        if !mandatory.contains(&i) {
            by_class.entry(arm.acid_class).or_default().insert(i);
        }
    }
    let mut levels = std::collections::BTreeMap::<usize, Vec<BTreeSet<usize>>>::new();
    for keep in by_class.into_values().filter(|group| group.len() >= 2) {
        let omit = (0..sites.len()).filter(|i| !keep.contains(i)).collect();
        levels.entry(keep.len()).or_default().push(omit);
    }
    let mut visited = 0usize;
    let mut charge = || {
        visited += 1;
        if visited > 4096 {
            return Err(NamingFailure::ResourceLimit {
                resource: "ester central prefix allocations and symmetry checks".into(),
                limit: 4096,
                actual: visited,
                rule_area: SECTION.into(),
            });
        }
        Ok(())
    };
    while let Some((size, frontier)) = levels.pop_last() {
        let mut candidates = Vec::new();
        let mut seen = BTreeSet::new();
        let mut marked = HashMap::<Vec<usize>, Vec<HashMap<String, usize>>>::new();
        for omit in frontier {
            if !seen.insert(omit.clone()) {
                continue;
            }
            charge()?;
            let mut key = omit.iter().map(|&j| orbits[j]).collect::<Vec<_>>();
            key.sort_unstable();
            let bucket = marked.entry(key).or_default();
            let colors = omit
                .iter()
                .map(|&j| (sites[j].2.clone(), 1))
                .collect::<HashMap<_, _>>();
            let mut equivalent = false;
            for prior in bucket.iter() {
                charge()?;
                if g.is_isomorphic_to_with_atom_colors(g, &colors, prior)
                    .map_err(|m| invalid(&m))?
                {
                    equivalent = true;
                    break;
                }
            }
            if equivalent {
                continue;
            }
            bucket.push(colors);
            if let Some(candidate) = partial_allocation(&plan, g, sites, fragments, &omit)? {
                candidates.push(candidate);
            } else {
                if size > 2 {
                    for i in 0..sites.len() {
                        if !omit.contains(&i) {
                            charge()?;
                            let mut smaller = omit.clone();
                            smaller.insert(i);
                            levels.entry(size - 1).or_default().push(smaller);
                        }
                    }
                }
            }
        }
        if candidates.len() > 1 {
            // P-45.1.2 ties only at this depth. Compare the actual
            // repeated acids before comparing complete names.
            let indices = candidates
                .iter()
                .map(|p| {
                    plan.arms
                        .iter()
                        .position(|a| a.acid_carbon == p.arms[0].acid_carbon)
                        .ok_or_else(|| invalid("lost acid during partial allocation"))
                })
                .collect::<Result<Vec<_>, _>>()?;
            let (best, rules) = star_ranking(&plan, &indices, true)?;
            candidates = candidates
                .into_iter()
                .zip(indices)
                .filter(|(_, i)| best.contains(i))
                .map(|(mut p, _)| {
                    p.acid_criteria.extend(&rules);
                    p
                })
                .collect();
        }
        let mut choices = candidates.into_iter();
        if let Some(first) = choices.next() {
            return choices
                .try_fold(first, |a, b| {
                    super::ester_assembly::preferred_finalist(g, a, b, |p| {
                        p.render(NameKind::Preferred)
                    })
                })
                .map(EsterOwnerConstruction::Network);
        }
    }
    // P-65.6.3.3.4.2: every multiplied subset has now been
    // excluded. Compare prefixes on the remaining parents before P-45.5.
    // Compare all complete functional-class names, never just the
    // terminal alkyl words. Missing candidates remain blocking.
    let facts = crate::chemistry::functional_occurrences(g).map_err(|m| invalid(&m))?;
    let mut best = None;
    let eligible = (0..sites.len())
        .filter(|i| !mandatory.contains(i))
        .collect::<Vec<_>>();
    let (best_acids, rules) = star_ranking(&plan, &eligible, true)?;
    for oxygen in representatives {
        if !best_acids.iter().any(|&i| sites[i].2 == oxygen) {
            continue;
        }
        let acid = plan
            .components
            .sites
            .iter()
            .find(|s| s.oxygen == oxygen)
            .ok_or_else(|| invalid("missing complete arm boundary"))?
            .acid_component;
        let candidate = carboxylic_polyester::map_polyacid(
            g,
            &plan.components,
            &facts,
            acid,
            Some(if best_acids.len() > 1 {
                "P-51.3.2.1/P-45.5"
            } else {
                rules
                    .last()
                    .or(plan.acid_criteria.last())
                    .copied()
                    .ok_or_else(|| invalid("missing diacid criterion"))?
            }),
        )?
        .ok_or_else(|| unresolved("one possible acid lacks a complete organyl map"))?;
        candidate.render(NameKind::Preferred)?;
        best = Some(match best {
            None => candidate,
            Some(other) => super::ester_assembly::preferred_finalist(g, other, candidate, |p| {
                p.render(NameKind::Preferred)
            })?,
        });
    }
    best.map(EsterOwnerConstruction::CarboxylicPolyester)
        .ok_or_else(|| unresolved("missing single-acid alternative"))
}

fn partial_allocation(
    plan: &EsterNetworkPlan,
    g: &ChemicalGraphV1,
    sites: &[(String, String, String)],
    fragments: &[ArmFragment],
    omit: &BTreeSet<usize>,
) -> Result<Option<EsterNetworkPlan>, NamingFailure> {
    let keep = (0..sites.len())
        .filter(|i| !omit.contains(i))
        .collect::<Vec<_>>();
    if keep
        .iter()
        .any(|&i| plan.arms[i].acid_class != plan.arms[keep[0]].acid_class)
    {
        return Err(invalid("mixed oriented acid classes in multiplication"));
    }
    let mut ids = plan.components.components[plan.central_index].clone();
    for &i in omit {
        ids.extend(fragments[i].0.atoms.iter().map(|a| a.id.clone()));
    }
    let (mut base, _) = fragment(g, &ids, &sites[0].2);
    let ports = keep.iter().map(|&i| sites[i].clone()).collect::<Vec<_>>();
    let free = ports.iter().map(|s| s.2.clone()).collect::<BTreeSet<_>>();
    for atom in &mut base.atoms {
        if free.contains(&atom.id) {
            atom.implicit_hydrogens += 1;
        }
    }
    base.validate().map_err(|m| invalid(&m))?;
    let mut children = Vec::new();
    let mut groups = Vec::new();
    for &i in &keep {
        let arm = &fragments[i];
        if let Some(index) = matching_group(&children, &groups, arm)? {
            groups[index].1 += 1;
        } else {
            groups.push((children.len(), 1));
        }
        children.push(arm.clone());
    }
    let (assembled, ambiguous) = allocate_arms(&base, &ports, &children, &groups)?;
    if ambiguous {
        return Ok(None);
    }
    if !assembled.is_isomorphic_to(g).map_err(|m| invalid(&m))? {
        return Err(invalid("partial multiplication changed a complete arm"));
    }
    let alcohol = plan_alcohol_organyl(&base, &free)?
        .ok_or_else(|| unresolved("substituted centre needs a complete acyloxy plan"))?;
    if let Some(issue) = alcohol.parent().and_then(MappedNamePlan::preferred_issue) {
        return Err(issue);
    }
    let parent = alcohol
        .parent()
        .ok_or_else(|| unresolved("partial multiplication requires a carbon parent"))?;
    for &i in omit {
        if !parent
            .substituents()
            .iter()
            .any(|s| s.attachment_atom == sites[i].2 && crate::english::plan::is_o_acyl_child(s))
        {
            return Err(unresolved(
                "each remaining acid needs its original mapped central oxygen",
            ));
        }
    }
    let mut candidate = plan.clone();
    candidate.arms = keep.iter().map(|&i| plan.arms[i].clone()).collect();
    candidate.terminal_groups = groups;
    candidate.numbering = alcohol.numbering();
    candidate.alcohol = alcohol;
    candidate.central_prefixes = omit.iter().map(|&i| sites[i].2.clone()).collect();
    candidate.render(NameKind::Preferred)?;
    Ok(Some(candidate))
}
type ArmFragment = (ChemicalGraphV1, String);
fn matching_group(
    fragments: &[ArmFragment],
    groups: &[(usize, usize)],
    arm: &ArmFragment,
) -> Result<Option<usize>, NamingFailure> {
    for (group, &(index, _)) in groups.iter().enumerate() {
        let (other, root) = &fragments[index];
        if same_rooted_component(other, root, &arm.0, &arm.1)? {
            return Ok(Some(group));
        }
    }
    Ok(None)
}
// P14.3/P65.6.3.3.4.1: no written positions. Compare all chemically
// distinct assignments on the complete centre, including its substituents.
fn allocate_arms(
    base: &ChemicalGraphV1,
    sites: &[(String, String, String)],
    fragments: &[ArmFragment],
    groups: &[(usize, usize)],
) -> Result<(ChemicalGraphV1, bool), NamingFailure> {
    let bindings = groups
        .iter()
        .flat_map(|&(i, n)| std::iter::repeat_n((i, None), n))
        .collect::<Vec<_>>();
    allocate(base, sites, &vec![0; sites.len()], fragments, &bindings)
}
pub(super) struct WrittenAcid {
    pub(super) graph: ChemicalGraphV1,
    pub(super) sites: Vec<(String, String, String)>,
    pub(super) written_locants: [usize; 2],
    pub(super) qualified: bool,
    general: bool,
    pub(super) substituted: bool,
}
pub(super) fn written_acid(word: &str) -> Result<Option<WrittenAcid>, NamingFailure> {
    let Some(stem) = word.strip_suffix("ate") else {
        return Ok(None);
    };
    let source_acid = format!("{stem}ic acid");
    let Some(ast) = parser::parse_organic_ast(&source_acid)? else {
        return Ok(None);
    };
    let parser::OrganicPrincipalAst::Polyacid { locants, .. } = &ast.principal else {
        return Ok(None);
    };
    let [first, last] = locants.as_slice() else {
        return Ok(None);
    };
    let (graph, binding) = parser::interpret_suffix_parent_ast(&ast)?;
    let Some(parser::OrganicPrincipalGroupAtoms::Polyacid { sites }) = binding else {
        return Ok(None);
    };
    let parent = crate::english::plan::plan_organic_graph(&graph)?.and_then(|p| p.structure);
    // P65.1.1.2.2: retained General diacid vocabulary allows
    // functionalization, not substitution. Its prefix graph can still be read.
    let retained_substitution =
        parser::retained_diacid_source_parent(&source_acid).is_some() && !ast.prefixes.is_empty();
    let qualified = !ast.unqualified_syntax
        && !retained_substitution
        && parent.as_ref().is_some_and(|p| {
            crate::english::plan::source_parent_plan_qualified(p, &graph, ast.carbons)
        });
    Ok(Some(WrittenAcid {
        graph,
        sites,
        qualified,
        written_locants: [*first, *last],
        general: ast.general_form,
        substituted: !ast.prefixes.is_empty(),
    }))
}
fn counted_acid(word: &str, count: usize) -> Result<Option<(WrittenAcid, bool)>, NamingFailure> {
    for (n, term) in crate::english::orthography::source_multipliers(word) {
        if n != count {
            continue;
        }
        let body = word.strip_prefix(term).unwrap();
        let (unit, mark) = if let Some((unit, tail, mark)) =
            crate::english::orthography::split_source_enclosure(body).map_err(|m| invalid(&m))?
        {
            if !tail.is_empty() {
                continue;
            }
            (unit, Some(mark))
        } else {
            (body, None)
        };
        if let Some(a) = written_acid(unit)? {
            let expected = if a.substituted {
                crate::english::fundamentals::complex_numerical_term(count)
            } else {
                crate::english::fundamentals::basic_numerical_term(count)
            }
            .map_err(|m| invalid(&m))?;
            let enclosed = a.substituted
                || unit.chars().any(|c| c.is_ascii_digit())
                || multiplied_simple_enclosure(unit);
            let q = term == expected
                && mark.is_some() == enclosed
                && mark.is_none_or(|m| m == crate::english::plan::derived_residue_marks(unit).0);
            return Ok(Some((a, q)));
        }
    }
    Ok(None)
}
pub(super) fn organyl(
    word: &str,
) -> Result<Option<(ArmFragment, usize, String, bool, bool)>, NamingFailure> {
    if let Some(parsed) = super::replacement::written_polyether(word)? {
        return Ok(Some(parsed));
    }
    if let Some(parsed) = carboxylic_polyester::written_ester_organyl(word)? {
        return Ok(Some((
            parser::carbon_child_ast_graph(&parsed.unit)?,
            1,
            word.into(),
            parsed.syntax_qualified,
            parsed.general_form,
        )));
    }
    let Some((tail, count, unit, word, qualified, general)) =
        parser::carbon_branch_token(word, false, false)?
    else {
        return Ok(None);
    };
    if !tail.is_empty() {
        return Ok(None);
    }
    match &unit {
        parser::MononuclearSubstituentAst::Hydrocarbyl { order, .. }
            if *order != FreeValenceOrderV1::Single =>
        {
            return Err(invalid(
                "ester terminal organyl requires one single free valence",
            ));
        }
        parser::MononuclearSubstituentAst::Hydrocarbyl { .. }
        | parser::MononuclearSubstituentAst::Phenyl
        | parser::MononuclearSubstituentAst::CarbonRing { .. } => (),
        _ => {
            return Err(invalid(
                "ester alcoholic component requires a carbon attachment",
            ));
        }
    }
    let graph = parser::carbon_child_ast_graph(&unit)?;
    let qualified = qualified && !super::replacement::nested_polyether(&graph.0);
    Ok(Some((graph, count, word, qualified, general)))
}
// Both the grouped and separate-word grammars bind the terminal
// alcohol to site 1. Use the written acid numbering before planning.
fn orient_terminal(acid: &mut WrittenAcid, loc: usize) -> Result<(), NamingFailure> {
    let [first, last] = acid.written_locants;
    if loc == first {
        acid.sites.swap(0, 1);
    } else if loc != last {
        return Err(invalid("terminal locant is not an acid suffix site"));
    }
    Ok(())
}
pub(crate) fn analyze_source(name: &str) -> Result<Option<OwnerSource>, NamingFailure> {
    let words = top_words(name)?;
    let mut explicit = false;
    let (central, acid, terminals, mut syntax, general) = if words.len() >= 3 {
        let end = words.len() - 2;
        let Some(central) = written_alcohol(words[end])? else {
            return Ok(None);
        };
        let count = central.sites.len();
        let Some((mut acid, aq)) = counted_acid(words[end + 1], count)? else {
            return Ok(None);
        };
        let mut general = acid.general;
        let mut syntax = central.qualified && acid.qualified && aq;
        let mut remaining = count;
        let mut previous: Option<String> = None;
        let mut terminals = Vec::new();
        // External positions on a multiplied acid form one complete
        // ordered set. A locant inside a child must stay with that child.
        explicit = words[..end].iter().any(|w| {
            w.split_once('-').is_some_and(|(head, _)| {
                head.contains('′')
                    && head
                        .chars()
                        .all(|c| c.is_ascii_digit() || matches!(c, ',' | '′'))
            })
        });
        let mut copies = BTreeSet::new();
        let mut orientation = None;
        for &token in &words[..end] {
            let (positions, body) = if explicit {
                let (head, rest) = token
                    .split_once('-')
                    .ok_or_else(|| invalid("missing multiplied acid positions"))?;
                (Some(head), rest)
            } else {
                (None, token)
            };
            let Some((terminal, n, word, tq, tg)) = organyl(body)? else {
                return Ok(None);
            };
            if let Some(head) = positions {
                if head.split(',').count() != n {
                    return Err(invalid(
                        "acid copy positions disagree with terminal multiplicity",
                    ));
                }
                for (i, raw) in head.split(',').enumerate() {
                    let digits = raw.trim_end_matches('′');
                    let loc = digits
                        .parse::<usize>()
                        .map_err(|_| invalid("invalid acid position"))?;
                    let copy = raw[digits.len()..].chars().count();
                    if copy >= count || !copies.insert(copy) {
                        return Err(invalid("missing or repeated acid copy position"));
                    }
                    syntax &=
                        ordinary_locant_spelling(digits, loc) && copy == count - remaining + i;
                    if orientation.replace(loc).is_some_and(|old| old != loc) {
                        return Err(unresolved(
                            "mixed acid orientations require distinct parent assignments",
                        ));
                    }
                }
            }
            remaining = remaining
                .checked_sub(n)
                .ok_or_else(|| invalid("excess network terminal multiplicity"))?;
            if let Some(prev) = previous {
                syntax &=
                    crate::english::preferred::compare_iupac_alphanumerical_names(&prev, &word)
                        .is_lt();
            }
            previous = Some(word);
            syntax &= tq;
            general |= tg;
            terminals.push((terminal, n));
        }
        if remaining != 0 {
            return Err(invalid("missing network terminal components"));
        }
        if let Some(loc) = orientation {
            orient_terminal(&mut acid, loc)?;
        }
        (central, acid, terminals, syntax, general)
    } else if words.len() == 2 {
        let Some(central) = written_alcohol(words[0])? else {
            return Ok(None);
        };
        let count = central.sites.len();
        let mut group = None;
        for (n, term) in crate::english::orthography::source_multipliers(words[1]) {
            if n != count {
                continue;
            }
            let body = words[1].strip_prefix(term).unwrap();
            let Some((inside, tail, mark)) =
                crate::english::orthography::split_source_enclosure(body)
                    .map_err(|m| invalid(&m))?
            else {
                continue;
            };
            if !tail.is_empty() {
                continue;
            }
            group = Some((inside, term, mark));
            break;
        }
        let Some((inside, term, mark)) = group else {
            return Ok(None);
        };
        let inner = top_words(inside)?;
        if inner.len() != 2 {
            return Ok(None);
        }
        let Some(mut acid) = written_acid(inner[1])? else {
            return Ok(None);
        };
        let mut spelling = true;
        let mut token = inner[0];
        if let Some((digits, rest)) = token.split_once('-') {
            if !digits.is_empty()
                && digits.bytes().all(|c| c.is_ascii_digit())
                && carboxylic_polyester::written_ester_organyl(token)?.is_none()
            {
                let loc = digits
                    .parse::<usize>()
                    .map_err(|_| invalid("invalid monoester locant"))?;
                orient_terminal(&mut acid, loc)?;
                spelling = ordinary_locant_spelling(digits, loc);
                explicit = true;
                token = rest;
            }
        }
        let Some((terminal, n, _, tq, _)) = organyl(token)? else {
            return Ok(None);
        };
        if n != 1 {
            return Err(invalid(
                "each repeated acid arm has exactly one terminal organyl",
            ));
        }
        let syntax = spelling
            && central.qualified
            && acid.qualified
            && tq
            && term == grouped_multiplier(count, inner[0], inner[1])?
            && mark == crate::english::plan::derived_residue_marks(inside).0;
        (central, acid, vec![(terminal, count)], syntax, true)
    } else {
        return Ok(None);
    };
    // Omitted acid attachment positions can be used only when both ports are
    // chemically equivalent; no arbitrary first site chooses a constitution.
    let equivalent =
        same_rooted_component(&acid.graph, &acid.sites[0].0, &acid.graph, &acid.sites[1].0)?;
    syntax &= !(explicit && equivalent);
    if !explicit && !equivalent {
        return Err(NamingFailure::Ambiguous {
            message: "network acid source omits nonequivalent attachment positions".into(),
        });
    }
    let mut atoms = central.graph.atoms.len();
    for ((terminal, _), n) in &terminals {
        let size = acid
            .graph
            .atoms
            .len()
            .saturating_sub(1)
            .saturating_add(terminal.atoms.len());
        atoms = atoms.saturating_add(size.saturating_mul(*n));
    }
    crate::english::plan::check_mapped_atom_budget(atoms)?;
    let mut fragments = Vec::new();
    let mut groups = Vec::new();
    for (terminal, n) in terminals {
        let mut arm = attach(&acid.graph, &acid.sites[1..2], &[terminal], &[0])?;
        let removed = &acid.sites[0].2;
        arm.atoms.retain(|a| &a.id != removed);
        arm.bonds.retain(|b| !b.atoms.contains(removed));
        arm.components[0].atoms.retain(|a| a != removed);
        let fragment = (arm, acid.sites[0].0.clone());
        groups.push((fragments.len(), n));
        fragments.push(fragment);
    }
    let sites = central
        .sites
        .iter()
        .map(|(c, o)| (c.clone(), c.clone(), o.clone()))
        .collect::<Vec<_>>();
    syntax &= super::ester_assembly::distinct_written_groups(&fragments)?;
    let (graph, ambiguous) = allocate_arms(&central.graph, &sites, &fragments, &groups)?;
    if ambiguous {
        return Err(NamingFailure::Ambiguous {
            message: "omitted network terminal positions give distinct structures".into(),
        });
    }
    // P41/P65/P29: General permission is proved from original class,
    // complete source components, equivalent or explicitly oriented ports and a valid central
    // source map. An optional Preferred-method failure cannot erase it.
    let source_facts = crate::chemistry::functional_occurrences(&graph).map_err(|m| invalid(&m))?;
    syntax &= crate::english::plan::principal_functional_class(&graph, &source_facts)
        == Some("esters")
        && crate::english::acyl_class_plan::acyl_class_occurrences(&graph)?.is_empty();
    // plan_network restores this same centre by capping the cut O atoms.
    // Use its original-ID map once and preserve its typed planning failure.
    let planned = plan_network(&graph);
    let (construction, selected) = match planned {
        Ok(Some(EsterOwnerConstruction::Network(p))) => {
            // A lower multiplicity or a different pair can describe
            // exactly this graph. Verify the ester ports as well as
            // their carbon numbering on one common isomorphism.
            let colors = |path: &[String], ports: Vec<&String>| {
                let mut labels = path
                    .iter()
                    .enumerate()
                    .map(|(i, id)| (id.clone(), i + 1))
                    .collect::<std::collections::HashMap<_, _>>();
                for id in ports {
                    labels.insert(id.clone(), path.len() + 1);
                }
                labels
            };
            let reference = crate::chemistry::normalized_benzene_representation(&central.graph)
                .map_err(|m| invalid(&m))?;
            let present = |id: &String| reference.atoms.iter().any(|a| &a.id == id);
            syntax &= p.arms.len() == central.sites.len()
                && p.numbering.iter().all(|id| central.numbering.contains(id))
                && p.arms.iter().all(|a| present(&a.central_oxygen))
                && reference
                    .is_isomorphic_to_with_atom_colors(
                        &reference,
                        &colors(
                            &central.numbering,
                            central.sites.iter().map(|(_, o)| o).collect(),
                        ),
                        &colors(
                            &p.numbering,
                            p.arms.iter().map(|a| &a.central_oxygen).collect(),
                        ),
                    )
                    .map_err(|m| invalid(&m))?;
            let selected = if p.alcohol.compound().is_some_and(|c| c.dioxy_chain()) {
                match super::plan_replacement_ester(&graph) {
                    Ok(Some(physical)) => physical.render(NameKind::Preferred),
                    Ok(None) => p.render(NameKind::Preferred),
                    Err(e) => Err(e),
                }
            } else {
                p.render(NameKind::Preferred)
            };
            (Some(EsterOwnerConstruction::Network(p)), selected)
        }
        Ok(Some(other)) => {
            syntax = false;
            let result = other.render(NameKind::Preferred);
            (Some(other), result)
        }
        Ok(None) => (
            None,
            Err(unresolved(
                "direct network graph requires its full method operation",
            )),
        ),
        Err(e) => (None, Err(e)),
    };
    let available = construction
        .as_ref()
        .is_some_and(|p| p.render(NameKind::Systematic).is_ok());
    let replacement_competes = matches!(&construction, Some(EsterOwnerConstruction::Network(p))
        if p.alcohol.compound().is_some_and(|c| c.dioxy_chain()));
    let designation =
        (syntax && available).then_some(if general || replacement_competes || selected.is_err() {
            D::GeneralSystematic
        } else {
            D::Preferred
        });
    Ok(Some(OwnerSource {
        family: EsterOwnerFamily::Network,
        graph,
        construction,
        designation,
        selected,
        section: SECTION,
    }))
}
