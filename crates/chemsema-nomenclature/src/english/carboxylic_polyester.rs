//! P-65.6.3.3.2.1: one actual acid component, independent monovalent organyls.
use super::super::{
    organic_parser as parser,
    plan::{GroupRole, MappedNamePlan, ParentFamily},
};
use super::ester_assembly::{allocate, fragment};
use super::*;
use std::collections::BTreeMap;

const SECTION: &str = "P-65.6.3.3.2.1/P-14.5/P-16.3/P-12.4";

#[derive(Debug, Clone)]
pub struct EsterSite {
    pub carbon: String,
    pub oxo: String,
    pub oxygen: String,
    pub organyl: SubstituentAttachment,
    pub organyl_atoms: BTreeSet<String>,
}
#[derive(Debug, Clone)]
pub struct CarboxylicPolyesterPlan {
    graph: ChemicalGraphV1,
    acid: MappedNamePlan,
    sites: Vec<EsterSite>,
    numbering: Vec<String>,
    locants_required: bool,
}
impl CarboxylicPolyesterPlan {
    pub fn graph(&self) -> &ChemicalGraphV1 {
        &self.graph
    }
    pub fn acid_parent(&self) -> &MappedNamePlan {
        &self.acid
    }
    pub fn sites(&self) -> &[EsterSite] {
        &self.sites
    }
    pub fn numbering(&self) -> &[String] {
        &self.numbering
    }
    pub fn locants_required(&self) -> bool {
        self.locants_required
    }
    pub(super) fn mapping_decision(&self) -> RuleDecision {
        trace(SECTION, &format!("retained {} original ester C/O/O sites, complete rooted organyl maps and the shared acid-parent numbering", self.sites.len()))
    }
    fn has_acylated_organyl(&self) -> bool {
        self.sites.iter().any(|s| has_acyloxy(&s.organyl))
    }
    pub fn render(&self, kind: NameKind) -> Result<NamingResult, NamingFailure> {
        let acid = self.acid.render()?;
        // P-65.6.3.3.2.1/P-72.2.2.2.1: final anion morphology operates
        // on the selected acid suffix, never on an unanalysed input name.
        let ordinary = acid.name.strip_suffix("ic acid").ok_or_else(|| {
            failure("selected acid suffix has no reviewed carboxylate realization")
        })?;
        // P-65.1.1.2.2 (PDF569–571): these are real unsubstituted
        // straight-chain acid-parent lexical alternatives, permitting ester
        // functionalization only. Never a table of complete ester answers.
        let n = self.acid.numbering().len();
        let retained = if self.acid.parent_family() == ParentFamily::SaturatedCarbonChain
            && self.acid.substituents().is_empty()
            && self.acid.parent_multiple_bonds().is_empty()
            && self.acid.graph().atoms.len() == n + 4
            && self.sites.len() == 2
        {
            match n {
                2 => Some("oxalate"),
                3 => Some("malonate"),
                4 => Some("succinate"),
                5 => Some("glutarate"),
                6 => Some("adipate"),
                _ => None,
            }
        } else {
            None
        };
        let anion = if kind == NameKind::Retained {
            retained
                .ok_or_else(|| {
                    failure("selected acid parent has no reviewed retained ester basis")
                })?
                .to_owned()
        } else {
            format!("{ordinary}ate")
        };
        let mut groups = BTreeMap::<String, Vec<&EsterSite>>::new();
        for site in &self.sites {
            groups
                .entry(super::super::plan::residue_branch_word(&site.organyl)?)
                .or_default()
                .push(site);
        }
        let mut groups = groups.into_iter().collect::<Vec<_>>();
        groups.sort_by(|a, b| {
            super::super::preferred::compare_iupac_alphanumerical_names(&a.0, &b.0)
        });
        let mut words = Vec::new();
        for (word, sites) in groups {
            let mut locants = sites
                .iter()
                .map(|s| site_locant(self.acid.graph(), &self.numbering, &s.carbon))
                .collect::<Result<Vec<_>, _>>()?;
            locants.sort_unstable();
            let label = if self.locants_required {
                format!(
                    "{}-",
                    locants
                        .iter()
                        .map(usize::to_string)
                        .collect::<Vec<_>>()
                        .join(",")
                )
            } else {
                String::new()
            };
            let mut component = organyl_word(&word, &sites[0].organyl, sites.len())?;
            if self.locants_required && sites.len() == 1 && has_acyloxy(&sites[0].organyl) {
                component = enclose(&component);
            }
            words.push(format!("{label}{component}"));
        }
        let mut named = result(
            format!("{} {anion}", words.join(" ")),
            if kind == NameKind::Retained {
                kind
            } else {
                NameKind::Preferred
            },
            SECTION,
        );
        if self.has_acylated_organyl() {
            named.decisions.push(trace("P-65.6.3.3.4.2/P-44.1.1","unique polyacid expresses the most ester suffix sites; terminal monoacids remain mapped acyloxy prefixes"));
        }
        named.decisions.extend(acid.decisions);
        named.decisions.push(self.mapping_decision());
        Ok(named)
    }
}

// P65.6.3.3.4.2: a single acyloxyalkyl component has its own
// locants and enclosure. Only multiplication encloses the whole word.
pub(super) fn has_acyloxy(child: &SubstituentAttachment) -> bool {
    matches!(&child.structure,SubstituentStructure::Hydrocarbyl{branches,..} if branches.iter().any(|a|
        matches!(&a.structure,SubstituentStructure::ChalcogenEther{atomic_number:8,child,..}
            if matches!(child.structure,SubstituentStructure::Acyl{..}))))
}
pub(super) fn written_acyloxyalkyl(
    word: &str,
) -> Result<Option<parser::ParsedCarbonResidueWord>, NamingFailure> {
    // P16.5: an enclosure ending before the final yl belongs to the child.
    if !word.starts_with(|c: char| c.is_ascii_digit())
        || !word.contains("oxy")
        || !word.ends_with("yl")
    {
        return Ok(None);
    }
    let Some(parsed) = parser::parse_carbon_residue_word(word)? else {
        return Ok(None);
    };
    if matches!(&parsed.unit,parser::MononuclearSubstituentAst::Hydrocarbyl{prefixes,order:FreeValenceOrderV1::Single,..}
        if prefixes.iter().any(|p|matches!(p,parser::OrganicPrefixAst::Acyloxy{..})))
    {
        Ok(Some(parsed))
    } else {
        Ok(None)
    }
}

// P-16.3.2/.4/.5: structural substitution and enclosure are separate
// properties. A simple internal/unsaturated root does not require bis/tris.
pub(super) fn organyl_word(
    word: &str,
    child: &SubstituentAttachment,
    count: usize,
) -> Result<String, NamingFailure> {
    if count == 1 && has_acyloxy(child) {
        return Ok(word.into());
    }
    let retained = matches!(
        word,
        "tert-butyl" | "benzyl" | "vinyl" | "allyl" | "isopropyl" | "isopropenyl"
    );
    let compound = !retained
        && matches!(&child.structure,SubstituentStructure::Hydrocarbyl {branches,..}|SubstituentStructure::CarbonRing {branches,..} if !branches.is_empty());
    let multiplier = super::super::alkane::prefix_multiplier(count, compound).ok_or_else(|| {
        failure("organyl multiplicative word exceeds the reviewed numerical grammar")
    })?;
    let enclosed = !retained && (compound || word.chars().any(|c| c.is_ascii_digit()))
        || count > 1 && multiplied_simple_enclosure(word);
    let body = if enclosed { enclose(word) } else { word.into() };
    let hyphen = if count > 1 && word.starts_with("tert-") {
        "-"
    } else {
        ""
    };
    Ok(format!("{multiplier}{hyphen}{body}"))
}

// P-65.1.2.2/P-65.6.3.3.2.1: an external carboxyl carbon uses its
// real numbered carrier; an incorporated endpoint uses its own locant.
fn site_locant(
    g: &ChemicalGraphV1,
    numbering: &[String],
    carbon: &str,
) -> Result<usize, NamingFailure> {
    numbering
        .iter()
        .position(|a| a == carbon)
        .or_else(|| {
            g.bonds
                .iter()
                .filter(|b| b.atoms.iter().any(|a| a == carbon))
                .find_map(|b| numbering.iter().position(|a| b.atoms.contains(a)))
        })
        .map(|i| i + 1)
        .ok_or_else(|| failure("ester suffix carbon is outside the selected acid-parent map"))
}

pub fn plan_carboxylic_polyester(
    g: &ChemicalGraphV1,
) -> Result<Option<CarboxylicPolyesterPlan>, NamingFailure> {
    if !closed(g) {
        return Ok(None);
    }
    let facts = crate::chemistry::functional_occurrences(g).map_err(|m| invalid(&m))?;
    let Some(partition) = super::ester_assembly::EsterComponents::from_facts(g, &facts)? else {
        return Ok(None);
    };
    // P44.1.1/P65.6.3.3.4.2: a unique polyacid can express more
    // principal ester groups than any of the independently attached monoacids.
    // Competing polyacids require their own multiplicative/method comparison.
    if !partition.independent_acid_alcohol_tree() {
        return Ok(None);
    }
    let ports = partition.polyacid_ports();
    if ports.len() != 1 {
        return Ok(None);
    }
    let (&principal, main) = ports.first_key_value().unwrap();
    let alcohols = main
        .iter()
        .map(|s| s.alcohol_component)
        .collect::<BTreeSet<_>>();
    if alcohols.len() != main.len()
        || partition
            .sites
            .iter()
            .any(|s| !alcohols.contains(&s.alcohol_component))
    {
        return Ok(None);
    }
    let sites = main
        .iter()
        .map(|s| (&s.carbon, &s.oxo, &s.oxygen, &s.organyl))
        .collect::<Vec<_>>();
    if sites.len() < 2
        || super::super::plan::principal_functional_class(g, &facts) != Some("esters")
    {
        return Ok(None);
    }
    super::super::plan::check_mapped_atom_budget(g.atoms.len())?;
    // P-41/P-65.6.3.3.4: a senior acid/class or another acid component
    // cannot disappear when alcohol-side fragments are cut off.
    if !super::super::acyl_class_plan::acyl_class_occurrences(g)?.is_empty() {
        return Ok(None);
    }
    let carbons = sites
        .iter()
        .map(|(c, _, _, _)| (*c).clone())
        .collect::<BTreeSet<_>>();
    if carbons.len() != sites.len() {
        return Ok(None);
    }
    let all = g
        .atoms
        .iter()
        .map(|a| a.id.clone())
        .collect::<BTreeSet<_>>();
    let mut removed = BTreeSet::new();
    let mut mapped = Vec::new();
    for (carbon, oxo, oxygen, organyl) in sites {
        let atoms = super::super::rooted_residue::component(g, organyl, oxygen, &all);
        if !atoms.is_disjoint(&carbons) || !atoms.is_disjoint(&removed) || atoms.contains(oxo) {
            return Ok(None);
        }
        let Some(child) =
            super::super::rooted_residue::carbon_child(g, oxygen, organyl, &atoms, 0)?
        else {
            return Ok(None);
        };
        if !matches!(
            child.structure,
            SubstituentStructure::Hydrocarbyl {
                order: FreeValenceOrderV1::Single,
                ..
            } | SubstituentStructure::Phenyl { .. }
                | SubstituentStructure::CarbonRing { .. }
        ) {
            return Ok(None);
        }
        removed.extend(atoms.iter().cloned());
        mapped.push(EsterSite {
            carbon: carbon.clone(),
            oxo: oxo.clone(),
            oxygen: oxygen.clone(),
            organyl: child,
            organyl_atoms: atoms,
        });
    }
    let acid_graph = partition.acid_reference(g, principal)?;
    // Retain each removed ester in an actual, independently rooted organyl.
    if removed.len() + acid_graph.atoms.len() != g.atoms.len() {
        return Ok(None);
    }
    let Some(parent) = super::super::plan::plan_organic_graph(&acid_graph)? else {
        return Ok(None);
    };
    let Some(acid) = parent.structure else {
        return Ok(None);
    };
    let actual = acid
        .groups()
        .iter()
        .filter(|a| a.role == GroupRole::PrincipalAcid)
        .filter_map(|a| match &a.occurrence {
            crate::chemistry::FunctionalOccurrence::Carboxyl { carbon, .. } => Some(carbon.clone()),
            _ => None,
        })
        .collect::<BTreeSet<_>>();
    if actual != carbons {
        return Ok(None);
    }
    let selected = acid
        .numbering()
        .iter()
        .map(|a| a.atom.clone())
        .collect::<Vec<_>>();
    let mut numberings = Vec::new();
    // P-65.1.2.3/P-14.4: only already equivalent acid numberings are
    // eligible for the final organyl-locant criterion. This operation cannot
    // override acid suffix, unsaturation or acid-prefix priorities.
    if matches!(
        acid.parent_family(),
        ParentFamily::SaturatedCarbonRing
            | ParentFamily::BenzeneParent
            | ParentFamily::BenzoicParent
    ) {
        for reverse in [false, true] {
            let mut order = selected.clone();
            if reverse {
                order.reverse();
            }
            for _ in 0..order.len() {
                numberings.push(order.clone());
                order.rotate_left(1);
            }
        }
    } else {
        numberings.push(selected.clone());
        numberings.push(selected.iter().rev().cloned().collect());
    }
    numberings.retain(|n| {
        super::super::rooted_residue::numbered_graph_equivalent(&acid_graph, &selected, n)
    });
    let mut citation = mapped
        .iter()
        .map(|s| super::super::plan::residue_branch_word(&s.organyl))
        .collect::<Result<Vec<_>, _>>()?;
    citation.sort_by(|a, b| super::super::preferred::compare_iupac_alphanumerical_names(a, b));
    citation.dedup();
    let key = |n: &[String]| -> Result<Vec<Vec<usize>>, NamingFailure> {
        citation
            .iter()
            .map(|w| {
                let mut ls = Vec::new();
                for s in &mapped {
                    if super::super::plan::residue_branch_word(&s.organyl)? == *w {
                        ls.push(site_locant(&acid_graph, n, &s.carbon)?);
                    }
                }
                ls.sort_unstable();
                Ok(ls)
            })
            .collect()
    };
    let mut keyed = numberings
        .into_iter()
        .map(|n| Ok((key(&n)?, n)))
        .collect::<Result<Vec<_>, NamingFailure>>()?;
    keyed.sort_by(|a, b| a.0.cmp(&b.0));
    let (best_key, numbering) = keyed
        .first()
        .ok_or_else(|| failure("acid parent omitted its selected numbering"))?
        .clone();
    for (_, other) in keyed.iter().filter(|(k, _)| *k == best_key) {
        if !super::super::rooted_residue::numbered_graph_equivalent(g, &numbering, other) {
            return Err(NamingFailure::Unresolved {
                message: "acid and organyl locant criteria leave nonequivalent complete numberings"
                    .into(),
                rule_area: SECTION.into(),
                causes: vec![],
            });
        }
    }
    let fragments = mapped
        .iter()
        .map(|s| fragment(g, &s.organyl_atoms, &s.organyl.attachment_atom))
        .collect::<Vec<_>>();
    let bindings = mapped
        .iter()
        .enumerate()
        .map(|(i, _)| (i, None))
        .collect::<Vec<_>>();
    let positions = mapped
        .iter()
        .map(|s| site_locant(&acid_graph, &numbering, &s.carbon))
        .collect::<Result<Vec<_>, _>>()?;
    let suffix = mapped
        .iter()
        .map(|s| (s.carbon.clone(), s.oxo.clone(), s.oxygen.clone()))
        .collect::<Vec<_>>();
    let (_, ambiguous) = allocate(&acid_graph, &suffix, &positions, &fragments, &bindings)?;
    Ok(Some(CarboxylicPolyesterPlan {
        graph: g.clone(),
        acid,
        sites: mapped,
        numbering,
        locants_required: ambiguous,
    }))
}

pub(super) fn analyze_source(name: &str) -> Result<Option<OwnerSource>, NamingFailure> {
    let Some((organyls, anion)) = name.rsplit_once(' ') else {
        return Ok(None);
    };
    let Some(stem) = anion.strip_suffix("ate") else {
        return Ok(None);
    };
    let Some(acid) = parser::parse_organic_name(&format!("{stem}ic acid"))? else {
        return Ok(None);
    };
    let Some(parser::OrganicPrincipalGroupAtoms::Polyacid { sites }) = &acid.principal_group else {
        return Ok(None);
    };
    if sites.len() < 2 {
        return Ok(None);
    }
    let written = acid
        .graph
        .atoms
        .iter()
        .take(acid.ast.carbons)
        .map(|a| a.id.clone())
        .collect::<Vec<_>>();
    let positions = sites
        .iter()
        .map(|s| site_locant(&acid.graph, &written, &s.0))
        .collect::<Result<Vec<_>, _>>()?;
    let mut parts = Vec::new();
    let mut depth = 0isize;
    let mut start = 0;
    for (i, c) in organyls.char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            ' ' if depth == 0 => {
                parts.push(&organyls[start..i]);
                start = i + 1;
            }
            _ => (),
        }
    }
    parts.push(&organyls[start..]);
    let mut fragments = Vec::new();
    let mut bindings = Vec::new();
    let mut words = Vec::new();
    let retained = super::super::general::retained_acid_designation(&format!("{stem}ic acid"));
    let mut syntax =
        !acid.ast.unqualified_syntax && !parser::retained_amino_ast_preference_pending(&acid.ast);
    let mut general = acid.ast.general_form;
    let mut explicit = false;
    let mut all_explicit = true;
    for part in parts {
        if let Some(parsed) = written_acyloxyalkyl(part)? {
            all_explicit = false;
            syntax &= parsed.syntax_qualified;
            general |= parsed.general_form;
            bindings.push((fragments.len(), None));
            fragments.push(parser::carbon_child_ast_graph(&parsed.unit)?);
            words.push(part.to_owned());
            continue;
        }
        let (labels, word) = if part.starts_with(|c: char| c.is_ascii_digit()) {
            let Some((labels, word)) = part.split_once('-') else {
                return Ok(None);
            };
            let parsed = labels
                .split(',')
                .map(|s| s.parse::<usize>().map(|n| (s, n)))
                .collect::<Result<Vec<_>, _>>()
                .map_err(|_| invalid("invalid ester organyl locants"))?;
            syntax &= parsed.iter().all(|(s, n)| ordinary_locant_spelling(s, *n));
            explicit = true;
            // P-14.3.3: a locant set is written in nondecreasing order,
            // even though permutation of its entries preserves connectivity.
            syntax &= parsed.windows(2).all(|p| p[0].1 <= p[1].1);
            (
                Some(parsed.into_iter().map(|(_, n)| n).collect::<Vec<_>>()),
                word,
            )
        } else {
            all_explicit = false;
            (None, part)
        };
        let Some((tail, count, unit, word, qualified, child_general)) =
            parser::carbon_branch_token(word, false, false)?
        else {
            return Ok(None);
        };
        if !tail.is_empty() {
            return Ok(None);
        }
        if count > sites.len() || labels.as_ref().is_some_and(|l| l.len() != count) {
            return Err(invalid(
                "ester organyl multiplicity and locants disagree with acid suffix count",
            ));
        }
        let (g, root) = parser::carbon_child_ast_graph(&unit)?;
        let id = fragments.len();
        fragments.push((g, root));
        for i in 0..count {
            bindings.push((id, labels.as_ref().map(|ls| ls[i])));
        }
        syntax &= qualified;
        general |= child_general;
        words.push(word);
    }
    if bindings.len() != sites.len() {
        return Ok(None);
    }
    syntax &= super::ester_assembly::distinct_written_groups(&fragments)?;
    syntax &= words
        .windows(2)
        .all(|p| super::super::preferred::compare_iupac_alphanumerical_names(&p[0], &p[1]).is_lt());
    let (graph, ambiguous) = allocate(&acid.graph, sites, &positions, &fragments, &bindings)?;
    if ambiguous {
        return Err(NamingFailure::Ambiguous {
            message:
                "ester source omits locants that distinguish nonisomorphic organyl allocations"
                    .into(),
        });
    }
    let construction =
        plan_carboxylic_polyester(&graph)?.map(EsterOwnerConstruction::CarboxylicPolyester);
    if let Some(EsterOwnerConstruction::CarboxylicPolyester(plan)) = &construction {
        // P-14.3/P-65.6.3.3.2.1: only written organyl positions claim
        // the full ester numbering. Without them the acid map plus unique
        // structural allocation is the proof; no preferred-string roundtrip.
        let written_sites = sites.iter().map(|site| &site.0).collect::<BTreeSet<_>>();
        syntax &= plan
            .sites
            .iter()
            .map(|site| &site.carbon)
            .collect::<BTreeSet<_>>()
            == written_sites;
        syntax &= if explicit {
            super::super::rooted_residue::numbered_graph_equivalent(
                &graph,
                &written,
                &plan.numbering,
            )
        } else {
            let selected = plan
                .acid
                .numbering()
                .iter()
                .map(|n| n.atom.clone())
                .collect::<Vec<_>>();
            super::super::rooted_residue::numbered_graph_equivalent(
                &acid.graph,
                &written,
                &selected,
            )
        };
        // P-14.3.4: redundant organyl positions are not PIN writing.
        syntax &= explicit == plan.locants_required;
        // P-14.3.3: once essential organyl locants are cited, retain
        // the complete positions of every organyl structural unit.
        syntax &= !explicit || all_explicit;
    }
    let selected = construction
        .as_ref()
        .ok_or_else(|| {
            failure("direct polyester graph requires a further parent/component operation")
        })
        .and_then(|p| p.render(NameKind::Preferred));
    let designation = (syntax && selected.is_ok()).then_some(match (general, retained.is_some()) {
        (true, true) => D::RetainedGeneral,
        (false, true) => D::RetainedPreferred,
        (true, false) => D::GeneralSystematic,
        (false, false) => D::Preferred,
    });
    Ok(Some(OwnerSource {
        family: EsterOwnerFamily::CarboxylicPolyester,
        graph,
        construction,
        designation,
        selected,
        section: SECTION,
    }))
}
