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
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Selection {
    SingleAcid,
    CompetingDiacid(&'static str),
    AlcoholParent,
    Bridge(&'static str),
    AlcoholFinalist,
    ChainAcid(&'static str),
    BenzoatePrefixes,
    BenzoateFinalist,
}
#[derive(Debug, Clone)]
pub struct CarboxylicPolyesterPlan {
    graph: ChemicalGraphV1,
    acid: MappedNamePlan,
    sites: Vec<EsterSite>,
    numbering: Vec<String>,
    locants_required: bool,
    selection: Selection,
    // Only a complete P-100 deferred pair may offer a second General
    // source map. Keep the original acid carbon and numbered path.
    general_alternative: Option<(String,Vec<String>)>,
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
        trace(
            SECTION,
            &format!(
                "retained {} original ester C/O/O sites, complete rooted organyl maps and the shared acid-parent numbering",
                self.sites.len()
            ),
        )
    }
    fn has_ester_bearing_organyl(&self) -> bool {
        self.sites.iter().any(|s| ester_bearing_organyl(&s.organyl))
    }
    fn issue(&self)->Option<NamingFailure> {
        super::super::general::select_preferred_issue(
            self.acid.preferred_issue().into_iter().chain(self.sites.iter()
                .filter_map(|s|super::super::plan::substituent_preferred_issue(&s.organyl))))
    }
    pub fn render(&self, kind: NameKind) -> Result<NamingResult, NamingFailure> {
        let issue=self.issue();
        if let Some(e)=&issue {
            // Only a verified General parent can survive a deferred
            // edition choice. A missing rule still blocks this operation.
            let scope=super::super::general::preferred_name_domain_issue(
                super::super::general::PreferredNameDomain::NaturalProductWithoutSelectedPin);
            if kind==NameKind::Preferred || !matches!(self.selection,Selection::ChainAcid(_))
                || scope.as_ref()!=Some(e) {return Err(e.clone());}
        }
        let acid=if issue.is_some(){self.acid.render_general_amino_parent()?}else{self.acid.render()?};
        // P-65.6.3.3.2.1/P-72.2.2.2.1: final anion morphology operates
        // on the selected acid suffix, never on an unanalysed input name.
        let amino=super::super::plan::amido_prefix::retained_amino_carboxylate(&self.acid)?;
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
        let anion = if let Some((word,_))=amino {
            word
        } else if kind == NameKind::Retained {
            retained
                .ok_or_else(|| {
                    failure("selected acid parent has no reviewed retained ester basis")
                })?
                .to_owned()
        } else {
            let stem = acid.name.strip_suffix("ic acid").ok_or_else(|| {
                failure("selected acid suffix has no reviewed carboxylate realization")
            })?;
            format!("{stem}ate")
        };
        let mut groups = BTreeMap::<String, Vec<&EsterSite>>::new();
        for site in &self.sites {
            groups
                .entry(super::replacement::terminal_word(&site.organyl)?)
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
            let mut component = if self.sites.len() == 1 {
                word
            } else {
                organyl_word(&word, &sites[0].organyl, sites.len())?
            };
            if self.locants_required && sites.len() == 1 && ester_bearing_organyl(&sites[0].organyl)
            {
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
        if let Some(e)=issue {
            named.kind=NameKind::Systematic;
            named.warnings.push(format!("P-100/P-103: amino-acid component has no selected overall PIN: {e:?}"));
        }
        if let Selection::Bridge(rule) = self.selection {
            named.decisions.push(trace(rule,"selected the alcohol chain by length and, if tied, mapped prefix counts and locants"));
        } else if self.selection == Selection::AlcoholParent {
            named.decisions.push(trace("P-65.6.3.3.4.2/P-44.1.2.2/P-44.3.2","compared actual alcohol attachments on the ring and its linear arms, keeping the other acid as an acyloxy prefix"));
        } else if self.selection == Selection::AlcoholFinalist {
            named.decisions.push(trace("P-65.6.3.3.4.2/P-44.3.2/P-45.2/P-45.5", "equal prefix counts, locants and citation-order locants on competing chains; compared both complete organyl and anion choices"));
        } else if self.general_alternative.is_some() {
            named.decisions.push(trace("P-65.6.3.3.4.2/P-100/P-103","kept both complete ester cuts as General alternatives without assigning a PIN"));
        } else if let Selection::ChainAcid(rule) = self.selection {
            named.decisions.push(trace(&format!("P-65.6.3.3.4.2/{rule}"),"compared single acid cuts with the other ester retained as a complete prefix"));
        } else if self.sites.len() == 1 {
            named.decisions.push(trace("P-65.6.3.3.4.2/P-65.6.3.3.2.2.2/P-45.2.1/P-45.2.2/P-45.2.3","compared benzoic acid parents by prefix count, locant set and citation-order locants"));
        } else if self.selection == Selection::CompetingDiacid("P-52.2.8") {
            named.decisions.push(trace(
                "P-65.6.3.3.4.2/P-44.1.2.2/P-52.2.8",
                "two mapped carboxyl sites per carbon parent; ring preferred over chain",
            ));
        } else if self.selection == Selection::CompetingDiacid("P-51.3.2.1/P-45.5") {
            named.decisions.push(trace("P-65.6.3.3.4.2/P-51.3.2.1/P-45.5","no unique multiplication of two or more equivalent acids; compared all distinct single-acid constructions with intact acyloxy groups"));
        } else if self.selection == Selection::CompetingDiacid("P-45.5") {
            named.decisions.push(trace("P-65.6.3.3.4.2/P-51.3.1/P-51.3.3/P-45.5","inequivalent linking arms or acid attachments preclude multiplication; compared both complete names after tied parent and prefix criteria"));
        } else if let Selection::CompetingDiacid(rule) = self.selection {
            named.decisions.push(trace(&format!("P-65.6.3.3.4.2/P-65.6.3.3.2.1/{rule}"),
                "compared mapped acid parents by applicable skeleton, unsaturation, suffix or prefix criteria; retained both terminal alcohols"));
        } else if self.has_ester_bearing_organyl() {
            named.decisions.push(trace("P-65.6.3.3.4.2/P-44.1.1","unique polyacid expresses the most ester suffix sites; retained complete ester-bearing organyl groups on the selected acid"));
        }
        if self.selection == Selection::BenzoateFinalist {
            named.decisions.push(trace("P-45.5","compared both complete ester names after tied prefix numbers and locants in a standard-valence domain"));
        }
        if self
            .sites
            .iter()
            .any(|s| super::replacement::polyether(&s.organyl))
        {
            named.decisions.push(trace("P-51.4.1/P-29.3.2", "numbered the terminal polyether independently of the acid suffix and before its free valence"));
        }
        named.decisions.extend(acid.decisions);
        named.decisions.push(self.mapping_decision());
        Ok(named)
    }
}

// P65.6.3.3.4.2: a single acyloxyalkyl component has its own
// locants and enclosure. Only multiplication encloses the whole word.
pub(super) fn has_acyloxy(child: &SubstituentAttachment) -> bool {
    matches!(&child.structure,SubstituentStructure::Hydrocarbyl{branches,..} | SubstituentStructure::CarbonRing{branches,..} if branches.iter().any(|a|
        matches!(&a.structure,SubstituentStructure::ChalcogenEther{atomic_number:8,child,..}
            if matches!(child.structure,SubstituentStructure::Acyl{..}))))
}
// P-65.6.3.2.3: the same ester C/O/O may be exterior
// (alkoxycarbonyl) or incorporated (coincident oxo and alkoxy).
pub(super) fn ester_bearing_organyl(child: &SubstituentAttachment) -> bool {
    use SubstituentStructure as S;
    let (S::CarbonRing { branches, .. } | S::Hydrocarbyl { branches, .. }) = &child.structure
    else {
        return false;
    };
    branches.iter().any(|b| {
        matches!(&b.structure, S::ChalcogenEther { atomic_number: 8, child, .. }
                if matches!(child.structure, S::Acyl { .. }) || ester_bearing_organyl(child))
            || matches!(b.structure, S::Alkoxycarbonyl { .. })
            || matches!(b.structure, S::Oxo { .. })
                && branches.iter().any(|a| {
                    a.parent_atom == b.parent_atom
                        && matches!(
                            a.structure,
                            S::ChalcogenEther {
                                atomic_number: 8,
                                ..
                            } | S::Alkoxy { .. }
                        )
                })
    })
}
fn written_ester_unit(unit: &parser::MononuclearSubstituentAst) -> bool {
    use parser::{MononuclearSubstituentAst as Unit, OrganicPrefixAst as P};
    let (Unit::Hydrocarbyl {
        prefixes,
        order: FreeValenceOrderV1::Single,
        ..
    }
    | Unit::CarbonRing { prefixes, .. }) = unit
    else {
        return false;
    };
    // An acyloxy on the next carbon chain is still inside the
    // same organyl. Follow only oxygen-linked residues, as in the plan.
    prefixes.iter().any(|p|matches!(p,P::ChalcogenEther{atomic_number:8,unit,..} if written_ester_unit(unit))
        || matches!(p,P::Acyloxy{..}|P::Alkoxycarbonyl{..}) ||
        matches!(p,P::Oxo{locant} if prefixes.iter().any(|a|matches!(a,P::Alkoxy{locant:l,..}|P::ChalcogenEther{locant:l,atomic_number:8,..} if locant==l))))
}
pub(super) fn written_ester_organyl(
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
    if written_ester_unit(&parsed.unit) {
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
    if count == 1 && ester_bearing_organyl(child) {
        return Ok(word.into());
    }
    let retained = matches!(
        word,
        "tert-butyl" | "benzyl" | "vinyl" | "allyl" | "isopropyl" | "isopropenyl"
    );
    let compound = !retained
        && !super::replacement::polyether(child)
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
pub(super) fn site_locant(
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
    Ok(match select_carboxylic(g)? {
        Some(EsterOwnerConstruction::CarboxylicPolyester(p)) => Some(p),
        _ => None,
    })
}
pub(crate) fn select_carboxylic(
    g: &ChemicalGraphV1,
) -> Result<Option<EsterOwnerConstruction>, NamingFailure> {
    if let Some(plan) = super::hydropyridine::select(g)? {
        return Ok(Some(EsterOwnerConstruction::Hydropyridine(plan)));
    }
    if !closed(g) {
        return Ok(None);
    }
    let facts = crate::chemistry::functional_occurrences(g).map_err(|m| invalid(&m))?;
    let Some(partition) = super::ester_assembly::EsterComponents::from_facts(g, &facts)? else {
        return Ok(None);
    };
    if let Some(plan) = super::dioyl_bridge::select(g, &partition, &facts)? {
        return Ok(Some(plan));
    }
    if let [a, b] = partition.sites.as_slice() {
        if a.acid_component == b.acid_component
            && (g.atoms.len() + 1..=g.atoms.len() + 3).contains(&g.bonds.len())
        {
            let normalized =
                crate::chemistry::normalized_benzene_representation(g).map_err(|m| invalid(&m))?;
            if let Some(bridge) = super::multiplied_benzoate::classify(&normalized, &partition)? {
                super::super::plan::check_mapped_atom_budget(g.atoms.len())?;
                if bridge.symmetric() {
                    return Ok(Some(EsterOwnerConstruction::MultipliedBenzoate(
                        super::multiplied_benzoate::multiplied(g, bridge),
                    )));
                }
                return Ok(competing_acids(g, &partition, &facts)?
                    .map(EsterOwnerConstruction::CarboxylicPolyester));
            }
        }
    }
    Ok(simple_carboxylic(g, partition, &facts)?.map(EsterOwnerConstruction::CarboxylicPolyester))
}
fn simple_carboxylic(
    g: &ChemicalGraphV1,
    partition: super::ester_assembly::EsterComponents,
    facts: &[crate::chemistry::FunctionalOccurrence],
) -> Result<Option<CarboxylicPolyesterPlan>, NamingFailure> {
    // P44.1.1/P65.6.3.3.4.2: a unique polyacid can express more
    // principal ester groups than any of the independently attached monoacids.
    // Competing polyacids require their own multiplicative/method comparison.
    // An acid bearing an acyloxy prefix owns both acid and alcohol
    // roles at the junction. It is outside the disjoint star domain.
    if let [a, b] = partition.sites.as_slice() {
        if partition.components.len() == 3
            && a.acid_component != b.acid_component
            && a.alcohol_component != b.alcohol_component
            && (a.acid_component == b.alcohol_component || b.acid_component == a.alcohol_component)
        {
            return competing_acids(g, &partition, facts);
        }
    }
    if let Some(choice) = partition.senior_alcohol_site(g)? {
        if super::super::plan::principal_functional_class(g, facts) != Some("esters")
            || !super::super::acyl_class_plan::acyl_class_occurrences(g)?.is_empty()
        {
            return Ok(None);
        }
        super::super::plan::check_mapped_atom_budget(g.atoms.len())?;
        use super::ester_assembly::{preferred_finalist, AlcoholChoice, EsterCut};
        let candidate = |site: &EsterCut,
                         selection|
         -> Result<Option<CarboxylicPolyesterPlan>, NamingFailure> {
            let acid_graph = partition.acid_reference(g, site.acid_component)?;
            let Some(acid) =
                super::super::plan::plan_organic_graph(&acid_graph)?.and_then(|p| p.structure)
            else {
                return Ok(None);
            };
            if !acid.groups().iter().any(|a|a.role==GroupRole::PrincipalAcid&&matches!(&a.occurrence,crate::chemistry::FunctionalOccurrence::Carboxyl{carbon,..}if carbon==&site.carbon)){return Ok(None);}
            let all = g.atoms.iter().map(|a| a.id.clone()).collect();
            let ids = super::super::rooted_residue::component(g, &site.organyl, &site.oxygen, &all);
            if ids.len() + acid_graph.atoms.len() != g.atoms.len() {
                return Ok(None);
            }
            single_site(g, g, acid, site, ids, selection)
        };
        return match choice {
            AlcoholChoice::AcrossBridge(site,rule) => candidate(site, Selection::Bridge(rule)),
            AlcoholChoice::Selected(site) => candidate(site, Selection::AlcoholParent),
            AlcoholChoice::Finalists(a, b) => {
                let complete = |site| {
                    candidate(site, Selection::AlcoholFinalist)?.ok_or_else(|| {
                        NamingFailure::Unresolved {
                            message: "one alcohol attachment lacks a complete candidate".into(),
                            rule_area: "P-65.6.3.3.4.2/P-45.5".into(),
                            causes: vec![],
                        }
                    })
                };
                // P45.2.3 requires the complete nested ether or ring prefix
                // in citation order. The two cut arms alone cannot supply it.
                let (mut left, mut right) = (complete(a)?, complete(b)?);
                let cited = |p: &CarboxylicPolyesterPlan| -> Result<Vec<usize>, NamingFailure> {
                    let SubstituentStructure::Hydrocarbyl {
                        atoms, branches, ..
                    } = &p.sites[0].organyl.structure
                    else {
                        return Err(invalid("alcohol finalist lacks a mapped chain"));
                    };
                    let prefixes = crate::english::rooted_residue::path_prefixes(atoms, branches)?;
                    Ok(crate::english::plan::carbon_attachments_numbering_key(&[], &prefixes).2)
                };
                match cited(&left)?.cmp(&cited(&right)?) {
                    std::cmp::Ordering::Less => {
                        left.selection = Selection::Bridge("P-65.6.3.3.4.2/P-45.2.3");
                        return Ok(Some(left));
                    }
                    std::cmp::Ordering::Greater => {
                        right.selection = Selection::Bridge("P-65.6.3.3.4.2/P-45.2.3");
                        return Ok(Some(right));
                    }
                    std::cmp::Ordering::Equal => {}
                }
                preferred_finalist(g, left, right, |p| {
                    p.render(NameKind::Preferred)
                })
                .map(Some)
            }
        };
    }
    use super::ester_assembly::DiacidChoice;
    let ports = partition.polyacid_ports();
    match partition.senior_diacid(g)? {
        Some(DiacidChoice::Selected(index, rule)) => {
            map_polyacid(g, &partition, facts, index, Some(rule))
        }
        Some(DiacidChoice::Finalists(a, b)) => compare_diacid_finalists(g, &partition, facts, a, b),
        None if ports.len() == 1 => map_polyacid(
            g,
            &partition,
            facts,
            *ports.first_key_value().unwrap().0,
            None,
        ),
        None => Ok(None),
    }
}

// P45.5 compares complete names only after both constructions
// survive. Never silently drop the missing candidate.
pub(super) fn compare_diacid_finalists(
    g: &ChemicalGraphV1,
    partition: &super::ester_assembly::EsterComponents,
    facts: &[crate::chemistry::FunctionalOccurrence],
    a: usize,
    b: usize,
) -> Result<Option<CarboxylicPolyesterPlan>, NamingFailure> {
    let build = |index| {
        map_polyacid(g, partition, facts, index, Some("P-45.5"))?.ok_or_else(|| {
            NamingFailure::Unresolved {
                message: "a tied diacid lacks a complete substituted organyl construction".into(),
                rule_area: "P-45.5".into(),
                causes: vec![],
            }
        })
    };
    super::ester_assembly::preferred_finalist(g, build(a)?, build(b)?, |p| {
        p.render(NameKind::Preferred)
    })
    .map(Some)
}

pub(super) fn map_polyacid(
    g: &ChemicalGraphV1,
    partition: &super::ester_assembly::EsterComponents,
    facts: &[crate::chemistry::FunctionalOccurrence],
    principal: usize,
    competing: Option<&'static str>,
) -> Result<Option<CarboxylicPolyesterPlan>, NamingFailure> {
    let ports = partition.polyacid_ports();
    let main = &ports[&principal];
    let alcohols = main
        .iter()
        .map(|s| s.alcohol_component)
        .collect::<BTreeSet<_>>();
    if alcohols.len() != main.len() {
        return Ok(None);
    }
    let direct = partition.independent_acid_alcohol_tree()
        && partition
            .sites
            .iter()
            .all(|s| alcohols.contains(&s.alcohol_component));
    if !direct && competing.is_none() {
        if !partition.terminal_ester_branches(principal, &alcohols) {
            return Ok(None);
        }
        // P-51.4.1: each arm has at most one hydroxy-acid junction.
        // Any path has at most two ester cuts beyond the two principal
        // ports, even when the principal acid has more branches.
        if !partition.simple_carbon_components(g, None)?
            || g.atoms.iter().any(|a| a.atomic_number == 7)
        {
            return Ok(None);
        }
    }
    let sites = main
        .iter()
        .map(|s| (&s.carbon, &s.oxo, &s.oxygen, &s.organyl))
        .collect::<Vec<_>>();
    if sites.len() < 2 || super::super::plan::principal_functional_class(g, facts) != Some("esters")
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
        .map(|s| super::replacement::terminal_word(&s.organyl))
        .collect::<Result<Vec<_>, _>>()?;
    citation.sort_by(|a, b| super::super::preferred::compare_iupac_alphanumerical_names(a, b));
    citation.dedup();
    let key = |n: &[String]| -> Result<Vec<Vec<usize>>, NamingFailure> {
        citation
            .iter()
            .map(|w| {
                let mut ls = Vec::new();
                for s in &mapped {
                    if super::replacement::terminal_word(&s.organyl)? == *w {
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
        general_alternative: None,
        selection: if let Some(rule) = competing {
            Selection::CompetingDiacid(rule)
        } else {
            Selection::SingleAcid
        },
    }))
}

// P-44.1.1/P-45.2.1/P-65.6.3.3.4.2. Compare a pair of monoacid
// parents with equal suffix count within the same family.
// Each candidate cuts just its own C-O bond. Hydrolysing both would
// erase the ester prefix that decides parent seniority.
fn competing_acids(
    original: &ChemicalGraphV1,
    parts: &super::ester_assembly::EsterComponents,
    facts: &[crate::chemistry::FunctionalOccurrence],
) -> Result<Option<CarboxylicPolyesterPlan>, NamingFailure> {
    super::super::plan::check_mapped_atom_budget(original.atoms.len())?;
    let g =
        &crate::chemistry::normalized_benzene_representation(original).map_err(|m| invalid(&m))?;
    let chain = g.bonds.len()+1==g.atoms.len();
    // Establish the same retained parent domain on BOTH sides before
    // attempting either private acid. An arbitrary aromatic atom is insufficient.
    for site in parts.sites.iter().filter(|_| !chain) {
        let Some((root, _)) = adjacent(g, &site.carbon)
            .into_iter()
            .find(|(a, k)| a.atomic_number == 6 && *k == BondKind::Single)
        else {
            return Ok(None);
        };
        let mut ring = BTreeSet::new();
        let mut stack = vec![&root.id];
        while let Some(id) = stack.pop() {
            if !ring.insert(id.clone()) {
                continue;
            }
            if ring.len() > 6 {
                return Ok(None);
            }
            stack.extend(
                adjacent(g, id)
                    .into_iter()
                    .filter(|(a, k)| a.atomic_number == 6 && *k == BondKind::Aromatic)
                    .map(|(a, _)| &a.id),
            );
        }
        if super::super::plan::benzene_cycle(g, &ring, &root.id).is_none() {
            return Ok(None);
        }
    }
    if super::super::plan::principal_functional_class(g, facts) != Some("esters")
        || !super::super::acyl_class_plan::acyl_class_occurrences(g)?.is_empty()
    {
        return Ok(None);
    }

    let all = g
        .atoms
        .iter()
        .map(|a| a.id.clone())
        .collect::<BTreeSet<_>>();
    let mut candidates = Vec::new();
    for site in &parts.sites {
        let ids = super::super::rooted_residue::component(g, &site.organyl, &site.oxygen, &all);
        if ids.contains(&site.carbon) {
            return Ok(None);
        }
        let keep = all.difference(&ids).cloned().collect();
        let (mut acid_graph, _) = fragment(g, &keep, &site.carbon);
        acid_graph.assumptions.clear();
        acid_graph
            .atoms
            .iter_mut()
            .find(|a| a.id == site.oxygen)
            .ok_or_else(|| invalid("missing ester oxygen"))?
            .implicit_hydrogens = 1;
        crate::engine::validate_public_graph_semantics(&acid_graph)?;
        let Some(acid) =
            super::super::plan::plan_organic_graph(&acid_graph)?.and_then(|p| p.structure)
        else {
            return Ok(None);
        };
        if (!chain&&acid.parent_family()!=ParentFamily::BenzoicParent) || !acid.groups().iter().any(|a|a.role==GroupRole::PrincipalAcid
            && matches!(&a.occurrence,crate::chemistry::FunctionalOccurrence::Carboxyl{carbon,..} if carbon==&site.carbon)){return Ok(None);}
        // P45.2.1-.3: count, sorted locants, then locants in citation
        // order. Only a remaining tie can reach P-45.5.
        let (locants, cited) = acid.prefix_locant_key();
        candidates.push((
            (std::cmp::Reverse(locants.len()), locants, cited),
            acid,
            site,
            ids,
        ));
    }
    if chain {
        use super::ester_assembly::{AcidParentCandidate,rank_acid_parents,acid_parent_section};
        let mut parents=Vec::new();
        for (i,(_,acid,site,_)) in candidates.iter().enumerate() {
            let Some(candidate)=AcidParentCandidate::monoacid_chain(i,acid,&site.carbon) else{return Ok(None)};
            parents.push(candidate);
        }
        let outcome=rank_acid_parents(&parents,true)?;
        if let [winner]=outcome.winners.as_slice() {
            let rule=acid_parent_section(outcome.steps.last().ok_or_else(||invalid("missing monoacid criterion"))?)?;
            let (_,acid,site,ids)=candidates.swap_remove(winner.component);
            return single_site(original,g,acid,site,ids,Selection::ChainAcid(rule));
        }
    }
    if chain || candidates[0].0 == candidates[1].0 {
        let mut plans = Vec::new();
        for (_, acid, site, ids) in candidates {
            let Some(mut p) =
                single_site(original, g, acid, site, ids, Selection::BenzoatePrefixes)?
            else {
                return Err(NamingFailure::Unresolved {
                    message: "a tied ester candidate lacks a complete organyl map".into(),
                    rule_area: "P-45.5".into(),
                    causes: vec![],
                });
            };
            p.selection = if chain {Selection::ChainAcid("P-45.5")} else {Selection::BenzoateFinalist};
            plans.push(p);
        }
        // P-100/P-103: the two complete constructions can both be
        // General even though a preferred rendering cannot break the tie.
        // P-45.5 only orders the output here. Neither spelling becomes PIN.
        if chain && super::super::plan::p45_5_simple_domain(g) && plans.iter().any(|p|p.issue().is_some()) {
            let pending=|msg:&str|NamingFailure::Unresolved {
                message:msg.into(),rule_area:"P-45.5/P-100/P-103".into(),causes:vec![],
            };
            let scope=super::super::general::preferred_name_domain_issue(
                super::super::general::PreferredNameDomain::NaturalProductWithoutSelectedPin);
            for p in &plans {
                if let Some(e)=p.issue().filter(|e|Some(e)!=scope.as_ref()) {return Err(e);}
            }
            if plans.iter().any(|p|p.issue().is_none()) {
                return Err(pending("inconsistent amino parent scope across competing acid cuts"));
            }
            let [left,right]:[CarboxylicPolyesterPlan;2]=plans.try_into().map_err(|_|invalid("expected two chain cuts"))?;
            let a=left.render(NameKind::Systematic)?;
            let b=right.render(NameKind::Systematic)?;
            let (mut chosen,alternative)=match super::super::preferred::compare_iupac_alphanumerical_names(&a.name,&b.name) {
                std::cmp::Ordering::Less=>(left,right),
                std::cmp::Ordering::Greater=>(right,left),
                std::cmp::Ordering::Equal=>return Err(pending("distinct general ester cuts remain tied")),
            };
            chosen.general_alternative=Some((alternative.sites[0].carbon.clone(),alternative.numbering));
            return Ok(Some(chosen));
        }
        let [left, right]: [CarboxylicPolyesterPlan; 2] = plans
            .try_into()
            .map_err(|_| invalid("expected two monoacid candidates"))?;
        return super::ester_assembly::preferred_finalist(g, left, right, |p| {
            p.render(NameKind::Preferred)
        })
        .map(Some);
    }
    let index = usize::from(candidates[1].0 < candidates[0].0);
    let (_, acid, site, ids) = candidates.swap_remove(index);
    single_site(original, g, acid, site, ids, Selection::BenzoatePrefixes)
}
fn single_site(
    original: &ChemicalGraphV1,
    g: &ChemicalGraphV1,
    acid: MappedNamePlan,
    site: &super::ester_assembly::EsterCut,
    ids: BTreeSet<String>,
    selection: Selection,
) -> Result<Option<CarboxylicPolyesterPlan>, NamingFailure> {
    let Some(organyl) =
        super::super::rooted_residue::carbon_child(g, &site.oxygen, &site.organyl, &ids, 0)?
    else {
        return Ok(None);
    };
    if !matches!(
        organyl.structure,
        SubstituentStructure::Hydrocarbyl {
            order: FreeValenceOrderV1::Single,
            ..
        } | SubstituentStructure::Phenyl { .. }
            | SubstituentStructure::CarbonRing { .. }
    ) {
        return Ok(None);
    }
    let numbering = acid.numbering().iter().map(|n| n.atom.clone()).collect();
    let mapped = EsterSite {
        carbon: site.carbon.clone(),
        oxo: site.oxo.clone(),
        oxygen: site.oxygen.clone(),
        organyl,
        organyl_atoms: ids,
    };
    Ok(Some(CarboxylicPolyesterPlan {
        graph: original.clone(),
        acid,
        sites: vec![mapped],
        numbering,
        locants_required: false,
        general_alternative: None,
        selection,
    }))
}

// P-12.4/P45: preserve the graph even when the source named the
// subordinate acid. Only the selected suffix and numbering prove priority.
pub(super) fn competing_source(
    ast: &parser::OrganicNameAst,
    graph: &ChemicalGraphV1,
    carbon: &str,
) -> Result<Option<OwnerSource>, NamingFailure> {
    let facts = crate::chemistry::functional_occurrences(graph).map_err(|m| invalid(&m))?;
    if facts
        .iter()
        .filter(|f| matches!(f, crate::chemistry::FunctionalOccurrence::Ester { .. }))
        .count()
        != 2
    {
        return Ok(None);
    }
    let plan = match plan_carboxylic_polyester(graph) {
        Ok(Some(plan)) => plan,
        Ok(None) => return Ok(None),
        Err(e @ (NamingFailure::Unresolved { .. }|NamingFailure::Unsupported { .. })) => {
            return Ok(Some(OwnerSource {
                graph: graph.clone(),
                construction: None,
                family: EsterOwnerFamily::CarboxylicPolyester,
                selected: Err(e),
                designation: None,
                section: "P-65.6.3.3.4.2/P-44/P-45",
            }));
        }
        Err(e) => return Err(e),
    };
    if plan.sites.len() != 1 {
        return Ok(None);
    }
    let written = graph
        .atoms
        .iter()
        .take(ast.carbons)
        .map(|a| a.id.clone())
        .collect::<Vec<_>>();
    let mapped=plan.sites[0].carbon==carbon
        &&super::super::rooted_residue::numbered_graph_equivalent(plan.acid.graph(),&written,&plan.numbering);
    let alternative=plan.general_alternative.as_ref().is_some_and(|(root,path)|root==carbon
        &&super::super::rooted_residue::numbered_graph_equivalent(graph,&written,path));
    let syntax=!ast.unqualified_syntax&&(mapped||alternative);
    let selected = plan.render(NameKind::Preferred);
    let available=selected.is_ok()||plan.render(NameKind::Systematic).is_ok();
    let designation = (syntax && available).then_some(if ast.source_method==parser::OrganicSourceMethod::RetainedAminoAcid {
        D::RetainedGeneral
    } else if ast.general_form||selected.is_err() {
        D::GeneralSystematic
    } else {
        D::Preferred
    });
    Ok(Some(OwnerSource {
        graph: graph.clone(),
        construction: Some(EsterOwnerConstruction::CarboxylicPolyester(plan)),
        family: EsterOwnerFamily::CarboxylicPolyester,
        selected,
        designation,
        section: "P-65.6.3.3.4.2/P-44/P-45",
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
    let retained = super::super::general::retained_acid_designation(&format!("{stem}ic acid"));
    let mut syntax =
        !acid.ast.unqualified_syntax && !parser::retained_amino_ast_preference_pending(&acid.ast);
    let mut general = acid.ast.general_form;
    let Some(allocation) = allocate_organyls(organyls, &acid.graph, sites, &positions)? else {
        return Ok(None);
    };
    let WrittenOrganyls {
        graph,
        explicit,
        all_explicit,
        ..
    } = allocation;
    syntax &= allocation.syntax;
    general |= allocation.general;
    // A single written anion can encode every other acid in its organyl.
    // Require the same maximal-multiplicity comparison as the graph API.
    let construction = match super::polyester_network::plan_network(&graph) {
        Ok(Some(p))=>Some(p),
        Ok(None)=>select_carboxylic(&graph)?,
        Err(issue)=>return Ok(Some(OwnerSource{family:EsterOwnerFamily::CarboxylicPolyester,graph,construction:None,designation:None,selected:Err(issue),section:SECTION})),
    };
    // A central-acid spelling can reconstruct the same graph but does
    // not express both multiplied outer acids.
    if matches!(
        construction,
        Some(EsterOwnerConstruction::DioylBridge(_) | EsterOwnerConstruction::Network(_))
    ) {
        syntax = false;
    }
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

// P-65.6.3.3.2.1. Bind the same organyl grammar to the suffix
// sites of a carbon parent or a numbered replacement skeleton.
pub(super) struct WrittenOrganyls {
    pub(super) graph: ChemicalGraphV1,
    pub(super) syntax: bool,
    pub(super) general: bool,
    pub(super) explicit: bool,
    pub(super) all_explicit: bool,
}
pub(super) fn allocate_organyls(
    organyls: &str,
    reference: &ChemicalGraphV1,
    sites: &[(String, String, String)],
    positions: &[usize],
) -> Result<Option<WrittenOrganyls>, NamingFailure> {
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
    let mut syntax = true;
    let mut general = false;
    let mut explicit = false;
    let mut all_explicit = true;
    for part in parts {
        if let Some(parsed) = written_ester_organyl(part)? {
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
        if let Some((fragment, count, stem, qualified, _)) =
            super::replacement::written_polyether(word)?
        {
            if count > sites.len() || labels.as_ref().is_some_and(|l| l.len() != count) {
                return Err(invalid("polyether multiplicity and locants disagree"));
            }
            for i in 0..count {
                bindings.push((fragments.len(), labels.as_ref().map(|ls| ls[i])));
            }
            fragments.push(fragment);
            words.push(stem);
            syntax &= qualified;
            continue;
        }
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
        // P-65.6.3.3.4.2/P-16.5: the local locants belong to
        // the separate organyl word. Only an external locant or
        // multiplication introduces a frame around that entire word.
        if count == 1 && labels.is_none() && written_ester_unit(&unit) {
            syntax = false;
        }
        let (g, root) = parser::carbon_child_ast_graph(&unit)?;
        let id = fragments.len();
        syntax &= !super::replacement::nested_polyether(&g);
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
    let (graph, ambiguous) = allocate(reference, sites, positions, &fragments, &bindings)?;
    if ambiguous {
        return Err(NamingFailure::Ambiguous {
            message:
                "ester source omits locants that distinguish nonisomorphic organyl allocations"
                    .into(),
        });
    }
    Ok(Some(WrittenOrganyls {
        graph,
        syntax,
        general,
        explicit,
        all_explicit,
    }))
}
