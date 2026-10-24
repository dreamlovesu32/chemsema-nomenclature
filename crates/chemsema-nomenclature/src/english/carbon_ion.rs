//! P-72/P-73/P-74: actual charged carbon sites on shared mapped hydrides.
use super::organic_parser::{OrganicNameAst, OrganicPrefixAst, OrganicPrincipalAst};
use super::plan::{MappedNamePlan, ParentFamily, plan_organic_graph};
use crate::graph::{BondKind, ChemicalGraphV1, RadicalState};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CarbonIonSite {
    pub atom: String,
    pub charge: i16,
}
#[derive(Debug, Clone)]
pub struct CarbonIonPlan {
    graph: ChemicalGraphV1,
    parent: MappedNamePlan,
    sites: Vec<CarbonIonSite>,
}
impl CarbonIonPlan {
    pub fn graph(&self) -> &ChemicalGraphV1 {
        &self.graph
    }
    pub fn parent(&self) -> &MappedNamePlan {
        &self.parent
    }
    pub fn sites(&self) -> &[CarbonIonSite] {
        &self.sites
    }
    // P-75.2: actual radical centers precede the ionic centers for numbering.
    // The ionic sites and full parent mapping are retained, not re-created.
    pub(crate) fn with_radical_priority(&self, radicals: &[String]) -> Result<Self, NamingFailure> {
        let negative = self
            .sites
            .iter()
            .filter(|s| s.charge < 0)
            .map(|s| s.atom.clone())
            .collect::<Vec<_>>();
        let positive = self
            .sites
            .iter()
            .filter(|s| s.charge > 0)
            .map(|s| s.atom.clone())
            .collect::<Vec<_>>();
        let mut plan = self.clone();
        plan.parent = self
            .parent
            .with_site_numbering(&[radicals, &negative, &positive])?;
        Ok(plan)
    }
    fn locants(&self, charge: i16) -> Vec<usize> {
        let mut out = self
            .sites
            .iter()
            .filter(|s| s.charge == charge)
            .map(|s| {
                self.parent
                    .numbering()
                    .iter()
                    .position(|n| n.atom == s.atom)
                    .unwrap()
                    + 1
            })
            .collect::<Vec<_>>();
        out.sort_unstable();
        out
    }
    // P-73.2.2.1.1/.2/P-72.2.2.1/P-74.1.1: combine suffix operations
    // only after parent/ion/prefix numbering has been chosen structurally.
    pub fn render(&self, kind: NameKind) -> Result<NamingResult, NamingFailure> {
        self.render_in_context(kind, false, false)
    }
    // P-75.2/P-14.3.4: do not inherit a two-atom ionic reference's omitted
    // locant when a radical center distinguishes its ends in the final entity.
    pub(crate) fn render_radical_parent(
        &self,
        uniform_halo: bool,
    ) -> Result<NamingResult, NamingFailure> {
        self.render_in_context(NameKind::Preferred, true, uniform_halo)
    }
    fn render_in_context(
        &self,
        kind: NameKind,
        has_radicals: bool,
        uniform_halo: bool,
    ) -> Result<NamingResult, NamingFailure> {
        if kind == NameKind::Retained {
            return Err(unsupported("no reviewed retained complete carbon-ion name"));
        }
        let n = self.parent.numbering().len();
        let root = super::alkane::ALKANE_ROOTS[n];
        let pos = self.locants(1);
        let neg = self.locants(-1);
        let mut name = self.parent.suffix_operation_prefixes(uniform_halo)?;
        if pos.len() == 1 && neg.is_empty() && pos[0] == 1 {
            // Specific terminal method remains valid with ordinary halo prefixes.
            name.push_str(&format!("{root}ylium"));
        } else {
            name.push_str(&format!("{root}ane"));
            if !pos.is_empty() {
                if pos.len() == 1 {
                    name.pop();
                }
                let suffix = if pos.len() == 1 {
                    "ylium".into()
                } else {
                    format!(
                        "{}(ylium)",
                        super::fundamentals::complex_numerical_term(pos.len())
                            .map_err(|m| invalid(&m))?
                    )
                };
                append_suffix(&mut name, &pos, &suffix, n == 1);
            }
            if !neg.is_empty() {
                let suffix = if neg.len() == 1 {
                    "ide".into()
                } else {
                    format!(
                        "{}ide",
                        super::fundamentals::basic_numerical_term(neg.len())
                            .map_err(|m| invalid(&m))?
                    )
                };
                // P-14.3.4.2(a,b): mononuclear, or unmodified dinuclear
                // monoanion. Additional halo positions require full locants.
                let omit = n == 1
                    || (n == 2
                        && !has_radicals
                        && pos.is_empty()
                        && neg.len() == 1
                        && self.parent.substituents().is_empty());
                if suffix.starts_with('i') && name.ends_with('e') {
                    name.pop();
                }
                append_suffix(&mut name, &neg, &suffix, omit);
            }
        }
        let mut decisions = vec![trace(
            "P-14.4",
            "numbered mapped carbon ion sites before detachable halo prefixes",
        )];
        if !pos.is_empty() {
            decisions.push(trace("P-73.0", "identified actual cationic carbon centers"));
            decisions.push(trace(
                "P-73.7",
                "kept all actual cationic centers in the mapped carbon parent",
            ));
            decisions.push(trace(
                "P-73.2.2.1",
                "formed actual hydride-removal carbon cation suffixes",
            ));
        }
        if !neg.is_empty() {
            decisions.push(trace(
                "P-72.1",
                "used a hydron-removal suffix rather than functional-class naming",
            ));
            decisions.push(trace(
                "P-72.7",
                "kept all actual anionic centers in the mapped carbon parent",
            ));
            decisions.push(trace(
                "P-72.2.2.1",
                "formed actual hydron-removal carbon anion suffixes",
            ));
        }
        if !pos.is_empty() && !neg.is_empty() {
            decisions.push(trace(
                "P-74.0",
                "identified actual positive and negative sites within one parent",
            ));
            decisions.push(trace("P-74.1.1","gave anionic centers lower locants and cited cation suffixes before anion suffixes"));
        }
        Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions,
            warnings: vec![],
        })
    }
}
fn append_suffix(name: &mut String, locants: &[usize], suffix: &str, omit: bool) {
    if !omit {
        name.push('-');
        name.push_str(
            &locants
                .iter()
                .map(usize::to_string)
                .collect::<Vec<_>>()
                .join(","),
        );
        name.push('-');
    }
    name.push_str(suffix);
}
fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-72.2.2.1/P-73.2.2.1/P-74.1.1 carbon-ion parent operations".into(),
    }
}
fn invalid(message: &str) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}
fn trace(section: &str, summary: &str) -> RuleDecision {
    let rule = crate::rules::ENGLISH_HYDROCARBON_RULES
        .iter()
        .find(|r| r.source_section == section)
        .expect("reviewed carbon ion rule registered");
    RuleDecision {
        rule_id: rule.rule_id.into(),
        source_section: section.into(),
        summary: summary.into(),
    }
}
// P-72.2.2.1/P-73.2.2.1: restoring one H at each actually represented
// charge site creates a private parent reference, never a replacement ion graph.
pub fn plan_carbon_ion(graph: &ChemicalGraphV1) -> Result<Option<CarbonIonPlan>, NamingFailure> {
    if graph.components.len() != 1
        || graph.components[0].count != 1
        || !graph.stereo.is_empty()
        || graph.atoms.len() > 100
        || !graph.atoms.iter().any(|a| a.formal_charge != 0)
        || graph.atoms.iter().any(|a| {
            a.isotope.is_some()
                || a.radical != RadicalState::None
                || !matches!(a.atomic_number, 6 | 9 | 17 | 35 | 53)
                || (a.formal_charge != 0
                    && (a.atomic_number != 6 || !matches!(a.formal_charge, -1 | 1)))
        })
        || graph.bonds.iter().any(|b| b.kind != BondKind::Single)
    {
        return Ok(None);
    }
    let sites = graph
        .atoms
        .iter()
        .filter(|a| a.formal_charge != 0)
        .map(|a| CarbonIonSite {
            atom: a.id.clone(),
            charge: a.formal_charge,
        })
        .collect::<Vec<_>>();
    let mut reference = graph.clone();
    for a in &mut reference.atoms {
        if a.formal_charge != 0 {
            let degree = graph
                .bonds
                .iter()
                .filter(|b| b.atoms.contains(&a.id))
                .count();
            // A hydron-added carbon or another bonding model is not this
            // removal operation; declining is not a verdict of invalid chemistry.
            if degree + usize::from(a.implicit_hydrogens) != 3 {
                return Ok(None);
            }
            a.formal_charge = 0;
            a.implicit_hydrogens += 1;
        }
    }
    let Some(parent) = plan_organic_graph(&reference)?.and_then(|p| p.structure) else {
        return Ok(None);
    };
    if parent.parent_family() != ParentFamily::SaturatedCarbonChain
        || parent.numbering().len() > 20
        || !parent.groups().is_empty()
    {
        return Ok(None);
    }
    let negative = sites
        .iter()
        .filter(|s| s.charge < 0)
        .map(|s| s.atom.clone())
        .collect::<Vec<_>>();
    let positive = sites
        .iter()
        .filter(|s| s.charge > 0)
        .map(|s| s.atom.clone())
        .collect::<Vec<_>>();
    let parent = parent.with_carbon_ion_numbering(&negative, &positive)?;
    Ok(Some(CarbonIonPlan {
        graph: graph.clone(),
        parent,
        sites,
    }))
}

#[derive(Debug, Clone)]
pub struct ParsedCarbonIon {
    pub graph: ChemicalGraphV1,
    pub precursor: OrganicNameAst,
    pub sites: Vec<CarbonIonSite>,
    pub general_form: bool,
}
// P-72/P-73/P-74/P-12.4: parse parent and explicit ion suffix nodes,
// then mutate exactly their AST-assigned C atoms. No generator admission.
pub fn parse_carbon_ion(name: &str) -> Result<Option<ParsedCarbonIon>, NamingFailure> {
    parse_carbon_ion_with_subtractions(name, &[])
}
// P-75.2/P-14.3.4.5: later radical H subtractions participate in omitted
// prefix allocation before constructing the private ionic-parent reference.
pub(crate) fn parse_carbon_ion_with_subtractions(
    name: &str,
    additional_h_sites: &[usize],
) -> Result<Option<ParsedCarbonIon>, NamingFailure> {
    if !name.ends_with("ide") && !name.ends_with("ylium") && !name.ends_with("(ylium)") {
        return Ok(None);
    }
    let mut found = None;
    // P-21/P-14: recognize a complete parent token before interpreting
    // positions; undec-/tetradec- must not be truncated to dec-.
    let mut sizes = (1..=20).collect::<Vec<_>>();
    sizes.sort_by_key(|&n| std::cmp::Reverse(super::alkane::ALKANE_ROOTS[n].len()));
    for n in sizes {
        let root = super::alkane::ALKANE_ROOTS[n];
        for marker in [format!("{root}ane-"), format!("{root}an-")] {
            if let Some((prefix, tail)) = name.rsplit_once(&marker) {
                let parts = tail.split('-').collect::<Vec<_>>();
                if parts.len() % 2 != 0 {
                    continue;
                }
                let mut sites = Vec::new();
                let mut matched = true;
                for pair in parts.chunks(2) {
                    let (q, count) = if pair[1] == "ylium" {
                        (1, 1)
                    } else if let Some(term) = pair[1].strip_suffix("(ylium)") {
                        let Ok(k) = super::fundamentals::parse_complex_numerical_term(term) else {
                            matched = false;
                            break;
                        };
                        (1, k)
                    } else if let Some(term) = pair[1].strip_suffix("ide") {
                        if term.is_empty() {
                            (-1, 1)
                        } else {
                            let Ok(k) = super::fundamentals::parse_basic_numerical_term(term)
                            else {
                                matched = false;
                                break;
                            };
                            (-1, k)
                        }
                    } else {
                        matched = false;
                        break;
                    };
                    let locants = pair[0]
                        .split(',')
                        .map(str::parse::<usize>)
                        .collect::<Result<Vec<_>, _>>()
                        .map_err(|_| invalid("carbon-ion locant syntax"))?;
                    if locants.len() != count {
                        return Err(invalid("ion suffix multiplicity and locant count disagree"));
                    }
                    sites.extend(locants.into_iter().map(|loc| (loc, q)));
                }
                if matched && !sites.is_empty() {
                    // P-73.2.2.1.1/.2: the explicit general construction
                    // is interpretable even where a terminal specific name is PIN.
                    let general = sites.len() == 1 && sites[0] == (1, 1);
                    found = Some((n, prefix.to_owned(), sites, general));
                    break;
                }
            }
        }
        if found.is_some() {
            break;
        }
        for (ending, q, general) in [
            (format!("{root}ylium"), 1, false),
            (format!("{root}anylium"), 1, true),
            (format!("{root}anide"), -1, false),
        ] {
            if let Some(prefix) = name.strip_suffix(&ending) {
                // P-14.3.3/.4/P-72/P-73: the generic endings do not
                // specify a terminal position. Only the specific root+ylium
                // method guarantees that attachment. Never invent C1.
                if (q < 0 || general) && n > 1 && (n > 2 || !prefix.is_empty()) {
                    if prefix.is_empty() {
                        return Err(NamingFailure::Ambiguous{message:"unlocanted generic carbon ion has nonequivalent possible charge sites".into()});
                    }
                    return Err(unsupported(
                        "omitted carbon-ion site with additional parent prefixes",
                    ));
                }
                found = Some((n, prefix.to_owned(), vec![(1, q)], general));
                break;
            }
        }
        if found.is_some() {
            break;
        }
    }
    let Some((n, prefix, charges, general_form)) = found else {
        return Ok(None);
    };
    let parent_name = format!("{prefix}{}ane", super::alkane::ALKANE_ROOTS[n]);
    let mut removed_sites = charges.iter().map(|(loc, _)| *loc).collect::<Vec<_>>();
    removed_sites.extend_from_slice(additional_h_sites);
    let Some(parent) =
        super::organic_parser::parse_carbon_ion_parent(&parent_name, &removed_sites)?
    else {
        return Ok(None);
    };
    if parent.ast.carbons != n {
        return Err(unsupported(
            "carbon parent token and interpreted AST size disagree",
        ));
    }
    if parent.ast.family != ParentFamily::SaturatedCarbonChain
        || parent.ast.principal != OrganicPrincipalAst::Hydride
        || parent
            .ast
            .prefixes
            .iter()
            .any(|p| !matches!(p, OrganicPrefixAst::Halogen { .. }))
    {
        return Ok(None);
    }
    // The direct interpreter creates its parent carbons first in AST locant
    // order; this is an interpreter binding, never an arbitrary input order.
    let parent_atoms = parent.graph.atoms[..n]
        .iter()
        .map(|a| a.id.clone())
        .collect::<Vec<_>>();
    let mut graph = parent.graph;
    let mut sites = Vec::new();
    for (loc, q) in charges {
        if loc == 0 || loc > n {
            return Err(invalid("carbon-ion locant outside parent"));
        }
        let id = &parent_atoms[loc - 1];
        let a = graph.atoms.iter_mut().find(|a| &a.id == id).unwrap();
        if a.formal_charge != 0 {
            return Err(unsupported("multiple signed operations on the same C atom"));
        }
        if a.implicit_hydrogens == 0 {
            return Err(invalid("carbon-ion removal site has no hydrogen"));
        }
        a.formal_charge = q;
        a.implicit_hydrogens -= 1;
        sites.push(CarbonIonSite {
            atom: id.clone(),
            charge: q,
        });
    }
    crate::engine::validate_public_graph_semantics(&graph)?;
    Ok(Some(ParsedCarbonIon {
        graph,
        precursor: parent.ast,
        sites,
        general_form,
    }))
}
