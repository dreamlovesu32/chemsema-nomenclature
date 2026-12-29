//! P-65.5/Table6.3: actual leaving-class occurrences composed with mapped acyl parents.
use super::p65_acyl_classes::{
    AcylLeavingClass, TABLE_6_3_CLASSES, attach_classes_to_free_valences,
    parse_class_words, parse_mapped_carboacyl, plan_mapped_carboacyl, render_class_words,
};
use super::functional_acyl::{FunctionalAcylKind, MappedFunctionalAcyl, plan_functional_acyl, parse_functional_acyl_structure};
use super::plan::{MappedNamePlan, ParentFamily};
use crate::graph::*;
use crate::{
    NameInput, NameInterpretationContext as Context, NameKind, NameParseResult, NamingFailure,
    NamingLanguage, NamingResult, RuleSetId,
};
use std::collections::BTreeSet;

#[derive(Debug, Clone)]
pub struct AcylClassOccurrence {
    pub carbonyl_carbon: String,
    pub carbonyl_oxygen: String,
    pub attachment_bond: String,
    pub proximal: String,
    pub atoms: Vec<String>,
    pub(super) class: AcylLeavingClass,
}
impl AcylClassOccurrence {
    pub fn class_word(&self) -> &str {
        self.class.class_word()
    }
}
/// P-65.5.1 functional replacement. The ligand is an actual atom in
/// the input graph. Carbonyl occurrences remain exclusive to C=O.
#[derive(Debug, Clone)]
pub struct FunctionalHalideSite {
    pub carbon: String,
    pub ligand: String,
    pub attachment_bond: String,
    pub halogen: String,
    pub kind: FunctionalAcylKind,
    class: AcylLeavingClass,
}
impl FunctionalHalideSite {
    pub fn class_word(&self) -> &str {
        self.class.class_word()
    }
}

#[derive(Debug, Clone)]
pub struct AcylClassPlan {
    graph: ChemicalGraphV1,
    occurrences: Vec<AcylClassOccurrence>,
    replacement: Option<FunctionalHalideSite>,
    parent: MappedFunctionalAcyl,
}
impl AcylClassPlan {
    pub fn graph(&self) -> &ChemicalGraphV1 {
        &self.graph
    }
    pub fn functional_halide(&self) -> Option<&FunctionalHalideSite> {
        self.replacement.as_ref()
    }
    /// Only real carbonyl sites. For C=N or C=S see functional_halide().
    pub fn occurrences(&self) -> &[AcylClassOccurrence] {
        &self.occurrences
    }
    pub fn fragment(&self) -> &ChemicalGraphV1 {
        &self.parent.fragment
    }
    /// Private acid reference; graph() remains the authoritative molecule.
    pub fn parent(&self) -> &MappedNamePlan {
        &self.parent.base.parent
    }
    // P-12/P-65.1.7/P-103.2.5: retain the selected parent's actual
    // cause in both strict rendering and independent source qualification.
    pub(crate) fn preferred_issue(&self)->Option<NamingFailure> {self.parent.preferred_issue()}
    pub fn pin_is_resolved(&self) -> bool {
        self.parent.pin_is_resolved()
    }
    pub(crate) fn has_pseudohalide(&self) -> bool {
        self.occurrences.iter().any(|o| !o.class.is_halide())
    }
    // P-65.1.7.2.1/.3.1/.4.1: real parent selection precedes stem realization.
    fn word(&self, kind: NameKind) -> Result<(String, bool), NamingFailure> {
        if self.replacement.is_some() {
            return Ok((self.parent.word()?, false));
        }
        // P-65.1.7.3.1: bare retained General roots are vocabulary;
        // the underlying actual acid parent and site count remain structural.
        if kind == NameKind::Systematic && self.parent.sites.len() == 2
            && self.parent().substituents().is_empty()
            && self.parent().parent_family() == ParentFamily::BenzeneParent
        {
            use super::fundamentals::Locant;
            let mut sites = self.parent().numbering().iter().filter_map(|n| {
                let Locant::Arabic(site) = n.locant else { return None };
                self.parent().groups().iter().any(|g| {
                    g.role == super::plan::GroupRole::PrincipalAcid && g.parent_atom == n.atom
                }).then_some(site)
            }).collect::<Vec<_>>();
            sites.sort_unstable();
            if let [1, second] = sites.as_slice()
                && let Some((_, root)) = super::p65_acyl_classes::PHTHALOYL_ROOTS.iter()
                    .find(|(site, _)| site == second)
            {
                return Ok(((*root).into(), true));
            }
        }
        if kind == NameKind::Systematic
            && self.parent.base.parent.substituents().is_empty()
            && self.parent.base.parent.parent_family() == ParentFamily::SaturatedCarbonChain
        {
            let n = self.parent.base.parent.numbering().len();
            let general = match (self.parent.sites.len(), n) {
                (1, 3) => Some("propionyl"),
                (1, 4) => Some("butyryl"),
                (2, 2) => Some("ethanedioyl"),
                (2, 3) => Some("malonyl"),
                (2, 4) => Some("succinyl"),
                (2, 5) => Some("glutaryl"),
                _ => None,
            };
            if let Some(word) = general {
                return Ok((word.into(), true));
            }
        }
        Ok((self.parent.word()?, false))
    }
    // P-65.5.1/.2.1: citation is alphabetical, distinct from class seniority.
    pub fn render(&self, kind: NameKind) -> Result<NamingResult, NamingFailure> {
        if kind == NameKind::Retained {
            return Err(unsupported(
                "retained identity of the complete acyl-class name is not established",
            ));
        }
        if kind==NameKind::Preferred {if let Some(issue)=self.preferred_issue(){return Err(issue);}}
        let (acyl, general) = self.word(kind)?;
        let classes = self.occurrences.iter().map(|o| o.class).chain(self.replacement.iter().map(|o| o.class)).collect::<Vec<_>>();
        let section = if self.has_pseudohalide() {
            "P-65.5.2"
        } else {
            "P-65.5.1"
        };
        let mut decisions = vec![
            super::plan::decision(
                section,
                "identified actual acyl/class attachment patterns and cited counted class words alphabetically after the mapped acyl parent",
            ),
            super::plan::decision(
                "P-65.1.7.1",
                "constructed the acyl parent from actual mapped acyl attachment sites rather than enumerated complete molecule candidates",
            ),
            super::plan::decision(
                "P-51.2.1",
                "used the source-required functional-class construction for actual acyl halides and pseudohalides",
            ),
        ];
        if self.replacement.is_some() {
            let clause = self.parent.functional_source_clause();
            decisions.push(super::plan::decision(
                super::acyl_role::acyl_root_rule(clause),
                &format!("{clause}: retained the actual doubly bound ligand in the acyl group"),
            ));
        }
        if general && self.parent().parent_family() == ParentFamily::BenzeneParent {
            decisions.push(super::plan::decision("P-65.1.7.3",
                "P-65.1.7.3.1 selected the general diacyl root from both mapped benzene attachment locants"));
        }
        if classes.contains(&AcylLeavingClass::Cyanide) {
            let mut trace=super::plan::decision("P-66.5.1","the actual alpha-oxo nitrile uses the senior acyl-cyanide functional class");
            trace.source_section="P-66.5.1.3.1".into();decisions.push(trace);
        }
        Ok(NamingResult {
            name: format!("{acyl} {}", render_class_words(&classes)?),
            kind: if general || !self.pin_is_resolved() {
                NameKind::Systematic
            } else {
                NameKind::Preferred
            },
            language: NamingLanguage::English,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions,
            warnings: vec![],
        })
    }
}

// Table6.3: traverse only the actual side of one carbonyl bond. The bound
// is the largest reviewed class topology, not a molecular-size restriction.
fn leaving_side(
    graph: &ChemicalGraphV1,
    carbon: &str,
    root: &str,
    max: usize,
) -> Option<BTreeSet<String>> {
    let mut seen = BTreeSet::new();
    let mut pending = vec![root.to_owned()];
    while let Some(id) = pending.pop() {
        if id == carbon || !seen.insert(id.clone()) {
            continue;
        }
        if seen.len() > max {
            return None;
        }
        for b in graph.bonds.iter().filter(|b| b.atoms.contains(&id)) {
            for next in &b.atoms {
                if next != &id && next != carbon {
                    pending.push(next.clone());
                }
            }
        }
    }
    Some(seen)
}

// P-65.5.1/.2.1: only the real proximal class root carries the free
// attachment in this private pattern view. All atom attributes are retained.
pub(super) fn match_class(
    graph: &ChemicalGraphV1,
    carbon: &str,
    root: &str,
    patterns: &[(AcylLeavingClass, ChemicalGraphV1)],
) -> Result<Option<(AcylLeavingClass, Vec<String>)>, NamingFailure> {
    let max = patterns
        .iter()
        .map(|(_, g)| g.atoms.len())
        .max()
        .ok_or_else(|| invalid("empty Table6.3 vocabulary"))?;
    let Some(ids) = leaving_side(graph, carbon, root, max) else {
        return Ok(None);
    };
    let mut group = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: graph
            .atoms
            .iter()
            .filter(|a| ids.contains(&a.id))
            .cloned()
            .collect(),
        bonds: graph
            .bonds
            .iter()
            .filter(|b| b.atoms.iter().all(|a| ids.contains(a)))
            .cloned()
            .collect(),
        components: vec![ComponentV1 {
            id: "class-view".into(),
            atoms: ids.iter().cloned().collect(),
            count: 1,
        }],
        stereo: vec![],
        assumptions: vec![],
    };
    group
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: root.into(),
                order: FreeValenceOrderV1::Single,
            }],
        })
        .map_err(invalid)?;
    for (class, pattern) in patterns {
        if group.is_isomorphic_to(pattern).map_err(invalid)? {
            return Ok(Some((*class, ids.into_iter().collect())));
        }
    }
    Ok(None)
}

// Table6.3: actual occurrences independent of parent/name selection;
// all bindings reference the original chemical graph.
pub fn acyl_class_occurrences(
    graph: &ChemicalGraphV1,
) -> Result<Vec<AcylClassOccurrence>, NamingFailure> {
    graph.validate().map_err(invalid)?;
    // Table6.3 templates are constructed once per perception call;
    // template errors propagate instead of masquerading as nonmatches.
    let patterns = TABLE_6_3_CLASSES
        .iter()
        .map(|c| Ok((*c, c.free_valence_graph()?)))
        .collect::<Result<Vec<_>, NamingFailure>>()?;
    let mut occurrences = Vec::new();
    for c in graph
        .atoms
        .iter()
        .filter(|a| a.atomic_number == 6 && a.formal_charge == 0)
    {
        let adjacent = graph
            .bonds
            .iter()
            .filter(|b| b.atoms.contains(&c.id))
            .collect::<Vec<_>>();
        let oxo = adjacent
            .iter()
            .filter_map(|b| {
                let id = b.atoms.iter().find(|a| *a != &c.id)?;
                graph.atoms.iter().find(|a| {
                    &a.id == id
                        && a.atomic_number == 8
                        && a.formal_charge == 0
                        && a.implicit_hydrogens == 0
                        && b.kind == BondKind::Double
                })
            })
            .collect::<Vec<_>>();
        let [oxo] = oxo.as_slice() else {
            continue;
        };
        for b in adjacent.into_iter().filter(|b| b.kind == BondKind::Single) {
            let root = b.atoms.iter().find(|a| *a != &c.id).unwrap();
            if let Some((class, atoms)) = match_class(graph, &c.id, root, &patterns)? {
                occurrences.push(AcylClassOccurrence {
                    carbonyl_carbon: c.id.clone(),
                    carbonyl_oxygen: oxo.id.clone(),
                    attachment_bond: b.id.clone(),
                    proximal: root.clone(),
                    atoms,
                    class,
                });
            }
        }
    }
    Ok(occurrences)
}

// P-65.5/P-65.1.7: occurrences are actual chemical roles, not one
// exclusive molecular category. Original graph/bonds/counts remain untouched.
// Shared P-65.1.7/P-65.5.1 boundary for both construction directions.
// One carbon-bound imino or thioxo site, no competing heterofunctions.
// The free valence must belong to that site, never a halo substituent.
fn functional_halide_site(
    graph: &ChemicalGraphV1,
) -> Result<Option<FunctionalHalideSite>, NamingFailure> {
    let mut ligands = graph.atoms.iter().filter(|a| !matches!(a.atomic_number, 6 | 9 | 17 | 35 | 53));
    let Some(ligand) = ligands.next() else { return Ok(None) };
    if ligands.next().is_some() || graph.atoms.iter().any(|a| a.formal_charge != 0) {
        return Ok(None);
    }
    let kind = match (ligand.atomic_number, ligand.implicit_hydrogens) {
        (7, 1) => FunctionalAcylKind::Imino,
        (16, 0) => FunctionalAcylKind::Thio,
        _ => return Ok(None),
    };
    let Some(carbon) = graph.bonds.iter()
        .find(|b| b.kind == BondKind::Double && b.atoms.contains(&ligand.id))
        .and_then(|b| b.atoms.iter().find(|id| **id != ligand.id))
        .filter(|id| graph.atoms.iter().any(|a| &a.id == *id && a.atomic_number == 6))
    else { return Ok(None) };
    let adjacent = graph.bonds.iter()
        .filter(|b| b.kind == BondKind::Single && b.atoms.contains(carbon))
        .filter_map(|b| {
            let id = b.atoms.iter().find(|id| *id != carbon)?;
            Some((b, graph.atoms.iter().find(|a| &a.id == id)?))
        }).collect::<Vec<_>>();
    if adjacent.len() != 2 || !adjacent.iter().any(|(_, a)| a.atomic_number == 6) {
        return Ok(None);
    }
    let Some((bond, halogen)) = adjacent.iter().find(|(_, a)| a.atomic_number != 6)
    else { return Ok(None) };
    let patterns = TABLE_6_3_CLASSES.iter().filter(|c| c.is_halide())
        .map(|c| Ok((*c, c.free_valence_graph()?)))
        .collect::<Result<Vec<_>, NamingFailure>>()?;
    let Some((class, _)) = match_class(graph, carbon, &halogen.id, &patterns)?
    else { return Ok(None) };
    Ok(Some(FunctionalHalideSite {
        carbon: carbon.clone(), ligand: ligand.id.clone(), attachment_bond: bond.id.clone(),
        halogen: halogen.id.clone(), kind, class,
    }))
}

pub fn plan_acyl_class(graph: &ChemicalGraphV1) -> Result<Option<AcylClassPlan>, NamingFailure> {
    graph.validate().map_err(invalid)?;
    crate::engine::validate_public_graph_semantics(graph)?;
    if graph.components.len() != 1
        || graph.components[0].count != 1
        || !graph.stereo.is_empty()
        || graph
            .atoms
            .iter()
            .any(|a| a.isotope.is_some() || a.radical != RadicalState::None)
        || !graph
            .free_valence_topology()
            .map_err(invalid)?
            .sites
            .is_empty()
    {
        return Ok(None);
    }
    if let Some(site) = functional_halide_site(graph)? {
        let mut fragment = graph.clone();
        super::acid_replacement::remove_terminal(&mut fragment, &site.halogen);
        fragment.set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: site.carbon.clone(),
                order: FreeValenceOrderV1::Single,
            }],
        }).map_err(invalid)?;
        let Some(parent) = plan_functional_acyl(&fragment)? else { return Ok(None) };
        return Ok(Some(AcylClassPlan {
            graph: graph.clone(), occurrences: vec![], replacement: Some(site), parent,
        }));
    }
    let occurrences = acyl_class_occurrences(graph)?;
    if occurrences.is_empty() {
        return Ok(None);
    }
    // P-41 Table4.1/P-65.5.4: real acids and esters are senior to
    // acyl halides. Keep their class occurrences, but let the senior-group
    // construction own the complete name instead of a class-only suffix.
    if crate::chemistry::functional_occurrences(graph)
        .map_err(invalid)?
        .iter()
        .any(|f| {
            matches!(
                f,
                crate::chemistry::FunctionalOccurrence::Carboxyl { .. }
                    | crate::chemistry::FunctionalOccurrence::Ester { .. }
            )
        })
    {
        return Ok(None);
    }
    let sites = occurrences
        .iter()
        .map(|o| o.carbonyl_carbon.clone())
        .collect::<BTreeSet<_>>();
    // P-65.5.3: two leaving classes on one carbonyl are carbonic-derived,
    // not a dicarboxylic acyl. They belong to the separate source profile.
    if sites.len() != occurrences.len() {
        return Ok(None);
    }
    let removed = occurrences
        .iter()
        .flat_map(|o| o.atoms.iter().cloned())
        .collect::<BTreeSet<_>>();
    if removed.len() != occurrences.iter().map(|o| o.atoms.len()).sum::<usize>() {
        return Ok(None);
    }
    let mut fragment = graph.clone();
    fragment.atoms.retain(|a| !removed.contains(&a.id));
    fragment
        .bonds
        .retain(|b| b.atoms.iter().all(|a| !removed.contains(a)));
    fragment.components[0]
        .atoms
        .retain(|a| !removed.contains(a));
    fragment
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: occurrences
                .iter()
                .map(|o| FreeValenceSiteV1 {
                    atom: o.carbonyl_carbon.clone(),
                    order: FreeValenceOrderV1::Single,
                })
                .collect(),
        })
        .map_err(invalid)?;
    let Some(mut parent) = plan_mapped_carboacyl(&fragment)? else {
        return Ok(None);
    };
    // P-65.5.2.1/P-12.4: unmarked different classes must not encode
    // a silently chosen nonisomorphic site assignment.
    let classes = occurrences.iter().map(|o| o.class).collect::<Vec<_>>();
    if classes.iter().any(|c| *c != classes[0]) {
        if classes.len() > 2 {
            return Err(NamingFailure::Unresolved {
                message: "mixed polyacyl class-site grammar is unimplemented".into(),
                rule_area: "P-65.5.2.1 class-site assignment".into(),
                causes: vec![],
            });
        }
        let swapped = attach_classes_to_free_valences(&fragment, &[classes[1], classes[0]])?;
        if !graph.is_isomorphic_to(&swapped).map_err(invalid)? {
            return Err(NamingFailure::Unresolved {
                message:
                    "different actual class placements need explicit site-qualified nomenclature"
                        .into(),
                rule_area: "P-65.5.2.1 class-site assignment".into(),
                causes: vec![],
            });
        }
        // Only the two equivalent inline acid ends enter this comparison.
        // Equal class sites share one category, never arbitrary individual priorities.
        let mut ranked = std::collections::BTreeMap::new();
        for o in &occurrences {
            ranked
                .entry(o.class.site_seniority_key())
                .or_insert_with(Vec::new)
                .push(o.carbonyl_carbon.clone());
        }
        parent.parent = parent
            .parent
            .with_site_numbering(&ranked.values().map(|v| v.as_slice()).collect::<Vec<_>>())?;
    }
    Ok(Some(AcylClassPlan {
        graph: graph.clone(),
        replacement: None,
        parent: MappedFunctionalAcyl {
            kinds: vec![FunctionalAcylKind::Oxo; occurrences.len()],
            sites: parent.sites.clone(),
            base: parent,
            fragment,
        },
        occurrences,
    }))
}

#[derive(Debug, Clone)]
pub enum AcylParentAst {
    Mono(super::organic_parser::OrganicNameAst),
    Polyacid(super::organic_parser::OrganicNameAst),
}
#[derive(Debug, Clone)]
pub struct ParsedAcylClassName {
    pub graph: ChemicalGraphV1,
    pub occurrences: Vec<AcylClassOccurrence>,
    pub functional_halide: Option<FunctionalHalideSite>,
    pub parent_ast: AcylParentAst,
    pub syntax_qualified: bool,
    pub general_form: bool,
    pub general_use_proven: bool,
}

// P-65.5.1/.2.1: preserve source class order as syntax evidence. An
// independently selected correct output cannot qualify wrong source citation.
pub fn parse_acyl_class_structure(
    name: &str,
) -> Result<Option<ParsedAcylClassName>, NamingFailure> {
    let Some((word, class_words)) = name.split_once(' ') else {
        return Ok(None);
    };
    let mut classes = Vec::new();
    for token in class_words.split_whitespace() {
        let Ok(mut one) = parse_class_words(token) else {
            return Ok(None);
        };
        classes.append(&mut one);
    }
    if classes.is_empty() {
        return Ok(None);
    }
    if (word.ends_with("imidoyl") || word.ends_with("thioyl"))
        && classes.iter().all(|c| c.is_halide())
    {
        let Some(acyl) = parse_functional_acyl_structure(word)? else { return Ok(None) };
        if !matches!(acyl.kinds(), [FunctionalAcylKind::Imino | FunctionalAcylKind::Thio]) {
            return Ok(None);
        }
        let graph = attach_classes_to_free_valences(acyl.graph(), &classes)?;
        let Some(site) = functional_halide_site(&graph)? else { return Ok(None) };
        let syntax_qualified = acyl.source_qualified() && acyl.source_issue.is_none()
            && render_class_words(&classes)? == class_words;
        return Ok(Some(ParsedAcylClassName {
            graph,
            functional_halide: Some(site),
            occurrences: vec![],
            parent_ast: AcylParentAst::Mono(acyl.reference.acid_ast),
            syntax_qualified,
            general_form: acyl.reference.general,
            general_use_proven: true,
        }));
    }
    let Some(p) = parse_mapped_carboacyl(word)? else {
        return Ok(None);
    };
    let mixed = p
        .acid_ast
        .prefixes
        .iter()
        .any(|p| matches!(p, super::organic_parser::OrganicPrefixAst::Carboxy { .. }));
    let parent_ast = if p.sites.len() == 1 {
        AcylParentAst::Mono(p.acid_ast)
    } else {
        AcylParentAst::Polyacid(p.acid_ast)
    };
    let (fragment, general, qualified, general_use_proven) =
        (p.fragment, p.general, p.qualified, !mixed);
    if fragment
        .free_valence_topology()
        .map_err(invalid)?
        .sites
        .len()
        != classes.len()
    {
        return Err(invalid(
            "explicit class count disagrees with actual acyl attachment count",
        ));
    }
    let graph = attach_classes_to_free_valences(&fragment, &classes)?;
    // P-65.5.2.1/P-12.4: compare actual interpretations, never the namer.
    if classes.iter().any(|c| *c != classes[0]) {
        if classes.len() > 2 {
            return Err(NamingFailure::Unresolved {
                message:
                    "unmarked mixed polyacyl class sites have no implemented unique interpretation"
                        .into(),
                rule_area: "P-65.5.2.1 class-site assignment".into(),
                causes: vec![],
            });
        }
        let swapped = attach_classes_to_free_valences(&fragment, &[classes[1], classes[0]])?;
        if !graph.is_isomorphic_to(&swapped).map_err(invalid)? {
            return Err(NamingFailure::Unresolved {
                message: "different nonisomorphic class placements require explicit site grammar"
                    .into(),
                rule_area: "P-65.5.2.1 class-site assignment".into(),
                causes: vec![],
            });
        }
    }
    let syntax_qualified = qualified && render_class_words(&classes)? == class_words;
    let occurrences = acyl_class_occurrences(&graph)?;
    Ok(Some(ParsedAcylClassName {
        graph,
        occurrences,
        functional_halide: None,
        parent_ast,
        syntax_qualified,
        general_form: general,
        general_use_proven,
    }))
}

// P-12.4: optional parent/name selection never admits or erases the
// independently interpreted complete molecular graph.
// P-65.5.3.3 and P-65.5.4 carry their own source qualifications.
// Neither operation can fill a free valence on an ordinary oxo acyl.
pub(crate) fn name_derivative(
    graph: &ChemicalGraphV1,
    kind: NameKind,
) -> Result<Option<NamingResult>, NamingFailure> {
    if let Some(named) = super::p65_carbonic_halides::cyanic_name(graph, kind)? {
        return Ok(Some(named));
    }
    super::p65_halide_substituents::acid_name(graph, kind)
}

pub(crate) fn parse_derivative(
    input: &NameInput,
    context: Context,
    evidence: &mut Option<crate::name_analysis::NameEvidence>,
) -> Result<Option<NameParseResult>, NamingFailure> {
    use super::acid_replacement::finish;
    if let Some(source) = super::p65_carbonic_halides::cyanic_source(&input.name)? {
        return finish(input, context, evidence, source, "P-65.5.3.3", super::p65_carbonic_halides::cyanic_name);
    }
    if let Some(source) = super::p65_halide_substituents::acid_source(&input.name)? {
        return finish(input, context, evidence, source, "P-65.5.4", super::p65_halide_substituents::acid_name);
    }
    Ok(None)
}

pub(crate) fn parse_public(
    input: &NameInput,
    context: Context,
    evidence: &mut Option<crate::name_analysis::NameEvidence>,
) -> Result<Option<NameParseResult>, NamingFailure> {
    let Some(parsed) = parse_acyl_class_structure(&input.name)? else {
        return Ok(None);
    };
    if context == Context::Substituent {
        return Err(unsupported(
            "complete acyl-class compound is Molecular, not a substituent attachment",
        ));
    }
    let mut preferred_issue=None;
    let (selected, resolved) = match plan_acyl_class(&parsed.graph) {
        Ok(Some(p)) => {
            preferred_issue=p.preferred_issue();
            let r = p.pin_is_resolved();
            (
                p.render(if r {
                    NameKind::Preferred
                } else {
                    NameKind::Systematic
                }),
                r,
            )
        }
        Ok(None) => (
            Err(unsupported(
                "preferred acyl-class parent selection unavailable for independently parsed structure",
            )),
            false,
        ),
        Err(e) => (Err(e), false),
    };
    let designation = if !parsed.syntax_qualified {
        None
    } else if parsed.general_form || !resolved&&parsed.general_use_proven {
        Some(super::general::NameDesignation::GeneralSystematic)
    } else if resolved {
        Some(super::general::NameDesignation::Preferred)
    } else {
        None
    };
    let mut proof = crate::name_analysis::NameEvidence::from_selection(
        &input.name,
        designation,
        Some(false),
        &selected,
        "P-65.1.7/P-65.5",
    );
    if parsed.syntax_qualified && parsed.general_use_proven {
        proof.supplied.general_use = Some(true);
        if !resolved {
            proof.supplied.qualification_issue = preferred_issue.clone().or_else(||selected.as_ref().err().cloned());
        }
    }
    if selected.is_ok() && !resolved {
        proof.canonical.general_use = Some(true);
        proof.canonical.qualification_issue = preferred_issue.clone();
    }
    proof.supplied.check(input.kind)?;
    *evidence = Some(proof);
    let (canonical_name, kind, decisions, warnings) = match selected {
        Ok(n) => (n.name, n.kind, n.decisions, n.warnings),
        Err(e) => (
            input.name.clone(),
            NameKind::Systematic,
            vec![super::plan::decision(
                "P-65.1.7.1",
                "interpreted actual acyl/class attachments before unavailable preferred analysis",
            )],
            vec![format!(
                "Canonical analysis unavailable: {e:?}; structure retained"
            )],
        ),
    };
    Ok(Some(NameParseResult {
        graph: parsed.graph,
        canonical_name,
        kind,
        language: NamingLanguage::English,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings,
    }))
}
pub(crate) fn supplied_designation(name: &str) -> Option<Option<super::general::NameDesignation>> {
    let parsed = parse_acyl_class_structure(name).ok()??;
    if !parsed.syntax_qualified {
        return Some(None);
    }
    if parsed.general_form || parsed.general_use_proven && !plan_acyl_class(&parsed.graph).ok().flatten().is_some_and(|p|p.pin_is_resolved()) {
        return Some(Some(super::general::NameDesignation::GeneralSystematic));
    }
    Some(
        plan_acyl_class(&parsed.graph)
            .ok()
            .flatten()
            .filter(|p| p.pin_is_resolved())
            .map(|_| super::general::NameDesignation::Preferred),
    )
}
fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}
fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-65.1.7/P-65.5 mapped acyl-class composition".into(),
    }
}
