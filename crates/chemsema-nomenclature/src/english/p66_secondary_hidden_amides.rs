//! P-66.1.2-.3 secondary/tertiary amides and "hidden" amides.

use super::p66_chalcogen_amides::{name_p66_1_4_preferred, parse_p66_1_4};
use super::p66_primary_amides::{name_p66_1_1_1_2_preferred, parse_p66_1_1_1_2};
use super::{
    alkane::name_hydrocarbon_substituent, parse_p29_acyclic_prefix,
    parse_p29_saturated_cyclic_prefix, parse_p32_substituent_name,
};
use crate::ChemicalGraphV1;
use crate::graph::{
    AtomV1, BondKind, BondV1, ComponentV1, FreeValenceOrderV1, FreeValenceSiteV1,
    FreeValenceTopologyV1, IndexedGraph, RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P66123ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
enum Method {
    SecondaryOrTertiary,
    HiddenPreferredPseudoketone,
    HiddenGeneralAcyl,
}

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    method: Method,
}

const SOURCE_NAMES: &[SourceName] = &[
    // P-66.1.2: use the senior primary amide as parent and cite every other
    // acyl group at nitrogen. Azane/amine-parent and old di-/tri-amide names
    // are explicitly displaced for these structures.
    pin(
        "N-(furan-2-carbonyl)furan-2-carboxamide",
        "O1C(=CC=C1)C(=O)NC(=O)C=1OC=CC1",
        Method::SecondaryOrTertiary,
    ),
    pin(
        "N-acetyl-N-(naphthalen-2-yl)benzamide",
        "C(C)(=O)N(C(C1=CC=CC=C1)=O)C1=CC2=CC=CC=C2C=C1",
        Method::SecondaryOrTertiary,
    ),
    // P-66.1.3/P-64.3: an acyl group on a heterocyclic nitrogen is a
    // pseudoketone for a PIN. The older N-acyl heterocycle construction
    // remains available only in general nomenclature.
    pin(
        "1-(piperidin-1-yl)ethan-1-one",
        "N1(CCCCC1)C(C)=O",
        Method::HiddenPreferredPseudoketone,
    ),
    general(
        "1-acetylpiperidine",
        "N1(CCCCC1)C(C)=O",
        Method::HiddenGeneralAcyl,
    ),
    pin(
        "1-(3,4-dihydroquinolin-1(2H)-yl)propan-1-one",
        "N1(CCCC2=CC=CC=C12)C(CC)=O",
        Method::HiddenPreferredPseudoketone,
    ),
    general(
        "1-propanoyl-1,2,3,4-tetrahydroquinoline",
        "N1(CCCC2=CC=CC=C12)C(CC)=O",
        Method::HiddenGeneralAcyl,
    ),
    general(
        "1-propionyl-1,2,3,4-tetrahydroquinoline",
        "N1(CCCC2=CC=CC=C12)C(CC)=O",
        Method::HiddenGeneralAcyl,
    ),
];

const REJECTED: &[&str] = &[
    // P-66.1.2, PDF pp. 647-648.
    "diformylazane",
    "diformylamine",
    "diformamide",
    "diacetylazanyl",
    "diacetamido",
    "acetyl(benzoyl)azane",
    "acetyl(benzoyl)amine",
    "di(furan-2-carbonyl)azane",
    "di(furan-2-carbonyl)amine",
    "tri(cyclohexanecarbonyl)azane",
    "tri(cyclohexanecarbonyl)amine",
    "acetyl(benzoyl)(3-chloropropanoyl)azane",
    "acetyl(benzoyl)(3-chloropropanoyl)amine",
    "diacetyl(cyclopentyl)azane",
    "diacetyl(cyclopentyl)amine",
    "acetyl(benzoyl)(naphthalen-2-yl)azane",
    "acetyl(benzoyl)(naphthalen-2-yl)amine",
];

const fn pin(name: &'static str, smiles: &'static str, method: Method) -> SourceName {
    SourceName {
        name,
        kind: NameKind::Preferred,
        smiles,
        method,
    }
}

const fn general(name: &'static str, smiles: &'static str, method: Method) -> SourceName {
    SourceName {
        name,
        kind: NameKind::Systematic,
        smiles,
        method,
    }
}

pub(crate) fn p66_1_2_3_rejected_name(name: &str) -> bool {
    if REJECTED.contains(&name) {
        return true;
    }
    // P-66.1.2 + P-41/P-44: a syntactically supported N-acyl name is also
    // a hard rejection when its reconstructed graph selects a different
    // senior primary amide.  Surface this through the public parser instead
    // of allowing an unrelated later route to replace the diagnostic.
    let Ok(Some(graph)) = parse_generated_multiacyl_name(name) else {
        return false;
    };
    name_with_kind(&graph, NameKind::Preferred).is_ok_and(|named| named.name != name)
}

pub(crate) fn name_p66_1_2_3_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p66_1_2_3_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Systematic)
}

fn name_with_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    // P-66.1.2: mapped carbon-acyl N composition owns its complete
    // actual domain before any remaining unmigrated source inventory.
    if let Some(plan)=super::amide_plan::plan_substituted_amide(graph)? {
        if plan.nitrogen_children().iter().any(|c|matches!(c.structure,super::plan::SubstituentStructure::Acyl {..})) {return plan.render();}
    }
    for source in SOURCE_NAMES.iter().filter(|source| source.kind == kind) {
        if graph
            .is_isomorphic_to(&source_graph(source)?)
            .map_err(invalid)?
        {
            return Ok(result(source));
        }
    }
    if graph
        .is_isomorphic_to(&n_acetylacetamido_graph()?)
        .map_err(invalid)?
    {
        return match kind {
            NameKind::Preferred => Ok(fragment_result(
                "N-acetylacetamido",
                NameKind::Preferred,
                "selected the senior primary-amide-derived prefix and cited the second acetyl group at nitrogen",
            )),
            NameKind::Systematic => Ok(fragment_result(
                "diacetylamino",
                NameKind::Systematic,
                "recognized the displayed general prefix while retaining N-acetylacetamido as the preferred prefix",
            )),
            _ => Err(unsupported(
                "P-66.1.2 fragment has no reviewed name in the requested category",
            )),
        };
    }
    if kind == NameKind::Preferred {
        // P-66.1.2 + P-41 class 11 + P-42/P-44: recover each carbonyl or
        // chalcogen-acyl component as the corresponding primary amide, select
        // first the corresponding-acid family and then its senior parent
        // hydride, and cite every remaining acyl component at nitrogen. This
        // is the executable rule; the source examples above remain independent
        // regression fixtures rather than a name table.
        if let Some(name) = generated_multiacyl_name(graph)? {
            return Ok(generated_mixed_multiacyl_result(&name));
        }
        if let Some(name) = generated_hidden_amide_name(graph)? {
            return Ok(generated_hidden_amide_result(&name));
        }
    } else if kind == NameKind::Systematic
        && let Some(name) = generated_hidden_amide_general_name(graph)?
    {
        return Ok(generated_hidden_amide_general_result(&name));
    }
    Err(unsupported(
        "graph is outside the currently implemented P-66.1.2-.3 structures",
    ))
}

pub(crate) fn parse_p66_1_2_3(
    name: &str,
    kind: NameKind,
) -> Result<P66123ParseResult, NamingFailure> {
    if REJECTED.contains(&name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("{name} is explicitly displaced by P-66.1.2"),
        });
    }
    // P-12/P-66.1.2: covered carbon-acyl sources construct a full
    // typed graph and prove their suffix/N mapping. The legacy generated
    // string-equality admission below is not used for this migrated domain.
    if let Some(designation)=super::organic_parser::amide_name_designation(name).or_else(||super::organic_parser::external_terminal_name_designation(name)) {
        if let Some(parsed)=super::organic_parser::parse_organic_name(name)? {
            if let Some(plan)=super::amide_plan::plan_substituted_amide(&parsed.graph)? {
                if plan.nitrogen_children().iter().any(|c|matches!(c.structure,super::plan::SubstituentStructure::Acyl {..})) {
                    if !designation.is_some_and(|d|d.satisfies(kind)){return Err(unsupported("mapped N-acyl source does not meet the requested designation"));}
                    return Ok(P66123ParseResult {graph:parsed.graph,canonical_name:name.into(),decisions:plan.render()?.decisions,kind});
                }
            }
        }
    }
    if p66_1_2_3_rejected_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!(
                "{name} does not use the senior primary-amide parent required by P-66.1.2"
            ),
        });
    }
    if (name == "N-acetylacetamido" && kind == NameKind::Preferred)
        || (name == "diacetylamino" && kind == NameKind::Systematic)
    {
        let graph = n_acetylacetamido_graph()?;
        let named = name_with_kind(&graph, kind)?;
        return Ok(P66123ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    // P-66.1.2-.3: preserve the graph representation and exact decision
    // attached to each directly reviewed printed example before entering
    // the open generative grammar.  This also avoids silently normalizing a
    // displayed Kekule source graph through a different aromatic adapter.
    if let Some(source) = SOURCE_NAMES
        .iter()
        .find(|source| source.name == name && source.kind == kind)
    {
        let graph = source_graph(source)?;
        return Ok(P66123ParseResult {
            graph,
            canonical_name: source.name.into(),
            decisions: result(source).decisions,
            kind,
        });
    }
    if kind == NameKind::Preferred
        && let Some(graph) = parse_generated_multiacyl_name(name)?
    {
        let named = name_with_kind(&graph, kind)?;
        if named.name != name {
            return Err(NamingFailure::InvalidInput {
                message: format!(
                    "P-66.1.2 name is not canonical; the senior primary amide gives `{}`",
                    named.name
                ),
            });
        }
        return Ok(P66123ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    if kind == NameKind::Preferred
        && let Some(graph) = parse_generated_hidden_amide_name(name)?
    {
        let named = name_with_kind(&graph, kind)?;
        if named.name != name {
            return Err(NamingFailure::InvalidInput {
                message: format!(
                    "P-66.1.3 hidden-amide name is not canonical; use `{}`",
                    named.name
                ),
            });
        }
        return Ok(P66123ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    if kind == NameKind::Systematic
        && let Some(graph) = parse_generated_hidden_amide_general_name(name)?
    {
        let named = name_with_kind(&graph, kind)?;
        if named.name != name {
            return Err(NamingFailure::InvalidInput {
                message: format!(
                    "P-66.1.3 general hidden-amide name is not canonical; use `{}`",
                    named.name
                ),
            });
        }
        return Ok(P66123ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    Err(unsupported(
        "name is not in the implemented P-66.1.2-.3 grammar",
    ))
}

#[derive(Debug)]
struct MultiacylCandidate {
    primary_graph: ChemicalGraphV1,
    primary_name: String,
    acid_family_rank: usize,
    replacement_rank: usize,
    profile: ParentSeniorityProfile,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum AcylCenterKind {
    Carbonyl,
    CarbonChalcogen { element: u8 },
    Chalcogen { element: u8, oxo_count: usize },
}

#[derive(Debug, Clone, PartialEq, Eq)]
enum ParentSeniorityProfile {
    // P-44.2.1.2-.8 coordinates for the ring carrying an external
    // carboxamide carbon.  The current constructor admits ordinary ring
    // systems for which these graph facts are unambiguous.
    Ring {
        has_nitrogen: bool,
        earliest_non_nitrogen_heteroatom: usize,
        ring_count: usize,
        skeletal_atoms: usize,
        heteroatom_count: usize,
        heteroatom_counts_by_seniority: Vec<usize>,
    },
    // P-44.3.1-.3 coordinates.  Carbon-only chains have zero acyclic
    // heteroatoms, but the fields remain explicit so the priority is not
    // replaced by a raw atom-count shortcut.
    Chain {
        acyclic_heteroatoms: usize,
        skeletal_atoms: usize,
        heteroatom_counts_by_seniority: Vec<usize>,
    },
}

// P-66.1.2/P-44: expose the existing structural primary-parent
// comparison to the mapped N-child owner. No whole-name comparison selects
// the source parent; equivalent primary graphs may share one representative.
pub(crate) fn mapped_carbon_multiacyl_center(g:&ChemicalGraphV1,nitrogen:&str,context:super::amide_plan::AmideParentContext<'_>)->Result<Option<String>,NamingFailure> {
    let indexed=IndexedGraph::from_chemical_graph(g).map_err(invalid)?;
    let Some(n)=indexed.atoms.iter().position(|a|a.id==nitrogen)else{return Ok(None);};
    let centers=indexed.adjacency[n].iter().copied().filter_map(|c|perceive_acyl_center(&indexed,n,c).map(|kind|(c,kind))).collect::<Vec<_>>();
    if !(2..=3).contains(&centers.len())||centers.iter().any(|(_,k)|*k!=AcylCenterKind::Carbonyl){return Ok(None);}
    let mut claimed=std::collections::HashSet::from([n]);let mut candidates=Vec::new();
    for (c,_) in &centers {
        let branch=branch_without_atom(&indexed,*c,n);
        // P-12.4/P-66.1.3/.5: prove separate original N components
        // before restoring any precursor H. A cyclic imide can reconnect
        // to another N neighbor and would leave its other cut site invalid.
        if indexed.adjacency[n].iter().any(|other|*other!=*c&&branch.contains(other)){return Ok(None);}
        if branch.iter().any(|id|!claimed.insert(*id)){return Ok(None);}
        let primary=induced_primary_amide_graph(g,&indexed,*c,&branch)?;
        // P-44/P-66.1.2: retain the actual common parent map; halogen
        // and other detachable atoms are not skeletal parent atoms. A parent
        // outside this migrated carbon family remains with its existing owner.
        // P-66.1.1.4.3/P-66.1.2: a source-bound amido prefix keeps
        // its actual amide carbon as suffix reference; a COOH in that
        // fragment remains real carboxy. Only complete molecules invoke P41.
        let parent=match context {
            super::amide_plan::AmideParentContext::CompleteMolecule=>super::plan::plan_organic_graph(&primary)?,
            super::amide_plan::AmideParentContext::AmidoPrefix {..}|super::amide_plan::AmideParentContext::AmidoLink {..}=>
                super::plan::plan_amido_reference(&primary,&std::collections::BTreeSet::from([indexed.atoms[*c].id.clone()]))?,
        };
        let Some(parent)=parent.and_then(|p|p.structure)else{return Ok(None);};
        use super::plan::ParentFamily as F;
        let profile=match parent.parent_family() {
            F::SaturatedCarbonChain|F::UnsaturatedCarbonChain=>ParentSeniorityProfile::Chain {acyclic_heteroatoms:0,skeletal_atoms:parent.numbering().len(),heteroatom_counts_by_seniority:vec![]},
            F::BenzamideParent|F::SaturatedCarbonRing=>ParentSeniorityProfile::Ring {has_nitrogen:false,earliest_non_nitrogen_heteroatom:usize::MAX,ring_count:1,skeletal_atoms:parent.numbering().len(),heteroatom_count:0,heteroatom_counts_by_seniority:vec![]},
            _=>return Ok(None),
        };
        candidates.push((primary,profile));
    }
    let mut best=0;
    for i in 1..candidates.len(){if compare_parent_seniority_profiles(&candidates[i].1,&candidates[best].1).is_lt(){best=i;}}
    for (i,(graph,profile)) in candidates.iter().enumerate(){
        if i!=best&&compare_parent_seniority_profiles(profile,&candidates[best].1).is_eq()&&!graph.is_isomorphic_to(&candidates[best].0).map_err(invalid)? {
            return Err(NamingFailure::Unresolved {message:"non-equivalent N-acyl primary parents remain tied under the implemented P44 profile".into(),rule_area:"P-66.1.2/P-44".into(),causes:vec![]});
        }
    }
    Ok(Some(indexed.atoms[centers[best].0].id.clone()))
}

// P-66.1.2: recognize a complete carbonyl or chalcogen multiacyl nitrogen
// rather than a spelling pattern. All atoms other than the central nitrogen
// must belong to one of two or three independently nameable acyl components.
fn generated_multiacyl_name(graph: &ChemicalGraphV1) -> Result<Option<String>, NamingFailure> {
    if !graph.stereo.is_empty() || graph.components.len() != 1 {
        return Ok(None);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    for nitrogen in 0..indexed.atoms.len() {
        let atom = &indexed.atoms[nitrogen];
        if atom.atomic_number != 7 || atom.formal_charge != 0 || atom.radical != RadicalState::None
        {
            continue;
        }
        let acyl_centres = indexed.adjacency[nitrogen]
            .iter()
            .copied()
            .filter_map(|neighbor| {
                perceive_acyl_center(&indexed, nitrogen, neighbor).map(|kind| (neighbor, kind))
            })
            .collect::<Vec<_>>();
        let other_substituents = indexed.adjacency[nitrogen]
            .iter()
            .copied()
            .filter(|neighbor| acyl_centres.iter().all(|(center, _)| center != neighbor))
            .collect::<Vec<_>>();
        if !(2..=3).contains(&acyl_centres.len())
            || other_substituents.len() > 1
            || atom.implicit_hydrogens as usize + indexed.adjacency[nitrogen].len() != 3
        {
            continue;
        }
        let mut candidates = Vec::with_capacity(acyl_centres.len());
        let mut claimed = std::collections::HashSet::from([nitrogen]);
        for (center, kind) in acyl_centres {
            let branch = branch_without_atom(&indexed, center, nitrogen);
            if branch.iter().any(|index| !claimed.insert(*index)) {
                return Err(invalid(
                    "P-66.1.2 acyl components overlap away from nitrogen",
                ));
            }
            candidates.push(multiacyl_candidate(graph, &indexed, center, kind, &branch)?);
        }
        let parent = select_senior_multiacyl_candidate(&candidates)?;
        let mut prefixes = candidates
            .iter()
            .enumerate()
            .filter(|(index, _)| *index != parent)
            .map(|(_, candidate)| primary_amide_to_acyl_prefix(&candidate.primary_name))
            .collect::<Result<Vec<_>, _>>()?;
        // P-66.1.2, PDF p. 648: after the senior primary amide is selected,
        // a third nonacyl group on nitrogen is cited alongside the junior
        // acyl prefix. Name that complete graph branch through P-29/P-46;
        // the cyclopentyl and naphthalen-2-yl source examples are instances,
        // not a finite list of the rule.
        for substituent in other_substituents {
            let branch = branch_without_atom(&indexed, substituent, nitrogen);
            if branch.iter().any(|index| !claimed.insert(*index)) {
                return Err(invalid(
                    "P-66.1.2 nitrogen substituent overlaps an acyl component",
                ));
            }
            let branch_set = branch
                .iter()
                .copied()
                .collect::<std::collections::HashSet<_>>();
            let excluded = (0..indexed.atoms.len())
                .filter(|index| !branch_set.contains(index))
                .collect::<std::collections::HashSet<_>>();
            let rendered = if cycle_core(&indexed, &excluded).is_empty() {
                name_hydrocarbon_substituent(substituent, nitrogen, &indexed)
                    .ok_or_else(|| unsupported("P-66.1.2 nonacyl nitrogen substituent"))?
                    .rendered
            } else {
                let fragment =
                    induced_monovalent_substituent_graph(graph, &indexed, substituent, &branch)?;
                // P-57.1.2: the retained mononuclear prefix `phenyl` is
                // preferred to systematic cyclohexa-1,3,5-trien-1-yl.
                // Recognize its graph independently of atom identifiers.
                if is_unsubstituted_phenyl_fragment(&fragment) {
                    "phenyl".into()
                } else {
                    super::name_p32_substituent_graph(&fragment)?.name
                }
            };
            prefixes.push(rendered);
        }
        if claimed.len() != indexed.atoms.len() {
            return Ok(None);
        }
        prefixes.sort_by(|left, right| {
            super::preferred::compare_iupac_alphanumerical_names(left, right)
        });
        return Ok(Some(render_multiacyl_name(
            &candidates[parent].primary_name,
            &prefixes,
        )?));
    }
    Ok(None)
}

// P-66.1.3/P-64.3: an acyl group on a heterocyclic nitrogen is a
// pseudoketone in preferred nomenclature. This open constructor covers a
// saturated one-nitrogen monocycle and a nameable saturated carbon acyl
// parent; the two printed structures remain regression examples, not the
// implementation domain.
fn generated_hidden_amide_name(graph: &ChemicalGraphV1) -> Result<Option<String>, NamingFailure> {
    if !graph.stereo.is_empty() || graph.components.len() != 1 {
        return Ok(None);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    for nitrogen in 0..indexed.atoms.len() {
        let atom = &indexed.atoms[nitrogen];
        if atom.atomic_number != 7
            || atom.formal_charge != 0
            || atom.radical != RadicalState::None
            || atom.implicit_hydrogens != 0
            || indexed.adjacency[nitrogen].len() != 3
        {
            continue;
        }
        let acyl_centres = indexed.adjacency[nitrogen]
            .iter()
            .copied()
            .filter_map(|neighbor| {
                perceive_acyl_center(&indexed, nitrogen, neighbor).and_then(|kind| {
                    matches!(
                        kind,
                        AcylCenterKind::Carbonyl | AcylCenterKind::CarbonChalcogen { .. }
                    )
                    .then_some((neighbor, kind))
                })
            })
            .collect::<Vec<_>>();
        if acyl_centres.len() != 1 {
            continue;
        }
        let (carbonyl, acyl_kind) = acyl_centres[0];
        // P-66.1.3/P-41/P-64.7.1: the original N-ring carbonyl is
        // a pseudoketone. Its private primary amide cannot outrank an
        // actual senior suffix on the whole molecule.
        if acyl_kind == AcylCenterKind::Carbonyl {
            let facts=crate::chemistry::functional_occurrences(graph).map_err(invalid)?;
            if super::plan::has_noncarbon_oxoacid(graph)
                || super::plan::principal_functional_class(graph,&facts)!=Some("ketones") {continue;}
        }
        let ring_branch = branch_without_atom(&indexed, nitrogen, carbonyl);
        let ring_set = ring_branch
            .iter()
            .copied()
            .collect::<std::collections::HashSet<_>>();
        if ring_set.len() < 3
            || ring_set
                .iter()
                .any(|index| !matches!(indexed.atoms[*index].atomic_number, 6 | 7))
            || ring_set
                .iter()
                .filter(|index| indexed.atoms[**index].atomic_number == 7)
                .count()
                != 1
            || graph.bonds.iter().any(|bond| {
                let left = indexed_atom_index(&indexed, &bond.atoms[0]);
                let right = indexed_atom_index(&indexed, &bond.atoms[1]);
                ring_set.contains(&left)
                    && ring_set.contains(&right)
                    && bond.kind != BondKind::Single
            })
        {
            continue;
        }
        let excluded = (0..indexed.atoms.len())
            .filter(|index| !ring_set.contains(index))
            .collect::<std::collections::HashSet<_>>();
        let core = cycle_core(&indexed, &excluded);
        if core != ring_set {
            continue;
        }

        let acyl_branch = branch_without_atom(&indexed, carbonyl, nitrogen);
        let primary = induced_primary_amide_graph(graph, &indexed, carbonyl, &acyl_branch)?;
        let primary_name = match acyl_kind {
            AcylCenterKind::Carbonyl => name_p66_1_1_1_2_preferred(&primary)?.name,
            AcylCenterKind::CarbonChalcogen { .. } => name_p66_1_4_preferred(&primary)?.name,
            AcylCenterKind::Chalcogen { .. } => unreachable!("filtered acyl kinds"),
        };
        let Some(ketone_parent) = primary_amide_to_terminal_pseudoketone_parent(&primary_name)
        else {
            continue;
        };
        let Some(prefix) = saturated_aza_monocycle_prefix_name(ring_set.len()) else {
            continue;
        };
        let boundary = if ketone_parent.starts_with(|character: char| character.is_ascii_digit()) {
            "-"
        } else {
            ""
        };
        return Ok(Some(format!("1-({prefix}){boundary}{ketone_parent}")));
    }
    Ok(None)
}

fn primary_amide_to_terminal_ketone_parent(name: &str) -> Option<String> {
    if name == "acetamide" {
        return Some("ethan-1-one".into());
    }
    let stem = name.strip_suffix("amide")?;
    stem.ends_with("an").then(|| format!("{stem}-1-one"))
}

fn primary_amide_to_terminal_pseudoketone_parent(name: &str) -> Option<String> {
    if let Some(parent) = primary_amide_to_terminal_ketone_parent(name) {
        return Some(parent);
    }
    for (amide, suffix) in [
        ("thioamide", "thione"),
        ("selenoamide", "selone"),
        ("telluroamide", "tellone"),
    ] {
        if let Some(stem) = name.strip_suffix(amide)
            && stem.ends_with('e')
        {
            return Some(format!("{stem}-1-{suffix}"));
        }
    }
    None
}

fn terminal_ketone_parent_to_primary_amide(name: &str) -> Option<String> {
    if name == "ethan-1-one" {
        return Some("acetamide".into());
    }
    let stem = name.strip_suffix("-1-one")?;
    stem.ends_with("an").then(|| format!("{stem}amide"))
}

fn terminal_pseudoketone_parent_to_primary_amide(name: &str) -> Option<String> {
    if let Some(primary) = terminal_ketone_parent_to_primary_amide(name) {
        return Some(primary);
    }
    for (suffix, amide) in [
        ("thione", "thioamide"),
        ("selone", "selenoamide"),
        ("tellone", "telluroamide"),
    ] {
        let ending = format!("-1-{suffix}");
        if let Some(stem) = name.strip_suffix(ending.as_str())
            && stem.ends_with('e')
        {
            return Some(format!("{stem}{amide}"));
        }
    }
    None
}

fn generated_hidden_amide_general_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    let Some(pin) = generated_hidden_amide_name(graph)? else {
        return Ok(None);
    };
    let Some(body) = pin.strip_prefix("1-(") else {
        return Ok(None);
    };
    let Some(close) = body.find(')') else {
        return Ok(None);
    };
    let ring_prefix = &body[..close];
    let ketone_parent = body[close + 1..]
        .strip_prefix('-')
        .unwrap_or(&body[close + 1..]);
    let Some(primary_name) = terminal_pseudoketone_parent_to_primary_amide(ketone_parent) else {
        return Ok(None);
    };
    let acyl = primary_amide_to_acyl_prefix(&primary_name)?;
    let Some(ring_parent) = saturated_aza_monocycle_parent_from_prefix(ring_prefix) else {
        return Ok(None);
    };
    let rendered_acyl = if simple_acyl_prefix(&acyl) {
        acyl
    } else {
        format!("({acyl})")
    };
    Ok(Some(format!("1-{rendered_acyl}{ring_parent}")))
}

fn saturated_aza_monocycle_prefix_name(ring_size: usize) -> Option<&'static str> {
    // P-22.2.2/P-29.3.3: retained aziridine, azetidine, pyrrolidine and
    // piperidine parent names, followed by the Hantzsch-Widman saturated
    // azepane/azocane names, lose the N-H hydrogen at locant 1.
    match ring_size {
        3 => Some("aziridin-1-yl"),
        4 => Some("azetidin-1-yl"),
        5 => Some("pyrrolidin-1-yl"),
        6 => Some("piperidin-1-yl"),
        7 => Some("azepan-1-yl"),
        8 => Some("azocan-1-yl"),
        _ => None,
    }
}

fn saturated_aza_monocycle_parent_name(ring_size: usize) -> Option<&'static str> {
    match ring_size {
        3 => Some("aziridine"),
        4 => Some("azetidine"),
        5 => Some("pyrrolidine"),
        6 => Some("piperidine"),
        7 => Some("azepane"),
        8 => Some("azocane"),
        _ => None,
    }
}

fn saturated_aza_monocycle_parent_from_prefix(prefix: &str) -> Option<&'static str> {
    (3..=8).find_map(|size| {
        (saturated_aza_monocycle_prefix_name(size) == Some(prefix))
            .then(|| saturated_aza_monocycle_parent_name(size))
            .flatten()
    })
}

fn parse_saturated_aza_monocycle_prefix(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let Some(size) = (3..=8).find(|size| saturated_aza_monocycle_prefix_name(*size) == Some(name))
    else {
        return Ok(None);
    };
    let mut atoms = Vec::with_capacity(size);
    atoms.push(AtomV1 {
        id: "p6613-n1".into(),
        atomic_number: 7,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::Doublet,
        implicit_hydrogens: 0,
    });
    for index in 1..size {
        atoms.push(AtomV1 {
            id: format!("p6613-c{}", index + 1),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 2,
        });
    }
    let mut bonds = Vec::with_capacity(size);
    for index in 0..size {
        bonds.push(BondV1 {
            id: format!("p6613-ring-b{}", index + 1),
            atoms: [
                atoms[index].id.clone(),
                atoms[(index + 1) % size].id.clone(),
            ],
            kind: BondKind::Single,
            dative_direction: None,
        });
    }
    let atom_ids = atoms.iter().map(|atom| atom.id.clone()).collect();
    let graph = ChemicalGraphV1 {
        schema: crate::graph::CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        components: vec![ComponentV1 {
            id: "p6613-ring-c1".into(),
            atoms: atom_ids,
            count: 1,
        }],
        stereo: Vec::new(),
        assumptions: Vec::new(),
    };
    graph.validate().map_err(invalid)?;
    Ok(Some(graph))
}

fn perceive_acyl_center(
    indexed: &IndexedGraph,
    nitrogen: usize,
    center: usize,
) -> Option<AcylCenterKind> {
    if indexed.bond_kind(nitrogen, center) != Some(BondKind::Single) {
        return None;
    }
    if carbonyl_oxygen(indexed, nitrogen, center).is_some() {
        return Some(AcylCenterKind::Carbonyl);
    }
    if indexed.atoms[center].atomic_number == 6
        && let Some(element) = indexed.adjacency[center]
            .iter()
            .copied()
            .find(|neighbor| {
                matches!(indexed.atoms[*neighbor].atomic_number, 16 | 34 | 52)
                    && indexed.bond_kind(center, *neighbor) == Some(BondKind::Double)
                    && indexed.adjacency[*neighbor].len() == 1
            })
            .map(|neighbor| indexed.atoms[neighbor].atomic_number)
    {
        return Some(AcylCenterKind::CarbonChalcogen { element });
    }
    let element = indexed.atoms[center].atomic_number;
    if !matches!(element, 16 | 34 | 52) {
        return None;
    }
    let oxo_count = indexed.adjacency[center]
        .iter()
        .copied()
        .filter(|neighbor| {
            indexed.atoms[*neighbor].atomic_number == 8
                && indexed.bond_kind(center, *neighbor) == Some(BondKind::Double)
                && indexed.adjacency[*neighbor].len() == 1
        })
        .count();
    let carbon_parents = indexed.adjacency[center]
        .iter()
        .copied()
        .filter(|neighbor| indexed.atoms[*neighbor].atomic_number == 6)
        .count();
    (matches!(oxo_count, 1 | 2)
        && carbon_parents == 1
        && indexed.adjacency[center].len() == oxo_count + 2)
        .then_some(AcylCenterKind::Chalcogen { element, oxo_count })
}

fn carbonyl_oxygen(indexed: &IndexedGraph, nitrogen: usize, carbonyl: usize) -> Option<usize> {
    (indexed.atoms[carbonyl].atomic_number == 6
        && indexed.bond_kind(nitrogen, carbonyl) == Some(BondKind::Single))
    .then(|| {
        indexed.adjacency[carbonyl]
            .iter()
            .copied()
            .find(|&neighbor| {
                indexed.atoms[neighbor].atomic_number == 8
                    && indexed.bond_kind(carbonyl, neighbor) == Some(BondKind::Double)
                    && indexed.adjacency[neighbor].len() == 1
            })
    })
    .flatten()
}

fn branch_without_atom(indexed: &IndexedGraph, start: usize, removed: usize) -> Vec<usize> {
    let mut seen = std::collections::HashSet::from([removed]);
    let mut stack = vec![start];
    let mut branch = Vec::new();
    while let Some(atom) = stack.pop() {
        if !seen.insert(atom) {
            continue;
        }
        branch.push(atom);
        stack.extend(indexed.adjacency[atom].iter().copied());
    }
    branch
}

fn multiacyl_candidate(
    graph: &ChemicalGraphV1,
    indexed: &IndexedGraph,
    center: usize,
    kind: AcylCenterKind,
    branch: &[usize],
) -> Result<MultiacylCandidate, NamingFailure> {
    let primary_graph = induced_primary_amide_graph(graph, indexed, center, branch)?;
    primary_graph.validate().map_err(invalid)?;
    let primary_name = match kind {
        AcylCenterKind::CarbonChalcogen { .. } => name_p66_1_4_preferred(&primary_graph)?.name,
        _ => name_p66_1_1_1_2_preferred(&primary_graph)?.name,
    };
    let acid_family_rank = primary_amide_acid_family_rank(&primary_name)?;
    let replacement_rank = match kind {
        AcylCenterKind::Carbonyl | AcylCenterKind::Chalcogen { .. } => 0,
        AcylCenterKind::CarbonChalcogen { element } => match element {
            16 => 1,
            34 => 2,
            52 => 3,
            _ => return Err(unsupported("P-43 chalcogen replacement element")),
        },
    };
    let profile = primary_amide_parent_seniority_profile(&primary_graph, kind)?;
    Ok(MultiacylCandidate {
        primary_graph,
        primary_name,
        acid_family_rank,
        replacement_rank,
        profile,
    })
}

fn induced_primary_amide_graph(
    graph: &ChemicalGraphV1,
    indexed: &IndexedGraph,
    center: usize,
    branch: &[usize],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let ids = branch
        .iter()
        .map(|index| indexed.atoms[*index].id.as_str())
        .collect::<std::collections::HashSet<_>>();
    let mut atoms = graph
        .atoms
        .iter()
        .filter(|atom| ids.contains(atom.id.as_str()))
        .cloned()
        .collect::<Vec<_>>();
    let mut bonds = graph
        .bonds
        .iter()
        .filter(|bond| ids.contains(bond.atoms[0].as_str()) && ids.contains(bond.atoms[1].as_str()))
        .cloned()
        .collect::<Vec<_>>();
    let nitrogen_id = unique_atom_id(&atoms, "p6612-primary-n");
    atoms.push(AtomV1 {
        id: nitrogen_id.clone(),
        atomic_number: 7,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 2,
    });
    bonds.push(BondV1 {
        id: unique_bond_id(&bonds, "p6612-primary-b"),
        atoms: [indexed.atoms[center].id.clone(), nitrogen_id.clone()],
        kind: BondKind::Single,
        dative_direction: None,
    });
    let atom_ids = atoms.iter().map(|atom| atom.id.clone()).collect();
    Ok(ChemicalGraphV1 {
        schema: graph.schema.clone(),
        atoms,
        bonds,
        components: vec![ComponentV1 {
            id: "p6612-primary-c1".into(),
            atoms: atom_ids,
            count: 1,
        }],
        stereo: Vec::new(),
        assumptions: graph.assumptions.clone(),
    })
}

fn induced_monovalent_substituent_graph(
    graph: &ChemicalGraphV1,
    indexed: &IndexedGraph,
    attachment: usize,
    branch: &[usize],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let ids = branch
        .iter()
        .map(|index| indexed.atoms[*index].id.as_str())
        .collect::<std::collections::HashSet<_>>();
    let mut atoms = graph
        .atoms
        .iter()
        .filter(|atom| ids.contains(atom.id.as_str()))
        .cloned()
        .collect::<Vec<_>>();
    let attachment_id = &indexed.atoms[attachment].id;
    let free_atom = atoms
        .iter_mut()
        .find(|atom| atom.id == *attachment_id)
        .ok_or_else(|| invalid("P-66.1.2 substituent attachment is outside its graph branch"))?;
    if free_atom.radical != RadicalState::None {
        return Err(unsupported(
            "P-66.1.2 substituted radical cannot become a monovalent prefix",
        ));
    }
    free_atom.radical = RadicalState::Doublet;
    let bonds = graph
        .bonds
        .iter()
        .filter(|bond| ids.contains(bond.atoms[0].as_str()) && ids.contains(bond.atoms[1].as_str()))
        .cloned()
        .collect::<Vec<_>>();
    let atom_ids = atoms.iter().map(|atom| atom.id.clone()).collect();
    let fragment = ChemicalGraphV1 {
        schema: graph.schema.clone(),
        atoms,
        bonds,
        components: vec![ComponentV1 {
            id: "p6612-substituent-c1".into(),
            atoms: atom_ids,
            count: 1,
        }],
        stereo: Vec::new(),
        assumptions: graph.assumptions.clone(),
    };
    fragment.validate().map_err(invalid)?;
    Ok(fragment)
}

fn is_unsubstituted_phenyl_fragment(graph: &ChemicalGraphV1) -> bool {
    graph.atoms.len() == 6
        && graph.bonds.len() == 6
        && graph.atoms.iter().all(|atom| {
            atom.atomic_number == 6
                && atom.isotope.is_none()
                && atom.formal_charge == 0
                && matches!(atom.radical, RadicalState::None | RadicalState::Doublet)
        })
        && graph
            .atoms
            .iter()
            .filter(|atom| atom.radical == RadicalState::Doublet)
            .count()
            == 1
        && graph
            .bonds
            .iter()
            .filter(|bond| bond.kind == BondKind::Double)
            .count()
            == 3
        && IndexedGraph::from_chemical_graph(graph).is_ok_and(|indexed| {
            indexed
                .adjacency
                .iter()
                .all(|neighbors| neighbors.len() == 2)
        })
}

fn unique_atom_id(atoms: &[AtomV1], base: &str) -> String {
    (1..)
        .map(|number| format!("{base}{number}"))
        .find(|candidate| atoms.iter().all(|atom| atom.id != *candidate))
        .expect("unbounded atom identifier sequence")
}

fn unique_bond_id(bonds: &[BondV1], base: &str) -> String {
    (1..)
        .map(|number| format!("{base}{number}"))
        .find(|candidate| bonds.iter().all(|bond| bond.id != *candidate))
        .expect("unbounded bond identifier sequence")
}

fn indexed_atom_index(indexed: &IndexedGraph, id: &str) -> usize {
    indexed
        .atoms
        .iter()
        .position(|atom| atom.id == id)
        .expect("IndexedGraph was built from the bond-owning graph")
}

// P-41 Table 4.1 class 11 inherits the complete order of the corresponding
// acids. P-42.1 places the carboxylic/oic family before the S/Se/Te suffix
// acid families in this exact order; only a tie proceeds to P-44.
fn primary_amide_acid_family_rank(name: &str) -> Result<usize, NamingFailure> {
    for (suffix, rank) in [
        ("sulfonamide", 1),
        ("sulfinamide", 2),
        ("selenonamide", 3),
        ("seleninamide", 4),
        ("telluronamide", 5),
        ("tellurinamide", 6),
    ] {
        if name.ends_with(suffix) {
            return Ok(rank);
        }
    }
    if name.ends_with("amide") {
        return Ok(0);
    }
    Err(unsupported(
        "P-66.1.2 primary amide has no corresponding P-42 acid-family rank",
    ))
}

fn primary_amide_parent_seniority_profile(
    primary: &ChemicalGraphV1,
    kind: AcylCenterKind,
) -> Result<ParentSeniorityProfile, NamingFailure> {
    match kind {
        AcylCenterKind::Carbonyl => carbonyl_parent_seniority_profile(primary),
        AcylCenterKind::CarbonChalcogen { element } => {
            let mut oxygen_analogue = primary.clone();
            let indexed = IndexedGraph::from_chemical_graph(primary).map_err(invalid)?;
            let sites = indexed
                .atoms
                .iter()
                .enumerate()
                .filter(|(_, atom)| atom.atomic_number == element)
                .filter(|(index, _)| {
                    indexed.adjacency[*index].len() == 1
                        && indexed.bond_kind(*index, indexed.adjacency[*index][0])
                            == Some(BondKind::Double)
                })
                .map(|(index, _)| index)
                .collect::<Vec<_>>();
            if sites.len() != 1 {
                return Err(unsupported(
                    "P-66.1.4.2 primary component has no unique replaced carbonyl chalcogen",
                ));
            }
            oxygen_analogue.atoms[sites[0]].atomic_number = 8;
            carbonyl_parent_seniority_profile(&oxygen_analogue)
        }
        AcylCenterKind::Chalcogen { element, oxo_count } => {
            chalcogen_parent_seniority_profile(primary, element, oxo_count)
        }
    }
}

fn chalcogen_parent_seniority_profile(
    primary: &ChemicalGraphV1,
    element: u8,
    oxo_count: usize,
) -> Result<ParentSeniorityProfile, NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(primary).map_err(invalid)?;
    let mut matches = Vec::new();
    for nitrogen in 0..indexed.atoms.len() {
        if indexed.atoms[nitrogen].atomic_number != 7
            || indexed.atoms[nitrogen].implicit_hydrogens != 2
            || indexed.adjacency[nitrogen].len() != 1
        {
            continue;
        }
        let center = indexed.adjacency[nitrogen][0];
        if indexed.atoms[center].atomic_number != element
            || indexed.bond_kind(nitrogen, center) != Some(BondKind::Single)
        {
            continue;
        }
        let actual_oxo = indexed.adjacency[center]
            .iter()
            .copied()
            .filter(|neighbor| {
                indexed.atoms[*neighbor].atomic_number == 8
                    && indexed.bond_kind(center, *neighbor) == Some(BondKind::Double)
            })
            .count();
        let parents = indexed.adjacency[center]
            .iter()
            .copied()
            .filter(|neighbor| indexed.atoms[*neighbor].atomic_number == 6)
            .collect::<Vec<_>>();
        if actual_oxo == oxo_count && parents.len() == 1 {
            matches.push((center, parents[0]));
        }
    }
    if matches.len() != 1 {
        return Err(unsupported(
            "P-66.1.2 chalcogen acyl component has no unique primary-amide parent attachment",
        ));
    }
    let (center, parent_attachment) = matches[0];
    let parent_atoms = branch_without_atom(&indexed, parent_attachment, center)
        .into_iter()
        .collect::<std::collections::HashSet<_>>();
    parent_profile_from_subset(primary, &indexed, parent_attachment, &parent_atoms)
}

fn parent_profile_from_subset(
    graph: &ChemicalGraphV1,
    indexed: &IndexedGraph,
    attachment: usize,
    parent_atoms: &std::collections::HashSet<usize>,
) -> Result<ParentSeniorityProfile, NamingFailure> {
    let excluded = (0..indexed.atoms.len())
        .filter(|index| !parent_atoms.contains(index))
        .collect::<std::collections::HashSet<_>>();
    let core = cycle_core(indexed, &excluded);
    if !core.is_empty() {
        return ring_parent_seniority_profile(graph, indexed, &core);
    }
    if parent_atoms
        .iter()
        .any(|index| indexed.atoms[*index].atomic_number != 6)
        || graph.bonds.iter().any(|bond| {
            let left = indexed_atom_index(indexed, &bond.atoms[0]);
            let right = indexed_atom_index(indexed, &bond.atoms[1]);
            parent_atoms.contains(&left)
                && parent_atoms.contains(&right)
                && bond.kind != BondKind::Single
        })
    {
        return Err(unsupported(
            "P-66.1.2 acyclic acyl parent needs a broader P-44.3 profile",
        ));
    }
    Ok(ParentSeniorityProfile::Chain {
        acyclic_heteroatoms: 0,
        skeletal_atoms: longest_distance_without(indexed, attachment, &excluded) + 1,
        heteroatom_counts_by_seniority: Vec::new(),
    })
}

fn ring_parent_seniority_profile(
    graph: &ChemicalGraphV1,
    indexed: &IndexedGraph,
    core: &std::collections::HashSet<usize>,
) -> Result<ParentSeniorityProfile, NamingFailure> {
    let heteroatoms = core
        .iter()
        .map(|index| indexed.atoms[*index].atomic_number)
        .filter(|atomic_number| *atomic_number != 6)
        .collect::<Vec<_>>();
    let has_nitrogen = heteroatoms.contains(&7);
    let order = super::preferred::P44_2_ALL_HETEROATOM_ORDER;
    let earliest_non_nitrogen_heteroatom = heteroatoms
        .iter()
        .filter(|atomic_number| **atomic_number != 7)
        .filter_map(|atomic_number| {
            order
                .iter()
                .position(|candidate| candidate == atomic_number)
        })
        .min()
        .unwrap_or(usize::MAX);
    let heteroatom_counts_by_seniority = order
        .iter()
        .map(|atomic_number| {
            heteroatoms
                .iter()
                .filter(|value| *value == atomic_number)
                .count()
        })
        .collect();
    let ring_edges = graph
        .bonds
        .iter()
        .filter(|bond| {
            let left = indexed_atom_index(indexed, &bond.atoms[0]);
            let right = indexed_atom_index(indexed, &bond.atoms[1]);
            core.contains(&left) && core.contains(&right)
        })
        .count();
    if ring_edges + 1 < core.len() {
        return Err(invalid(
            "P-44 ring core has fewer edges than a connected cycle",
        ));
    }
    Ok(ParentSeniorityProfile::Ring {
        has_nitrogen,
        earliest_non_nitrogen_heteroatom,
        ring_count: ring_edges + 1 - core.len(),
        skeletal_atoms: core.len(),
        heteroatom_count: heteroatoms.len(),
        heteroatom_counts_by_seniority,
    })
}

fn carbonyl_parent_seniority_profile(
    primary: &ChemicalGraphV1,
) -> Result<ParentSeniorityProfile, NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(primary).map_err(invalid)?;
    let (nitrogen, carbonyl, oxygen) = terminal_primary_amide_site(&indexed)?;
    let excluded = std::collections::HashSet::from([nitrogen, oxygen]);
    let core = cycle_core(&indexed, &excluded);
    if !core.is_empty() {
        let heteroatoms = core
            .iter()
            .map(|index| indexed.atoms[*index].atomic_number)
            .filter(|atomic_number| *atomic_number != 6)
            .collect::<Vec<_>>();
        let has_nitrogen = heteroatoms.contains(&7);
        let order = super::preferred::P44_2_ALL_HETEROATOM_ORDER;
        let earliest_non_nitrogen_heteroatom = heteroatoms
            .iter()
            .filter(|atomic_number| **atomic_number != 7)
            .filter_map(|atomic_number| {
                order
                    .iter()
                    .position(|candidate| candidate == atomic_number)
            })
            .min()
            .unwrap_or(usize::MAX);
        let heteroatom_counts_by_seniority = order
            .iter()
            .map(|atomic_number| {
                heteroatoms
                    .iter()
                    .filter(|value| *value == atomic_number)
                    .count()
            })
            .collect();
        let ring_edges = primary
            .bonds
            .iter()
            .filter(|bond| {
                let left = indexed_atom_index(&indexed, &bond.atoms[0]);
                let right = indexed_atom_index(&indexed, &bond.atoms[1]);
                core.contains(&left) && core.contains(&right)
            })
            .count();
        return Ok(ParentSeniorityProfile::Ring {
            has_nitrogen,
            earliest_non_nitrogen_heteroatom,
            ring_count: ring_edges + 1 - core.len(),
            skeletal_atoms: core.len(),
            heteroatom_count: heteroatoms.len(),
            heteroatom_counts_by_seniority,
        });
    }

    // The reusable P-66.1.1 generator currently names saturated carbon
    // monoamide parents.  Reject a broader acyclic graph here instead of
    // inventing a P-44.3 ordering that its primary-amide route cannot name.
    let skeletal = (0..indexed.atoms.len())
        .filter(|index| !excluded.contains(index))
        .collect::<Vec<_>>();
    if skeletal
        .iter()
        .any(|index| indexed.atoms[*index].atomic_number != 6)
        || primary.bonds.iter().any(|bond| {
            let left = indexed_atom_index(&indexed, &bond.atoms[0]);
            let right = indexed_atom_index(&indexed, &bond.atoms[1]);
            !excluded.contains(&left)
                && !excluded.contains(&right)
                && bond.kind != BondKind::Single
                && !((left == carbonyl && right == oxygen) || (right == carbonyl && left == oxygen))
        })
    {
        return Err(unsupported(
            "P-66.1.2 mixed acyclic parent needs a complete P-44.3 profile",
        ));
    }
    let skeletal_atoms = longest_distance_without(&indexed, carbonyl, &excluded) + 1;
    Ok(ParentSeniorityProfile::Chain {
        acyclic_heteroatoms: 0,
        skeletal_atoms,
        heteroatom_counts_by_seniority: Vec::new(),
    })
}

fn terminal_primary_amide_site(
    indexed: &IndexedGraph,
) -> Result<(usize, usize, usize), NamingFailure> {
    let mut sites = Vec::new();
    for nitrogen in 0..indexed.atoms.len() {
        if indexed.atoms[nitrogen].atomic_number != 7
            || indexed.atoms[nitrogen].implicit_hydrogens != 2
            || indexed.adjacency[nitrogen].len() != 1
        {
            continue;
        }
        let carbonyl = indexed.adjacency[nitrogen][0];
        if let Some(oxygen) = carbonyl_oxygen(indexed, nitrogen, carbonyl) {
            sites.push((nitrogen, carbonyl, oxygen));
        }
    }
    if sites.len() != 1 {
        return Err(unsupported(
            "P-66.1.2 acyl component must recover exactly one primary carboxamide site",
        ));
    }
    Ok(sites[0])
}

fn terminal_primary_acyl_site(indexed: &IndexedGraph) -> Result<(usize, usize), NamingFailure> {
    let sites = (0..indexed.atoms.len())
        .filter_map(|nitrogen| {
            let atom = &indexed.atoms[nitrogen];
            if atom.atomic_number != 7
                || atom.implicit_hydrogens != 2
                || indexed.adjacency[nitrogen].len() != 1
            {
                return None;
            }
            let center = indexed.adjacency[nitrogen][0];
            perceive_acyl_center(indexed, nitrogen, center).map(|_| (nitrogen, center))
        })
        .collect::<Vec<_>>();
    if sites.len() != 1 {
        return Err(unsupported(
            "P-66.1.2 component must recover exactly one primary carbonyl or chalcogen amide site",
        ));
    }
    Ok(sites[0])
}

fn cycle_core(
    indexed: &IndexedGraph,
    excluded: &std::collections::HashSet<usize>,
) -> std::collections::HashSet<usize> {
    let mut core = (0..indexed.atoms.len())
        .filter(|index| !excluded.contains(index))
        .collect::<std::collections::HashSet<_>>();
    loop {
        let leaves = core
            .iter()
            .copied()
            .filter(|index| {
                indexed.adjacency[*index]
                    .iter()
                    .filter(|neighbor| core.contains(neighbor))
                    .count()
                    < 2
            })
            .collect::<Vec<_>>();
        if leaves.is_empty() {
            break;
        }
        for leaf in leaves {
            core.remove(&leaf);
        }
    }
    core
}

fn longest_distance_without(
    indexed: &IndexedGraph,
    start: usize,
    excluded: &std::collections::HashSet<usize>,
) -> usize {
    let mut best = 0;
    let mut seen = excluded.clone();
    let mut stack = vec![(start, 0)];
    while let Some((atom, distance)) = stack.pop() {
        if !seen.insert(atom) {
            continue;
        }
        best = best.max(distance);
        stack.extend(
            indexed.adjacency[atom]
                .iter()
                .copied()
                .map(|neighbor| (neighbor, distance + 1)),
        );
    }
    best
}

fn compare_parent_seniority_profiles(
    left: &ParentSeniorityProfile,
    right: &ParentSeniorityProfile,
) -> std::cmp::Ordering {
    use ParentSeniorityProfile::{Chain, Ring};
    match (left, right) {
        (Ring { .. }, Chain { .. }) => std::cmp::Ordering::Less,
        (Chain { .. }, Ring { .. }) => std::cmp::Ordering::Greater,
        (
            Ring {
                has_nitrogen: left_n,
                earliest_non_nitrogen_heteroatom: left_hetero,
                ring_count: left_rings,
                skeletal_atoms: left_atoms,
                heteroatom_count: left_count,
                heteroatom_counts_by_seniority: left_counts,
            },
            Ring {
                has_nitrogen: right_n,
                earliest_non_nitrogen_heteroatom: right_hetero,
                ring_count: right_rings,
                skeletal_atoms: right_atoms,
                heteroatom_count: right_count,
                heteroatom_counts_by_seniority: right_counts,
            },
        ) => {
            // P-44.2.1.2-.8, in source order.  Every candidate here is a
            // ring, so criterion (a) heterocycle over carbocycle is encoded
            // by whether any heteroatom is present.
            let left_is_hetero = *left_count > 0;
            let right_is_hetero = *right_count > 0;
            // P-44.2.1.4 applies only in the absence of nitrogen.  If both
            // rings contain N, proceed directly to the ring-count and later
            // criteria; a junior O/S atom cannot be inserted as an extra
            // discriminator here.
            let non_nitrogen_order = if !left_n && !right_n {
                left_hetero.cmp(right_hetero)
            } else {
                std::cmp::Ordering::Equal
            };
            right_is_hetero
                .cmp(&left_is_hetero)
                .then_with(|| right_n.cmp(left_n))
                .then(non_nitrogen_order)
                .then_with(|| right_rings.cmp(left_rings))
                .then_with(|| right_atoms.cmp(left_atoms))
                .then_with(|| right_count.cmp(left_count))
                .then_with(|| compare_descending_count_vectors(left_counts, right_counts))
        }
        (
            Chain {
                acyclic_heteroatoms: left_hetero,
                skeletal_atoms: left_atoms,
                heteroatom_counts_by_seniority: left_counts,
            },
            Chain {
                acyclic_heteroatoms: right_hetero,
                skeletal_atoms: right_atoms,
                heteroatom_counts_by_seniority: right_counts,
            },
        ) => right_hetero
            .cmp(left_hetero)
            .then_with(|| right_atoms.cmp(left_atoms))
            .then_with(|| compare_descending_count_vectors(left_counts, right_counts)),
    }
}

fn compare_descending_count_vectors(left: &[usize], right: &[usize]) -> std::cmp::Ordering {
    left.iter()
        .zip(right)
        .find_map(|(left, right)| {
            let order = right.cmp(left);
            (!order.is_eq()).then_some(order)
        })
        .unwrap_or_else(|| left.len().cmp(&right.len()))
}

fn select_senior_multiacyl_candidate(
    candidates: &[MultiacylCandidate],
) -> Result<usize, NamingFailure> {
    let mut best = 0;
    for index in 1..candidates.len() {
        if candidates[index]
            .acid_family_rank
            .cmp(&candidates[best].acid_family_rank)
            .then_with(|| {
                candidates[index]
                    .replacement_rank
                    .cmp(&candidates[best].replacement_rank)
            })
            .then_with(|| {
                compare_parent_seniority_profiles(
                    &candidates[index].profile,
                    &candidates[best].profile,
                )
            })
            .is_lt()
        {
            best = index;
        }
    }
    for (index, candidate) in candidates.iter().enumerate() {
        if index != best
            && candidate.acid_family_rank == candidates[best].acid_family_rank
            && candidate.replacement_rank == candidates[best].replacement_rank
            && compare_parent_seniority_profiles(&candidate.profile, &candidates[best].profile)
                .is_eq()
            && !candidate
                .primary_graph
                .is_isomorphic_to(&candidates[best].primary_graph)
                .map_err(invalid)?
        {
            return Err(unsupported(
                "P-66.1.2 senior primary amides remain tied after the implemented P-44 profile",
            ));
        }
    }
    Ok(best)
}

// P-65/P-66.1.2: the acyl prefix is the primary-amide parent with terminal
// `amide` changed to `oyl`, except external `carboxamide` uses `carbonyl` and
// the closed retained forms use their prescribed acyl stems.
fn primary_amide_to_acyl_prefix(name: &str) -> Result<String, NamingFailure> {
    for (amide, acyl) in [
        ("thioamide", "thioyl"),
        ("selenoamide", "selenoyl"),
        ("telluroamide", "telluroyl"),
    ] {
        if let Some(parent) = name.strip_suffix(amide) {
            return Ok(format!("{parent}{acyl}"));
        }
    }
    for (amide, acyl) in [
        ("sulfonamide", "sulfonyl"),
        ("sulfinamide", "sulfinyl"),
        ("selenonamide", "selenonyl"),
        ("seleninamide", "seleninyl"),
        ("telluronamide", "telluronyl"),
        ("tellurinamide", "tellurinyl"),
    ] {
        if let Some(parent) = name.strip_suffix(amide) {
            return Ok(format!("{parent}{acyl}"));
        }
    }
    match name {
        "formamide" => Ok("formyl".into()),
        "acetamide" => Ok("acetyl".into()),
        "benzamide" => Ok("benzoyl".into()),
        _ if name.ends_with("carboxamide") => Ok(format!(
            "{}carbonyl",
            name.strip_suffix("carboxamide").expect("checked suffix")
        )),
        _ if name.ends_with("amide") => Ok(format!(
            "{}oyl",
            name.strip_suffix("amide").expect("checked suffix")
        )),
        _ => Err(unsupported(
            "P-66.1.2 primary-amide parent has no implemented preferred acyl prefix",
        )),
    }
}

fn acyl_prefix_to_primary_amide(name: &str) -> Option<String> {
    for (acyl, amide) in [
        ("thioyl", "thioamide"),
        ("selenoyl", "selenoamide"),
        ("telluroyl", "telluroamide"),
    ] {
        if let Some(parent) = name.strip_suffix(acyl) {
            return Some(format!("{parent}{amide}"));
        }
    }
    for (acyl, amide) in [
        ("sulfonyl", "sulfonamide"),
        ("sulfinyl", "sulfinamide"),
        ("selenonyl", "selenonamide"),
        ("seleninyl", "seleninamide"),
        ("telluronyl", "telluronamide"),
        ("tellurinyl", "tellurinamide"),
    ] {
        if let Some(parent) = name.strip_suffix(acyl) {
            return Some(format!("{parent}{amide}"));
        }
    }
    match name {
        "formyl" => Some("formamide".into()),
        "acetyl" => Some("acetamide".into()),
        "benzoyl" => Some("benzamide".into()),
        _ if name.ends_with("carbonyl") => {
            Some(format!("{}carboxamide", name.strip_suffix("carbonyl")?))
        }
        _ if name.ends_with("oyl") => Some(format!("{}amide", name.strip_suffix("oyl")?)),
        _ => None,
    }
}

fn simple_acyl_prefix(prefix: &str) -> bool {
    prefix
        .chars()
        .all(|character| character.is_ascii_alphabetic())
        && !["thioyl", "selenoyl", "telluroyl"]
            .iter()
            .any(|suffix| prefix.ends_with(suffix))
}

fn render_one_n_prefix(prefix: &str) -> String {
    if simple_acyl_prefix(prefix) {
        prefix.into()
    } else {
        format!("({prefix})")
    }
}

fn render_multiacyl_name(parent: &str, prefixes: &[String]) -> Result<String, NamingFailure> {
    let boundary = if parent.starts_with(|character: char| character.is_ascii_digit()) {
        "-"
    } else {
        ""
    };
    match prefixes {
        [prefix] => Ok(format!(
            "N-{}{boundary}{parent}",
            render_one_n_prefix(prefix)
        )),
        [left, right] if left == right && simple_acyl_prefix(left) => {
            Ok(format!("N,N-di{left}{boundary}{parent}"))
        }
        [left, right] if left == right => Ok(format!("N,N-bis({left}){boundary}{parent}")),
        [left, right] => Ok(format!(
            "N-{}-N-{}{boundary}{parent}",
            render_one_n_prefix(left),
            render_one_n_prefix(right)
        )),
        _ => Err(invalid(
            "P-66.1.2 multiacyl names require one or two N-acyl prefixes",
        )),
    }
}

fn generated_mixed_multiacyl_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.1.2.multiacyl.generated".into(),
            source_section: "P-66.1.2/P-41/P-42/P-44".into(),
            summary: "recovered every carbonyl or chalcogen-acyl component as a primary amide, selected the senior corresponding-acid family and parent hydride, and cited the other acyl components with N locants".into(),
        }],
        warnings: Vec::new(),
    }
}

fn generated_hidden_amide_result(name: &str) -> NamingResult {
    let chalcogen = ["thione", "selone", "tellone"]
        .iter()
        .any(|suffix| name.ends_with(suffix));
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: if chalcogen {
                "en.iupac2013.p66.1.4.3.hidden-chalcogen-amide.generated"
            } else {
                "en.iupac2013.p66.1.3.hidden-amide.generated"
            }.into(),
            source_section: if chalcogen { "P-66.1.4.3/P-64.6.1" } else { "P-66.1.3/P-64.3" }.into(),
            summary: if chalcogen {
                "recognized a carbon chalcogen acyl group on heterocyclic nitrogen and generated the preferred pseudothioketone, pseudoselone, or pseudotellone name"
            } else {
                "recognized an acyl group on a heterocyclic nitrogen and generated the preferred pseudoketone name from the acyl parent and heterocyclic substituent graph"
            }.into(),
        }],
        warnings: Vec::new(),
    }
}

fn generated_hidden_amide_general_result(name: &str) -> NamingResult {
    let chalcogen = ["thioyl", "selenoyl", "telluroyl"]
        .iter()
        .any(|token| name.contains(token));
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Systematic,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: if chalcogen {
                "en.iupac2013.p66.1.4.3.hidden-chalcogen-amide.general.generated"
            } else {
                "en.iupac2013.p66.1.3.hidden-amide.general.generated"
            }.into(),
            source_section: if chalcogen { "P-66.1.4.3/P-66.1.3" } else { "P-66.1.3" }.into(),
            summary: "used the permitted general N-acyl heterocycle construction while retaining the P-64.3 pseudoketone as the preferred name".into(),
        }],
        warnings: Vec::new(),
    }
}

// P-66.1.3/P-64.3/P-12.4: direct source grammar owns qualification.
// The primary-amide AST is a structural reference, not a generator admission test.
fn direct_hidden_carbon_amide_source(name: &str) -> Result<Option<(ChemicalGraphV1, Option<super::general::NameDesignation>)>, NamingFailure> {
    use super::general::NameDesignation as D;
    let (primary_name, fragment, preferred_form, writing) = if let Some(body) = name.strip_prefix("1-(") {
        let Some((prefix, tail)) = body.split_once(')') else {return Ok(None);};
        let Some(fragment) = parse_saturated_aza_monocycle_prefix(prefix)? else {return Ok(None);};
        let parent = tail.strip_prefix('-').unwrap_or(tail);
        let Some(primary) = terminal_ketone_parent_to_primary_amide(parent) else {return Ok(None);};
        // P-16.5: a numeric following parent needs the intervening hyphen;
        // an alphabetic parent follows the closed prefix without that hyphen.
        let writing = tail.starts_with('-') == parent.starts_with(|c:char| c.is_ascii_digit());
        (primary, fragment, true, writing)
    } else if let Some(body) = name.strip_prefix("1-") {
        let Some((size, acyl)) = (3..=8).find_map(|size| body.strip_suffix(saturated_aza_monocycle_parent_name(size)?).map(|acyl|(size,acyl))) else {return Ok(None);};
        let inner = strip_prefix_enclosure(acyl);
        let Some(primary) = acyl_prefix_to_primary_amide(inner) else {return Ok(None);};
        let fragment = parse_saturated_aza_monocycle_prefix(saturated_aza_monocycle_prefix_name(size).expect("same intrinsic parent domain"))?.expect("known intrinsic prefix");
        let writing = if simple_acyl_prefix(inner) {acyl == inner} else {acyl == format!("({inner})")};
        (primary, fragment, false, writing)
    } else {return Ok(None);};
    let Some(ast) = super::organic_parser::parse_organic_ast(&primary_name)? else {return Ok(None);};
    // P-66.1.3: this operation replaces a single actual primary-amide N
    // by a saturated ring N. Multiple amide sites/N children need their own map.
    if !matches!(ast.principal, super::organic_parser::OrganicPrincipalAst::Amide {count:1}) || !ast.nitrogen_children.is_empty() {return Ok(None);}
    let parsed = super::organic_parser::interpret_mapped_organic_ast(ast)?;
    let qualified = writing && !parsed.ast.unqualified_syntax
        && super::plan::source_parent_path_qualified(&parsed.graph, parsed.ast.carbons);
    let general_form=parsed.ast.general_form;
    let graph=replace_primary_amide_nitrogen(parsed.graph, &fragment)?;
    // P-41/P-66.1.3/P-64.7.1: assess the original hidden-amide
    // pseudoketone role after reattachment, not only the private amide.
    let facts=crate::chemistry::functional_occurrences(&graph).map_err(invalid)?;
    let qualified=qualified&&!super::plan::has_noncarbon_oxoacid(&graph)
        &&super::plan::principal_functional_class(&graph,&facts)==Some("ketones");
    let designation = if !qualified {None} else if preferred_form && !general_form {Some(D::Preferred)} else {Some(D::GeneralSystematic)};
    Ok(Some((graph, designation)))
}

// P-66.1.3/.5.1: the disjoint lexical domains distinguish a carbonyl
// inside the N ring from an actual exterior N-acyl bond before any selection.
enum AmideSourceFamily { Exterior, Lactam, Imide, ImideAcid, Sulfonanilide, Aryl, LinkedRings }
fn direct_carbon_amide_source(name:&str) -> Result<Option<(ChemicalGraphV1, Option<super::general::NameDesignation>, AmideSourceFamily)>, NamingFailure> {
    if super::p66_amide_substitution::prohibited(name){return Err(NamingFailure::InvalidInput{message:format!("{name} is displaced by P-66.1.1.3.5")});}
    if let Some((graph,d))=super::p66_amide_substitution::source(name)? {return Ok(Some((graph,d,AmideSourceFamily::LinkedRings)));}
    if let Some((graph,d))=super::aryl_amide::source(name)? {return Ok(Some((graph,d,AmideSourceFamily::Aryl)));}
    if let Some((graph,d))=super::sulfonanilide::source(name)? {return Ok(Some((graph,d,AmideSourceFamily::Sulfonanilide)));}
    if let Some((graph,d)) = super::p66_imides::imide_acid::source(name)? {return Ok(Some((graph,d,AmideSourceFamily::ImideAcid)));}
    if let Some((graph,d)) = super::ester_owner::imide_source(name)? {return Ok(Some((graph,d,AmideSourceFamily::Imide)));}
    if let Some((graph,d)) = super::ester_owner::lactam_source(name)? {return Ok(Some((graph,d,AmideSourceFamily::Lactam)));}
    Ok(direct_hidden_carbon_amide_source(name)?.map(|(g,d)|(g,d,AmideSourceFamily::Exterior)))
}

pub(super) fn carbon_amide_source_designation(name:&str) -> Option<Option<super::general::NameDesignation>> {
    direct_carbon_amide_source(name).ok().flatten().map(|(_,d,_)|d)
}

pub(crate) fn parse_direct_carbon_amide_public(input:&crate::NameInput, evidence:&mut Option<crate::name_analysis::NameEvidence>) -> Result<Option<crate::NameParseResult>, NamingFailure> {
    let Some((graph,designation,family)) = direct_carbon_amide_source(&input.name)? else {return Ok(None);};
    // P-12.4: optional selected-name analysis cannot reject a constructed
    // permitted General source or confer its own properties on that source.
    let (selected,section) = match family {
        AmideSourceFamily::LinkedRings => (super::p66_amide_substitution::name(&graph).and_then(|n|n.ok_or_else(||unsupported("no equivalent cyclic amide parents"))),"P-66.1.1.3.5/P-51.3.1"),
        AmideSourceFamily::Aryl => (super::aryl_amide::name(&graph).and_then(|n|n.ok_or_else(||unsupported("no selected aryl amide parent"))),"P-66.1.1.3.5/P-22.2.1/P-14.4"),
        AmideSourceFamily::Sulfonanilide => (super::sulfonanilide::name(&graph).and_then(|n|n.ok_or_else(||unsupported("no selected sulfonanilide parent"))),"P-66.1.1.3.4/P-25.3.3"),
        AmideSourceFamily::Lactam => (super::p66_cyclic_amides::name_p66_1_5_preferred(&graph),"P-66.1.5.1/P-64.3/P-12.4"),
        AmideSourceFamily::ImideAcid => (super::p66_imides::name_p66_2_preferred(&graph),"P-66.2.2/P-25.3.3/P-65.1/P-12.4"),
        AmideSourceFamily::Imide => (super::p66_imides::name_p66_2_preferred(&graph),"P-66.2.1/P-64.3/P-12.4"),
        AmideSourceFamily::Exterior => (name_p66_1_2_3_preferred(&graph),"P-66.1.3/P-64.3/P-12.4"),
    };
    *evidence = Some(crate::name_analysis::NameEvidence::from_selection(&input.name,designation,Some(false),&selected,section));
    if input.kind.is_some_and(|kind| !designation.is_some_and(|d|d.satisfies(kind))) {return Err(unsupported("direct carbon-amide source does not establish the requested name qualification"));}
    let (canonical_name,kind,decisions,warnings) = match selected {
        Ok(n)=>(n.name,n.kind,n.decisions,n.warnings),
        Err(e)=>(input.name.clone(),NameKind::Systematic,vec![],vec![format!("carbon-amide structure interpreted; selected-name analysis unavailable: {e:?}")]),
    };
    Ok(Some(crate::NameParseResult {graph,canonical_name,kind,decisions,warnings,language:NamingLanguage::English,rule_set:RuleSetId::IUPAC_BLUE_BOOK_2013_EN}))
}

fn parse_generated_hidden_amide_general_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let Some(body) = name.strip_prefix("1-") else {
        return Ok(None);
    };
    for size in 3..=8 {
        let Some(ring_parent) = saturated_aza_monocycle_parent_name(size) else {
            continue;
        };
        let Some(acyl) = body.strip_suffix(ring_parent) else {
            continue;
        };
        let acyl = strip_prefix_enclosure(acyl);
        let Some(primary_name) = acyl_prefix_to_primary_amide(acyl) else {
            continue;
        };
        let Some(primary) = parse_any_primary_amide(&primary_name) else {
            continue;
        };
        let prefix = saturated_aza_monocycle_prefix_name(size)
            .expect("the general ring-parent and prefix domains are identical");
        let fragment = parse_saturated_aza_monocycle_prefix(prefix)?
            .expect("a prefix selected from the supported ring-size domain must parse");
        return Ok(Some(replace_primary_amide_nitrogen(primary, &fragment)?));
    }
    Ok(None)
}

fn parse_generated_hidden_amide_name(name: &str) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let Some(body) = name.strip_prefix("1-(") else {
        return Ok(None);
    };
    let Some(close) = body.find(')') else {
        return Ok(None);
    };
    let prefix = &body[..close];
    let ketone_parent = body[close + 1..]
        .strip_prefix('-')
        .filter(|tail| tail.starts_with(|character: char| character.is_ascii_digit()))
        .unwrap_or(&body[close + 1..]);
    let Some(primary_name) = terminal_pseudoketone_parent_to_primary_amide(ketone_parent) else {
        return Ok(None);
    };
    let Some(primary) = parse_any_primary_amide(&primary_name) else {
        return Ok(None);
    };
    let fragment = if let Some(fragment) = parse_saturated_aza_monocycle_prefix(prefix)? {
        fragment
    } else if let Ok(fragment) = parse_p32_substituent_name(prefix) {
        fragment.graph
    } else {
        return Ok(None);
    };
    Ok(Some(replace_primary_amide_nitrogen(primary, &fragment)?))
}

fn replace_primary_amide_nitrogen(
    mut primary: ChemicalGraphV1,
    fragment: &ChemicalGraphV1,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(&primary).map_err(invalid)?;
    let (nitrogen, center) = terminal_primary_acyl_site(&indexed)?;
    let nitrogen_id = indexed.atoms[nitrogen].id.clone();
    let center_id = indexed.atoms[center].id.clone();
    primary.atoms.retain(|atom| atom.id != nitrogen_id);
    primary
        .bonds
        .retain(|bond| !bond.atoms.iter().any(|id| id == &nitrogen_id));
    primary.components[0].atoms.retain(|id| id != &nitrogen_id);

    let free_sites = fragment
        .atoms
        .iter()
        .filter(|atom| atom.radical != RadicalState::None)
        .collect::<Vec<_>>();
    if free_sites.len() != 1
        || free_sites[0].radical != RadicalState::Doublet
        || free_sites[0].atomic_number != 7
    {
        return Err(unsupported(
            "P-66.1.3 inverse prefix must expose one monovalent ring-nitrogen site",
        ));
    }
    let ids = fragment
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| {
            (
                atom.id.clone(),
                unique_atom_id(&primary.atoms, &format!("p6613-ring-a{}-", index + 1)),
            )
        })
        .collect::<std::collections::BTreeMap<_, _>>();
    let mut attachment_id = None;
    for atom in &fragment.atoms {
        let mut atom = atom.clone();
        atom.id = ids[&atom.id].clone();
        if atom.radical == RadicalState::Doublet {
            atom.radical = RadicalState::None;
            attachment_id = Some(atom.id.clone());
        }
        primary.components[0].atoms.push(atom.id.clone());
        primary.atoms.push(atom);
    }
    for bond in &fragment.bonds {
        primary.bonds.push(BondV1 {
            id: unique_bond_id(&primary.bonds, "p6613-ring-b"),
            atoms: [ids[&bond.atoms[0]].clone(), ids[&bond.atoms[1]].clone()],
            kind: bond.kind,
            dative_direction: bond.dative_direction.clone(),
        });
    }
    primary.bonds.push(BondV1 {
        id: unique_bond_id(&primary.bonds, "p6613-ring-attach"),
        atoms: [
            center_id,
            attachment_id.expect("one nitrogen free-valence site was validated"),
        ],
        kind: BondKind::Single,
        dative_direction: None,
    });
    primary.validate().map_err(invalid)?;
    Ok(primary)
}

fn parse_generated_multiacyl_name(name: &str) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let mut candidates = Vec::new();
    if let Some(body) = name.strip_prefix("N,N-di") {
        collect_repeated_prefix_parses(body, &mut candidates)?;
    }
    if let Some(body) = name.strip_prefix("N,N-bis(")
        && let Some(close) = body.find(')')
    {
        let prefix = &body[..close];
        let parent = &body[close + 1..];
        collect_complete_multiacyl_parse(parent, &[prefix, prefix], &mut candidates)?;
    }
    if let Some(body) = name.strip_prefix("N-") {
        for marker in body.match_indices("-N-").map(|(index, _)| index) {
            let left = strip_prefix_enclosure(&body[..marker]);
            let right_and_parent = &body[marker + 3..];
            collect_prefix_parent_splits(right_and_parent, left, &mut candidates)?;
        }
        collect_prefix_parent_splits(body, "", &mut candidates)?;
    }
    deduplicate_generated_parses(candidates)
}

fn collect_repeated_prefix_parses(
    body: &str,
    output: &mut Vec<ChemicalGraphV1>,
) -> Result<(), NamingFailure> {
    for split in char_boundaries(body) {
        let prefix = &body[..split];
        let parent = &body[split..];
        collect_complete_multiacyl_parse(parent, &[prefix, prefix], output)?;
    }
    Ok(())
}

fn collect_prefix_parent_splits(
    body: &str,
    first_prefix: &str,
    output: &mut Vec<ChemicalGraphV1>,
) -> Result<(), NamingFailure> {
    for split in char_boundaries(body) {
        let prefix = strip_prefix_enclosure(&body[..split]);
        let parent = &body[split..];
        if first_prefix.is_empty() {
            collect_complete_multiacyl_parse(parent, &[prefix], output)?;
        } else {
            collect_complete_multiacyl_parse(parent, &[first_prefix, prefix], output)?;
        }
    }
    Ok(())
}

fn char_boundaries(value: &str) -> impl Iterator<Item = usize> + '_ {
    value
        .char_indices()
        .map(|(index, _)| index)
        .filter(|index| *index > 0)
}

fn strip_prefix_enclosure(value: &str) -> &str {
    value
        .strip_prefix('(')
        .and_then(|inner| inner.strip_suffix(')'))
        .unwrap_or(value)
}

fn collect_complete_multiacyl_parse(
    parent: &str,
    prefixes: &[&str],
    output: &mut Vec<ChemicalGraphV1>,
) -> Result<(), NamingFailure> {
    let parent = parent
        .strip_prefix('-')
        .filter(|tail| tail.starts_with(|character: char| character.is_ascii_digit()))
        .unwrap_or(parent);
    let Some(parent) = parse_any_primary_amide(parent) else {
        return Ok(());
    };
    let mut attachments = Vec::new();
    for prefix in prefixes {
        if let Some(primary_name) = acyl_prefix_to_primary_amide(prefix)
            && let Some(parsed) = parse_any_primary_amide(&primary_name)
        {
            attachments.push(NitrogenAttachment::Acyl(parsed));
            continue;
        }
        let substituent = if let Ok(parsed) = parse_p29_acyclic_prefix(prefix) {
            parsed.graph
        } else if let Ok(parsed) = parse_p29_saturated_cyclic_prefix(prefix) {
            parsed.graph
        } else if *prefix == "phenyl" {
            phenyl_fragment()?
        } else if let Ok(parsed) = parse_p32_substituent_name(prefix) {
            parsed.graph
        } else {
            return Ok(());
        };
        attachments.push(NitrogenAttachment::Substituent(substituent));
    }
    if attachments
        .iter()
        .filter(|attachment| matches!(attachment, NitrogenAttachment::Acyl(_)))
        .count()
        + 1
        < 2
    {
        return Ok(());
    }
    output.push(attach_groups_to_primary_amide(parent, &attachments)?);
    Ok(())
}

fn parse_any_primary_amide(name: &str) -> Option<ChemicalGraphV1> {
    parse_p66_1_1_1_2(name, NameKind::Preferred)
        .map(|parsed| parsed.graph)
        .or_else(|_| parse_p66_1_4(name, NameKind::Preferred).map(|parsed| parsed.graph))
        .ok()
}

enum NitrogenAttachment {
    Acyl(ChemicalGraphV1),
    Substituent(ChemicalGraphV1),
}

fn phenyl_fragment() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-57.1.2 retained prefix parser: remove one hydrogen from benzene and
    // expose that valence as a doublet site for graph attachment.
    let mut graph = crate::smiles::parse_smiles("C1=CC=CC=C1").map_err(invalid)?;
    let atom = graph
        .atoms
        .first_mut()
        .ok_or_else(|| invalid("benzene constructor returned no atom"))?;
    atom.implicit_hydrogens = atom
        .implicit_hydrogens
        .checked_sub(1)
        .ok_or_else(|| invalid("benzene attachment atom has no hydrogen"))?;
    atom.radical = RadicalState::Doublet;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn attach_groups_to_primary_amide(
    mut parent: ChemicalGraphV1,
    attachments: &[NitrogenAttachment],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(&parent).map_err(invalid)?;
    let (nitrogen, _) = terminal_primary_acyl_site(&indexed)?;
    let nitrogen_id = indexed.atoms[nitrogen].id.clone();
    if attachments.len() > 2 {
        return Err(invalid(
            "P-66.1.2 nitrogen accepts at most two added acyl or substituent groups",
        ));
    }
    parent.atoms[nitrogen].implicit_hydrogens = 2 - attachments.len() as u8;
    for (ordinal, attachment) in attachments.iter().enumerate() {
        match attachment {
            NitrogenAttachment::Acyl(acyl) => {
                attach_acyl_to_nitrogen(&mut parent, &nitrogen_id, ordinal, acyl)?;
            }
            NitrogenAttachment::Substituent(substituent) => {
                attach_substituent_to_nitrogen(&mut parent, &nitrogen_id, ordinal, substituent)?;
            }
        }
    }
    parent.validate().map_err(invalid)?;
    Ok(parent)
}

fn attach_acyl_to_nitrogen(
    parent: &mut ChemicalGraphV1,
    nitrogen_id: &str,
    ordinal: usize,
    acyl: &ChemicalGraphV1,
) -> Result<(), NamingFailure> {
    let acyl_indexed = IndexedGraph::from_chemical_graph(acyl).map_err(invalid)?;
    let (removed_nitrogen, acyl_center) = terminal_primary_acyl_site(&acyl_indexed)?;
    let removed_id = acyl_indexed.atoms[removed_nitrogen].id.as_str();
    let tag = format!("p6612-acyl{}-", ordinal + 1);
    let ids = acyl
        .atoms
        .iter()
        .filter(|atom| atom.id != removed_id)
        .enumerate()
        .map(|(index, atom)| {
            (
                atom.id.clone(),
                unique_atom_id(&parent.atoms, &format!("{tag}a{}-", index + 1)),
            )
        })
        .collect::<std::collections::BTreeMap<_, _>>();
    for atom in acyl.atoms.iter().filter(|atom| atom.id != removed_id) {
        let mut atom = atom.clone();
        atom.id = ids[&atom.id].clone();
        parent.components[0].atoms.push(atom.id.clone());
        parent.atoms.push(atom);
    }
    for bond in &acyl.bonds {
        if bond.atoms.iter().any(|id| id == removed_id) {
            continue;
        }
        parent.bonds.push(BondV1 {
            id: unique_bond_id(&parent.bonds, &format!("{tag}b")),
            atoms: [ids[&bond.atoms[0]].clone(), ids[&bond.atoms[1]].clone()],
            kind: bond.kind,
            dative_direction: bond.dative_direction.clone(),
        });
    }
    parent.bonds.push(BondV1 {
        id: unique_bond_id(&parent.bonds, &format!("{tag}attach")),
        atoms: [
            nitrogen_id.to_owned(),
            ids[&acyl_indexed.atoms[acyl_center].id].clone(),
        ],
        kind: BondKind::Single,
        dative_direction: None,
    });
    Ok(())
}

fn attach_substituent_to_nitrogen(
    parent: &mut ChemicalGraphV1,
    nitrogen_id: &str,
    ordinal: usize,
    substituent: &ChemicalGraphV1,
) -> Result<(), NamingFailure> {
    let free_sites = substituent
        .atoms
        .iter()
        .filter(|atom| atom.radical != RadicalState::None)
        .collect::<Vec<_>>();
    if free_sites.len() != 1 || free_sites[0].radical != RadicalState::Doublet {
        return Err(invalid(
            "P-66.1.2 nonacyl N prefix requires exactly one monovalent free-valence site",
        ));
    }
    let tag = format!("p6612-sub{}-", ordinal + 1);
    let ids = substituent
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| {
            (
                atom.id.clone(),
                unique_atom_id(&parent.atoms, &format!("{tag}a{}-", index + 1)),
            )
        })
        .collect::<std::collections::BTreeMap<_, _>>();
    let mut attachment_id = None;
    for atom in &substituent.atoms {
        let mut atom = atom.clone();
        atom.id = ids[&atom.id].clone();
        if atom.radical == RadicalState::Doublet {
            atom.radical = RadicalState::None;
            attachment_id = Some(atom.id.clone());
        }
        parent.components[0].atoms.push(atom.id.clone());
        parent.atoms.push(atom);
    }
    for bond in &substituent.bonds {
        parent.bonds.push(BondV1 {
            id: unique_bond_id(&parent.bonds, &format!("{tag}b")),
            atoms: [ids[&bond.atoms[0]].clone(), ids[&bond.atoms[1]].clone()],
            kind: bond.kind,
            dative_direction: bond.dative_direction.clone(),
        });
    }
    parent.bonds.push(BondV1 {
        id: unique_bond_id(&parent.bonds, &format!("{tag}attach")),
        atoms: [
            nitrogen_id.to_owned(),
            attachment_id.expect("one free-valence site was validated"),
        ],
        kind: BondKind::Single,
        dative_direction: None,
    });
    Ok(())
}

fn deduplicate_generated_parses(
    candidates: Vec<ChemicalGraphV1>,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let mut unique: Vec<ChemicalGraphV1> = Vec::new();
    'candidate: for candidate in candidates {
        for existing in &unique {
            if candidate.is_isomorphic_to(existing).map_err(invalid)? {
                continue 'candidate;
            }
        }
        unique.push(candidate);
    }
    match unique.len() {
        0 => Ok(None),
        1 => Ok(unique.pop()),
        _ => Err(NamingFailure::Ambiguous {
            message: "P-66.1.2 name has more than one supported primary-amide/acyl segmentation"
                .into(),
        }),
    }
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(invalid)
}

// P-66.1.2: (CH3CO)2N- is a genuine substituent-group graph. Preserve the
// open N valence explicitly; treating it as neutral diacetamide would lose
// the very attachment site whose preferred prefix the rule selects.
fn n_acetylacetamido_graph() -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = crate::smiles::parse_smiles("CC(=O)N(C(=O)C)").map_err(invalid)?;
    let nitrogen = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.atomic_number == 7)
        .ok_or_else(|| invalid("P-66.1.2 prefix graph has no nitrogen"))?;
    nitrogen.implicit_hydrogens = 0;
    let nitrogen_id = nitrogen.id.clone();
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: nitrogen_id,
                order: FreeValenceOrderV1::Single,
            }],
        })
        .map_err(invalid)?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn result(source: &SourceName) -> NamingResult {
    let (section, method, summary) = match source.method {
        Method::SecondaryOrTertiary => (
            "P-66.1.2",
            "senior-primary-amide-parent",
            "named the multiacyl nitrogen compound as an N-acyl derivative of the senior primary amide",
        ),
        Method::HiddenPreferredPseudoketone => (
            "P-66.1.3/P-64.3",
            "hidden-amide-pseudoketone",
            "treated the N-acyl heterocycle as a pseudoketone for the preferred name",
        ),
        Method::HiddenGeneralAcyl => (
            "P-66.1.3",
            "hidden-amide-general-n-acyl",
            "recognized the older N-acyl heterocycle construction only as a general name",
        ),
    };
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p66.{method}"),
            source_section: section.into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn fragment_result(name: &str, kind: NameKind, summary: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.1.2.n-acyl-prefix".into(),
            source_section: "P-66.1.2".into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-66.1.2-.3 secondary, tertiary, and hidden amides".into(),
    }
}

fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_source_name_has_a_bidirectional_module_route() {
        for source in SOURCE_NAMES {
            let parsed = parse_p66_1_2_3(source.name, source.kind)
                .unwrap_or_else(|error| panic!("{}: {error:?}", source.name));
            assert!(
                parsed
                    .graph
                    .is_isomorphic_to(&source_graph(source).unwrap())
                    .unwrap()
            );
            let named = name_with_kind(&parsed.graph, source.kind).unwrap();
            let canonical = SOURCE_NAMES
                .iter()
                .find(|candidate| candidate.kind == source.kind && candidate.name == named.name)
                .unwrap();
            assert!(
                source_graph(canonical)
                    .unwrap()
                    .is_isomorphic_to(&source_graph(source).unwrap())
                    .unwrap()
            );
        }
    }

    #[test]
    fn preferred_prefix_preserves_one_open_nitrogen_valence() {
        let parsed = parse_p66_1_2_3("N-acetylacetamido", NameKind::Preferred).unwrap();
        let topology = parsed.graph.free_valence_topology().unwrap();
        assert_eq!(topology.sites.len(), 1);
        assert_eq!(topology.sites[0].order, FreeValenceOrderV1::Single);
    }

    #[test]
    fn identical_secondary_and_tertiary_linear_amides_are_generated() {
        for name in [
            "N-acetylacetamide",
            "N-propanoylpropanamide",
            "N-hexanoylhexanamide",
            "N,N-diacetylacetamide",
            "N,N-dipropanoylpropanamide",
            "N,N-di(hexanoyl)hexanamide",
        ] {
            let parsed = parse_p66_1_2_3(name, NameKind::Preferred).unwrap_or_else(|e|panic!("{name}: {e:?}"));
            assert_eq!(name_p66_1_2_3_preferred(&parsed.graph).unwrap().name, name);
        }
        // P-16.5: distinguish di(hexanoyl) from a single longer acid residue.
        let target=crate::smiles::parse_smiles("CCCCCC(=O)N(C(=O)CCCCC)C(=O)CCCCC").unwrap();
        let p=parse_p66_1_2_3("N,N-di(hexanoyl)hexanamide",NameKind::Preferred).unwrap();
        assert!(p.graph.is_isomorphic_to(&target).unwrap());
        assert!(parse_p66_1_2_3("N,N-dihexanoylhexanamide",NameKind::Preferred).is_err());
    }

    #[test]
    fn nitrogen_ring_skips_the_non_nitrogen_only_p44_2_1_4_criterion() {
        let n_bicyclic = ParentSeniorityProfile::Ring {
            has_nitrogen: true,
            earliest_non_nitrogen_heteroatom: usize::MAX,
            ring_count: 2,
            skeletal_atoms: 8,
            heteroatom_count: 1,
            heteroatom_counts_by_seniority: vec![0; 22],
        };
        let n_o_monocyclic = ParentSeniorityProfile::Ring {
            has_nitrogen: true,
            earliest_non_nitrogen_heteroatom: 4,
            ring_count: 1,
            skeletal_atoms: 6,
            heteroatom_count: 2,
            heteroatom_counts_by_seniority: vec![0; 22],
        };
        assert!(compare_parent_seniority_profiles(&n_bicyclic, &n_o_monocyclic).is_lt());
    }
}
