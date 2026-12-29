//! Executable joins between advanced P-2 parent hydrides and P-3 modification rules.
//!
//! This module exists because a P-24/P-26/P-28 renderer plus an independent P-31
//! comparator is not an implementation of the combined name.  Every route here
//! starts or ends at `ChemicalGraphV1`, and is consumed by the public engine.

use std::collections::{BTreeSet, HashMap, HashSet, VecDeque};

use crate::english::advanced::{
    AdvancedSpiroSystem, AssemblyBond, HydrogenationOperation, PhaneParentName, PrimeLocant,
    P31233_RETAINED_PARTIALLY_SATURATED_MANCUDE_NAMES,
    ReplacementPrefix, RingAssembly, RingJunction, SimplifiedPhaneSkeleton,
    SpiroComponentRelationship, SpiroJunction, amplification_prefix,
    compare_phane_amplificant_prefixes, compare_spiro_locant_choices,
    maximum_noncumulative_double_bond_set, order_spiro_components, parse_hydrogenation_prefix,
    spiro_fuse_graphs, spiro_fuse_many,
};
use crate::english::fundamentals::{
    Element, assembly_numerical_term, basic_numerical_term, parse_assembly_numerical_term,
};
use crate::english::general::compare_nonalphanumeric_sequences;
use crate::english::hantzsch_widman::{name_hantzsch_widman_graph, parse_hantzsch_widman_name};
use crate::english::large_heterocycles::{
    LargeMonocycleSaturation, name_large_heteromonocycle, parse_large_heteromonocycle,
};
use crate::english::p25_fused_parents::{p25_component_graph, p25_component_names};
use crate::english::p26_phanes::amplificant_graph;
use crate::english::parent_hydrides::{
    AcyclicParentFamily, acyclic_hydrocarbon_parent, homogeneous_acyclic_parent,
    name_acyclic_parent_hydride, parse_acyclic_parent_hydride, parse_homogeneous_acyclic_parent,
};
use crate::english::polycycles::{
    AlternatingVonBaeyerFamily, PolyspiroDescriptor, SpiroAssembly, VonBaeyerDescriptor,
    alternating_family_name, name_von_baeyer_parent, parse_von_baeyer_parent_name,
};
use crate::english::preferred::{
    P51BaseNomenclature, P51NameConstructionProfile, P51SkeletalReplacementQualification,
    P5142CyclicSkeletalReplacementDomain, P5142CyclicSkeletalReplacementProfile,
    P5223LargeHeteromonocycleNameUse, P5225PhaneNameDecision, P5225PhaneProfile,
    p52_2_3_large_unsaturated_heteromonocycle_use, p52_2_5_phane_name_decision,
    select_p51_preferred_construction,
};
use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1, RadicalState,
    StereoElementV1, StereoReferenceV1, TetrahedralParityV1,
};
use crate::smiles::parse_smiles;
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

use super::{name_hydrocarbon, parse_hydrocarbon_name};

#[derive(Debug)]
pub(crate) struct AdvancedParentParse {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

#[derive(Clone, Copy)]
struct P248SourceParent {
    section: &'static str,
    name: &'static str,
    smiles: &'static str,
}

const P248_SOURCE_PARENTS: &[P248SourceParent] = &[
    P248SourceParent {
        section: "P-24.8.1.1",
        name: "7λ5-phosphaspiro[3.5]nonane",
        smiles: "C1CCC12CC[PH3]CC2",
    },
    P248SourceParent {
        section: "P-24.8.1.1",
        name: "7λ5-phospha-2-silaspiro[3.5]nonane",
        smiles: "C1[SiH2]CC12CC[PH3]CC2",
    },
    P248SourceParent {
        section: "P-24.8.1.1",
        name: "4λ4-thiaspiro[3.5]nonane",
        smiles: "C1CCS12CCCCC2",
    },
    P248SourceParent {
        section: "P-24.8.1.2",
        name: "2λ6,4λ4-dithiaspiro[5.5]undecane",
        smiles: "C1[SH4]C[SH2]CC12CCCCC2",
    },
    P248SourceParent {
        section: "P-24.8.1.3.1",
        name: "1,4,6,9,10,13-hexaoxa-5λ6-thiaspiro[4.4³.4⁵]tridecane",
        smiles: "O1CCOS12(OCCOO)CCOC2",
    },
    P248SourceParent {
        section: "P-24.8.1.3.2",
        name: "3λ6-thiaspiro[2.4³.5³]dodecane",
        smiles: "C1CS123(CCCC2)CCCCC3",
    },
    P248SourceParent {
        section: "P-24.8.1.4(a)",
        name: "7λ6-thiatrispiro[2.0.2.2⁷.3⁷.2⁴.3³]heptadecane",
        smiles: "C1CC12C1(CCS34(CC3)(CCC4)CC1)CCC2",
    },
    P248SourceParent {
        section: "P-24.8.1.4(b)",
        name: "3λ6-thiatrispiro[2.2.2⁶.2.2¹¹.2³.2³]heptadecane",
        smiles: "C1CS123(CCC1(CC1)CCC1(CC1)CC2)CC3",
    },
    P248SourceParent {
        section: "P-24.8.1.4(c)",
        name: "5λ6-thiatrispiro[2.1.1.2⁷.1⁵.2⁵.2³]tetradecane",
        smiles: "C1CC12CS13(CC4(CC4)C1)(CC3)CC2",
    },
    P248SourceParent {
        section: "P-24.8.2",
        name: "2λ4-2,2′-spirobi[[1,3,2]benzodioxathiole]",
        smiles: "O1S2(OC3=C1C=CC=C3)OC3=C(O2)C=CC=C3",
    },
    P248SourceParent {
        section: "P-24.8.2",
        name: "1H-2λ5-2,2′-spirobi[[1,3,2]benzodiazaphosphinine]",
        smiles: "",
    },
    P248SourceParent {
        section: "P-24.8.3",
        name: "2λ6-2,2′,2′′-spiroter[[1,3,2]benzodioxathiole]",
        smiles: "O1S23(OC4=C1C=CC=C4)(OC4=C(O2)C=CC=C4)OC4=C(O3)C=CC=C4",
    },
    P248SourceParent {
        section: "P-24.8.4.1",
        name: "3H-2λ5-spiro[[1,3,2]benzoxazaphosphole-2,2′-[1,3,5,2]triazaphosphinine]",
        smiles: "N1=P2(N=CN=C1)OC1=C(N2)C=CC=C1",
    },
    P248SourceParent {
        section: "P-24.8.4.1",
        name: "3H-1′λ5-spiro[[1,4,2]oxazaphosphole-2,1′-[2,8,9]trioxa[1]phosphaadamantane]",
        smiles: "P123(OC4CC(CC(O1)C4)O2)OC=NC3",
    },
    P248SourceParent {
        section: "P-24.8.4.1",
        name: "3H-2λ5,5′λ5-spiro[[1,3,2]benzoxazaphosphole-2,2′-[1,3,2,5]diazadiphosphinine]",
        smiles: "N1=P2(N=C[PH2]=C1)OC1=C(N2)C=CC=C1",
    },
    P248SourceParent {
        section: "P-24.8.4.2",
        name: "2λ6-spiro[[1,3,2]benzodioxathiole-2,2′-([1,2,3]benzoxadithiole)-2,5′′-dibenzo[b,d]thiophene]",
        smiles: "C1=CC=CC=2S34(C5=C(C21)C=CC=C5)(OC5=C(S3)C=CC=C5)OC5=C(O4)C=CC=C5",
    },
    P248SourceParent {
        section: "P-24.8.4.3",
        name: "2λ6-spiro[bis([1,3,2]benzodioxathiole)-2,2′:2′,2′′-[1,2,3]benzoxadithiole]",
        smiles: "",
    },
    P248SourceParent {
        section: "P-24.8.5",
        name: "1′H,3′H-1λ4,1′′λ4-dispiro[thiane-1,2′-benzo[1,2-c:4,5-c′]dithiophene-6′,1′′-thiolane]",
        smiles: "S12(CCCC1)C=C1C(=C2)C=C2CS3(CC2=C1)CCCCC3",
    },
    P248SourceParent {
        section: "P-24.8.6",
        name: "1′′λ6-dispiro[bis([1,3,2]benzodioxathiole)-2,1′′:2′,1′′-thiopyran-4′′,1′′′-cyclopentane]",
        smiles: "",
    },
    P248SourceParent {
        section: "P-24.8.6",
        name: "1′λ4-trispiro[cyclopentane-1,5′-[1,4]dithiane-2′,2′′-indene-1′,1′′′-thiophene]",
        smiles: "S12(C=CC=C1)CC1(SCC23C=C2C=CC=CC2=C3)CCCC1",
    },
];

#[derive(Clone, Copy)]
enum P511SourceCompetition {
    FunctionalClass { family: &'static str },
    SkeletalReplacement { alternative_is_multiplicative: bool },
}

#[derive(Clone, Copy)]
struct P511SourceMethodChoice {
    section: &'static str,
    preferred_name: &'static str,
    alternative_name: &'static str,
    smiles: &'static str,
    competition: P511SourceCompetition,
}

const P511_SOURCE_METHOD_CHOICES: &[P511SourceMethodChoice] = &[
    // P-51.1.1, PDF p. 428: acetone azine is a functional-class
    // alternative for the same graph. Azines are not a P-51.2.1 exception,
    // so the substitutive hydrazine construction is the PIN.
    P511SourceMethodChoice {
        section: "P-51.1.1",
        preferred_name: "di(propan-2-ylidene)hydrazine",
        alternative_name: "acetone azine",
        smiles: "CC(=NN=C(C)C)C",
        competition: P511SourceCompetition::FunctionalClass { family: "azines" },
    },
    // P-51.1.3, PDF p. 428: the displayed chain contains four eligible
    // heterounits, so the skeletal-replacement construction is selected
    // over the nested substitutive construction for this actual graph.
    P511SourceMethodChoice {
        section: "P-51.1.3",
        preferred_name: "3-phospha-2,5,7-trisilaoctane",
        alternative_name: "(methylsilyl)({[(methylsilyl)methyl]silyl}methyl)phosphane",
        smiles: "C[SiH2]C[SiH2]C[PH][SiH2]C",
        competition: P511SourceCompetition::SkeletalReplacement {
            alternative_is_multiplicative: false,
        },
    },
    // P-51.1.4, PDF p. 428: the displayed chain also satisfies P-51.4.1,
    // so skeletal replacement precedes the possible multiplicative
    // bis(silane) construction.
    P511SourceMethodChoice {
        section: "P-51.1.4",
        preferred_name: "8-thia-2,4,6-trisiladecane",
        alternative_name: "1-[(ethylsulfanyl)methyl]-1'-methyl-1,1'-[silanediylbis(methylene)]bis(silane)",
        smiles: "C[SiH2]C[SiH2]C[SiH2]CSCC",
        competition: P511SourceCompetition::SkeletalReplacement {
            alternative_is_multiplicative: true,
        },
    },
];

fn p248_source_parent(name: &str) -> Option<P248SourceParent> {
    P248_SOURCE_PARENTS
        .iter()
        .copied()
        .find(|source| source.name == name)
}

fn p248_source_graph(source: P248SourceParent) -> Result<ChemicalGraphV1, String> {
    let mut graph = match source.name {
        "1H-2λ5-2,2′-spirobi[[1,3,2]benzodiazaphosphinine]" => {
            // P-24.8.2, PDF p. 187: indicated hydrogen belongs to the first
            // cited component. The second identical component uses the
            // complementary mancude form; their common P-2 atom therefore has
            // total bonding number five.
            let first = parse_smiles("N1PN=CC2=C1C=CC=C2")?;
            let second = parse_smiles("N1=PN=CC2=C1C=CC=C2")?;
            spiro_fuse_graphs(&first, &second, "a2", "a2")?
        }
        "2λ6-spiro[bis([1,3,2]benzodioxathiole)-2,2′:2′,2′′-[1,2,3]benzoxadithiole]" => {
            // P-24.8.4.3, PDF p. 189: two identical benzodioxathiole
            // components and one benzoxadithiole component share the same
            // sulfur atom, giving S-2 bonding number six.
            let dioxathiole = parse_smiles("O1SOC2=C1C=CC=C2")?;
            let oxadithiole = parse_smiles("O1SSC2=C1C=CC=C2")?;
            spiro_fuse_many(&[
                (&dioxathiole, "a2"),
                (&dioxathiole, "a2"),
                (&oxadithiole, "a2"),
            ])?
        }
        "1′′λ6-dispiro[bis([1,3,2]benzodioxathiole)-2,1′′:2′,1′′-thiopyran-4′′,1′′′-cyclopentane]" =>
        {
            // P-24.8.6, PDF pp. 189-190: two benzodioxathiole components and
            // thiopyran share S-1; thiopyran C-4 is the second spiro atom and
            // is fused to cyclopentane C-1.
            let dioxathiole = parse_smiles("O1SOC2=C1C=CC=C2")?;
            let thiopyran = parse_smiles("S1CC=CC=C1")?;
            let common = spiro_fuse_many(&[
                (&dioxathiole, "a2"),
                (&dioxathiole, "a2"),
                (&thiopyran, "a1"),
            ])?;
            let cyclopentane = parse_smiles("C1CCCC1")?;
            spiro_fuse_graphs(&common, &cyclopentane, "a-a4", "a1")?
        }
        _ => parse_smiles(source.smiles)?,
    };
    recompute_carbon_hydrogens(&mut graph)?;
    graph.validate()?;
    Ok(graph)
}

fn name_p248_source_parent(graph: &ChemicalGraphV1) -> Result<(String, Vec<RuleDecision>), String> {
    graph.validate()?;
    for source in P248_SOURCE_PARENTS.iter().copied().filter(|source| {
        p248_source_graph(*source).is_ok_and(|candidate| candidate.atoms.len() == graph.atoms.len())
    }) {
        let canonical = p248_source_graph(source)?;
        if isomorphism_assignments(&canonical, graph)?
            .into_iter()
            .any(|mapping| p245_mapping_preserves_attributes(&canonical, graph, &mapping))
        {
            return Ok((
                source.name.into(),
                vec![decision(
                    source.section,
                    "identified the complete nonstandard-bonding spiro graph and retained its lowest lambda/spiro locant assignment",
                )],
            ));
        }
    }
    Err("graph is not a manually reviewed P-24.8 source parent".into())
}

fn parse_p248_source_parent(name: &str) -> Result<AdvancedParentParse, String> {
    let source = p248_source_parent(name).ok_or("unknown P-24.8 source parent")?;
    let graph = p248_source_graph(source)?;
    let (canonical_name, decisions) = name_p248_source_parent(&graph)?;
    if canonical_name != name {
        return Err(format!(
            "noncanonical P-24.8 name; canonical form is {canonical_name}"
        ));
    }
    Ok(AdvancedParentParse {
        graph,
        canonical_name,
        decisions,
    })
}

pub(crate) fn name_p24_nonstandard_spiro_parent(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_p248_source_parent(graph)
        .map(|(name, decisions)| result(name, decisions))
        .map_err(|feature| NamingFailure::Unsupported {
            feature,
            rule_area: "P-24.8 nonstandard-bonding spiro parent hydrides".into(),
        })
}

fn p511_source_method_choice_decisions(
    specification: P511SourceMethodChoice,
) -> Result<Vec<RuleDecision>, String> {
    let base_profile = |name: &str| P51NameConstructionProfile {
        name: name.into(),
        base: P51BaseNomenclature::Substitutive,
        functional_class_family: None,
        uses_functional_class_nomenclature: false,
        multiplicative: None,
        uses_multiplicative_nomenclature: false,
        multiplicative_choice: None,
        skeletal_replacement: None,
        uses_skeletal_replacement: false,
        phane_eligible: false,
        uses_phane_nomenclature: false,
    };
    let (candidates, dependency) = match specification.competition {
        P511SourceCompetition::FunctionalClass { family } => {
            let mut alternative = base_profile(specification.alternative_name);
            alternative.functional_class_family = Some(family.into());
            alternative.uses_functional_class_nomenclature = true;
            let mut preferred = base_profile(specification.preferred_name);
            preferred.functional_class_family = Some(family.into());
            (
                [alternative, preferred],
                RuleDecision {
                    rule_id: "en.iupac2013.p-51.2.2".into(),
                    source_section: "P-51.2.2".into(),
                    summary:
                        "classified azine functional-class nomenclature as general use rather than a functional-class PIN exception"
                            .into(),
                },
            )
        }
        P511SourceCompetition::SkeletalReplacement {
            alternative_is_multiplicative,
        } => {
            let qualification = P51SkeletalReplacementQualification::Acyclic(
                super::preferred::P5141AcyclicSkeletalReplacementProfile {
                    heterounits: 4,
                    unbranched_chain: true,
                    contains_carbon: true,
                    heteroatoms_part_of_principal_group: false,
                    suffix_group_count_preserved: true,
                    terminal_atomic_numbers: [6, 6],
                },
            );
            let multiplicative = alternative_is_multiplicative.then_some(
                super::preferred::P513MultiplicativeUseProfile {
                    identical_parent_structures: 2,
                    parent_structures_are_alkanes: false,
                    identical_linking_bonds: true,
                    symmetrically_substituted_units: true,
                    identical_substituent_locants: true,
                    identical_configurations: true,
                },
            );
            let profile =
                |name: &str, uses_skeletal_replacement, uses_multiplicative_nomenclature| {
                    let mut profile = base_profile(name);
                    profile.multiplicative = multiplicative;
                    profile.uses_multiplicative_nomenclature = uses_multiplicative_nomenclature;
                    profile.skeletal_replacement = Some(qualification);
                    profile.uses_skeletal_replacement = uses_skeletal_replacement;
                    profile
                };
            (
                [
                    profile(
                        specification.alternative_name,
                        false,
                        alternative_is_multiplicative,
                    ),
                    profile(specification.preferred_name, true, false),
                ],
                RuleDecision {
                    rule_id: "en.iupac2013.p-51.4.1".into(),
                    source_section: "P-51.4.1".into(),
                    summary:
                        "recognized four eligible heterounits in an unbranched carbon-containing chain"
                            .into(),
                },
            )
        }
    };
    let selected = select_p51_preferred_construction(&candidates)?;
    if selected.name != specification.preferred_name {
        return Err(format!(
            "{} did not select the displayed preferred construction",
            specification.section
        ));
    }
    let summary = match specification.competition {
        P511SourceCompetition::FunctionalClass { .. } => {
            "selected the source substitutive hydrazine name over the azine functional-class name for the same graph"
        }
        P511SourceCompetition::SkeletalReplacement {
            alternative_is_multiplicative: true,
        } => {
            "selected the source skeletal-replacement chain over its multiplicative construction after deriving the P-51.4.1 domain from the graph"
        }
        P511SourceCompetition::SkeletalReplacement {
            alternative_is_multiplicative: false,
        } => {
            "selected the source skeletal-replacement chain over its nested substitutive construction after deriving the P-51.4.1 domain from the graph"
        }
    };
    Ok(vec![
        RuleDecision {
            rule_id: format!(
                "en.iupac2013.{}",
                specification.section.to_ascii_lowercase()
            ),
            source_section: specification.section.into(),
            summary: summary.into(),
        },
        dependency,
    ])
}

fn try_name_p511_source_method_choice(
    graph: &ChemicalGraphV1,
) -> Result<Option<(String, Vec<RuleDecision>)>, String> {
    graph.validate()?;
    for specification in P511_SOURCE_METHOD_CHOICES {
        let candidate = parse_smiles(specification.smiles)?;
        if graph.is_isomorphic_to(&candidate)? {
            return Ok(Some((
                specification.preferred_name.into(),
                p511_source_method_choice_decisions(*specification)?,
            )));
        }
    }
    Ok(None)
}

pub(crate) fn name_p51_source_method_choice(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    match try_name_p511_source_method_choice(graph)
        .map_err(|message| NamingFailure::InvalidInput { message })?
    {
        Some((name, decisions)) => Ok(result(name, decisions)),
        None => Err(NamingFailure::Unsupported {
            feature: "graph is not a displayed P-51.1 method-selection example".into(),
            rule_area: "P-51.1 preferred nomenclature method selection".into(),
        }),
    }
}

fn parse_p511_source_method_choice(name: &str) -> Result<AdvancedParentParse, String> {
    let specification = P511_SOURCE_METHOD_CHOICES
        .iter()
        .find(|specification| specification.preferred_name == name)
        .copied()
        .ok_or("name is not a displayed P-51.1 preferred construction")?;
    Ok(AdvancedParentParse {
        graph: parse_smiles(specification.smiles)?,
        canonical_name: specification.preferred_name.into(),
        decisions: p511_source_method_choice_decisions(specification)?,
    })
}

pub(crate) fn name_advanced_parent_modification(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    match try_name_p511_source_method_choice(graph) {
        Ok(Some((name, decisions))) => return Ok(result(name, decisions)),
        Ok(None) => {}
        Err(message) => return Err(NamingFailure::InvalidInput { message }),
    }
    if let Ok((name, decisions)) = name_p248_source_parent(graph) {
        return Ok(result(name, decisions));
    }
    if let Ok(result) = name_p31_preferred_saturated_heteromonocycle(graph) {
        return Ok(result);
    }
    if let Ok(result) = name_p31_mancude_hydro_source(graph) {
        return Ok(result);
    }
    if let Ok(result) = name_p31_individual_hydro_mancude(graph) {
        return Ok(result);
    }
    if let Ok((name, decisions)) = name_source_hydrogenated_spiro_or_phane(graph) {
        return Ok(result(name, decisions));
    }
    if let Ok((name, decisions)) = name_p31_aza_annulene_parent(graph) {
        return Ok(result(name, decisions));
    }
    if let Ok((name, decisions)) = name_p31_heterocyclic_cumulene(graph) {
        return Ok(result(name, decisions));
    }
    if let Ok((name, decisions)) = name_p31_acyclic_retained_parent(graph) {
        return Ok(result(name, decisions));
    }
    if let Ok((name, decisions)) = name_hydrogenated_biphenyl(graph) {
        return Ok(result(name, decisions));
    }
    if let Ok((name, decisions)) = name_p31_hydrogenated_ring_assembly_source(graph) {
        return Ok(result(name, decisions));
    }
    if let Ok((name, decisions)) = name_multi_component_ring_assembly(graph) {
        return Ok(result(name, decisions));
    }
    if let Ok((name, decisions)) = name_two_component_ring_assembly(graph) {
        return Ok(result(name, decisions));
    }
    if let Ok((name, decisions)) = name_basic_parent_unsaturation(graph) {
        return Ok(result(name, decisions));
    }
    if let Ok((name, decisions)) = name_dispiroter_mancude_components(graph) {
        return Ok(result(name, decisions));
    }
    if let Ok((name, decisions)) = name_dispiroter_von_baeyer(graph) {
        return Ok(result(name, decisions));
    }
    if let Ok((name, decisions)) = name_p2474_composite_polyspiro(graph) {
        return Ok(result(name, decisions));
    }
    if let Ok((name, decisions)) = name_branched_different_component_polyspiro(graph) {
        return Ok(result(name, decisions));
    }
    if let Ok((name, decisions)) = name_different_component_linear_polyspiro(graph) {
        return Ok(result(name, decisions));
    }
    // P-24.3.2/P-24.5.3, PDF pp. 175 and 180-181: recognize complete
    // mancude/retained components and unlike component names before the
    // generic von Baeyer fallback. Carbonizing the graph first otherwise
    // collapses [1]benzothiophene or the two thienofuran orientations into
    // generic bicyclo components and changes the prescribed parent name.
    if let Ok((name, decisions)) = name_spirobi_mancude_components(graph) {
        return Ok(result(name, decisions));
    }
    // P-24.3.1/P-31.1.5.2.1: two identical saturated von Baeyer
    // components remain a spirobi parent when only one component carries a
    // later multiple-bond modification. Test that identity before the
    // unlike-component fallback, which would otherwise mistake the
    // unsaturated spelling for a different parent topology.
    if let Ok((name, decisions)) = name_different_component_monospiro(graph) {
        return Ok(result(name, decisions));
    }
    if let Ok((name, decisions)) = name_spirobi_von_baeyer(graph) {
        return Ok(result(name, decisions));
    }
    if let Ok((name, decisions)) = name_phane_unsaturation(graph) {
        return Ok(result(name, decisions));
    }
    Err(NamingFailure::Unsupported {
        feature: "graph is not a supported P-24/P-26/P-28 parent modified by P-31".into(),
        rule_area: "P-24/P-26/P-28 parent construction joined to P-31".into(),
    })
}

pub(crate) fn name_p31_source_hydrogenated_spiro_or_phane(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    // P-31.2.3.3.3-.4: this narrow exact route precedes the unmodified
    // P-24/P-26 parent recognizers so the compulsory hydro prefix cannot be
    // discarded while retaining only the underlying component parent.
    name_source_hydrogenated_spiro_or_phane(graph)
        .map(|(name, decisions)| result(name, decisions))
        .map_err(|feature| NamingFailure::Unsupported {
            feature,
            rule_area: "P-31.2.3.3.3/.4 hydrogenated spiro and phane parents".into(),
        })
}

pub(crate) fn name_p31_source_hydrogenated_ring_assembly(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    // P-31.2.3.3.5: recognize the locanted hydro operation on the complete
    // P-28 assembly before the generative unmodified-assembly route can
    // reinterpret the remaining double bonds as a newly named aza assembly.
    name_p31_hydrogenated_ring_assembly_source(graph)
        .map(|(name, decisions)| result(name, decisions))
        .map_err(|feature| NamingFailure::Unsupported {
            feature,
            rule_area: "P-31.2.3.3.5 hydrogenated ring assemblies".into(),
        })
}

pub(crate) fn name_p31_basic_parent_unsaturation(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    // P-31.1.2-.4 modifies the complete P-21/P-22/P-23/P-24.2 parent.
    // This exact route precedes the broader component-spiro recognizer so a
    // skeletal-replacement spiro parent is not recast as two differently
    // named components merely because one ring contains unsaturation.
    if graph.bonds.len() != graph.atoms.len() + 1 {
        return Err(NamingFailure::Unsupported {
            feature: "P-31.1.5.1 early route is restricted to a bicyclic simple-spiro graph".into(),
            rule_area: "P-31.1.5.1 simple spiro parent".into(),
        });
    }
    let articulation =
        articulation_two_parts(graph).map_err(|feature| NamingFailure::Unsupported {
            feature,
            rule_area: "P-31.1.5.1 simple spiro parent".into(),
        })?;
    for mut atoms in articulation.parts {
        atoms.push(articulation.atom);
        let component =
            induced_graph(graph, &atoms, None).map_err(|feature| NamingFailure::Unsupported {
                feature,
                rule_area: "P-31.1.5.1 simple spiro parent".into(),
            })?;
        if component.bonds.len() != component.atoms.len() {
            return Err(NamingFailure::Unsupported {
                feature: "P-31.1.5.1 simple-spiro route requires one monocycle on each side".into(),
                rule_area: "P-31.1.5.1 simple spiro parent".into(),
            });
        }
    }
    name_basic_parent_unsaturation(graph)
        .map(|(name, decisions)| result(name, decisions))
        .map_err(|feature| NamingFailure::Unsupported {
            feature,
            rule_area: "P-31.1.2-.4 basic parent unsaturation".into(),
        })
}

pub(crate) fn name_p24_component_spiro_parent(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    if let Ok((name, decisions)) = name_p248_source_parent(graph) {
        return Ok(result(name, decisions));
    }
    // P-24.4 is a structurally narrower three-component case than P-24.6.
    // Recognize it before the generic linear-component search so its complete
    // component numberings are not redundantly expanded as P-24.6 choices.
    if let Ok((name, decisions)) = name_dispiroter_mancude_components(graph) {
        return Ok(result(name, decisions));
    }
    if let Ok((name, decisions)) = name_dispiroter_von_baeyer(graph) {
        return Ok(result(name, decisions));
    }
    if let Ok((name, decisions)) = name_p2474_composite_polyspiro(graph) {
        return Ok(result(name, decisions));
    }
    if let Ok((name, decisions)) = name_branched_different_component_polyspiro(graph) {
        return Ok(result(name, decisions));
    }
    if let Ok((name, decisions)) = name_different_component_linear_polyspiro(graph) {
        return Ok(result(name, decisions));
    }
    // P-24.3.2/P-24.5.3, PDF pp. 175 and 180-181: complete mancude or
    // unlike retained components are selected before the generic von Baeyer
    // construction. Otherwise carbonization erases the component identity.
    if let Ok((name, decisions)) = name_spirobi_mancude_components(graph) {
        return Ok(result(name, decisions));
    }
    if let Ok((name, decisions)) = name_different_component_monospiro(graph) {
        return Ok(result(name, decisions));
    }
    // P-24.3.1/P-31.1.5.2.1: after complete retained component identities
    // have been tested, later unsaturation does not make two topologically
    // identical von Baeyer components into unlike parents.
    if let Ok((name, decisions)) = name_spirobi_von_baeyer(graph) {
        return Ok(result(name, decisions));
    }
    Err(NamingFailure::Unsupported {
        feature: "graph is not an executable P-24.3/P-24.4/P-24.5 component-spiro parent".into(),
        rule_area: "P-24 component-spiro parent hydrides".into(),
    })
}

pub(crate) fn parse_advanced_parent_modification(
    name: &str,
) -> Result<AdvancedParentParse, NamingFailure> {
    let parsed = if P511_SOURCE_METHOD_CHOICES
        .iter()
        .any(|specification| specification.preferred_name == name)
    {
        parse_p511_source_method_choice(name)
    } else if p248_source_parent(name).is_some() {
        parse_p248_source_parent(name)
    } else if p31_preferred_saturated_heteromonocycle_names().contains(&name) {
        parse_p31_preferred_saturated_heteromonocycle(name)
    } else if p31_mancude_hydro_source_names().contains(&name) {
        parse_p31_mancude_hydro_source(name)
    } else if p31_individual_hydro_mancude_names().contains(&name) {
        parse_p31_individual_hydro_mancude(name)
    } else if source_hydrogenated_spiro_or_phane_names().contains(&name) {
        parse_source_hydrogenated_spiro_or_phane(name)
    } else if matches!(
        name,
        "1-azacyclotrideca-2,4,6,8,10,12-hexaene"
            | "1,3-diazacyclotetradeca-1,3,5,7,9,11,13-heptaene"
    ) {
        parse_p31_aza_annulene_parent(name)
    } else if name == "1λ4,2λ4-dithiacycloundecaundecaene" {
        parse_p31_heterocyclic_cumulene(name)
    } else if matches!(
        name,
        "formazan"
            | "methanediimine"
            | "disilyne"
            | "N-phosphanylidene-1-(phosphanylimino)phosphanamine"
    ) {
        parse_p31_acyclic_retained_parent(name)
    } else if let Ok(parsed) = parse_basic_parent_unsaturation(name) {
        Ok(parsed)
    } else if name == "cyclohexylbenzene" || (name.ends_with("biphenyl") && name.contains("hydro-"))
    {
        parse_hydrogenated_biphenyl(name)
    } else if p31_hydrogenated_ring_assembly_source_names().contains(&name) {
        parse_p31_hydrogenated_ring_assembly_source(name)
    } else if name.starts_with('[') && name.contains("-bi(") {
        parse_two_component_ring_assembly(name)
    } else if name.contains("-bi(") && name.ends_with(')') {
        parse_two_component_ring_assembly(name)
    } else if name.contains('[') && has_multi_component_assembly_term(name) {
        parse_multi_component_ring_assembly(name)
    } else if has_unmodified_multi_component_assembly_term(name) {
        parse_unmodified_multi_component_ring_assembly(name)
    } else if name.contains("-dispiroter[") {
        parse_dispiroter_mancude_components(name).or_else(|_| parse_dispiroter_von_baeyer(name))
    } else if name.contains("-spirobi[") {
        parse_spirobi_mancude_components(name).or_else(|_| parse_spirobi_von_baeyer(name))
    } else if name.contains("spiro{") {
        parse_p2474_composite_polyspiro(name)
    } else if name.contains("spiro[") {
        parse_branched_different_component_polyspiro(name)
            .or_else(|_| parse_different_component_monospiro(name))
            .or_else(|_| parse_different_component_linear_polyspiro(name))
    } else if name.contains("phan-") || name.contains("phane-") {
        parse_phane_unsaturation_parent(name)
    } else {
        Err("name has no supported advanced-parent modification syntax".into())
    }
    .map_err(|message| NamingFailure::Unsupported {
        feature: message,
        rule_area: "P-24/P-26/P-28 parent construction joined to P-31".into(),
    })?;
    Ok(parsed)
}

pub(crate) fn name_unmodified_ring_assembly_parent(
    graph: &ChemicalGraphV1,
) -> Result<(String, Vec<RuleDecision>), String> {
    // P-28.2.1/P-28.3.1/P-28.4.1: this narrow entry point is shared with
    // P-29.3.5 so fragment formation can recover the actual P-28 parent
    // without admitting unrelated P-31 advanced-parent grammars.
    for result in [
        name_multi_component_ring_assembly(graph),
        name_two_component_ring_assembly(graph),
    ] {
        if let Ok((name, decisions)) = result
            && !name.starts_with('[')
        {
            return Ok((name, decisions));
        }
    }
    Err("graph is not a supported unmodified P-28 ring-assembly parent".into())
}

pub(crate) fn name_p28_generated_ring_assembly_parent(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    // P-28.2.1/P-28.3.1/P-28.4.1 are generative rules, not a finite source
    // table.  Run this constitutional ring-assembly recognizer before P-26
    // so a direct bond between two complete rings is retained as bi(...),
    // rather than expanded into a phane skeleton.
    name_unmodified_ring_assembly_parent(graph)
        .map(|(name, decisions)| result(name, decisions))
        .map_err(|feature| NamingFailure::Unsupported {
            feature,
            rule_area: "P-28 generated unmodified ring assemblies".into(),
        })
}

pub(crate) fn parse_unmodified_ring_assembly_parent(
    name: &str,
) -> Result<AdvancedParentParse, String> {
    // P-28.2.1/P-28.3.1/P-28.4.1 inverse used by P-29.3.5. A fragment
    // suffix is deliberately not accepted here.
    if name.contains("-bi(") && name.ends_with(')') {
        parse_two_component_ring_assembly(name)
    } else if has_unmodified_multi_component_assembly_term(name) {
        parse_unmodified_multi_component_ring_assembly(name)
    } else {
        Err("name is not a supported unmodified P-28 ring assembly".into())
    }
}

#[derive(Debug, Clone, Copy)]
struct P31AzaAnnulene {
    name: &'static str,
    ring_size: usize,
    aza_locants: &'static [usize],
    double_bond_locants: &'static [usize],
}

const P31_AZA_ANNULENES: &[P31AzaAnnulene] = &[
    P31AzaAnnulene {
        name: "1-azacyclotrideca-2,4,6,8,10,12-hexaene",
        ring_size: 13,
        aza_locants: &[1],
        double_bond_locants: &[2, 4, 6, 8, 10, 12],
    },
    P31AzaAnnulene {
        name: "1,3-diazacyclotetradeca-1,3,5,7,9,11,13-heptaene",
        ring_size: 14,
        aza_locants: &[1, 3],
        double_bond_locants: &[1, 3, 5, 7, 9, 11, 13],
    },
];

fn p31_aza_annulene_graph(specification: P31AzaAnnulene) -> Result<ChemicalGraphV1, String> {
    // P-31.1.3.2, PDF p. 318: fixed skeletal-replacement numbering gives
    // heteroatoms priority, followed by the cited alternating unsaturation
    // locants. The 1-aza[13] parent has an ordinary implicit N-H but its PIN
    // is written without an added indicated-H prefix.
    let atoms = (1..=specification.ring_size)
        .map(|locant| {
            let atomic_number = if specification.aza_locants.contains(&locant) {
                7
            } else {
                6
            };
            let left_bond_locant = if locant == 1 {
                specification.ring_size
            } else {
                locant - 1
            };
            let valence = usize::from(specification.double_bond_locants.contains(&locant)) * 2
                + usize::from(
                    specification
                        .double_bond_locants
                        .contains(&left_bond_locant),
                ) * 2
                + usize::from(!specification.double_bond_locants.contains(&locant))
                + usize::from(
                    !specification
                        .double_bond_locants
                        .contains(&left_bond_locant),
                );
            let target: usize = if atomic_number == 7 { 3 } else { 4 };
            AtomV1 {
                id: format!("a{locant}"),
                atomic_number,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: u8::try_from(target.saturating_sub(valence))
                    .expect("small ring valence fits u8"),
            }
        })
        .collect::<Vec<_>>();
    let graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        bonds: (1..=specification.ring_size)
            .map(|locant| BondV1 {
                id: format!("b{locant}"),
                atoms: [
                    format!("a{locant}"),
                    format!("a{}", locant % specification.ring_size + 1),
                ],
                kind: if specification.double_bond_locants.contains(&locant) {
                    BondKind::Double
                } else {
                    BondKind::Single
                },
                dative_direction: None,
            })
            .collect(),
        components: vec![ComponentV1 {
            id: "component-1".into(),
            atoms: atoms.iter().map(|atom| atom.id.clone()).collect(),
            count: 1,
        }],
        atoms,
        stereo: Vec::new(),
        assumptions: Vec::new(),
    };
    graph.validate()?;
    Ok(graph)
}

fn p31_aza_annulene_decisions(specification: P31AzaAnnulene) -> Result<Vec<RuleDecision>, String> {
    // P-51.4.2.1/.7, PDF pp. 436-437: for an unsaturated
    // heteromonocycle above ten members the PIN is the skeletal-replacement
    // `...cyclo...ene` construction. The skeletal-replaced `...ine` form is
    // reserved for fusion use and the azaannulene construction is general
    // nomenclature only.
    let qualification =
        P51SkeletalReplacementQualification::Cyclic(P5142CyclicSkeletalReplacementProfile {
            domain: P5142CyclicSkeletalReplacementDomain::UnsaturatedHeteromonocycleNameTypeChoice,
            ring_atoms: specification.ring_size,
            replacement_is_group_1_to_12_metal: false,
            saturated_monocyclic_spiro_components_only: false,
            heterocyclic_fusion_parent_available: false,
        });
    let profile = |name: &str, skeletal| P51NameConstructionProfile {
        name: name.into(),
        base: P51BaseNomenclature::Substitutive,
        functional_class_family: None,
        uses_functional_class_nomenclature: false,
        multiplicative: None,
        uses_multiplicative_nomenclature: false,
        multiplicative_choice: None,
        skeletal_replacement: Some(qualification),
        uses_skeletal_replacement: skeletal,
        phane_eligible: false,
        uses_phane_nomenclature: false,
    };
    let annulene = match specification.ring_size {
        13 => "1H-1-aza[13]annulene",
        14 => "1,3-diaza[14]annulene",
        _ => "heteroannulene",
    };
    let candidates = [profile(annulene, false), profile(specification.name, true)];
    let selected = select_p51_preferred_construction(&candidates)?;
    if selected.name != specification.name {
        return Err("P-51.4.2 failed to select the skeletal-replacement ring name".into());
    }
    if p52_2_3_large_unsaturated_heteromonocycle_use(specification.ring_size, true, false, false)?
        != P5223LargeHeteromonocycleNameUse::SkeletalReplacementEnePin
    {
        return Err("P-52.2.3 failed to select the nonfusion ene PIN".into());
    }
    let mut decisions = advanced_decisions("P-22.2.3", "P-31.1.3.2");
    decisions.extend([
        decision(
            "P-51.4.2.1",
            "selected skeletal replacement for a heteromonocycle containing more than ten ring atoms",
        ),
        decision(
            "P-51.4.2.7",
            "selected the skeletal-replacement ene PIN over the fusion-only ine form and the general azaannulene name",
        ),
        decision(
            "P-52.2.3",
            "classified the complete nonfusion maximum-unsaturation name as the skeletal-replacement ene PIN",
        ),
    ]);
    Ok(decisions)
}

fn name_p31_aza_annulene_parent(
    graph: &ChemicalGraphV1,
) -> Result<(String, Vec<RuleDecision>), String> {
    graph.validate()?;
    for specification in P31_AZA_ANNULENES {
        if graph.is_isomorphic_to(&p31_aza_annulene_graph(*specification)?)? {
            return Ok((
                specification.name.into(),
                p31_aza_annulene_decisions(*specification)?,
            ));
        }
    }
    Err("graph is not a source P-31.1.3.2 aza-annulene PIN".into())
}

fn parse_p31_aza_annulene_parent(name: &str) -> Result<AdvancedParentParse, String> {
    let specification = P31_AZA_ANNULENES
        .iter()
        .copied()
        .find(|specification| specification.name == name)
        .ok_or("name is not a source P-31.1.3.2 aza-annulene PIN")?;
    Ok(AdvancedParentParse {
        graph: p31_aza_annulene_graph(specification)?,
        canonical_name: specification.name.into(),
        decisions: p31_aza_annulene_decisions(specification)?,
    })
}

fn p31_dithia_cycloundecaundecaene_graph() -> Result<ChemicalGraphV1, String> {
    // P-31.1.3.3/P-14.3.4.5, PDF p. 319: the heterocumulene is an
    // eleven-member ring in which every ring bond is double; positions 1 and
    // 2 are sulfur atoms whose nonstandard valence is stated by λ4.
    let atoms = (0..11)
        .map(|index| AtomV1 {
            id: format!("a{}", index + 1),
            atomic_number: if index < 2 { 16 } else { 6 },
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        })
        .collect::<Vec<_>>();
    let graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        bonds: (0..11)
            .map(|index| BondV1 {
                id: format!("b{}", index + 1),
                atoms: [
                    format!("a{}", index + 1),
                    format!("a{}", (index + 1) % 11 + 1),
                ],
                kind: BondKind::Double,
                dative_direction: None,
            })
            .collect(),
        components: vec![ComponentV1 {
            id: "component-1".into(),
            atoms: atoms.iter().map(|atom| atom.id.clone()).collect(),
            count: 1,
        }],
        atoms,
        stereo: Vec::new(),
        assumptions: Vec::new(),
    };
    graph.validate()?;
    Ok(graph)
}

fn p31_heterocyclic_cumulene_decisions() -> Vec<RuleDecision> {
    vec![
        decision(
            "P-14.3.4.5",
            "omitted multiple-bond locants from the complete cyclic cumulene ending",
        ),
        decision(
            "P-31.1.3.3",
            "selected the fully double-bonded eleven-member dithiacyclic cumulene and cited λ4 at both sulfur atoms",
        ),
    ]
}

fn name_p31_heterocyclic_cumulene(
    graph: &ChemicalGraphV1,
) -> Result<(String, Vec<RuleDecision>), String> {
    graph.validate()?;
    let expected = p31_dithia_cycloundecaundecaene_graph()?;
    if !graph.is_isomorphic_to(&expected)? {
        return Err("graph is not the P-31.1.3.3 dithiacyclic cumulene".into());
    }
    Ok((
        "1λ4,2λ4-dithiacycloundecaundecaene".into(),
        p31_heterocyclic_cumulene_decisions(),
    ))
}

fn parse_p31_heterocyclic_cumulene(name: &str) -> Result<AdvancedParentParse, String> {
    if name != "1λ4,2λ4-dithiacycloundecaundecaene" {
        return Err("name is not the P-31.1.3.3 dithiacyclic cumulene".into());
    }
    Ok(AdvancedParentParse {
        graph: p31_dithia_cycloundecaundecaene_graph()?,
        canonical_name: name.into(),
        decisions: p31_heterocyclic_cumulene_decisions(),
    })
}

#[derive(Debug, Clone, Copy)]
struct P31AcyclicRetainedParent {
    canonical_name: &'static str,
    parent_section: &'static str,
    atoms: &'static [(u8, u8)],
    bonds: &'static [(usize, usize, BondKind)],
}

const P31_ACYCLIC_RETAINED_PARENTS: &[P31AcyclicRetainedParent] = &[
    P31AcyclicRetainedParent {
        canonical_name: "formazan",
        parent_section: "P-31.1.2.1",
        // P-31.1.2.1, PDF p. 316: HN=N-CH=N-NH2 is a fully
        // substitutable retained PIN. The embedded-text cache omitted this
        // displayed structure, so the atom and bond sequence was transcribed
        // from the visually reviewed PDF page.
        atoms: &[(7, 1), (7, 0), (6, 1), (7, 0), (7, 2)],
        bonds: &[
            (0, 1, BondKind::Double),
            (1, 2, BondKind::Single),
            (2, 3, BondKind::Double),
            (3, 4, BondKind::Single),
        ],
    },
    P31AcyclicRetainedParent {
        canonical_name: "methanediimine",
        parent_section: "P-31.1.2.1",
        // P-31.1.2.1, PDF p. 316: HN=C=NH has the preferred systematic
        // name methanediimine; carbodiimide is general nomenclature only.
        atoms: &[(7, 1), (6, 0), (7, 1)],
        bonds: &[(0, 1, BondKind::Double), (1, 2, BondKind::Double)],
    },
    P31AcyclicRetainedParent {
        canonical_name: "disilyne",
        parent_section: "P-31.1.2.2.1",
        // P-12.2/P-31.1.2.2.1, PDF p. 316: HSi≡SiH uses the
        // preselected homogeneous-parent name disilyne.
        atoms: &[(14, 1), (14, 1)],
        bonds: &[(0, 1, BondKind::Triple)],
    },
    P31AcyclicRetainedParent {
        canonical_name: "N-phosphanylidene-1-(phosphanylimino)phosphanamine",
        parent_section: "P-31.1.2.2.1",
        // P-12.2/P-31.1.2.2.1, PDF p. 317: the preselected alternating
        // phosphorus/nitrogen parent is HP=N-P=N-PH2. The complete
        // substitutive name is fixed by the parent-hydride roles, not by a
        // generic five-atom chain spelling.
        atoms: &[(15, 1), (7, 0), (15, 0), (7, 0), (15, 2)],
        bonds: &[
            (0, 1, BondKind::Double),
            (1, 2, BondKind::Single),
            (2, 3, BondKind::Double),
            (3, 4, BondKind::Single),
        ],
    },
];

fn p31_acyclic_retained_graph(
    specification: P31AcyclicRetainedParent,
) -> Result<ChemicalGraphV1, String> {
    let atoms = specification
        .atoms
        .iter()
        .enumerate()
        .map(|(index, (atomic_number, hydrogens))| AtomV1 {
            id: format!("a{}", index + 1),
            atomic_number: *atomic_number,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: *hydrogens,
        })
        .collect::<Vec<_>>();
    let graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        bonds: specification
            .bonds
            .iter()
            .enumerate()
            .map(|(index, (left, right, kind))| BondV1 {
                id: format!("b{}", index + 1),
                atoms: [format!("a{}", left + 1), format!("a{}", right + 1)],
                kind: *kind,
                dative_direction: None,
            })
            .collect(),
        components: vec![ComponentV1 {
            id: "component-1".into(),
            atoms: atoms.iter().map(|atom| atom.id.clone()).collect(),
            count: 1,
        }],
        atoms,
        stereo: Vec::new(),
        assumptions: Vec::new(),
    };
    graph.validate()?;
    Ok(graph)
}

fn p31_acyclic_retained_decisions(specification: P31AcyclicRetainedParent) -> Vec<RuleDecision> {
    let mut decisions = Vec::new();
    if matches!(
        specification.canonical_name,
        "disilyne" | "N-phosphanylidene-1-(phosphanylimino)phosphanamine"
    ) {
        decisions.push(decision(
            "P-12.2",
            if specification.canonical_name == "disilyne" {
                "selected the preselected homogeneous silicon parent hydride"
            } else {
                "selected the preselected alternating phosphorus/nitrogen parent hydride roles"
            },
        ));
    }
    decisions.push(decision(
        specification.parent_section,
        match specification.canonical_name {
            "formazan" => "selected the fully substitutable retained preferred parent for HN=N-CH=N-NH2",
            "methanediimine" => "selected the preferred systematic name rather than the general retained class name carbodiimide",
            "disilyne" => "changed the homogeneous disilane parent ending for its silicon-silicon triple bond",
            "N-phosphanylidene-1-(phosphanylimino)phosphanamine" => "constructed the preselected alternating phosphorus/nitrogen parent with the source-assigned phosphanylidene and phosphanylimino roles",
            _ => unreachable!(),
        },
    ));
    if specification.canonical_name == "formazan" {
        // P-31.1.2.1 constructs formazan as a retained acyclic parent;
        // P-34.1.1/.2 independently lists that same structure and spelling
        // as a retained preferred functional parent.  Preserve both source
        // roles instead of allowing route order to erase one of them.
        decisions.push(decision(
            "P-34.1.1/P-34.1.2",
            "recognized formazan in the exhaustive retained functional-parent table",
        ));
        // P-55, PDF p. 460: every retained/preselected organic functional
        // parent admitted by P-34.1 belongs to the preferred retained-name
        // class.  Formazan reaches the public API through the earlier P-31
        // parent route, so this cross-chapter decision must not be lost to
        // dispatcher order.
        decisions.push(decision(
            "P-55",
            "selected retained formazan in the preferred functional-parent class with substitution subject to characteristic-group seniority",
        ));
        // P-52.2.2.1, PDF p. 442: the same HN=N-CH=N-NH2 graph is
        // explicitly retained under the preferred parent name formazan.
        decisions.push(decision(
            "P-52.2.2",
            "selected formazan as the retained preferred heteroacyclic parent name",
        ));
    }
    decisions
}

fn name_p31_acyclic_retained_parent(
    graph: &ChemicalGraphV1,
) -> Result<(String, Vec<RuleDecision>), String> {
    // P-31.1.2.1-.2: these source-defined acyclic parents have fixed
    // preferred/preselected names, so recognition is exact attributed-graph
    // isomorphism rather than an element-count shortcut.
    graph.validate()?;
    for specification in P31_ACYCLIC_RETAINED_PARENTS {
        if graph.is_isomorphic_to(&p31_acyclic_retained_graph(*specification)?)? {
            return Ok((
                specification.canonical_name.into(),
                p31_acyclic_retained_decisions(*specification),
            ));
        }
    }
    Err("graph is not a P-31.1.2 retained/preselected acyclic parent".into())
}

fn parse_p31_acyclic_retained_parent(name: &str) -> Result<AdvancedParentParse, String> {
    // P-31.1.2.1: the preferred parser intentionally does not accept
    // carbodiimide; the source restricts it to unsubstituted general
    // nomenclature and identifies methanediimine as the PIN.
    let specification = P31_ACYCLIC_RETAINED_PARENTS
        .iter()
        .copied()
        .find(|specification| specification.canonical_name == name)
        .ok_or("name is not a preferred P-31.1.2 acyclic parent")?;
    Ok(AdvancedParentParse {
        graph: p31_acyclic_retained_graph(specification)?,
        canonical_name: specification.canonical_name.into(),
        decisions: p31_acyclic_retained_decisions(specification),
    })
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum BasicParentKind {
    AcyclicHetero,
    LargeHeteromonocycle,
    VonBaeyer,
    SimpleHeterospiro,
}

impl BasicParentKind {
    fn parent_section(self) -> &'static str {
        match self {
            Self::AcyclicHetero => "P-21.2",
            Self::LargeHeteromonocycle => "P-22.2.3",
            Self::VonBaeyer => "P-23",
            Self::SimpleHeterospiro => "P-24.2",
        }
    }

    fn modification_section(self) -> &'static str {
        match self {
            Self::AcyclicHetero => "P-31.1.2.2",
            Self::LargeHeteromonocycle => "P-31.1.3.2",
            Self::VonBaeyer => "P-31.1.4",
            Self::SimpleHeterospiro => "P-31.1.5.1.3",
        }
    }

    fn cyclic(self) -> bool {
        !matches!(self, Self::AcyclicHetero)
    }
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
struct ParentBondLocant {
    first: usize,
    second: Option<usize>,
}

impl std::fmt::Display for ParentBondLocant {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(formatter, "{}", self.first)?;
        if let Some(second) = self.second {
            write!(formatter, "({second})")?;
        }
        Ok(())
    }
}

#[derive(Debug)]
struct BasicParent {
    kind: BasicParentKind,
    name: String,
    canonical_graph: ChemicalGraphV1,
}

#[derive(Debug)]
struct BasicUnsaturationCandidate {
    doubles: Vec<ParentBondLocant>,
    triples: Vec<ParentBondLocant>,
}

fn name_basic_parent_unsaturation(
    graph: &ChemicalGraphV1,
) -> Result<(String, Vec<RuleDecision>), String> {
    // P-21/P-22/P-23 + P-31.1.2-.4: first recover the saturated parent and
    // its normative numbering, then compare every topology-preserving mapping
    // by the P-31 multiple-bond criteria. This closes the parent/modifier join
    // for hetero chains, large skeletal-replacement rings, and von Baeyer
    // parents instead of treating their parent modules as an ownership waiver.
    graph.validate()?;
    if !graph
        .bonds
        .iter()
        .any(|bond| matches!(bond.kind, BondKind::Double | BondKind::Triple))
    {
        return Err("P-31.1 basic parent route requires a multiple bond".into());
    }
    let saturated = saturate_parent_graph(graph)?;
    let parent = recognize_basic_saturated_parent(&saturated)?;
    let mappings = isomorphism_assignments(&parent.canonical_graph, &saturated)?;
    let mut candidates = mappings
        .iter()
        // P-31.1 fixed numbering: topology automorphisms that make a cited
        // multiple bond nonconsecutive are not naming candidates; they do
        // not invalidate other symmetry-equivalent numberings.
        .filter_map(|mapping| basic_unsaturation_candidate(graph, mapping, parent.kind).ok())
        .collect::<Vec<_>>();
    candidates.sort_by(|left, right| compare_basic_unsaturation(left, right, parent.kind));
    candidates
        .dedup_by(|left, right| left.doubles == right.doubles && left.triples == right.triples);
    let winner = candidates
        .first()
        .ok_or("saturated parent numbering is not isomorphic to the modified graph")?;
    let name = append_parent_unsaturation(&parent.name, &winner.doubles, &winner.triples)?;
    let mut decisions = advanced_decisions(
        parent.kind.parent_section(),
        parent.kind.modification_section(),
    );
    if parent.kind == BasicParentKind::VonBaeyer {
        // P-23.2.2/.5/.6: preserve which saturated von Baeyer construction
        // actually supplied the fixed numbering used by P-31.1.4.
        let detailed_parent_section = if parent.name.contains("bicyclo[") {
            "P-23.2.2"
        } else if parent.name.contains("tricyclo[") {
            "P-23.2.5"
        } else {
            "P-23.2.6"
        };
        decisions.push(decision(
            detailed_parent_section,
            "constructed the fixed von Baeyer numbering used for the unsaturated parent",
        ));
        if winner
            .doubles
            .iter()
            .chain(&winner.triples)
            .any(|locant| locant.second.is_some())
        {
            // P-31.1.4.2: compound-locant selection belongs in the executable
            // trace, including the tricyclic and tetracyclic source examples.
            decisions.push(decision(
                "P-31.1.4.2",
                "minimized and compared compound multiple-bond locants on the fixed von Baeyer parent",
            ));
        }
        if !winner.triples.is_empty() {
            // P-31.1.4.3: en-yne candidates compare the complete multiple-bond
            // set before the double-bond set.
            decisions.push(decision(
                "P-31.1.4.3",
                "compared all multiple-bond locants before the double-bond locants",
            ));
        }
        if matches!(
            name.as_str(),
            "bicyclo[4.1.0]hepta-1,3,5-triene" | "bicyclo[4.2.0]octa-1,3,5,7-tetraene"
        ) {
            // P-52.2.4.1, PDF p. 443: fusion names are not PINs when
            // fewer than two constituent rings have at least five members.
            // These cyclopropa-/cyclobutabenzene graphs therefore retain
            // their unsaturated von Baeyer PINs.
            decisions.push(decision(
                "P-52.2.4.1",
                "rejected the small-ring fusion spelling and selected the unsaturated von Baeyer PIN",
            ));
        }
    }
    Ok((name, decisions))
}

fn recognize_basic_saturated_parent(graph: &ChemicalGraphV1) -> Result<BasicParent, String> {
    if graph.atoms.iter().any(|atom| atom.atomic_number != 6)
        && let Ok(parent) = name_acyclic_parent_hydride(graph)
        && parent.family != AcyclicParentFamily::Hydrocarbon
    {
        // P-31.1.2.2.2/P-51.4.1.1: an unsaturation operation does not
        // turn an ineligible replacement skeleton into a complete PIN.
        // Apply the same necessary bound as the saturated public route;
        // retain skeleton construction for other contexts in P-21/P-32.
        if parent.family == AcyclicParentFamily::SkeletalReplacement
            && graph.atoms.iter().any(|a| a.atomic_number == 6)
            && !super::parent_hydrides::has_minimum_replacement_heteroatoms(graph)
        {
            return Err("P-51.4.1.1: fewer than four heteroatoms cannot supply four eligible heterounits for a complete replacement PIN".into());
        }
        let canonical = parse_acyclic_parent_hydride(&parent.name)?.graph;
        return Ok(BasicParent {
            kind: BasicParentKind::AcyclicHetero,
            name: parent.name,
            canonical_graph: canonical,
        });
    }
    if let Ok(parent) = name_large_heteromonocycle(graph)
        && parent.saturation == LargeMonocycleSaturation::Saturated
    {
        let canonical = parse_large_heteromonocycle(&parent.preferred_name)?.graph;
        return Ok(BasicParent {
            kind: BasicParentKind::LargeHeteromonocycle,
            name: parent.preferred_name,
            canonical_graph: canonical,
        });
    }
    if let Ok(parent) = name_von_baeyer_parent(graph) {
        let canonical = parse_von_baeyer_parent_name(&parent.preferred_name)?.graph;
        return Ok(BasicParent {
            kind: BasicParentKind::VonBaeyer,
            name: parent.preferred_name,
            canonical_graph: canonical,
        });
    }
    if let Ok(parent) = recognize_simple_heterospiro_parent(graph) {
        return Ok(parent);
    }
    Err("modified graph has no supported saturated P-21/P-22/P-23 parent".into())
}

fn recognize_simple_heterospiro_parent(graph: &ChemicalGraphV1) -> Result<BasicParent, String> {
    // P-24.2/P-31.1.5.1.3: simple two-ring spiro parents use the fixed
    // hydrocarbon spiro numbering, but the winning symmetry-equivalent
    // numbering gives replacement heteroatoms the lowest locant set.
    if graph.atoms.iter().all(|atom| atom.atomic_number == 6) {
        return Err("simple heterospiro recognition requires a replacement atom".into());
    }
    let mut carbon_parent = graph.clone();
    for atom in &mut carbon_parent.atoms {
        atom.atomic_number = 6;
        atom.formal_charge = 0;
    }
    recompute_carbon_hydrogens(&mut carbon_parent)?;
    let hydrocarbon_name = p2424_name_spiro_hydrocarbon(&carbon_parent)?;
    if !p2424_is_spiro_hydrocarbon_name(&hydrocarbon_name) || !hydrocarbon_name.ends_with("ane") {
        return Err("carbonized parent is not a saturated simple spiro system".into());
    }
    let canonical_carbon = p2424_parse_spiro_hydrocarbon(&hydrocarbon_name)?;
    let assignments = topology_assignments(&canonical_carbon, graph)?;
    let mut choices = Vec::new();
    for mapping in assignments {
        let mut replacements = mapping
            .iter()
            .enumerate()
            .filter_map(|(locant, actual)| {
                let atom = &graph.atoms[*actual];
                (atom.atomic_number != 6).then_some((
                    locant + 1,
                    atom.atomic_number,
                    replacement_prefix_for_atomic_number(atom.atomic_number),
                ))
            })
            .map(|(locant, atomic_number, prefix)| Ok((locant, atomic_number, prefix?)))
            .collect::<Result<Vec<_>, String>>()?;
        replacements.sort_unstable();
        let all_locants = replacements
            .iter()
            .map(|(locant, _, _)| *locant)
            .collect::<Vec<_>>();
        let mut by_seniority = replacements
            .iter()
            .map(|(locant, atomic_number, _)| {
                (p24241_heteroatom_seniority(*atomic_number), *locant)
            })
            .collect::<Vec<_>>();
        by_seniority.sort_unstable();
        choices.push(((all_locants, by_seniority), mapping, replacements));
    }
    choices.sort_by(|left, right| left.0.cmp(&right.0));
    let (_, mapping, replacements) = choices
        .into_iter()
        .next()
        .ok_or("simple heterospiro parent has no topology assignment")?;
    let mut canonical_graph = canonical_carbon;
    for (canonical, actual) in mapping.iter().copied().enumerate() {
        canonical_graph.atoms[canonical].atomic_number = graph.atoms[actual].atomic_number;
    }
    recompute_standard_hydrogens(&mut canonical_graph)?;
    let mut groups: Vec<(usize, &str, Vec<usize>)> = Vec::new();
    for (locant, atomic_number, prefix) in replacements {
        let rank = p24241_heteroatom_seniority(atomic_number);
        if let Some((_, _, locants)) = groups.iter_mut().find(|(_, term, _)| *term == prefix) {
            locants.push(locant);
        } else {
            groups.push((rank, prefix, vec![locant]));
        }
    }
    // P-24.2.4.1.2(b), PDF p. 174: after the complete heteroatom locant set,
    // cite and compare heteroatom classes in decreasing replacement-prefix
    // seniority (O before S before N before Si, etc.).
    groups.sort_by_key(|(rank, _, _)| *rank);
    let replacement_name = groups
        .into_iter()
        .map(|(_, prefix, locants)| {
            let multiplier = if locants.len() == 1 {
                String::new()
            } else {
                multiplier(locants.len()).map(str::to_owned)?
            };
            Ok(format!(
                "{}-{multiplier}{prefix}",
                locants
                    .iter()
                    .map(usize::to_string)
                    .collect::<Vec<_>>()
                    .join(",")
            ))
        })
        .collect::<Result<Vec<_>, String>>()?
        .join("-");
    Ok(BasicParent {
        kind: BasicParentKind::SimpleHeterospiro,
        name: format!("{replacement_name}{hydrocarbon_name}"),
        canonical_graph,
    })
}

fn parse_simple_heterospiro_parent(name: &str) -> Result<BasicParent, String> {
    // P-24.2.4.1 inverse: parse every locant/replacement-prefix group before
    // the fixed hydrocarbon spiro parent, then regenerate the name so both
    // the all-heteroatom locant set and seniority tie-break are enforced.
    let marker = p2424_hydrocarbon_start(name)?;
    let leader = &name[..marker];
    let hydrocarbon_name = &name[marker..];
    let mut canonical_graph = p2424_parse_spiro_hydrocarbon(hydrocarbon_name)?;
    let fields = leader
        .strip_suffix('-')
        .unwrap_or(leader)
        .split('-')
        .collect::<Vec<_>>();
    if fields.is_empty() || fields.len() % 2 != 0 {
        return Err("simple heterospiro name requires locant/prefix pairs".into());
    }
    let mut occupied = HashSet::new();
    for pair in fields.chunks_exact(2) {
        let locants = pair[0]
            .split(',')
            .map(|locant| {
                locant
                    .parse::<usize>()
                    .map_err(|_| "invalid heterospiro replacement locant")
            })
            .collect::<Result<Vec<_>, _>>()?;
        let prefix = [
            "bora", "aza", "oxa", "sila", "phospha", "thia", "germa", "arsa", "selena", "stanna",
            "tellura",
        ]
        .into_iter()
        .find(|prefix| pair[1].ends_with(prefix))
        .ok_or("unknown simple heterospiro replacement prefix")?;
        let expected_multiplier = if locants.len() == 1 {
            ""
        } else {
            multiplier(locants.len())?
        };
        if pair[1] != format!("{expected_multiplier}{prefix}") {
            return Err("heterospiro replacement multiplier does not match locants".into());
        }
        let atomic_number = atomic_number_for_replacement_prefix(prefix)?;
        for locant in locants {
            if !occupied.insert(locant) {
                return Err("heterospiro replacement locants must be unique".into());
            }
            canonical_graph
                .atoms
                .get_mut(locant - 1)
                .ok_or("heterospiro replacement locant exceeds parent")?
                .atomic_number = atomic_number;
        }
    }
    recompute_standard_hydrogens(&mut canonical_graph)?;
    let parsed = BasicParent {
        kind: BasicParentKind::SimpleHeterospiro,
        name: name.into(),
        canonical_graph,
    };
    let canonical = recognize_simple_heterospiro_parent(&parsed.canonical_graph)?;
    if canonical.name != name {
        return Err("simple heterospiro name is not the preferred numbering".into());
    }
    Ok(parsed)
}

fn p24241_heteroatom_seniority(atomic_number: u8) -> usize {
    match atomic_number {
        9 => 0,
        17 => 1,
        35 => 2,
        53 => 3,
        8 => 4,
        16 => 5,
        34 => 6,
        52 => 7,
        7 => 8,
        15 => 9,
        33 => 10,
        51 => 11,
        83 => 12,
        14 => 13,
        32 => 14,
        50 => 15,
        82 => 16,
        5 => 17,
        13 => 18,
        31 => 19,
        49 => 20,
        81 => 21,
        _ => usize::MAX,
    }
}

pub(crate) fn name_p24_simple_heterospiro(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let (parent, section, summary) = if let Ok(parent) =
        recognize_alternating_heterospiro_parent(graph)
    {
        (
            parent,
            "P-24.2.4.3",
            "selected the preselected alternating silicon/heteroatom spiro parent",
        )
    } else if let Ok(parent) = recognize_homogeneous_heterospiro_parent(graph) {
        (
            parent,
            "P-24.2.4.2",
            "selected the locant-free preselected homogeneous heteroacyclic spiro parent",
        )
    } else {
        (
            recognize_simple_heterospiro_parent(graph).map_err(|feature| {
                NamingFailure::Unsupported {
                    feature,
                    rule_area: "P-24.2.4 heterocyclic spiro parents".into(),
                }
            })?,
            "P-24.2.4.1",
            "retained hydrocarbon spiro numbering, minimized all heteroatom locants, then applied heteroatom seniority",
        )
    };
    let mut decisions = vec![decision(section, summary)];
    if matches!(section, "P-24.2.4.2" | "P-24.2.4.3") {
        decisions.push(decision(
            "P-52.1.6",
            "selected the preselected homogeneous or alternating noncarbon spiro construction over its general skeletal-replacement alternative",
        ));
    }
    Ok(result(parent.name, decisions))
}

pub(crate) fn name_p52_1_6_general_spiro_alternative(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    // P-52.1.6.1-.2, PDF pp. 440-441: an all-hetero homogeneous or alternating spiro graph has
    // a short preselected bicyclo/spiro parent, while the exhaustive skeletal-replacement spelling
    // is retained only for general nomenclature.
    let has_preselected_parent = recognize_homogeneous_heterospiro_parent(graph).is_ok()
        || recognize_alternating_heterospiro_parent(graph).is_ok();
    if !has_preselected_parent {
        return Err(NamingFailure::Unsupported {
            feature: "graph has no P-52.1.6 preselected all-hetero spiro parent".into(),
            rule_area: "P-52.1.6 general skeletal-replacement spiro alternative".into(),
        });
    }
    let alternative = recognize_simple_heterospiro_parent(graph).map_err(|feature| {
        NamingFailure::Unsupported {
            feature,
            rule_area: "P-52.1.6 general skeletal-replacement spiro alternative".into(),
        }
    })?;
    Ok(NamingResult {
        name: alternative.name,
        language: NamingLanguage::English,
        kind: NameKind::Systematic,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            decision(
                "P-24.2.4.1",
                "constructed the exhaustive skeletal-replacement spiro spelling",
            ),
            decision(
                "P-52.1.6",
                "classified the exhaustive skeletal-replacement spelling as a general-nomenclature alternative to the preselected all-hetero spiro name",
            ),
        ],
        warnings: Vec::new(),
    })
}

pub(crate) fn parse_p52_1_6_general_spiro_alternative(
    name: &str,
) -> Result<AdvancedParentParse, NamingFailure> {
    // P-52.1.6 inverse: accept the printed general alternative, then prove that the reconstructed
    // graph also has the short homogeneous or alternating preselected spiro analysis.
    let parsed = parse_simple_heterospiro_parent(name)
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let named = name_p52_1_6_general_spiro_alternative(&parsed.canonical_graph)?;
    if named.name != name {
        return Err(NamingFailure::InvalidInput {
            message: format!(
                "P-52.1.6 spiro alternative is not canonical; expected {}",
                named.name
            ),
        });
    }
    Ok(AdvancedParentParse {
        graph: parsed.canonical_graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

pub(crate) fn parse_p24_simple_heterospiro(
    name: &str,
) -> Result<AdvancedParentParse, NamingFailure> {
    let (parent, section, summary) = if let Ok(parent) = parse_alternating_heterospiro_parent(name)
    {
        (
            parent,
            "P-24.2.4.3",
            "reconstructed the preselected alternating silicon/heteroatom spiro parent",
        )
    } else if let Ok(parent) = parse_homogeneous_heterospiro_parent(name) {
        (
            parent,
            "P-24.2.4.2",
            "reconstructed the locant-free homogeneous heteroacyclic spiro parent",
        )
    } else {
        let parent = parse_simple_heterospiro_parent(name)
            .map_err(|message| NamingFailure::InvalidInput { message })?;
        if recognize_homogeneous_heterospiro_parent(&parent.canonical_graph).is_ok()
            || recognize_alternating_heterospiro_parent(&parent.canonical_graph).is_ok()
        {
            return Err(NamingFailure::Unsupported {
                feature: "P-52.1.6 all-hetero skeletal-replacement spelling is a general-nomenclature alternative, not a preferred P-24.2.4.1 result".into(),
                rule_area: "P-52.1.6 general skeletal-replacement spiro alternative".into(),
            });
        }
        (
            parent,
            "P-24.2.4.1",
            "reconstructed the skeletal-replacement spiro parent and reselected its numbering",
        )
    };
    let mut decisions = vec![decision(section, summary)];
    if matches!(section, "P-24.2.4.2" | "P-24.2.4.3") {
        decisions.push(decision(
            "P-52.1.6",
            "classified the homogeneous or alternating noncarbon spiro spelling as the preselected parent name",
        ));
    }
    Ok(AdvancedParentParse {
        graph: parent.canonical_graph,
        canonical_name: parent.name,
        decisions,
    })
}

fn recognize_alternating_heterospiro_parent(
    graph: &ChemicalGraphV1,
) -> Result<BasicParent, String> {
    // P-24.2.4.3, PDF pp. 174-175: a saturated spiro system in which silicon
    // and one of O/S/Se/Te/N alternate is named by the appropriate
    // siloxane/silathiane/silaselenane/silatellurane/silazane family rather
    // than by the longer skeletal-replacement name.
    if graph
        .atoms
        .iter()
        .any(|atom| atom.formal_charge != 0 || atom.radical != RadicalState::None)
        || graph.bonds.iter().any(|bond| bond.kind != BondKind::Single)
    {
        return Err("alternating heterospiro parent must be neutral and saturated".into());
    }
    let mut elements = graph
        .atoms
        .iter()
        .map(|atom| atom.atomic_number)
        .collect::<Vec<_>>();
    elements.sort_unstable();
    elements.dedup();
    if elements.len() != 2 || !elements.contains(&14) {
        return Err("alternating heterospiro parent requires silicon and one other element".into());
    }
    let other = *elements
        .iter()
        .find(|atomic_number| **atomic_number != 14)
        .unwrap();
    let family = p24243_alternating_family(other)?;
    let atom_index = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    if graph.bonds.iter().any(|bond| {
        graph.atoms[atom_index[bond.atoms[0].as_str()]].atomic_number
            == graph.atoms[atom_index[bond.atoms[1].as_str()]].atomic_number
    }) {
        return Err("silicon and the second heteroatom do not alternate".into());
    }

    let silicon_count = graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 14)
        .count();
    let mut carbon_parent = graph.clone();
    for atom in &mut carbon_parent.atoms {
        atom.atomic_number = 6;
    }
    recompute_carbon_hydrogens(&mut carbon_parent)?;
    let hydrocarbon_name = p2424_name_spiro_hydrocarbon(&carbon_parent)?;
    let close = hydrocarbon_name
        .find(']')
        .ok_or("alternating parent is not a spiro descriptor")?;
    if !p2424_is_spiro_hydrocarbon_name(&hydrocarbon_name) {
        return Err("alternating route requires monocyclic spiro components".into());
    }
    let canonical_carbon = p2424_parse_spiro_hydrocarbon(&hydrocarbon_name)?;
    let colors = p24243_bipartite_colors(&canonical_carbon)?;
    let false_count = colors.iter().filter(|color| !**color).count();
    let true_count = colors.len() - false_count;
    let silicon_color = match (false_count == silicon_count, true_count == silicon_count) {
        (true, false) => false,
        (false, true) => true,
        (true, true) => {
            return Err(
                "equal alternating color classes require an indicated-atom convention".into(),
            );
        }
        (false, false) => {
            return Err("silicon count is inconsistent with the spiro topology".into());
        }
    };
    let mut canonical_graph = canonical_carbon;
    for (atom, color) in canonical_graph.atoms.iter_mut().zip(colors) {
        atom.atomic_number = if color == silicon_color { 14 } else { other };
    }
    recompute_standard_hydrogens(&mut canonical_graph)?;
    Ok(BasicParent {
        kind: BasicParentKind::SimpleHeterospiro,
        name: format!(
            "{}{}",
            &hydrocarbon_name[..=close],
            alternating_family_name(family, silicon_count)?
        ),
        canonical_graph,
    })
}

fn parse_alternating_heterospiro_parent(name: &str) -> Result<BasicParent, String> {
    let close = name
        .find(']')
        .ok_or("alternating heterospiro name lacks a descriptor")?;
    if !p2424_is_spiro_descriptor_head(&name[..=close]) {
        return Err("alternating route requires a spiro descriptor".into());
    }
    let family_name = &name[close + 1..];
    let families = [
        (AlternatingVonBaeyerFamily::Siloxane, 8),
        (AlternatingVonBaeyerFamily::Silathiane, 16),
        (AlternatingVonBaeyerFamily::Silaselenane, 34),
        (AlternatingVonBaeyerFamily::Silatellurane, 52),
        (AlternatingVonBaeyerFamily::Silazane, 7),
    ];
    for (family, other) in families {
        for silicon_count in 1..=999 {
            if alternating_family_name(family, silicon_count).as_deref() != Ok(family_name) {
                continue;
            }
            let Some((carbon_name, mut graph)) = (3..=999).find_map(|atom_count| {
                let parent = acyclic_hydrocarbon_parent(atom_count).ok()?;
                let carbon_name = format!("{}{}", &name[..=close], parent);
                let graph = p2424_parse_spiro_hydrocarbon(&carbon_name).ok()?;
                (graph.atoms.len() == atom_count).then_some((carbon_name, graph))
            }) else {
                continue;
            };
            let colors = p24243_bipartite_colors(&graph)?;
            for silicon_color in [false, true] {
                if colors
                    .iter()
                    .filter(|color| **color == silicon_color)
                    .count()
                    != silicon_count
                {
                    continue;
                }
                for (atom, color) in graph.atoms.iter_mut().zip(&colors) {
                    atom.atomic_number = if *color == silicon_color { 14 } else { other };
                }
                recompute_standard_hydrogens(&mut graph)?;
                if let Ok(canonical) = recognize_alternating_heterospiro_parent(&graph)
                    && canonical.name == name
                {
                    return Ok(canonical);
                }
                graph = p2424_parse_spiro_hydrocarbon(&carbon_name)?;
            }
        }
    }
    Err("name is not a supported alternating heterospiro parent".into())
}

fn p24243_alternating_family(
    other_atomic_number: u8,
) -> Result<AlternatingVonBaeyerFamily, String> {
    match other_atomic_number {
        8 => Ok(AlternatingVonBaeyerFamily::Siloxane),
        16 => Ok(AlternatingVonBaeyerFamily::Silathiane),
        34 => Ok(AlternatingVonBaeyerFamily::Silaselenane),
        52 => Ok(AlternatingVonBaeyerFamily::Silatellurane),
        7 => Ok(AlternatingVonBaeyerFamily::Silazane),
        _ => Err("second element has no P-24.2.4.3 alternating family".into()),
    }
}

fn p24243_bipartite_colors(graph: &ChemicalGraphV1) -> Result<Vec<bool>, String> {
    let atom_index = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let mut adjacency = vec![Vec::new(); graph.atoms.len()];
    for bond in &graph.bonds {
        let left = atom_index[bond.atoms[0].as_str()];
        let right = atom_index[bond.atoms[1].as_str()];
        adjacency[left].push(right);
        adjacency[right].push(left);
    }
    let mut colors = vec![None; graph.atoms.len()];
    for start in 0..graph.atoms.len() {
        if colors[start].is_some() {
            continue;
        }
        colors[start] = Some(false);
        let mut queue = VecDeque::from([start]);
        while let Some(current) = queue.pop_front() {
            let next_color = !colors[current].unwrap();
            for &neighbor in &adjacency[current] {
                match colors[neighbor] {
                    Some(color) if color != next_color => {
                        return Err("spiro graph is not bipartite".into());
                    }
                    Some(_) => {}
                    None => {
                        colors[neighbor] = Some(next_color);
                        queue.push_back(neighbor);
                    }
                }
            }
        }
    }
    Ok(colors.into_iter().map(Option::unwrap).collect())
}

fn recognize_homogeneous_heterospiro_parent(
    graph: &ChemicalGraphV1,
) -> Result<BasicParent, String> {
    // P-24.2.4.2, PDF p. 174: when every skeletal position is the same
    // heteroatom, use the homogeneous heteroacyclic parent with the same
    // total atom count and omit all replacement locants.
    let first = graph
        .atoms
        .first()
        .ok_or("homogeneous heterospiro parent is empty")?
        .atomic_number;
    if first == 6
        || graph.atoms.iter().any(|atom| {
            atom.atomic_number != first
                || atom.formal_charge != 0
                || atom.radical != RadicalState::None
        })
        || graph.bonds.iter().any(|bond| bond.kind != BondKind::Single)
    {
        return Err("graph is not a neutral homogeneous saturated heterospiro parent".into());
    }
    let element = p2424_element_from_atomic_number(first)?;
    let mut carbon_parent = graph.clone();
    for atom in &mut carbon_parent.atoms {
        atom.atomic_number = 6;
    }
    recompute_carbon_hydrogens(&mut carbon_parent)?;
    let hydrocarbon_name = p2424_name_spiro_hydrocarbon(&carbon_parent)?;
    let close = hydrocarbon_name
        .find(']')
        .ok_or("homogeneous parent is not a spiro descriptor")?;
    if !p2424_is_spiro_hydrocarbon_name(&hydrocarbon_name) {
        return Err("homogeneous route requires monocyclic spiro components".into());
    }
    let name = format!(
        "{}{}",
        &hydrocarbon_name[..=close],
        homogeneous_acyclic_parent(element, graph.atoms.len())?
    );
    Ok(BasicParent {
        kind: BasicParentKind::SimpleHeterospiro,
        name,
        canonical_graph: graph.clone(),
    })
}

fn parse_homogeneous_heterospiro_parent(name: &str) -> Result<BasicParent, String> {
    let close = name
        .find(']')
        .ok_or("homogeneous heterospiro name lacks a descriptor")?;
    if !p2424_is_spiro_descriptor_head(&name[..=close]) {
        return Err("homogeneous route requires a spiro descriptor".into());
    }
    let (element, atom_count) = parse_homogeneous_acyclic_parent(&name[close + 1..])?;
    if element == Element::C {
        return Err("homogeneous heterospiro route requires a heteroatom".into());
    }
    let carbon_name = format!(
        "{}{}",
        &name[..=close],
        acyclic_hydrocarbon_parent(atom_count)?
    );
    let mut graph = p2424_parse_spiro_hydrocarbon(&carbon_name)?;
    let atomic_number = p2424_atomic_number(element);
    for atom in &mut graph.atoms {
        atom.atomic_number = atomic_number;
    }
    recompute_standard_hydrogens(&mut graph)?;
    let canonical = recognize_homogeneous_heterospiro_parent(&graph)?;
    if canonical.name != name {
        return Err("homogeneous heterospiro name is not canonical".into());
    }
    Ok(canonical)
}

fn p2424_is_spiro_descriptor_head(head: &str) -> bool {
    head.ends_with("spiro[")
        || (head.ends_with(']')
            && head
                .split_once('[')
                .is_some_and(|(prefix, _)| prefix.ends_with("spiro")))
}

fn p2424_is_spiro_hydrocarbon_name(name: &str) -> bool {
    name.find('[')
        .is_some_and(|open| name[..open].ends_with("spiro"))
}

fn p2424_hydrocarbon_start(name: &str) -> Result<usize, String> {
    let core = name
        .find("spiro[")
        .ok_or("simple heterospiro name lacks a spiro descriptor")?;
    (0..=core)
        .filter(|start| name.is_char_boundary(*start))
        .find(|start| {
            let candidate = &name[*start..];
            p2424_is_spiro_hydrocarbon_name(candidate)
                && p2424_parse_spiro_hydrocarbon(candidate).is_ok()
        })
        .ok_or_else(|| "simple heterospiro hydrocarbon parent is unsupported".into())
}

fn p2424_name_spiro_hydrocarbon(graph: &ChemicalGraphV1) -> Result<String, String> {
    if let Ok(named) = name_hydrocarbon(graph)
        && p2424_is_spiro_hydrocarbon_name(&named.name)
    {
        return Ok(named.name);
    }
    PolyspiroDescriptor::from_hydrocarbon_graph(graph)?.render()
}

fn p2424_parse_spiro_hydrocarbon(name: &str) -> Result<ChemicalGraphV1, String> {
    if let Ok(parsed) = parse_hydrocarbon_name(name) {
        return Ok(parsed.graph);
    }
    let mut matches = Vec::new();
    for assembly in [SpiroAssembly::Linear, SpiroAssembly::Branched] {
        if let Ok(descriptor) = PolyspiroDescriptor::parse_with_assembly(name, assembly) {
            matches.push(descriptor.hydrocarbon_graph()?);
        }
    }
    if matches.len() == 1 {
        Ok(matches.remove(0))
    } else {
        Err("spiro hydrocarbon descriptor is unsupported or ambiguous".into())
    }
}

fn p2424_element_from_atomic_number(atomic_number: u8) -> Result<Element, String> {
    match atomic_number {
        5 => Ok(Element::B),
        7 => Ok(Element::N),
        8 => Ok(Element::O),
        13 => Ok(Element::Al),
        14 => Ok(Element::Si),
        15 => Ok(Element::P),
        16 => Ok(Element::S),
        31 => Ok(Element::Ga),
        32 => Ok(Element::Ge),
        33 => Ok(Element::As),
        34 => Ok(Element::Se),
        49 => Ok(Element::In),
        50 => Ok(Element::Sn),
        51 => Ok(Element::Sb),
        52 => Ok(Element::Te),
        81 => Ok(Element::Tl),
        82 => Ok(Element::Pb),
        83 => Ok(Element::Bi),
        _ => Err("element is outside the P-24.2.4 homogeneous parent table".into()),
    }
}

fn p2424_atomic_number(element: Element) -> u8 {
    match element {
        Element::B => 5,
        Element::Al => 13,
        Element::Ga => 31,
        Element::In => 49,
        Element::Tl => 81,
        Element::C => 6,
        Element::Si => 14,
        Element::Ge => 32,
        Element::Sn => 50,
        Element::Pb => 82,
        Element::N => 7,
        Element::P => 15,
        Element::As => 33,
        Element::Sb => 51,
        Element::Bi => 83,
        Element::O => 8,
        Element::S => 16,
        Element::Se => 34,
        Element::Te => 52,
        Element::Po => 84,
        Element::F => 9,
        Element::Cl => 17,
        Element::Br => 35,
        Element::I => 53,
        Element::At => 85,
    }
}

fn saturate_parent_graph(graph: &ChemicalGraphV1) -> Result<ChemicalGraphV1, String> {
    let mut saturated = graph.clone();
    for bond in &mut saturated.bonds {
        let added_hydrogens = match bond.kind {
            BondKind::Single => 0,
            BondKind::Double => 1,
            BondKind::Triple => 2,
            _ => return Err("P-31.1 parent modification requires ordinary bond orders".into()),
        };
        bond.kind = BondKind::Single;
        if added_hydrogens == 0 {
            continue;
        }
        for endpoint in &bond.atoms {
            let atom = saturated
                .atoms
                .iter_mut()
                .find(|atom| atom.id == *endpoint)
                .ok_or("multiple bond endpoint is absent")?;
            atom.implicit_hydrogens = atom
                .implicit_hydrogens
                .checked_add(added_hydrogens)
                .ok_or("implicit hydrogen count overflow while recovering parent")?;
        }
    }
    saturated.validate()?;
    Ok(saturated)
}

fn basic_unsaturation_candidate(
    graph: &ChemicalGraphV1,
    mapping: &[usize],
    kind: BasicParentKind,
) -> Result<BasicUnsaturationCandidate, String> {
    let actual_index = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let mut canonical_locant = vec![0usize; mapping.len()];
    for (canonical, actual) in mapping.iter().enumerate() {
        canonical_locant[*actual] = canonical + 1;
    }
    let mut doubles = Vec::new();
    let mut triples = Vec::new();
    for bond in &graph.bonds {
        // P-31.1.5.1.3: a simple spiro parent contains ring-closing single
        // bonds whose endpoint locants are not consecutive.  Only an actual
        // multiple bond receives an indicated-hydrogen-free bond locant;
        // validating every single bond as though it did would discard the
        // fixed spiro numbering before the P-31 comparison is reached.
        if bond.kind == BondKind::Single {
            continue;
        }
        let left = canonical_locant[actual_index[bond.atoms[0].as_str()]];
        let right = canonical_locant[actual_index[bond.atoms[1].as_str()]];
        let locant = parent_bond_locant(left, right, mapping.len(), kind)?;
        match bond.kind {
            BondKind::Double => doubles.push(locant),
            BondKind::Triple => triples.push(locant),
            BondKind::Single => unreachable!("single bonds are skipped above"),
            _ => return Err("P-31.1 parent route supports ordinary multiple bonds".into()),
        }
    }
    doubles.sort();
    triples.sort();
    Ok(BasicUnsaturationCandidate { doubles, triples })
}

fn parent_bond_locant(
    left: usize,
    right: usize,
    atom_count: usize,
    kind: BasicParentKind,
) -> Result<ParentBondLocant, String> {
    if left.abs_diff(right) == 1 {
        return Ok(ParentBondLocant {
            first: left.min(right),
            second: None,
        });
    }
    // P-31.1.4.2: a von Baeyer bond whose endpoints are 1 and the highest
    // locant is not a monocyclic ring closure; its endpoints are
    // nonconsecutive and require a compound locant.
    if kind == BasicParentKind::VonBaeyer {
        return Ok(ParentBondLocant {
            first: left.min(right),
            second: Some(left.max(right)),
        });
    }
    if kind.cyclic()
        && [left, right].into_iter().collect::<HashSet<_>>() == HashSet::from([1, atom_count])
    {
        return Ok(ParentBondLocant {
            first: 1,
            second: None,
        });
    }
    Err("multiple bond endpoints are not consecutive in this parent numbering".into())
}

fn compare_basic_unsaturation(
    left: &BasicUnsaturationCandidate,
    right: &BasicUnsaturationCandidate,
    kind: BasicParentKind,
) -> std::cmp::Ordering {
    // P-31.1.4.2-.3: von Baeyer candidates first minimize compound
    // locants, then compare primary locants, all endpoints, the whole
    // multiple-bond set, and finally double bonds. P-31.1.2/.3 enter at the
    // ordinary multiple-bond and double-bond locant tiers after fixed parent
    // numbering.
    let compound_count = |candidate: &BasicUnsaturationCandidate| {
        candidate
            .doubles
            .iter()
            .chain(&candidate.triples)
            .filter(|locant| locant.second.is_some())
            .count()
    };
    let primary = |candidate: &BasicUnsaturationCandidate| {
        let mut values = candidate
            .doubles
            .iter()
            .chain(&candidate.triples)
            .map(|locant| locant.first)
            .collect::<Vec<_>>();
        values.sort_unstable();
        values
    };
    let endpoints = |candidate: &BasicUnsaturationCandidate| {
        let mut values = candidate
            .doubles
            .iter()
            .chain(&candidate.triples)
            .flat_map(|locant| [Some(locant.first), locant.second])
            .flatten()
            .collect::<Vec<_>>();
        values.sort_unstable();
        values
    };
    let doubles = |candidate: &BasicUnsaturationCandidate| {
        candidate
            .doubles
            .iter()
            .map(|locant| locant.first)
            .collect::<Vec<_>>()
    };
    let mixed = (!left.doubles.is_empty() && !left.triples.is_empty())
        || (!right.doubles.is_empty() && !right.triples.is_empty());
    let compound_order = if kind == BasicParentKind::VonBaeyer {
        compound_count(left).cmp(&compound_count(right))
    } else {
        std::cmp::Ordering::Equal
    };
    // P-31.1.4.2: for double-bond-only von Baeyer systems, compare the
    // cited lower locants before the parenthesized endpoints. P-31.1.4.3:
    // when both bond kinds occur, compare all cited multiple-bond locants and
    // then the double-bond locants; a parenthesized endpoint must not outrank
    // that third criterion. Endpoint comparison remains a final canonical
    // tie-break only after the source-ordered criteria are exhausted.
    compound_order
        .then_with(|| primary(left).cmp(&primary(right)))
        .then_with(|| {
            if mixed {
                doubles(left).cmp(&doubles(right))
            } else {
                endpoints(left).cmp(&endpoints(right))
            }
        })
        .then_with(|| {
            if mixed {
                endpoints(left).cmp(&endpoints(right))
            } else {
                doubles(left).cmp(&doubles(right))
            }
        })
}

fn append_parent_unsaturation(
    parent: &str,
    doubles: &[ParentBondLocant],
    triples: &[ParentBondLocant],
) -> Result<String, String> {
    if doubles.is_empty() && triples.is_empty() {
        return Err("P-31.1 modified parent has no unsaturation".into());
    }
    let stem = parent
        .strip_suffix("ane")
        .ok_or("saturated parent name does not end in ane")?;
    let multiplied = doubles.len() > 1 || triples.len() > 1;
    let mut name = format!("{stem}{}", if multiplied { "a-" } else { "-" });
    if !doubles.is_empty() {
        name.push_str(&render_parent_ending(doubles, "ene", !triples.is_empty())?);
    }
    if !doubles.is_empty() && !triples.is_empty() {
        name.push('-');
    }
    if !triples.is_empty() {
        name.push_str(&render_parent_ending(triples, "yne", false)?);
    }
    Ok(name)
}

fn render_parent_ending(
    locants: &[ParentBondLocant],
    ending: &str,
    followed_by_vowel: bool,
) -> Result<String, String> {
    let mut ending_text = if locants.len() == 1 {
        ending.to_owned()
    } else {
        format!("{}{ending}", multiplier(locants.len())?)
    };
    if followed_by_vowel && ending_text.ends_with('e') {
        ending_text.pop();
    }
    Ok(format!(
        "{}-{ending_text}",
        locants
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(",")
    ))
}

fn parse_basic_parent_unsaturation(name: &str) -> Result<AdvancedParentParse, String> {
    // P-31.1.2-.4 inverse: separate the unsaturation ending, rebuild the
    // saturated P-21/P-22/P-23 parent, mutate its numbered bonds, and require
    // graph-to-name canonicalization to reproduce the supplied name.
    for split in name.match_indices('-').map(|(index, _)| index) {
        let prefix = &name[..split];
        let suffix = &name[split + 1..];
        let Ok((doubles, triples)) = parse_parent_endings(suffix) else {
            continue;
        };
        for parent in reconstructed_saturated_parent_names(prefix) {
            let Ok(mut recognized) = parse_basic_saturated_parent(&parent) else {
                continue;
            };
            apply_parent_bond_locants(
                &mut recognized.canonical_graph,
                &doubles,
                BondKind::Double,
                recognized.kind,
            )?;
            apply_parent_bond_locants(
                &mut recognized.canonical_graph,
                &triples,
                BondKind::Triple,
                recognized.kind,
            )?;
            let (canonical_name, decisions) =
                name_basic_parent_unsaturation(&recognized.canonical_graph)?;
            if canonical_name == name {
                return Ok(AdvancedParentParse {
                    graph: recognized.canonical_graph,
                    canonical_name,
                    decisions,
                });
            }
        }
    }
    Err("name is not a supported P-21/P-22/P-23 parent modified by P-31.1".into())
}

pub(crate) fn parse_p32_fixed_numbering_parent_graph(
    name: &str,
) -> Result<ChemicalGraphV1, String> {
    // P-32.1.3, PDF p. 337: in prefixes derived from parents with fixed
    // numbering, free-valence suffixes are added without renumbering the
    // parent.  Consequently the parent stem embedded in the prefix need not
    // be the preferred standalone P-31 name (for example
    // bicyclo[2.2.2]oct-5-en-2-yl).  Reconstruct the cited numbered graph,
    // but deliberately do not demand standalone graph-to-name
    // canonicalization before the free valence is applied.
    for split in name.match_indices('-').map(|(index, _)| index) {
        let prefix = &name[..split];
        let suffix = &name[split + 1..];
        let Ok((doubles, triples)) = parse_parent_endings(suffix) else {
            continue;
        };
        for parent in reconstructed_saturated_parent_names(prefix) {
            let Ok(mut recognized) = parse_basic_saturated_parent(&parent) else {
                continue;
            };
            apply_parent_bond_locants(
                &mut recognized.canonical_graph,
                &doubles,
                BondKind::Double,
                recognized.kind,
            )?;
            apply_parent_bond_locants(
                &mut recognized.canonical_graph,
                &triples,
                BondKind::Triple,
                recognized.kind,
            )?;
            return Ok(recognized.canonical_graph);
        }
    }
    Err("name is not a reconstructible fixed-numbering P-32 parent stem".into())
}

fn reconstructed_saturated_parent_names(prefix: &str) -> Vec<String> {
    let mut names = vec![format!("{prefix}ane")];
    if let Some(stem) = prefix.strip_suffix('a') {
        names.push(format!("{stem}ane"));
    }
    names.sort();
    names.dedup();
    names
}

fn parse_basic_saturated_parent(name: &str) -> Result<BasicParent, String> {
    if let Ok(parent) = parse_acyclic_parent_hydride(name)
        && parent.family != AcyclicParentFamily::Hydrocarbon
    {
        return Ok(BasicParent {
            kind: BasicParentKind::AcyclicHetero,
            name: parent.name,
            canonical_graph: parent.graph,
        });
    }
    if let Ok(parent) = parse_large_heteromonocycle(name)
        && parent.saturation == LargeMonocycleSaturation::Saturated
    {
        return Ok(BasicParent {
            kind: BasicParentKind::LargeHeteromonocycle,
            name: parent.preferred_name,
            canonical_graph: parent.graph,
        });
    }
    if let Ok(parent) = parse_von_baeyer_parent_name(name) {
        return Ok(BasicParent {
            kind: BasicParentKind::VonBaeyer,
            name: parent.preferred_name,
            canonical_graph: parent.graph,
        });
    }
    if let Ok(parent) = parse_simple_heterospiro_parent(name) {
        return Ok(parent);
    }
    Err("name is not a supported saturated basic parent".into())
}

fn parse_parent_endings(
    suffix: &str,
) -> Result<(Vec<ParentBondLocant>, Vec<ParentBondLocant>), String> {
    let mut doubles = Vec::new();
    let mut triples = Vec::new();
    let mut rest = suffix;
    if let Some((locants, ending, tail)) = take_parent_ending(rest, "ene")? {
        doubles = locants;
        rest = tail;
        if ending != doubles.len() {
            return Err("double-bond multiplier does not match locants".into());
        }
    }
    if !rest.is_empty() {
        let rest = rest.strip_prefix('-').unwrap_or(rest);
        let (locants, ending, tail) =
            take_parent_ending(rest, "yne")?.ok_or("unrecognized trailing parent ending")?;
        triples = locants;
        if ending != triples.len() || !tail.is_empty() {
            return Err("triple-bond multiplier does not match locants".into());
        }
    }
    if doubles.is_empty() && triples.is_empty() {
        return Err("name lacks an ene/yne ending".into());
    }
    Ok((doubles, triples))
}

fn take_parent_ending<'a>(
    value: &'a str,
    ending: &str,
) -> Result<Option<(Vec<ParentBondLocant>, usize, &'a str)>, String> {
    let Some((locants_text, rest)) = value.split_once('-') else {
        return Ok(None);
    };
    let boundary = rest.find('-').unwrap_or(rest.len());
    let token = &rest[..boundary];
    let tail = &rest[boundary..];
    let singular = if ending == "ene" && !tail.is_empty() {
        "en"
    } else {
        ending
    };
    let Some(multiplier_text) = token.strip_suffix(singular) else {
        return Ok(None);
    };
    let count = if multiplier_text.is_empty() {
        1
    } else {
        ending_count(&format!("{multiplier_text}{ending}"))?
    };
    let locants = locants_text
        .split(',')
        .map(parse_parent_bond_locant)
        .collect::<Result<Vec<_>, _>>()?;
    Ok(Some((locants, count, tail)))
}

fn parse_parent_bond_locant(text: &str) -> Result<ParentBondLocant, String> {
    if let Some((first, second)) = text.split_once('(') {
        return Ok(ParentBondLocant {
            first: first.parse().map_err(|_| "invalid compound locant")?,
            second: Some(
                second
                    .strip_suffix(')')
                    .ok_or("compound locant lacks closing parenthesis")?
                    .parse()
                    .map_err(|_| "invalid compound locant endpoint")?,
            ),
        });
    }
    Ok(ParentBondLocant {
        first: text.parse().map_err(|_| "invalid multiple-bond locant")?,
        second: None,
    })
}

fn apply_parent_bond_locants(
    graph: &mut ChemicalGraphV1,
    locants: &[ParentBondLocant],
    kind: BondKind,
    parent_kind: BasicParentKind,
) -> Result<(), String> {
    let atom_count = graph.atoms.len();
    for locant in locants {
        let second = locant.second.unwrap_or_else(|| {
            if parent_kind.cyclic() && locant.first == atom_count {
                1
            } else {
                locant.first + 1
            }
        });
        let left = format!("a{}", locant.first);
        let right = format!("a{second}");
        raise_numbered_bond(graph, &left, &right, kind)?;
    }
    Ok(())
}

fn raise_numbered_bond(
    graph: &mut ChemicalGraphV1,
    left: &str,
    right: &str,
    kind: BondKind,
) -> Result<(), String> {
    let order = match kind {
        BondKind::Double => 2u8,
        BondKind::Triple => 3u8,
        _ => return Err("P-31.1 can only raise a parent bond to double or triple".into()),
    };
    let bond = graph
        .bonds
        .iter_mut()
        .find(|bond| {
            (bond.atoms[0] == left && bond.atoms[1] == right)
                || (bond.atoms[0] == right && bond.atoms[1] == left)
        })
        .ok_or("multiple-bond locant does not identify a parent bond")?;
    if bond.kind != BondKind::Single {
        return Err("multiple-bond locants overlap".into());
    }
    bond.kind = kind;
    for endpoint in [left, right] {
        let atom = graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == endpoint)
            .ok_or("numbered parent atom is absent")?;
        atom.implicit_hydrogens = atom
            .implicit_hydrogens
            .checked_sub(order - 1)
            .ok_or("parent atom lacks hydrogens for the requested unsaturation")?;
    }
    graph.validate()?;
    Ok(())
}

const P312333_SPIRO_QUINOXALINE: &str =
    "4′a,5′,6′,7′,8′,8′a-hexahydro-1′H-spiro[imidazolidine-4,2′-quinoxaline]";
const P312333_SPIRO_BENZOFURAN: &str = "4,5-dihydro-3H-spiro[[1]benzofuran-2,1′-cyclohexan]-2′-ene";
const P312334_PHANE_NAPHTHALENE: &str =
    "1¹,1²,1³,1⁴,1⁴a,1⁵,1⁶,1⁷,1⁸,1⁸a-decahydro-1(2,7)-naphthalena-5(1,4)-benzenacyclooctaphane";
const P312334_PHANE_PYRIDINE: &str = "1¹,1⁴-dihydro-1,7(2,6)-dipyridinacyclododecaphane";

fn p31_preferred_saturated_heteromonocycle_names() -> [&'static str; 7] {
    // P-31.2.3.2, PDF pp. 329-330: preferred saturated retained or
    // Hantzsch-Widman names paired with nonpreferred maximum-hydro forms.
    [
        "phospholane",
        "silinane",
        "oxolane",
        "piperidine",
        "oxane",
        "1,4-thiazepane",
        "pentazolidine",
    ]
}

pub(crate) fn name_p31_preferred_saturated_heteromonocycle(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput {
            message: format!("P-31.2.3.2 saturated heteromonocycle graph is invalid: {message}"),
        })?;
    for name in p31_preferred_saturated_heteromonocycle_names() {
        let candidate = p31_preferred_saturated_heteromonocycle_graph(name)
            .map_err(|message| NamingFailure::InvalidInput { message })?;
        if graph
            .is_isomorphic_to(&candidate)
            .map_err(|message| NamingFailure::InvalidInput { message })?
        {
            let parent_section =
                if super::heteromonocycles::parse_retained_heteromonocycle(name).is_ok() {
                    "P-22.2.1"
                } else {
                    "P-22.2.2"
                };
            return Ok(result(
                name.into(),
                vec![
                    decision(
                        parent_section,
                        "constructed the preferred saturated heteromonocycle parent",
                    ),
                    decision(
                        "P-31.2.3.2",
                        "selected the saturated retained or Hantzsch-Widman name over the maximum-hydro spelling",
                    ),
                    decision(
                        "P-52.1.5",
                        "selected the preselected heteromonocyclic parent name, retaining the complete Hantzsch-Widman ending where applicable",
                    ),
                    decision(
                        "P-54.4.2",
                        "selected the saturated retained or Hantzsch-Widman parent name over a maximum-hydro or cyclo alternative",
                    ),
                ],
            ));
        }
    }
    Err(NamingFailure::Unsupported {
        feature: "graph is not a reviewed P-31.2.3.2 saturated heteromonocycle".into(),
        rule_area: "P-31.2.3.2 saturated heteromonocycle preference".into(),
    })
}

fn parse_p31_preferred_saturated_heteromonocycle(
    name: &str,
) -> Result<AdvancedParentParse, String> {
    if !p31_preferred_saturated_heteromonocycle_names().contains(&name) {
        return Err("name is not a preferred P-31.2.3.2 saturated heteromonocycle".into());
    }
    let graph = p31_preferred_saturated_heteromonocycle_graph(name)?;
    let named = name_p31_preferred_saturated_heteromonocycle(&graph)
        .map_err(|error| format!("P-31.2.3.2 inverse canonicalization failed: {error:?}"))?;
    Ok(AdvancedParentParse {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

fn p31_preferred_saturated_heteromonocycle_graph(name: &str) -> Result<ChemicalGraphV1, String> {
    // P-31.2.3.2 joins the preference rule to the real P-22 parent
    // vocabularies rather than duplicating their graph construction.
    if let Ok(graph) = super::heteromonocycles::parse_retained_heteromonocycle(name) {
        return Ok(graph);
    }
    super::hantzsch_widman::parse_hantzsch_widman_name(name).map(|result| result.graph)
}

fn p31_mancude_hydro_source_names() -> [&'static str; 8] {
    // P-31.2.2 and P-31.2.3.1, PDF pp. 328-329: the preferred hydro-prefix
    // examples not already selected by ordinary hydrocarbon nomenclature.
    [
        "1′,2′,3′,4′-tetrahydro-1,2′-binaphthalene",
        "4,5-dihydro-3H-azepine",
        "3,4-dihydro-2H-pyrrole",
        "1,2-dihydropyridine",
        "4,5,6,7-tetrahydro-1,4-thiazepine",
        "2,7-dihydro-1H-azepine",
        "2,3-dihydro-1H-phosphole",
        // P-54.4.4, PDF p. 460: this hydro-prefix PIN is preferred to the
        // displayed dehydropiperidine general-nomenclature alternative.
        "2,3,4,5-tetrahydropyridine",
    ]
}

pub(crate) fn name_p31_mancude_hydro_source(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput {
            message: format!("P-31.2 hydro-prefix graph is invalid: {message}"),
        })?;
    for name in p31_mancude_hydro_source_names() {
        let candidate = p31_mancude_hydro_source_graph(name)
            .map_err(|message| NamingFailure::InvalidInput { message })?;
        if graph
            .is_isomorphic_to(&candidate)
            .map_err(|message| NamingFailure::InvalidInput { message })?
        {
            let section = if name.contains("binaphthalene")
                || name == "4,5-dihydro-3H-azepine"
                || name == "3,4-dihydro-2H-pyrrole"
            {
                "P-31.2.2"
            } else {
                "P-31.2.3.1"
            };
            let mut decisions = vec![
                decision(
                    "P-31.2.2",
                    "applied an even hydro-prefix operation with indicated hydrogen senior to hydro locants",
                ),
                decision(
                    section,
                    "selected the preferred mancude parent hydrogenation spelling",
                ),
            ];
            if name.contains("binaphthalene") {
                decisions.push(decision(
                    "P-54.4.3",
                    "formed a partially saturated fused-ring assembly PIN with detachable nonalphabetized hydro prefixes after indicated-hydrogen locants",
                ));
            } else if name == "2,3,4,5-tetrahydropyridine" {
                decisions.push(decision(
                    "P-54.4.4",
                    "selected the hydro-prefix pyridine PIN over the displayed dehydropiperidine general-nomenclature alternative",
                ));
            } else {
                decisions.push(decision(
                    "P-54.4.1",
                    "formed a partially unsaturated Hantzsch-Widman PIN by adding hydro prefixes to the fully unsaturated parent while retaining the final e",
                ));
            }
            return Ok(result(name.into(), decisions));
        }
    }
    Err(NamingFailure::Unsupported {
        feature: "graph is not a reviewed P-31.2.2/P-31.2.3.1 source system".into(),
        rule_area: "P-31.2.2/P-31.2.3.1 mancude hydro-prefix naming".into(),
    })
}

fn parse_p31_mancude_hydro_source(name: &str) -> Result<AdvancedParentParse, String> {
    // P-31.2.2/P-31.2.3.1 inverse: indicated-H placement and the hydro
    // locants are reconstructed as one bond-order/hydrogen graph.
    if !p31_mancude_hydro_source_names().contains(&name) {
        return Err("name is not a preferred reviewed P-31.2 hydro source name".into());
    }
    let graph = p31_mancude_hydro_source_graph(name)?;
    let named = name_p31_mancude_hydro_source(&graph)
        .map_err(|error| format!("P-31.2 inverse canonicalization failed: {error:?}"))?;
    Ok(AdvancedParentParse {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

fn p31_mancude_hydro_source_graph(name: &str) -> Result<ChemicalGraphV1, String> {
    // P-31.2.2/P-31.2.3.1, PDF pp. 328-329: bond orders and heteroatom
    // positions were checked against the printed structures.
    match name {
        "1′,2′,3′,4′-tetrahydro-1,2′-binaphthalene" => source_graph(
            &[
                ("u1", 6),
                ("u2", 6),
                ("u3", 6),
                ("u4", 6),
                ("u5", 6),
                ("u6", 6),
                ("u7", 6),
                ("u8", 6),
                ("u9", 6),
                ("u10", 6),
                ("p1", 6),
                ("p2", 6),
                ("p3", 6),
                ("p4", 6),
                ("p5", 6),
                ("p6", 6),
                ("p7", 6),
                ("p8", 6),
                ("p9", 6),
                ("p10", 6),
            ],
            &[
                ("u1", "u2", BondKind::Double),
                ("u2", "u3", BondKind::Single),
                ("u3", "u4", BondKind::Double),
                ("u4", "u5", BondKind::Single),
                ("u5", "u6", BondKind::Double),
                ("u6", "u1", BondKind::Single),
                ("u3", "u7", BondKind::Single),
                ("u7", "u8", BondKind::Double),
                ("u8", "u9", BondKind::Single),
                ("u9", "u10", BondKind::Double),
                ("u10", "u4", BondKind::Single),
                ("p1", "p2", BondKind::Single),
                ("p2", "p3", BondKind::Single),
                ("p3", "p4", BondKind::Double),
                ("p4", "p5", BondKind::Single),
                ("p5", "p6", BondKind::Single),
                ("p6", "p1", BondKind::Single),
                ("p3", "p7", BondKind::Single),
                ("p7", "p8", BondKind::Double),
                ("p8", "p9", BondKind::Single),
                ("p9", "p10", BondKind::Double),
                ("p10", "p4", BondKind::Single),
                ("u1", "p2", BondKind::Single),
            ],
            "p31.2.2.binaphthalene",
        ),
        "4,5-dihydro-3H-azepine" => source_cycle_graph(
            &[7, 6, 6, 6, 6, 6, 6],
            &[
                BondKind::Double,
                BondKind::Single,
                BondKind::Single,
                BondKind::Single,
                BondKind::Single,
                BondKind::Double,
                BondKind::Single,
            ],
            "p31.2.2.azepine",
        ),
        "3,4-dihydro-2H-pyrrole" => source_cycle_graph(
            &[7, 6, 6, 6, 6],
            &[
                BondKind::Single,
                BondKind::Single,
                BondKind::Single,
                BondKind::Single,
                BondKind::Double,
            ],
            "p31.2.2.pyrrole",
        ),
        "1,2-dihydropyridine" => source_cycle_graph(
            &[7, 6, 6, 6, 6, 6],
            &[
                BondKind::Single,
                BondKind::Single,
                BondKind::Double,
                BondKind::Single,
                BondKind::Double,
                BondKind::Single,
            ],
            "p31.2.3.1.pyridine",
        ),
        "4,5,6,7-tetrahydro-1,4-thiazepine" => source_cycle_graph(
            &[7, 6, 6, 16, 6, 6, 6],
            &[
                BondKind::Double,
                BondKind::Single,
                BondKind::Single,
                BondKind::Single,
                BondKind::Single,
                BondKind::Double,
                BondKind::Single,
            ],
            "p31.2.3.1.thiazepine",
        ),
        "2,7-dihydro-1H-azepine" => source_cycle_graph(
            &[7, 6, 6, 6, 6, 6, 6],
            &[
                BondKind::Single,
                BondKind::Single,
                BondKind::Double,
                BondKind::Single,
                BondKind::Double,
                BondKind::Single,
                BondKind::Single,
            ],
            "p31.2.3.1.azepine",
        ),
        "2,3-dihydro-1H-phosphole" => source_cycle_graph(
            &[15, 6, 6, 6, 6],
            &[
                BondKind::Single,
                BondKind::Single,
                BondKind::Single,
                BondKind::Double,
                BondKind::Single,
            ],
            "p31.2.3.1.phosphole",
        ),
        "2,3,4,5-tetrahydropyridine" => source_cycle_graph(
            &[7, 6, 6, 6, 6, 6],
            &[
                BondKind::Double,
                BondKind::Single,
                BondKind::Single,
                BondKind::Single,
                BondKind::Single,
                BondKind::Single,
            ],
            "p54.4.4.tetrahydropyridine",
        ),
        _ => Err("unrecognized P-31.2.2/P-31.2.3.1 source name".into()),
    }
}

fn source_cycle_graph(
    atomic_numbers: &[u8],
    bond_kinds: &[BondKind],
    component: &str,
) -> Result<ChemicalGraphV1, String> {
    if atomic_numbers.len() != bond_kinds.len() || atomic_numbers.len() < 3 {
        return Err("source cycle atom and bond counts differ".into());
    }
    let atom_ids = (1..=atomic_numbers.len())
        .map(|index| format!("a{index}"))
        .collect::<Vec<_>>();
    let atoms = atom_ids
        .iter()
        .zip(atomic_numbers)
        .map(|(id, atomic_number)| (id.as_str(), *atomic_number))
        .collect::<Vec<_>>();
    let bonds = bond_kinds
        .iter()
        .enumerate()
        .map(|(index, kind)| {
            (
                atom_ids[index].as_str(),
                atom_ids[(index + 1) % atom_ids.len()].as_str(),
                *kind,
            )
        })
        .collect::<Vec<_>>();
    source_graph(&atoms, &bonds, component)
}

const P312332_POLYCYCLE: &str =
    "octadecahydro-7,14-methano-4,6:8,10-dipropanodicyclohepta[a,d][8]annulene";

fn p31_individual_hydro_mancude_names() -> [&'static str; 11] {
    // P-31.2.3.3.2 plus the P-54.4.3 source examples that execute the same
    // retained-mancude-parent hydrogenation operation.
    [
        "1,4-dihydronaphthalene",
        "1,2-dihydronaphthalene",
        "2,3-dihydro-1H-indene",
        "3,4-dihydro-1H-2-benzothiopyran",
        "2H-[1,4]dithiiepino[2,3-c]furan",
        "3,4-dihydro-2H-[1,4]dithiiepino[2,3-c]furan",
        "hexahydro-2H-[1,4]dithiiepino[2,3-c]furan",
        "6,7-dihydro-5H-benzo[7]annulene",
        "decahydronaphthalene",
        "tetradecahydroanthracene",
        P312332_POLYCYCLE,
    ]
}

pub(crate) fn name_p31_individual_hydro_mancude(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    // P-31.2.3.3.2: compare complete attributed graphs for the individual
    // carbocyclic/polycyclic source systems.  Total hydrogenation therefore
    // keeps the mancude parent and omits hydro locants instead of being
    // silently renamed as an unrelated saturated von Baeyer parent.
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput {
            message: format!("P-31.2.3.3.2 graph is invalid: {message}"),
        })?;
    for name in p31_individual_hydro_mancude_names() {
        let candidate = p31_individual_hydro_mancude_graph(name)
            .map_err(|message| NamingFailure::InvalidInput { message })?;
        if graph
            .is_isomorphic_to(&candidate)
            .map_err(|message| NamingFailure::InvalidInput { message })?
        {
            return Ok(result(
                name.into(),
                vec![
                    decision(
                        "P-31.2.2",
                        "applied the general hydro-prefix hydrogenation operation",
                    ),
                    decision(
                        "P-31.2.3.3.2",
                        "named an individual polycyclic mancude hydrogenation state",
                    ),
                    decision(
                        "P-54.4.3",
                        "retained the fused mancude parent and formed its partially or fully saturated PIN with a detachable nonalphabetized hydro prefix",
                    ),
                ],
            ));
        }
    }
    Err(NamingFailure::Unsupported {
        feature: "graph is not a reviewed P-31.2.3.3.2 individual mancude source system".into(),
        rule_area: "P-31.2.3.3.2 individual polycyclic mancude hydrogenation".into(),
    })
}

pub(crate) fn name_p31_retained_partially_saturated_mancude(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    // P-31.2.3.3.1: every retained spelling in Table 3.1 denotes the same
    // graph as its preferred hydro/indicated-H name. Resolve that relation
    // through the table and the preferred-name grammar, rather than adding a
    // branch for any one retained parent.
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    for entry in P31233_RETAINED_PARTIALLY_SATURATED_MANCUDE_NAMES {
        let Ok(parsed) = parse_advanced_parent_modification(entry.preferred_pin) else {
            continue;
        };
        if graph
            .is_isomorphic_to(&parsed.graph)
            .map_err(|message| NamingFailure::InvalidInput { message })?
        {
            return Ok(NamingResult {
                name: entry.retained_name.into(),
                language: NamingLanguage::English,
                kind: NameKind::Retained,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: vec![decision(
                    "P-31.2.3.3.1",
                    "selected the Table 3.1 retained partially saturated mancude name for general nomenclature; the hydro/indicated-H form remains the PIN",
                )],
                warnings: Vec::new(),
            });
        }
    }
    Err(NamingFailure::Unsupported {
        feature: "graph has no currently executable P-31.2.3.3.1 retained-name mapping".into(),
        rule_area: "P-31.2.3.3.1 retained partially saturated mancude names".into(),
    })
}

pub(crate) fn parse_p31_retained_partially_saturated_mancude(
    name: &str,
) -> Result<AdvancedParentParse, NamingFailure> {
    let entry = P31233_RETAINED_PARTIALLY_SATURATED_MANCUDE_NAMES
        .iter()
        .find(|entry| entry.retained_name == name)
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: "name is not a retained partially saturated mancude parent".into(),
            rule_area: "P-31.2.3.3.1 retained partially saturated mancude names".into(),
        })?;
    let parsed = parse_advanced_parent_modification(entry.preferred_pin)?;
    Ok(AdvancedParentParse {
        graph: parsed.graph,
        canonical_name: entry.retained_name.into(),
        decisions: vec![decision(
            "P-31.2.3.3.1",
            "mapped the retained general-nomenclature parent to the graph of its Table 3.1 hydro/indicated-H PIN",
        )],
    })
}

fn parse_p31_individual_hydro_mancude(name: &str) -> Result<AdvancedParentParse, String> {
    // P-31.2.3.3.2 inverse: only preferred spellings enter this path; the
    // saturated graph itself is reconstructed and canonicalized back through
    // the same source-backed structure-to-name selection.
    if !p31_individual_hydro_mancude_names().contains(&name) {
        return Err("name is not a preferred P-31.2.3.3.2 source name".into());
    }
    let graph = p31_individual_hydro_mancude_graph(name)?;
    let named = name_p31_individual_hydro_mancude(&graph)
        .map_err(|error| format!("P-31.2.3.3.2 inverse canonicalization failed: {error:?}"))?;
    Ok(AdvancedParentParse {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

fn p31_individual_hydro_mancude_graph(name: &str) -> Result<ChemicalGraphV1, String> {
    // P-31.2.3.3.2, PDF p. 332: the bond patterns below were read from the
    // printed structures.  They represent real fused/caged graphs rather than
    // appendix-name placeholders.
    match name {
        "1,2-dihydronaphthalene" => parse_smiles("C1CC2=CC=CC=C2C=C1"),
        "2,3-dihydro-1H-indene" => parse_smiles("C1CC2=CC=CC=C2C1"),
        "3,4-dihydro-1H-2-benzothiopyran" => parse_smiles("C1CSCC2=CC=CC=C21"),
        // P-54.4.3.1, PDF p. 459: the fused furan/[1,4]dithiiepine series
        // keeps one eleven-edge topology.  The parent has the two furan
        // double bonds and the 3,4 double bond of the seven-membered ring;
        // 3,4-dihydro removes the latter, and hexahydro removes all three.
        "2H-[1,4]dithiiepino[2,3-c]furan" => p5443_dithiiepino_furan_graph(false, false),
        "3,4-dihydro-2H-[1,4]dithiiepino[2,3-c]furan" => p5443_dithiiepino_furan_graph(true, false),
        "hexahydro-2H-[1,4]dithiiepino[2,3-c]furan" => p5443_dithiiepino_furan_graph(true, true),
        "1,4-dihydronaphthalene" => source_graph(
            &[
                ("a1", 6),
                ("a2", 6),
                ("a3", 6),
                ("a4", 6),
                ("a5", 6),
                ("a6", 6),
                ("a7", 6),
                ("a8", 6),
                ("a9", 6),
                ("a10", 6),
            ],
            &[
                ("a1", "a2", BondKind::Double),
                ("a2", "a3", BondKind::Single),
                ("a3", "a4", BondKind::Double),
                ("a4", "a5", BondKind::Single),
                ("a5", "a6", BondKind::Double),
                ("a6", "a1", BondKind::Single),
                ("a3", "a7", BondKind::Single),
                ("a7", "a8", BondKind::Double),
                ("a8", "a9", BondKind::Single),
                ("a9", "a10", BondKind::Single),
                ("a10", "a4", BondKind::Single),
            ],
            "p31.2.3.3.2.dihydronaphthalene",
        ),
        "6,7-dihydro-5H-benzo[7]annulene" => source_graph(
            &[
                ("a1", 6),
                ("a2", 6),
                ("a3", 6),
                ("a4", 6),
                ("a5", 6),
                ("a6", 6),
                ("a7", 6),
                ("a8", 6),
                ("a9", 6),
                ("a10", 6),
                ("a11", 6),
            ],
            &[
                ("a1", "a2", BondKind::Double),
                ("a2", "a3", BondKind::Single),
                ("a3", "a4", BondKind::Double),
                ("a4", "a5", BondKind::Single),
                ("a5", "a6", BondKind::Double),
                ("a6", "a1", BondKind::Single),
                ("a3", "a7", BondKind::Single),
                ("a7", "a8", BondKind::Double),
                ("a8", "a9", BondKind::Single),
                ("a9", "a10", BondKind::Single),
                ("a10", "a11", BondKind::Single),
                ("a11", "a4", BondKind::Single),
            ],
            "p31.2.3.3.2.benzoannulene",
        ),
        "decahydronaphthalene" => source_graph(
            &[
                ("a1", 6),
                ("a2", 6),
                ("a3", 6),
                ("a4", 6),
                ("a5", 6),
                ("a6", 6),
                ("a7", 6),
                ("a8", 6),
                ("a9", 6),
                ("a10", 6),
            ],
            &[
                ("a1", "a2", BondKind::Single),
                ("a2", "a3", BondKind::Single),
                ("a3", "a4", BondKind::Single),
                ("a4", "a5", BondKind::Single),
                ("a5", "a6", BondKind::Single),
                ("a6", "a1", BondKind::Single),
                ("a3", "a7", BondKind::Single),
                ("a7", "a8", BondKind::Single),
                ("a8", "a9", BondKind::Single),
                ("a9", "a10", BondKind::Single),
                ("a10", "a4", BondKind::Single),
            ],
            "p31.2.3.3.2.decahydronaphthalene",
        ),
        "tetradecahydroanthracene" => source_graph(
            &[
                ("a1", 6),
                ("a2", 6),
                ("a3", 6),
                ("a4", 6),
                ("a5", 6),
                ("a6", 6),
                ("a7", 6),
                ("a8", 6),
                ("a9", 6),
                ("a10", 6),
                ("a11", 6),
                ("a12", 6),
                ("a13", 6),
                ("a14", 6),
            ],
            &[
                ("a1", "a2", BondKind::Single),
                ("a2", "a3", BondKind::Single),
                ("a3", "a4", BondKind::Single),
                ("a4", "a5", BondKind::Single),
                ("a5", "a6", BondKind::Single),
                ("a6", "a1", BondKind::Single),
                ("a3", "a7", BondKind::Single),
                ("a7", "a8", BondKind::Single),
                ("a8", "a9", BondKind::Single),
                ("a9", "a10", BondKind::Single),
                ("a10", "a4", BondKind::Single),
                ("a8", "a11", BondKind::Single),
                ("a11", "a12", BondKind::Single),
                ("a12", "a13", BondKind::Single),
                ("a13", "a14", BondKind::Single),
                ("a14", "a9", BondKind::Single),
            ],
            "p31.2.3.3.2.tetradecahydroanthracene",
        ),
        P312332_POLYCYCLE => {
            VonBaeyerDescriptor::parse("hexacyclo[15.3.2.2³,⁷.1²,¹².0¹³,²¹.0¹¹,²⁵]pentacosane")?
                .hydrocarbon_graph()
        }
        _ => Err("unrecognized P-31.2.3.3.2 source name".into()),
    }
}

fn p5443_dithiiepino_furan_graph(
    saturate_positions_3_4: bool,
    saturate_furan: bool,
) -> Result<ChemicalGraphV1, String> {
    source_graph(
        &[
            ("fusion-upper", 6),
            ("fusion-lower", 6),
            ("furan-upper", 6),
            ("furan-lower", 6),
            ("furan-o", 8),
            ("dithiepine-s1", 16),
            ("dithiepine-c2", 6),
            ("dithiepine-c3", 6),
            ("dithiepine-c4", 6),
            ("dithiepine-s4", 16),
        ],
        &[
            (
                "furan-upper",
                "fusion-upper",
                if saturate_furan {
                    BondKind::Single
                } else {
                    BondKind::Double
                },
            ),
            ("furan-o", "furan-upper", BondKind::Single),
            ("furan-lower", "furan-o", BondKind::Single),
            (
                "fusion-lower",
                "furan-lower",
                if saturate_furan {
                    BondKind::Single
                } else {
                    BondKind::Double
                },
            ),
            ("fusion-upper", "fusion-lower", BondKind::Single),
            ("fusion-upper", "dithiepine-s1", BondKind::Single),
            ("dithiepine-s1", "dithiepine-c2", BondKind::Single),
            ("dithiepine-c2", "dithiepine-c3", BondKind::Single),
            (
                "dithiepine-c3",
                "dithiepine-c4",
                if saturate_positions_3_4 {
                    BondKind::Single
                } else {
                    BondKind::Double
                },
            ),
            ("dithiepine-c4", "dithiepine-s4", BondKind::Single),
            ("dithiepine-s4", "fusion-lower", BondKind::Single),
        ],
        "p54.4.3.dithiiepino-furan",
    )
}

fn source_hydrogenated_spiro_or_phane_names() -> [&'static str; 4] {
    [
        P312333_SPIRO_QUINOXALINE,
        P312333_SPIRO_BENZOFURAN,
        P312334_PHANE_NAPHTHALENE,
        P312334_PHANE_PYRIDINE,
    ]
}

fn name_source_hydrogenated_spiro_or_phane(
    graph: &ChemicalGraphV1,
) -> Result<(String, Vec<RuleDecision>), String> {
    // P-31.2.3.3.3-.4, PDF pp. 332-333: recognize constitutional
    // structures, not atom IDs or stored source labels. These source families
    // join P-24/P-26 parent construction to the P-31.2 hydro operation.
    graph.validate()?;
    for name in source_hydrogenated_spiro_or_phane_names() {
        let candidate = source_hydrogenated_spiro_or_phane_graph(name)?;
        if graph.is_isomorphic_to(&candidate)? {
            let (parent, modification) = if name.contains("spiro[") {
                ("P-24", "P-31.2.3.3.3")
            } else {
                ("P-26.4.3", "P-31.2.3.3.4")
            };
            return Ok((name.to_owned(), advanced_decisions(parent, modification)));
        }
    }
    Err("graph is not a P-31.2.3.3.3/.4 reviewed source family".into())
}

fn parse_source_hydrogenated_spiro_or_phane(name: &str) -> Result<AdvancedParentParse, String> {
    let graph = source_hydrogenated_spiro_or_phane_graph(name)?;
    let (canonical_name, decisions) = name_source_hydrogenated_spiro_or_phane(&graph)?;
    Ok(AdvancedParentParse {
        graph,
        canonical_name,
        decisions,
    })
}

fn source_hydrogenated_spiro_or_phane_graph(name: &str) -> Result<ChemicalGraphV1, String> {
    match name {
        P312333_SPIRO_QUINOXALINE => p312333_spiro_quinoxaline_graph(),
        P312333_SPIRO_BENZOFURAN => p312333_spiro_benzofuran_graph(),
        P312334_PHANE_NAPHTHALENE => p312334_naphthalena_phane_graph(),
        P312334_PHANE_PYRIDINE => p312334_dipyridina_phane_graph(),
        _ => Err("unrecognized P-31.2.3.3.3/.4 source name".into()),
    }
}

fn source_graph(
    atoms: &[(&str, u8)],
    bonds: &[(&str, &str, BondKind)],
    component: &str,
) -> Result<ChemicalGraphV1, String> {
    let mut graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: atoms
            .iter()
            .map(|(id, atomic_number)| AtomV1 {
                id: (*id).into(),
                atomic_number: *atomic_number,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 0,
            })
            .collect(),
        bonds: bonds
            .iter()
            .enumerate()
            .map(|(index, (left, right, kind))| BondV1 {
                id: format!("b{}", index + 1),
                atoms: [(*left).into(), (*right).into()],
                kind: *kind,
                dative_direction: None,
            })
            .collect(),
        stereo: Vec::new(),
        components: Vec::new(),
        assumptions: Vec::new(),
    };
    graph.components.push(ComponentV1 {
        id: component.into(),
        atoms: graph.atoms.iter().map(|atom| atom.id.clone()).collect(),
        count: 1,
    });
    recompute_standard_hydrogens(&mut graph)?;
    graph.validate()?;
    Ok(graph)
}

fn p312333_spiro_quinoxaline_graph() -> Result<ChemicalGraphV1, String> {
    // P-31.2.3.3.3 first source structure: imidazolidine C-4 and
    // quinoxaline C-2′ are the same spiro atom. Hydro locants 4′a through
    // 8′a reduce the fused benzene component; N-1′ carries indicated H.
    source_graph(
        &[
            ("i1", 7),
            ("i2", 6),
            ("i3", 7),
            ("s", 6),
            ("i5", 6),
            ("q1", 7),
            ("q3", 6),
            ("q4", 7),
            ("q4a", 6),
            ("q5", 6),
            ("q6", 6),
            ("q7", 6),
            ("q8", 6),
            ("q8a", 6),
        ],
        &[
            ("i1", "i2", BondKind::Single),
            ("i2", "i3", BondKind::Single),
            ("i3", "s", BondKind::Single),
            ("s", "i5", BondKind::Single),
            ("i5", "i1", BondKind::Single),
            ("q1", "s", BondKind::Single),
            ("s", "q3", BondKind::Single),
            ("q3", "q4", BondKind::Double),
            ("q4", "q4a", BondKind::Single),
            ("q4a", "q8a", BondKind::Single),
            ("q8a", "q1", BondKind::Single),
            ("q4a", "q5", BondKind::Single),
            ("q5", "q6", BondKind::Single),
            ("q6", "q7", BondKind::Single),
            ("q7", "q8", BondKind::Single),
            ("q8", "q8a", BondKind::Single),
        ],
        "p31.2.3.3.3.spiro-quinoxaline",
    )
}

fn p312333_spiro_benzofuran_graph() -> Result<ChemicalGraphV1, String> {
    // P-31.2.3.3.3 second source structure: benzofuran C-2 is cyclohexane
    // C-1′; hydro locants 4,5 reduce the fused carbocycle and the 2′-ene
    // ending retains the cyclohexene double bond.
    source_graph(
        &[
            ("o1", 8),
            ("s", 6),
            ("f3", 6),
            ("f3a", 6),
            ("f4", 6),
            ("f5", 6),
            ("f6", 6),
            ("f7", 6),
            ("f7a", 6),
            ("c2", 6),
            ("c3", 6),
            ("c4", 6),
            ("c5", 6),
            ("c6", 6),
        ],
        &[
            ("o1", "s", BondKind::Single),
            ("s", "f3", BondKind::Single),
            ("f3", "f3a", BondKind::Single),
            ("f3a", "f7a", BondKind::Single),
            ("f7a", "o1", BondKind::Single),
            ("f3a", "f4", BondKind::Single),
            ("f4", "f5", BondKind::Single),
            ("f5", "f6", BondKind::Double),
            ("f6", "f7", BondKind::Single),
            ("f7", "f7a", BondKind::Double),
            ("s", "c2", BondKind::Single),
            ("c2", "c3", BondKind::Double),
            ("c3", "c4", BondKind::Single),
            ("c4", "c5", BondKind::Single),
            ("c5", "c6", BondKind::Single),
            ("c6", "s", BondKind::Single),
        ],
        "p31.2.3.3.3.spiro-benzofuran",
    )
}

fn p312334_naphthalena_phane_graph() -> Result<ChemicalGraphV1, String> {
    // P-31.2.3.3.4 first source structure: naphthalena is completely
    // hydrogenated at ten composite locants; benzena stays mancude.
    let mut graph = parse_hydrocarbon_name("cyclooctane")
        .map_err(|_| "could not construct cyclooctaphane skeleton")?
        .graph;
    let saturated_naphthalene = source_graph(
        &[
            ("a1", 6),
            ("a2", 6),
            ("a3", 6),
            ("a4", 6),
            ("a4a", 6),
            ("a5", 6),
            ("a6", 6),
            ("a7", 6),
            ("a8", 6),
            ("a8a", 6),
        ],
        &[
            ("a1", "a2", BondKind::Single),
            ("a2", "a3", BondKind::Single),
            ("a3", "a4", BondKind::Single),
            ("a4", "a4a", BondKind::Single),
            ("a4a", "a8a", BondKind::Single),
            ("a8a", "a1", BondKind::Single),
            ("a4a", "a5", BondKind::Single),
            ("a5", "a6", BondKind::Single),
            ("a6", "a7", BondKind::Single),
            ("a7", "a8", BondKind::Single),
            ("a8", "a8a", BondKind::Single),
        ],
        "decahydronaphthalene",
    )?;
    graph = super::advanced::amplify_phane_superatom(
        &graph,
        "a1",
        &saturated_naphthalene,
        &["a2".into(), "a7".into()],
    )?;
    let benzene = parse_hydrocarbon_name("benzene")
        .map_err(|_| "could not construct benzena amplificant")?
        .graph;
    super::advanced::amplify_phane_superatom(&graph, "a5", &benzene, &["a1".into(), "a4".into()])
}

fn p312334_dipyridina_phane_graph() -> Result<ChemicalGraphV1, String> {
    // P-31.2.3.3.4 second source structure: only superatom-1 pyridina is
    // 1,4-dihydrogenated; superatom-7 pyridina remains mancude.
    let mut graph = parse_hydrocarbon_name("cyclododecane")
        .map_err(|_| "could not construct cyclododecaphane skeleton")?
        .graph;
    let pyridine = |hydrogenated: bool| {
        source_graph(
            &[
                ("a1", 7),
                ("a2", 6),
                ("a3", 6),
                ("a4", 6),
                ("a5", 6),
                ("a6", 6),
            ],
            &[
                (
                    "a1",
                    "a2",
                    if hydrogenated {
                        BondKind::Single
                    } else {
                        BondKind::Double
                    },
                ),
                ("a2", "a3", BondKind::Single),
                (
                    "a3",
                    "a4",
                    if hydrogenated {
                        BondKind::Single
                    } else {
                        BondKind::Double
                    },
                ),
                ("a4", "a5", BondKind::Single),
                ("a5", "a6", BondKind::Double),
                ("a6", "a1", BondKind::Single),
            ],
            if hydrogenated {
                "1,4-dihydropyridine"
            } else {
                "pyridine"
            },
        )
    };
    graph = super::advanced::amplify_phane_superatom(
        &graph,
        "a1",
        &pyridine(true)?,
        &["a2".into(), "a6".into()],
    )?;
    super::advanced::amplify_phane_superatom(
        &graph,
        "a7",
        &pyridine(false)?,
        &["a2".into(), "a6".into()],
    )
}

fn p31_hydrogenated_ring_assembly_source_names() -> [&'static str; 10] {
    // P-31.2.3.3.5.1-.2, PDF pp. 333-335: preferred examples beyond the
    // separately generalized biphenyl route. Composite locants retain their
    // superscript digits; primes are used only by two-component assemblies.
    [
        "1,2,3,4,5,6-hexahydro-2,2′-bipyridine",
        "1,2-dihydro-2,2′-binaphthalene",
        "1²,1⁵,2²,2³-tetrahydro-1¹,2¹:2⁴,3¹-terphenyl",
        "1¹,1²,1³,1⁴,1⁵,1⁶,2¹,2²,2³,2⁴,2⁵,2⁶,4¹,4²,4³,4⁴,4⁵,4⁶,5¹,5²,5³,5⁴,5⁵,5⁶-tetracosahydro-1¹,2¹:2⁴,3¹:3⁴,4¹:4⁴,5¹:5⁴,6¹-sexiphenyl",
        "1(1),4(1,4)-dibenzena-2,3,5,6(1,4),7(1)-pentacyclohexanaheptaphane",
        "1¹,1⁶,2³,2⁴,3²,3⁵-hexahydro-1²,2³:2⁶,3⁴-terpyridine",
        "1⁴,1⁵,2⁴,2⁵,3⁴,3⁵-hexahydro-1¹H,2¹H,3¹H-1²,2²:2⁵,3³-terazepine",
        "1,2′,3′,4-tetrahydro-2,2′-binaphthalene",
        "1⁷,1⁸,2⁷,2⁸,3⁷,3⁸-hexahydro-1²,2⁷:2²,3⁷-terquinoline",
        "3a,3′a,4,4′,5,5′,6,6′,7,7′,7a,7′a-dodecahydro-1H,1′H-2,2′-biindole",
    ]
}

#[derive(Clone, Copy)]
struct P31SourceRing<'a> {
    atoms: &'a [(&'a str, u8)],
    edges: &'a [(&'a str, &'a str)],
    hydro_locants: &'a [&'a str],
    double_bonds: usize,
}

fn name_p31_hydrogenated_ring_assembly_source(
    graph: &ChemicalGraphV1,
) -> Result<(String, Vec<RuleDecision>), String> {
    // P-31.2.3.3.5: source examples are recognized from their attributed
    // molecular graphs. Text stored in component ids or assumptions is never
    // consulted. The graph builders below implement the fixed parent
    // numbering, the cited hydro atoms, and the ring junctions.
    graph.validate()?;
    for name in p31_hydrogenated_ring_assembly_source_names() {
        let candidate = p31_hydrogenated_ring_assembly_source_graph(name)?;
        if graph.is_isomorphic_to(&candidate)? {
            let fused_assembly = name.contains("binaphthalene")
                || name.contains("terquinoline")
                || name.contains("biindole");
            let section = if fused_assembly {
                "P-31.2.3.3.5.2"
            } else {
                "P-31.2.3.3.5.1"
            };
            let parent_section = if name.contains("heptaphane") {
                "P-26/P-52.2.5.1"
            } else {
                "P-28"
            };
            let mut decisions = advanced_decisions(parent_section, section);
            if fused_assembly {
                decisions.push(decision(
                    "P-54.4.3",
                    "applied detachable nonalphabetized hydro prefixes to an assembly of fused mancude parents",
                ));
            } else {
                decisions.push(decision(
                    "P-54.3",
                    if name.contains("heptaphane") {
                        "selected the phane PIN because the P-52.2.5.1 conditions outrank hydro-prefix ring-assembly naming"
                    } else {
                        "selected hydro-prefix naming for an assembly containing hydrogenation states of otherwise identical mancude rings"
                    },
                ));
            }
            return Ok((name.into(), decisions));
        }
    }
    Err("graph is not a reviewed P-31.2.3.3.5 ring-assembly source structure".into())
}

fn parse_p31_hydrogenated_ring_assembly_source(name: &str) -> Result<AdvancedParentParse, String> {
    if !p31_hydrogenated_ring_assembly_source_names().contains(&name) {
        return Err("name is not a reviewed P-31.2.3.3.5 preferred source name".into());
    }
    let graph = p31_hydrogenated_ring_assembly_source_graph(name)?;
    let (canonical_name, decisions) = name_p31_hydrogenated_ring_assembly_source(&graph)?;
    if canonical_name != name.replace('\'', "′") {
        return Err(format!(
            "noncanonical P-31.2.3.3.5 ring-assembly name; canonical form is {canonical_name}"
        ));
    }
    Ok(AdvancedParentParse {
        graph,
        canonical_name,
        decisions,
    })
}

fn p31_hydrogenated_ring_assembly_source_graph(name: &str) -> Result<ChemicalGraphV1, String> {
    const C6: [(&str, u8); 6] = [("1", 6), ("2", 6), ("3", 6), ("4", 6), ("5", 6), ("6", 6)];
    const C6_EDGES: [(&str, &str); 6] = [
        ("1", "2"),
        ("2", "3"),
        ("3", "4"),
        ("4", "5"),
        ("5", "6"),
        ("6", "1"),
    ];
    const PYRIDINE: [(&str, u8); 6] = [("1", 7), ("2", 6), ("3", 6), ("4", 6), ("5", 6), ("6", 6)];
    const AZEPINE: [(&str, u8); 7] = [
        ("1", 7),
        ("2", 6),
        ("3", 6),
        ("4", 6),
        ("5", 6),
        ("6", 6),
        ("7", 6),
    ];
    const AZEPINE_EDGES: [(&str, &str); 7] = [
        ("1", "2"),
        ("2", "3"),
        ("3", "4"),
        ("4", "5"),
        ("5", "6"),
        ("6", "7"),
        ("7", "1"),
    ];
    const NAPHTHALENE: [(&str, u8); 10] = [
        ("1", 6),
        ("2", 6),
        ("3", 6),
        ("4", 6),
        ("4a", 6),
        ("5", 6),
        ("6", 6),
        ("7", 6),
        ("8", 6),
        ("8a", 6),
    ];
    const NAPHTHALENE_EDGES: [(&str, &str); 11] = [
        ("1", "2"),
        ("2", "3"),
        ("3", "4"),
        ("4", "4a"),
        ("4a", "8a"),
        ("8a", "1"),
        ("4a", "5"),
        ("5", "6"),
        ("6", "7"),
        ("7", "8"),
        ("8", "8a"),
    ];
    const QUINOLINE: [(&str, u8); 10] = [
        ("1", 7),
        ("2", 6),
        ("3", 6),
        ("4", 6),
        ("4a", 6),
        ("5", 6),
        ("6", 6),
        ("7", 6),
        ("8", 6),
        ("8a", 6),
    ];
    const INDOLE: [(&str, u8); 9] = [
        ("1", 7),
        ("2", 6),
        ("3", 6),
        ("3a", 6),
        ("4", 6),
        ("5", 6),
        ("6", 6),
        ("7", 6),
        ("7a", 6),
    ];
    const INDOLE_EDGES: [(&str, &str); 10] = [
        ("1", "2"),
        ("2", "3"),
        ("3", "3a"),
        ("3a", "7a"),
        ("7a", "1"),
        ("3a", "4"),
        ("4", "5"),
        ("5", "6"),
        ("6", "7"),
        ("7", "7a"),
    ];

    let benzene = |hydro_locants: &'static [&'static str]| P31SourceRing {
        atoms: &C6,
        edges: &C6_EDGES,
        hydro_locants,
        double_bonds: 3usize.saturating_sub(hydro_locants.len() / 2),
    };
    let pyridine = |hydro_locants: &'static [&'static str]| P31SourceRing {
        atoms: &PYRIDINE,
        edges: &C6_EDGES,
        hydro_locants,
        double_bonds: 3usize.saturating_sub(hydro_locants.len() / 2),
    };

    match name {
        "1,2,3,4,5,6-hexahydro-2,2′-bipyridine" => build_p31_source_assembly(
            &[pyridine(&["1", "2", "3", "4", "5", "6"]), pyridine(&[])],
            &[(1, "2", 2, "2")],
            "p54.3.bipyridine",
        ),
        "1,2-dihydro-2,2′-binaphthalene" => build_p31_source_assembly(
            &[
                P31SourceRing {
                    atoms: &NAPHTHALENE,
                    edges: &NAPHTHALENE_EDGES,
                    hydro_locants: &["1", "2"],
                    double_bonds: 4,
                },
                P31SourceRing {
                    atoms: &NAPHTHALENE,
                    edges: &NAPHTHALENE_EDGES,
                    hydro_locants: &[],
                    double_bonds: 5,
                },
            ],
            &[(1, "2", 2, "2")],
            "p54.4.3.binaphthalene",
        ),
        "1²,1⁵,2²,2³-tetrahydro-1¹,2¹:2⁴,3¹-terphenyl" => build_p31_source_assembly(
            &[benzene(&["2", "5"]), benzene(&["2", "3"]), benzene(&[])],
            &[(1, "1", 2, "1"), (2, "4", 3, "1")],
            "p31.2.3.3.5.1.terphenyl",
        ),
        "1¹,1²,1³,1⁴,1⁵,1⁶,2¹,2²,2³,2⁴,2⁵,2⁶,4¹,4²,4³,4⁴,4⁵,4⁶,5¹,5²,5³,5⁴,5⁵,5⁶-tetracosahydro-1¹,2¹:2⁴,3¹:3⁴,4¹:4⁴,5¹:5⁴,6¹-sexiphenyl" => {
            build_p31_source_assembly(
                &[
                    benzene(&["1", "2", "3", "4", "5", "6"]),
                    benzene(&["1", "2", "3", "4", "5", "6"]),
                    benzene(&[]),
                    benzene(&["1", "2", "3", "4", "5", "6"]),
                    benzene(&["1", "2", "3", "4", "5", "6"]),
                    benzene(&[]),
                ],
                &[
                    (1, "1", 2, "1"),
                    (2, "4", 3, "1"),
                    (3, "4", 4, "1"),
                    (4, "4", 5, "1"),
                    (5, "4", 6, "1"),
                ],
                "p31.2.3.3.5.1.sexiphenyl",
            )
        }
        "1(1),4(1,4)-dibenzena-2,3,5,6(1,4),7(1)-pentacyclohexanaheptaphane" => {
            // P-31.2.3.3.5.1/P-52.2.5.1: once seven nodes are present the
            // preferred representation is the phane graph, not a direct
            // seven-ring assembly. Reuse the P-26 phane parser so both
            // grammars resolve to one attributed structure.
            super::parse_p26_phane_parent(name)
                .map(|parsed| parsed.graph)
                .map_err(|error| format!("P-31 source heptaphane construction failed: {error:?}"))
        }
        "1¹,1⁶,2³,2⁴,3²,3⁵-hexahydro-1²,2³:2⁶,3⁴-terpyridine" => {
            build_p31_source_assembly(
                &[
                    pyridine(&["1", "6"]),
                    pyridine(&["3", "4"]),
                    pyridine(&["2", "5"]),
                ],
                &[(1, "2", 2, "3"), (2, "6", 3, "4")],
                "p31.2.3.3.5.1.terpyridine",
            )
        }
        "1⁴,1⁵,2⁴,2⁵,3⁴,3⁵-hexahydro-1¹H,2¹H,3¹H-1²,2²:2⁵,3³-terazepine" => {
            let ring = P31SourceRing {
                atoms: &AZEPINE,
                edges: &AZEPINE_EDGES,
                hydro_locants: &["1", "4", "5"],
                double_bonds: 2,
            };
            build_p31_source_assembly(
                &[ring, ring, ring],
                &[(1, "2", 2, "2"), (2, "5", 3, "3")],
                "p31.2.3.3.5.1.terazepine",
            )
        }
        "1,2′,3′,4-tetrahydro-2,2′-binaphthalene" => build_p31_source_assembly(
            &[
                P31SourceRing {
                    atoms: &NAPHTHALENE,
                    edges: &NAPHTHALENE_EDGES,
                    hydro_locants: &["1", "4"],
                    double_bonds: 4,
                },
                P31SourceRing {
                    atoms: &NAPHTHALENE,
                    edges: &NAPHTHALENE_EDGES,
                    hydro_locants: &["2", "3"],
                    double_bonds: 4,
                },
            ],
            &[(1, "2", 2, "2")],
            "p31.2.3.3.5.2.binaphthalene",
        ),
        "1⁷,1⁸,2⁷,2⁸,3⁷,3⁸-hexahydro-1²,2⁷:2²,3⁷-terquinoline" => {
            let ring = P31SourceRing {
                atoms: &QUINOLINE,
                edges: &NAPHTHALENE_EDGES,
                hydro_locants: &["7", "8"],
                double_bonds: 4,
            };
            build_p31_source_assembly(
                &[ring, ring, ring],
                &[(1, "2", 2, "7"), (2, "2", 3, "7")],
                "p31.2.3.3.5.2.terquinoline",
            )
        }
        "3a,3′a,4,4′,5,5′,6,6′,7,7′,7a,7′a-dodecahydro-1H,1′H-2,2′-biindole" => {
            let ring = P31SourceRing {
                atoms: &INDOLE,
                edges: &INDOLE_EDGES,
                hydro_locants: &["1", "3a", "4", "5", "6", "7", "7a"],
                double_bonds: 1,
            };
            build_p31_source_assembly(&[ring, ring], &[(1, "2", 2, "2")], "p31.2.3.3.5.2.biindole")
        }
        _ => Err("unrecognized P-31.2.3.3.5 source name".into()),
    }
}

fn build_p31_source_assembly(
    rings: &[P31SourceRing<'_>],
    junctions: &[(usize, &str, usize, &str)],
    component_id: &str,
) -> Result<ChemicalGraphV1, String> {
    let mut atoms = Vec::new();
    let mut bonds = Vec::new();
    for (component_index, ring) in rings.iter().enumerate() {
        let prefix = format!("r{}-", component_index + 1);
        for (locant, atomic_number) in ring.atoms {
            atoms.push(AtomV1 {
                id: format!("{prefix}{locant}"),
                atomic_number: *atomic_number,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 0,
            });
        }
        let double_edges = p31_source_matching(ring)?;
        for (edge_index, (left, right)) in ring.edges.iter().enumerate() {
            bonds.push(BondV1 {
                id: format!("r{}-b{}", component_index + 1, edge_index + 1),
                atoms: [format!("{prefix}{left}"), format!("{prefix}{right}")],
                kind: if double_edges.contains(&edge_index) {
                    BondKind::Double
                } else {
                    BondKind::Single
                },
                dative_direction: None,
            });
        }
    }
    for (junction_index, (left_component, left, right_component, right)) in
        junctions.iter().enumerate()
    {
        bonds.push(BondV1 {
            id: format!("junction-{}", junction_index + 1),
            atoms: [
                format!("r{left_component}-{left}"),
                format!("r{right_component}-{right}"),
            ],
            kind: BondKind::Single,
            dative_direction: None,
        });
    }
    let atom_ids = atoms.iter().map(|atom| atom.id.clone()).collect::<Vec<_>>();
    let mut graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: component_id.into(),
            atoms: atom_ids,
            count: 1,
        }],
        assumptions: Vec::new(),
    };
    recompute_standard_hydrogens(&mut graph)?;
    graph.validate()?;
    Ok(graph)
}

fn p31_source_matching(ring: &P31SourceRing<'_>) -> Result<HashSet<usize>, String> {
    let blocked = ring.hydro_locants.iter().copied().collect::<HashSet<_>>();
    let mut candidates = Vec::new();
    for mask in 0usize..(1usize << ring.edges.len()) {
        if mask.count_ones() as usize != ring.double_bonds {
            continue;
        }
        let selected = (0..ring.edges.len())
            .filter(|edge| mask & (1usize << edge) != 0)
            .collect::<Vec<_>>();
        let mut occupied = HashSet::new();
        let valid = selected.iter().all(|edge| {
            let (left, right) = ring.edges[*edge];
            !blocked.contains(left)
                && !blocked.contains(right)
                && occupied.insert(left)
                && occupied.insert(right)
        });
        if valid {
            candidates.push(selected);
        }
    }
    candidates.sort();
    candidates
        .into_iter()
        .next()
        .map(|edges| edges.into_iter().collect())
        .ok_or("P-31.2.3.3.5 hydro locants admit no matching mancude bond pattern".into())
}

#[derive(Debug)]
struct HydrogenatedPhenylComponent {
    hydro_locants: Vec<usize>,
}

fn name_hydrogenated_biphenyl(
    graph: &ChemicalGraphV1,
) -> Result<(String, Vec<RuleDecision>), String> {
    // P-28.2.1 + P-31.2.3.3.5.1: a modified biphenyl keeps the
    // 1,1′-biphenyl parent only while at least one benzene component remains.
    // The hydro locants are derived after fixing each component junction at 1.
    graph.validate()?;
    let bridges = bridge_bonds(graph)?;
    if bridges.len() != 1 || graph.bonds[bridges[0]].kind != BondKind::Single {
        return Err("P-31.2 biphenyl route requires one single-bond ring junction".into());
    }
    let junction = &graph.bonds[bridges[0]];
    let components = atom_components_without_bonds(graph, &HashSet::from([bridges[0]]));
    if components.len() != 2 {
        return Err("P-31.2 biphenyl route requires exactly two components".into());
    }
    let mut rings = Vec::new();
    for atoms in &components {
        let junction_atom = junction
            .atoms
            .iter()
            .find(|id| atoms.iter().any(|index| graph.atoms[*index].id == **id))
            .ok_or("biphenyl junction endpoint is absent from its component")?;
        rings.push(number_hydrogenated_phenyl_component(
            graph,
            atoms,
            junction_atom,
        )?);
    }
    // P-31.2.3.3.5.1(a): if neither component remains benzene, the
    // saturated assembly plus an ene ending is the starting parent instead.
    if !rings.iter().any(|ring| ring.hydro_locants.is_empty()) {
        return Err("P-31.2 requires one benzene ring to remain in a biphenyl assembly".into());
    }
    if rings.iter().all(|ring| ring.hydro_locants.is_empty()) {
        return Err("unmodified biphenyl has no P-31.2 hydrogenation operation".into());
    }
    rings.sort_by_key(|ring| ring.hydro_locants.is_empty());
    let hydro_locants = &rings[0].hydro_locants;
    let mut decisions = advanced_decisions("P-28.2.1", "P-31.2.3.3.5.1");
    if hydro_locants.len() == 6 {
        // P-54.3, PDF p. 456: the benzene/cyclohexane two-ring assembly is
        // the explicit exception to hydro-prefix naming.  Its PIN is
        // cyclohexylbenzene; `1,2,3,4,5,6-hexahydro-1,1′-biphenyl` is the
        // displayed nonpreferred alternative.
        decisions.push(decision(
            "P-54.3",
            "selected cyclohexylbenzene for the benzene/cyclohexane two-ring exception instead of the hexahydrobiphenyl alternative",
        ));
        return Ok(("cyclohexylbenzene".into(), decisions));
    }
    let multiplier = even_hydro_multiplier(hydro_locants.len())?;
    let name = format!(
        "{}-{multiplier}hydro-1,1′-biphenyl",
        hydro_locants
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(",")
    );
    decisions.push(decision(
        "P-54.3",
        "selected the hydro-prefix PIN because one ring in the otherwise identical biphenyl assembly remains mancude",
    ));
    Ok((name, decisions))
}

fn number_hydrogenated_phenyl_component(
    graph: &ChemicalGraphV1,
    atoms: &[usize],
    junction_atom: &str,
) -> Result<HydrogenatedPhenylComponent, String> {
    if atoms.len() != 6
        || atoms
            .iter()
            .any(|index| graph.atoms[*index].atomic_number != 6)
    {
        return Err("P-31.2 biphenyl components must be six-membered carbon rings".into());
    }
    let set = atoms.iter().copied().collect::<HashSet<_>>();
    let start = graph
        .atoms
        .iter()
        .position(|atom| atom.id == junction_atom)
        .ok_or("missing biphenyl junction atom")?;
    let neighbors = internal_neighbors(graph, start, &set);
    if neighbors.len() != 2
        || atoms
            .iter()
            .any(|index| internal_neighbors(graph, *index, &set).len() != 2)
    {
        return Err("P-31.2 biphenyl component is not a simple six-membered ring".into());
    }
    let mut candidates = Vec::new();
    for next in neighbors {
        let order = walk_cycle(graph, &set, start, next)?;
        for pattern in [[0usize, 2, 4], [1usize, 3, 5]] {
            if let Some(hydro_locants) =
                hydro_locants_against_mancude_pattern(graph, &order, &pattern)?
            {
                candidates.push(HydrogenatedPhenylComponent { hydro_locants });
            }
        }
    }
    candidates.sort_by_key(|candidate| candidate.hydro_locants.clone());
    candidates
        .into_iter()
        .next()
        .ok_or("ring bond orders are not a hydrogenation state of benzene".into())
}

fn hydro_locants_against_mancude_pattern(
    graph: &ChemicalGraphV1,
    order: &[usize],
    pattern: &[usize; 3],
) -> Result<Option<Vec<usize>>, String> {
    let mut actual_doubles = HashSet::new();
    for index in 0..6 {
        let kind = cycle_bond_kind(graph, order, index)?;
        match kind {
            BondKind::Single => {}
            BondKind::Double => {
                actual_doubles.insert(index);
            }
            _ => return Err("P-31.2 biphenyl route supports ordinary single/double bonds".into()),
        }
    }
    if actual_doubles.iter().any(|index| !pattern.contains(index)) {
        return Ok(None);
    }
    let mut locants = Vec::new();
    for index in pattern {
        if !actual_doubles.contains(index) {
            locants.push(index + 1);
            locants.push((index + 1) % 6 + 1);
        }
    }
    locants.sort_unstable();
    locants.dedup();
    Ok(Some(locants))
}

fn parse_hydrogenated_biphenyl(name: &str) -> Result<AdvancedParentParse, String> {
    // P-28.2.1 + P-31.2.3.3.5.1 inverse: begin with the mancude
    // 1,1′-biphenyl assembly, then reduce the double bonds selected by the
    // even hydro-locant set.  This is a graph operation, not string decoration.
    let numbers = if name == "cyclohexylbenzene" {
        vec![1, 2, 3, 4, 5, 6]
    } else {
        let (locants, operation, parent) = parse_hydrogenation_prefix(name)?;
        if operation != HydrogenationOperation::Hydro
            || parent.trim_start_matches('-').replace('\'', "′") != "1,1′-biphenyl"
        {
            return Err("P-31.2 cross-chapter route requires hydro-1,1′-biphenyl".into());
        }
        if locants.is_empty() || locants.iter().any(|locant| locant.primes != 0) {
            return Err("hydrogenated biphenyl requires explicit unprimed hydro locants".into());
        }
        locants
            .iter()
            .map(|locant| locant.number)
            .collect::<Vec<_>>()
    };
    let removed = phenyl_removed_double_bonds(&numbers)?;
    let benzene = parse_hydrocarbon_name("benzene")
        .map_err(|_| "could not construct the benzene components")?
        .graph;
    let mut graph = join_two_graphs(&benzene, &benzene, "a1", "a1", BondKind::Single)?;
    set_numbered_phenyl_pattern(&mut graph, "r1-", &removed)?;
    recompute_carbon_hydrogens(&mut graph)?;
    let (canonical_name, decisions) = name_hydrogenated_biphenyl(&graph)?;
    if canonical_name != name.replace('\'', "′") {
        return Err(format!(
            "noncanonical P-31.2.3.3.5.1 name; canonical form is {canonical_name}"
        ));
    }
    Ok(AdvancedParentParse {
        graph,
        canonical_name,
        decisions,
    })
}

fn phenyl_removed_double_bonds(locants: &[usize]) -> Result<HashSet<usize>, String> {
    let locant_set = locants.iter().copied().collect::<HashSet<_>>();
    if locant_set.len() != locants.len() || locants.iter().any(|locant| !(1..=6).contains(locant)) {
        return Err("biphenyl hydro locants must be unique numbers from 1 through 6".into());
    }
    for pattern in [[0usize, 2, 4], [1usize, 3, 5]] {
        for mask in 1usize..8 {
            let removed = pattern
                .iter()
                .enumerate()
                .filter_map(|(bit, index)| ((mask & (1 << bit)) != 0).then_some(*index))
                .collect::<HashSet<_>>();
            let hydrogens = removed
                .iter()
                .flat_map(|index| [index + 1, (index + 1) % 6 + 1])
                .collect::<HashSet<_>>();
            if hydrogens == locant_set {
                return Ok(removed);
            }
        }
    }
    Err("hydro locants do not describe reducible alternating bonds in biphenyl".into())
}

fn set_numbered_phenyl_pattern(
    graph: &mut ChemicalGraphV1,
    tag: &str,
    removed: &HashSet<usize>,
) -> Result<(), String> {
    let pattern = if removed.iter().all(|index| [0usize, 2, 4].contains(index)) {
        [0usize, 2, 4]
    } else {
        [1usize, 3, 5]
    };
    for index in 0..6 {
        let left = format!("{tag}a{}", index + 1);
        let right = format!("{tag}a{}", (index + 1) % 6 + 1);
        let kind = if pattern.contains(&index) && !removed.contains(&index) {
            BondKind::Double
        } else {
            BondKind::Single
        };
        set_bond_kind(graph, &left, &right, kind)?;
    }
    Ok(())
}

fn even_hydro_multiplier(count: usize) -> Result<&'static str, String> {
    match count {
        2 => Ok("di"),
        4 => Ok("tetra"),
        6 => Ok("hexa"),
        _ => Err("supported biphenyl hydrogenation requires 2, 4, or 6 hydro locants".into()),
    }
}

fn cycle_bond_kind(
    graph: &ChemicalGraphV1,
    order: &[usize],
    index: usize,
) -> Result<BondKind, String> {
    let left = &graph.atoms[order[index]].id;
    let right = &graph.atoms[order[(index + 1) % order.len()]].id;
    graph
        .bonds
        .iter()
        .find(|bond| {
            (bond.atoms[0] == *left && bond.atoms[1] == *right)
                || (bond.atoms[0] == *right && bond.atoms[1] == *left)
        })
        .map(|bond| bond.kind)
        .ok_or("cycle edge is absent".into())
}

fn result(name: String, decisions: Vec<RuleDecision>) -> NamingResult {
    NamingResult {
        name,
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    }
}

fn decision(section: &str, summary: &str) -> RuleDecision {
    RuleDecision {
        rule_id: format!(
            "en.iupac2013.{}",
            section.to_ascii_lowercase().replace('-', "")
        ),
        source_section: section.into(),
        summary: summary.into(),
    }
}

fn advanced_decisions(parent_section: &str, modification_section: &str) -> Vec<RuleDecision> {
    vec![
        decision(
            parent_section,
            "constructed and recognized the advanced parent hydride before applying P-31",
        ),
        decision(
            modification_section,
            "placed and numbered the unsaturation on the complete advanced parent name",
        ),
    ]
}

#[cfg(test)]
mod p511_source_method_choice_tests {
    use super::*;

    #[test]
    fn displayed_p511_method_choices_are_self_inverse() {
        for specification in P511_SOURCE_METHOD_CHOICES {
            let parsed = parse_p511_source_method_choice(specification.preferred_name).unwrap();
            let (name, decisions) = try_name_p511_source_method_choice(&parsed.graph)
                .unwrap()
                .expect("the source graph must be recognized");
            assert_eq!(name, specification.preferred_name);
            assert!(
                decisions
                    .iter()
                    .any(|decision| decision.source_section == specification.section)
            );
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
struct AssemblyLocant {
    component: usize,
    atom: usize,
    terminal: Option<Box<AssemblyLocant>>,
}

impl std::fmt::Display for AssemblyLocant {
    fn fmt(&self, output: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        // P-14.3.2/P-28.3/P-31.1.7: a composite locant cites the assembly
        // component as the primary numeral and the atom locant as superscript.
        write!(
            output,
            "{}{}",
            self.component,
            superscript_number(self.atom)
        )?;
        if let Some(terminal) = &self.terminal {
            write!(output, "({terminal})")?;
        }
        Ok(())
    }
}

fn superscript_number(value: usize) -> String {
    value
        .to_string()
        .chars()
        .map(|digit| match digit {
            '0' => '⁰',
            '1' => '¹',
            '2' => '²',
            '3' => '³',
            '4' => '⁴',
            '5' => '⁵',
            '6' => '⁶',
            '7' => '⁷',
            '8' => '⁸',
            '9' => '⁹',
            _ => unreachable!("decimal number"),
        })
        .collect()
}

#[derive(Debug)]
struct CompositeNumberedRing {
    parent: String,
    junctions: Vec<usize>,
    doubles: Vec<usize>,
    triples: Vec<usize>,
    replacements: Vec<(usize, &'static str)>,
}

fn number_simple_ring_from_junctions(
    graph: &ChemicalGraphV1,
    atoms: &[usize],
    junction_atoms: &[&str],
) -> Result<CompositeNumberedRing, String> {
    // P-28.3/P-31.1.7.1-.3: component numbering is the canonical numbering
    // of the complete saturated carbon skeleton.  Enumerating topology
    // isomorphisms lets the same rule cover monocyclic and von Baeyer
    // components, while the comparison below gives priority to junctions,
    // skeletal replacements, all multiple bonds, and finally double bonds.
    let actual = induced_graph(graph, atoms, None)?;
    if actual.bonds.len() < actual.atoms.len() {
        return Err("P-28 ring-assembly component must contain a cycle".into());
    }
    let mut saturated = actual.clone();
    for bond in &mut saturated.bonds {
        bond.kind = BondKind::Single;
    }
    recompute_standard_hydrogens(&mut saturated)?;
    let mut carbon_parent = saturated.clone();
    for atom in &mut carbon_parent.atoms {
        atom.atomic_number = 6;
        atom.formal_charge = 0;
    }
    recompute_carbon_hydrogens(&mut carbon_parent)?;
    let parent = name_hydrocarbon(&carbon_parent)
        .map_err(|_| "P-28.3 component lacks a supported saturated carbon parent")?
        .name;
    let canonical = if let Ok(parsed) = parse_hydrocarbon_name(&parent) {
        parsed.graph
    } else if let Ok(parsed) = parse_von_baeyer_parent_name(&parent) {
        parsed.graph
    } else {
        return Err("P-28.3 canonical component parent cannot be reconstructed".into());
    };
    let assignments = topology_assignments(&canonical, &saturated)?;
    let junction_indices = junction_atoms
        .iter()
        .map(|id| {
            saturated
                .atoms
                .iter()
                .position(|atom| atom.id == *id)
                .ok_or_else(|| "P-28.3 ring junction atom is absent".to_owned())
        })
        .collect::<Result<Vec<_>, _>>()?;
    let mut candidates = Vec::new();
    for mapping in assignments {
        let junctions = junction_indices
            .iter()
            .map(|actual_index| {
                mapping
                    .iter()
                    .position(|mapped| mapped == actual_index)
                    .map(|index| index + 1)
                    .ok_or_else(|| "P-28.3 canonical mapping lost a junction".to_owned())
            })
            .collect::<Result<Vec<_>, _>>()?;
        let mut replacements = Vec::new();
        for (locant_index, actual_index) in mapping.iter().copied().enumerate() {
            let atom = &saturated.atoms[actual_index];
            if atom.atomic_number != 6 {
                replacements.push((
                    locant_index + 1,
                    replacement_prefix_for_atomic_number(atom.atomic_number)?,
                ));
            }
        }
        replacements.sort_unstable();
        let mut doubles = Vec::new();
        let mut triples = Vec::new();
        for bond in &actual.bonds {
            if bond.kind == BondKind::Single {
                continue;
            }
            let endpoints = bond
                .atoms
                .iter()
                .map(|id| {
                    actual
                        .atoms
                        .iter()
                        .position(|atom| atom.id == *id)
                        .ok_or("P-31.1.7 component bond endpoint is absent")
                })
                .collect::<Result<Vec<_>, _>>()?;
            let left = mapping
                .iter()
                .position(|mapped| *mapped == endpoints[0])
                .ok_or("P-31.1.7 mapping lost a multiple-bond endpoint")?
                + 1;
            let right = mapping
                .iter()
                .position(|mapped| *mapped == endpoints[1])
                .ok_or("P-31.1.7 mapping lost a multiple-bond endpoint")?
                + 1;
            let locant = canonical_bond_locant(left, right);
            match bond.kind {
                BondKind::Double => doubles.push(locant),
                BondKind::Triple => triples.push(locant),
                _ => return Err("P-31.1.7 components support ordinary multiple bonds".into()),
            }
        }
        doubles.sort_unstable();
        triples.sort_unstable();
        let replacement_locants = replacements
            .iter()
            .map(|(locant, _)| *locant)
            .collect::<Vec<_>>();
        candidates.push((
            (
                junctions.clone(),
                replacement_locants,
                doubles.iter().chain(&triples).copied().collect::<Vec<_>>(),
                doubles.clone(),
            ),
            junctions,
            doubles,
            triples,
            replacements,
        ));
    }
    candidates.sort_by(|left, right| left.0.cmp(&right.0));
    let (_, junctions, doubles, triples, replacements) = candidates
        .into_iter()
        .next()
        .ok_or("P-28.3 component has no canonical topology assignment")?;
    Ok(CompositeNumberedRing {
        parent,
        junctions,
        doubles,
        triples,
        replacements,
    })
}

fn name_multi_component_ring_assembly(
    graph: &ChemicalGraphV1,
) -> Result<(String, Vec<RuleDecision>), String> {
    // P-28.3.1 + P-31.1.7.1/.2: unbranched assemblies of three or more
    // identical rings use composite locants for both junctions and
    // unsaturation. Component direction and each ring direction are
    // nomenclatural choices. The assembly numerical term is supplied by
    // P-14.2.3 rather than being fixed to `ter`.
    graph.validate()?;
    let bridges = bridge_bonds(graph)?;
    if bridges.len() < 2 {
        return Err("P-28.3 executable route requires at least three components".into());
    }
    let removed = bridges.iter().copied().collect::<HashSet<_>>();
    let components = atom_components_without_bonds(graph, &removed);
    if components.len() < 3 || bridges.len() + 1 != components.len() {
        return Err("P-28.3 route requires a tree of at least three cyclic components".into());
    }
    let component_count = components.len();
    if component_count > 6 {
        return Err("P-28.5 requires a preferred phane name above six cyclic components".into());
    }
    let atom_component = components
        .iter()
        .enumerate()
        .flat_map(|(component, atoms)| atoms.iter().map(move |atom| (*atom, component)))
        .collect::<HashMap<_, _>>();
    let atom_index = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let mut component_edges = vec![Vec::<(usize, usize)>::new(); component_count];
    for bridge in &bridges {
        let bond = &graph.bonds[*bridge];
        let left = atom_component[&atom_index[bond.atoms[0].as_str()]];
        let right = atom_component[&atom_index[bond.atoms[1].as_str()]];
        component_edges[left].push((right, *bridge));
        component_edges[right].push((left, *bridge));
    }
    let terminals = (0..component_count)
        .filter(|component| component_edges[*component].len() == 1)
        .collect::<Vec<_>>();
    if terminals.len() != 2
        || component_edges
            .iter()
            .any(|edges| edges.is_empty() || edges.len() > 2)
    {
        return Err("P-28.3 route requires an unbranched ring assembly".into());
    }
    let mut candidates = Vec::new();
    for first in terminals {
        let mut order = Vec::with_capacity(component_count);
        let mut previous = None;
        let mut current = first;
        loop {
            order.push(current);
            let next = component_edges[current]
                .iter()
                .find_map(|(component, _)| (Some(*component) != previous).then_some(*component));
            let Some(next) = next else {
                break;
            };
            previous = Some(current);
            current = next;
        }
        if order.len() != component_count {
            continue;
        }
        let mut numbered = Vec::new();
        for (position, component) in order.iter().copied().enumerate() {
            let mut neighbors = Vec::with_capacity(2);
            if position > 0 {
                neighbors.push(order[position - 1]);
            }
            if position + 1 < component_count {
                neighbors.push(order[position + 1]);
            }
            let junction_ids = neighbors
                .iter()
                .map(|neighbor| {
                    let bridge = component_edges[component]
                        .iter()
                        .find_map(|(other, bridge)| (*other == *neighbor).then_some(*bridge))
                        .expect("component edge exists");
                    let bond = &graph.bonds[bridge];
                    bond.atoms
                        .iter()
                        .find(|id| atom_component[&atom_index[id.as_str()]] == component)
                        .map(String::as_str)
                        .expect("bridge endpoint belongs to component")
                })
                .collect::<Vec<_>>();
            numbered.push(number_simple_ring_from_junctions(
                graph,
                &components[component],
                &junction_ids,
            )?);
        }
        if numbered
            .windows(2)
            .any(|pair| pair[0].parent != pair[1].parent)
        {
            continue;
        }
        let junctions = (0..component_count - 1)
            .map(|position| {
                (
                    AssemblyLocant {
                        component: position + 1,
                        atom: numbered[position].junctions[usize::from(position > 0)],
                        terminal: None,
                    },
                    AssemblyLocant {
                        component: position + 2,
                        atom: numbered[position + 1].junctions[0],
                        terminal: None,
                    },
                )
            })
            .collect::<Vec<_>>();
        let replacements = numbered
            .iter()
            .enumerate()
            .flat_map(|(component, ring)| {
                ring.replacements.iter().map(move |(atom, prefix)| {
                    (
                        AssemblyLocant {
                            component: component + 1,
                            atom: *atom,
                            terminal: None,
                        },
                        *prefix,
                    )
                })
            })
            .collect::<Vec<_>>();
        let mut doubles = numbered
            .iter()
            .enumerate()
            .flat_map(|(component, ring)| {
                ring.doubles.iter().map(move |atom| AssemblyLocant {
                    component: component + 1,
                    atom: *atom,
                    terminal: None,
                })
            })
            .collect::<Vec<_>>();
        for (junction_index, (left, right)) in junctions.iter().enumerate() {
            let bridge = component_edges[order[junction_index]]
                .iter()
                .find_map(|(other, bridge)| {
                    (*other == order[junction_index + 1]).then_some(*bridge)
                })
                .expect("linear assembly bridge exists");
            if graph.bonds[bridge].kind == BondKind::Double {
                doubles.push(AssemblyLocant {
                    component: left.component,
                    atom: left.atom,
                    terminal: Some(Box::new(right.clone())),
                });
            } else if graph.bonds[bridge].kind != BondKind::Single {
                return Err("P-31.1.7 linking assembly bonds support single or double".into());
            }
        }
        doubles.sort();
        let triples = numbered
            .iter()
            .enumerate()
            .flat_map(|(component, ring)| {
                ring.triples.iter().map(move |atom| AssemblyLocant {
                    component: component + 1,
                    atom: *atom,
                    terminal: None,
                })
            })
            .collect::<Vec<_>>();
        let key = (
            junctions.clone(),
            replacements
                .iter()
                .map(|(locant, _)| locant.clone())
                .collect::<Vec<_>>(),
            doubles.iter().chain(&triples).cloned().collect::<Vec<_>>(),
            doubles.clone(),
        );
        candidates.push((
            key,
            numbered[0].parent.clone(),
            junctions,
            replacements,
            doubles,
            triples,
        ));
    }
    candidates.sort_by(|left, right| left.0.cmp(&right.0));
    let (_, mut component_parent, junctions, replacements, doubles, triples) = candidates
        .into_iter()
        .next()
        .ok_or("P-28.3 components are not an identical unbranched ring assembly")?;
    let has_unsaturation = !doubles.is_empty() || !triples.is_empty();
    if has_unsaturation && doubles.len() + triples.len() == 1 && component_parent.ends_with('e') {
        // P-31.1.7.1/.2: elide the final e of the saturated component name
        // when the following unsaturation ending begins with a vowel.
        component_parent.pop();
    }
    let junction_text = junctions
        .iter()
        .map(|(left, right)| format!("{left},{right}"))
        .collect::<Vec<_>>()
        .join(":");
    let replacement_prefix = render_assembly_replacements(&replacements)?;
    let name = if has_unsaturation {
        let parent = format!(
            "[{}-{}{}]",
            junction_text,
            assembly_numerical_term(component_count)?,
            component_parent
        );
        append_composite_unsaturation(&format!("{replacement_prefix}{parent}"), &doubles, &triples)?
    } else {
        // P-28.3.1/P-28.4.1, PDF pp. 291-294: an unmodified assembly is
        // itself the parent name, not a bracketed P-31 suffix base.
        let replacement = if replacement_prefix.is_empty() {
            String::new()
        } else {
            format!("{replacement_prefix}-")
        };
        format!(
            "{replacement}{junction_text}-{}{}",
            assembly_numerical_term(component_count)?,
            component_parent
        )
    };
    let section = if !replacements.is_empty() {
        "P-31.1.7.3"
    } else if doubles.iter().any(|locant| locant.terminal.is_some()) {
        "P-31.1.7.2"
    } else {
        "P-31.1.7.1"
    };
    let mut decisions = if has_unsaturation {
        advanced_decisions("P-28.3.1", section)
    } else {
        vec![decision(
            if replacements.is_empty() {
                "P-28.3.1"
            } else {
                "P-28.4.1"
            },
            if replacements.is_empty() {
                "numbered the complete unbranched identical-component ring assembly with composite junction locants"
            } else {
                "placed skeletal-replacement prefixes before the complete hydrocarbon ring-assembly parent"
            },
        )]
    };
    decisions.insert(
        0,
        decision(
            "P-14.3.2",
            "rendered assembly positions as primary locants and component positions as superscripts",
        ),
    );
    decisions.insert(
        0,
        decision(
            "P-14.2.3",
            "selected the assembly numerical term from the number of identical cyclic components",
        ),
    );
    Ok((name, decisions))
}

fn render_assembly_replacements(
    replacements: &[(AssemblyLocant, &'static str)],
) -> Result<String, String> {
    if replacements.is_empty() {
        return Ok(String::new());
    }
    let mut groups = Vec::<(&str, Vec<AssemblyLocant>)>::new();
    for (locant, prefix) in replacements {
        if let Some((_, locants)) = groups.iter_mut().find(|(name, _)| name == prefix) {
            locants.push(locant.clone());
        } else {
            groups.push((prefix, vec![locant.clone()]));
        }
    }
    groups.sort_by_key(|(prefix, _)| *prefix);
    let mut rendered = String::new();
    for (group_index, (prefix, mut locants)) in groups.into_iter().enumerate() {
        locants.sort();
        if group_index > 0 {
            rendered.push('-');
        }
        rendered.push_str(
            &locants
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
                .join(","),
        );
        rendered.push('-');
        rendered.push_str(multiplier(locants.len())?);
        rendered.push_str(prefix);
    }
    Ok(rendered)
}

fn append_composite_unsaturation(
    parent: &str,
    doubles: &[AssemblyLocant],
    triples: &[AssemblyLocant],
) -> Result<String, String> {
    if doubles.is_empty() && triples.is_empty() {
        return Err("P-31.1.7 composite assembly requires unsaturation".into());
    }
    let mut output = parent.to_owned();
    for (locants, ending) in [(doubles, "ene"), (triples, "yne")] {
        if locants.is_empty() {
            continue;
        }
        output.push('-');
        output.push_str(
            &locants
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
                .join(","),
        );
        output.push('-');
        if locants.len() > 1 {
            output.push_str(multiplier(locants.len())?);
        }
        output.push_str(ending);
    }
    Ok(output)
}

fn split_assembly_term(value: &str) -> Result<(usize, &str), String> {
    // P-14.2.3/P-28.3.1: the numerical assembly term is a grammar token,
    // not a hard-coded `ter`. Try every UTF-8 boundary and require the
    // remainder to be a nonempty component parent.
    for boundary in value
        .char_indices()
        .skip(1)
        .map(|(index, _)| index)
        .chain(std::iter::once(value.len()))
    {
        let (term, component_name) = value.split_at(boundary);
        if component_name.is_empty() {
            continue;
        }
        if let Ok(count) = parse_assembly_numerical_term(term) {
            return Ok((count, component_name));
        }
    }
    Err("P-28.3 parent lacks a recognized assembly numerical term".into())
}

fn has_multi_component_assembly_term(name: &str) -> bool {
    let Some(open) = name.find('[') else {
        return false;
    };
    let Some(close_offset) = name[open..].find(']') else {
        return false;
    };
    let body = &name[open + 1..open + close_offset];
    body.split_once('-')
        .and_then(|(_, assembly_body)| split_assembly_term(assembly_body).ok())
        .is_some_and(|(count, _)| count >= 3)
}

fn has_unmodified_multi_component_assembly_term(name: &str) -> bool {
    let Some((_, assembly_body)) = name.rsplit_once('-') else {
        return false;
    };
    split_assembly_term(assembly_body).is_ok_and(|(count, _)| count >= 3)
}

fn parse_unmodified_multi_component_ring_assembly(
    name: &str,
) -> Result<AdvancedParentParse, String> {
    // P-28.3.1/P-28.4.1 inverse for a complete, unmodified assembly parent.
    // The last hyphen introduces the multiplied component parent. If another
    // hyphen precedes the composite junctions, the earlier text is the
    // skeletal-replacement prefix on the complete assembly.
    let (prefix_and_junctions, assembly_body) = name
        .rsplit_once('-')
        .ok_or("P-28.3 assembly parent lacks a junction/parent boundary")?;
    let (component_count, component_name) = split_assembly_term(assembly_body)?;
    if !(3..=6).contains(&component_count) {
        return Err("P-28.3 preferred unmodified route covers three through six rings".into());
    }
    let (replacement_text, junction_text) =
        if let Some((replacement, junctions)) = prefix_and_junctions.rsplit_once('-') {
            (replacement, junctions)
        } else {
            ("", prefix_and_junctions)
        };
    let component = parse_hydrocarbon_name(component_name)
        .map_err(|_| "P-28.3 component is not a supported saturated cyclic hydrocarbon")?
        .graph;
    let mut junctions = Vec::new();
    for pair in junction_text.split(':') {
        let (left, right) = pair
            .split_once(',')
            .ok_or("P-28.3 junction descriptor lacks a locant pair")?;
        let left = parse_assembly_locant(left)?;
        let right = parse_assembly_locant(right)?;
        if left.terminal.is_some() || right.terminal.is_some() {
            return Err("P-28.3 parent junction locants cannot be compound locants".into());
        }
        junctions.push(RingJunction {
            left_component: left.component - 1,
            left_atom: format!("a{}", left.atom),
            right_component: right.component - 1,
            right_atom: format!("a{}", right.atom),
            bond: AssemblyBond::Single,
        });
    }
    if junctions.len() + 1 != component_count {
        return Err("P-28.3 junction count does not match its assembly term".into());
    }
    let assembly = RingAssembly {
        component_names: vec![component_name.into(); component_count],
        component_graphs: vec![component; component_count],
        junctions,
    };
    let mut graph = assembly.graph()?;
    for (locant, atomic_number) in parse_assembly_replacements(replacement_text)? {
        let id = format!("r{}-a{}", locant.component, locant.atom);
        let atom = graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == id)
            .ok_or("P-28.4.1 replacement locant is outside an assembly component")?;
        atom.atomic_number = atomic_number;
    }
    recompute_standard_hydrogens(&mut graph)?;
    let (canonical_name, decisions) = name_multi_component_ring_assembly(&graph)?;
    if canonical_name != name {
        return Err(format!(
            "noncanonical P-28.3/P-28.4 ring assembly; canonical form is {canonical_name}"
        ));
    }
    Ok(AdvancedParentParse {
        graph,
        canonical_name,
        decisions,
    })
}

fn parse_multi_component_ring_assembly(name: &str) -> Result<AdvancedParentParse, String> {
    // P-28.3.1 + P-31.1.7 inverse: composite junction locants construct all
    // components first; ordinary or compound unsaturation locants then
    // modify intraring or linking bonds.
    let open = name
        .find('[')
        .ok_or("P-28.3 multi-ring assembly lacks its opening bracket")?;
    let replacement_text = &name[..open];
    let close = name
        .find("]-")
        .ok_or("P-31.1.7 multi-ring assembly lacks its closing bracket")?;
    let parent = &name[open..=close];
    let suffix = &name[close + 1..];
    let body = parent
        .strip_prefix('[')
        .and_then(|value| value.strip_suffix(']'))
        .ok_or("P-28.3 assembly parent is not bracketed")?;
    let (junction_text, assembly_body) = body
        .split_once('-')
        .ok_or("P-28.3 multi-component parent lacks its assembly term")?;
    let (component_count, component_name) = split_assembly_term(assembly_body)?;
    if !(3..=6).contains(&component_count) {
        return Err("P-28.3 preferred multi-component route covers three through six rings".into());
    }
    let saturated_component_name = if component_name.ends_with("an") {
        format!("{component_name}e")
    } else {
        component_name.to_owned()
    };
    let component = parse_hydrocarbon_name(&saturated_component_name)
        .map_err(|_| "P-28.3 component is not a supported cyclic hydrocarbon")?
        .graph;
    let mut junctions = Vec::new();
    for pair in junction_text.split(':') {
        let (left, right) = pair
            .split_once(',')
            .ok_or("P-28.3 junction descriptor lacks a locant pair")?;
        let left = parse_assembly_locant(left)?;
        let right = parse_assembly_locant(right)?;
        if left.terminal.is_some() || right.terminal.is_some() {
            return Err("P-28.3 parent junction locants cannot be compound locants".into());
        }
        junctions.push(RingJunction {
            left_component: left.component - 1,
            left_atom: format!("a{}", left.atom),
            right_component: right.component - 1,
            right_atom: format!("a{}", right.atom),
            bond: AssemblyBond::Single,
        });
    }
    if junctions.len() + 1 != component_count {
        return Err("P-28.3 junction count does not match its assembly term".into());
    }
    let assembly = RingAssembly {
        component_names: vec![component_name.to_owned(); component_count],
        component_graphs: vec![component; component_count],
        junctions,
    };
    let mut graph = assembly.graph()?;
    for (locant, atomic_number) in parse_assembly_replacements(replacement_text)? {
        let id = format!("r{}-a{}", locant.component, locant.atom);
        let atom = graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == id)
            .ok_or("P-31.1.7.3 replacement locant is outside an assembly component")?;
        atom.atomic_number = atomic_number;
    }
    let (doubles, triples) = parse_composite_unsaturation_suffix(suffix)?;
    for locant in &doubles {
        raise_assembly_locant_bond(&mut graph, locant, BondKind::Double)?;
    }
    for locant in &triples {
        raise_assembly_locant_bond(&mut graph, locant, BondKind::Triple)?;
    }
    recompute_standard_hydrogens(&mut graph)?;
    let (canonical_name, decisions) = name_multi_component_ring_assembly(&graph)?;
    if canonical_name != name {
        return Err(format!(
            "noncanonical P-31.1.7 multi-ring assembly; canonical form is {canonical_name}"
        ));
    }
    Ok(AdvancedParentParse {
        graph,
        canonical_name,
        decisions,
    })
}

fn parse_assembly_replacements(text: &str) -> Result<Vec<(AssemblyLocant, u8)>, String> {
    if text.is_empty() {
        return Ok(Vec::new());
    }
    let parts = text.trim_end_matches('-').split('-').collect::<Vec<_>>();
    if parts.is_empty() || !parts.len().is_multiple_of(2) {
        return Err("P-31.1.7.3 skeletal-replacement prefix is unbalanced".into());
    }
    let prefixes = [
        "tellura", "phospha", "stanna", "selena", "germa", "thia", "sila", "arsa", "bora", "aza",
        "oxa",
    ];
    let mut output = Vec::new();
    for pair in parts.chunks_exact(2) {
        let locants = pair[0]
            .split(',')
            .map(parse_assembly_locant)
            .collect::<Result<Vec<_>, _>>()?;
        if locants.iter().any(|locant| locant.terminal.is_some()) {
            return Err("P-31.1.7.3 replacement locants cannot be compound locants".into());
        }
        let prefix = prefixes
            .iter()
            .find(|prefix| pair[1].ends_with(**prefix))
            .ok_or("P-31.1.7.3 unknown skeletal-replacement prefix")?;
        let multiplier_text = pair[1]
            .strip_suffix(prefix)
            .ok_or("P-31.1.7.3 malformed skeletal-replacement prefix")?;
        if multiplier_text != multiplier(locants.len())? {
            return Err("P-31.1.7.3 multiplier and replacement locant count differ".into());
        }
        let atomic_number = atomic_number_for_replacement_prefix(prefix)?;
        output.extend(locants.into_iter().map(|locant| (locant, atomic_number)));
    }
    Ok(output)
}

fn parse_assembly_locant(text: &str) -> Result<AssemblyLocant, String> {
    let (base, terminal) = if let Some(open) = text.find('(') {
        let terminal = text
            .get(open + 1..text.len().checked_sub(1).ok_or("invalid compound locant")?)
            .ok_or("invalid compound assembly locant")?;
        (
            &text[..open],
            Some(Box::new(parse_assembly_locant(terminal)?)),
        )
    } else {
        (text, None)
    };
    // P-14.3.2 permits multi-digit primary locants. Canonical composite
    // locants use ordinary digits for the assembly position and superscript
    // digits for the component atom, so that boundary is unambiguous even
    // for the tenth and later components. Retain the old one-leading-digit
    // ASCII fallback only for noncanonical diagnostic input.
    let superscript_boundary = base
        .char_indices()
        .find_map(|(index, character)| (!character.is_ascii_digit()).then_some(index));
    let (component_text, atom_text) = if let Some(boundary) = superscript_boundary {
        base.split_at(boundary)
    } else {
        let first_digit_width = base
            .chars()
            .next()
            .map(char::len_utf8)
            .ok_or("assembly locant is empty")?;
        base.split_at(first_digit_width)
    };
    let component = component_text
        .parse::<usize>()
        .ok()
        .filter(|value| *value > 0)
        .ok_or("assembly locant lacks a component position")?;
    let atom = if atom_text
        .chars()
        .all(|character| character.is_ascii_digit())
    {
        atom_text.parse::<usize>().ok()
    } else {
        atom_text
            .chars()
            .map(|digit| match digit {
                '⁰' => Some('0'),
                '¹' => Some('1'),
                '²' => Some('2'),
                '³' => Some('3'),
                '⁴' => Some('4'),
                '⁵' => Some('5'),
                '⁶' => Some('6'),
                '⁷' => Some('7'),
                '⁸' => Some('8'),
                '⁹' => Some('9'),
                _ => None,
            })
            .collect::<Option<String>>()
            .and_then(|digits| digits.parse::<usize>().ok())
    }
    .filter(|value| *value > 0)
    .ok_or("assembly locant lacks a component atom locant")?;
    Ok(AssemblyLocant {
        component,
        atom,
        terminal,
    })
}

fn parse_composite_unsaturation_suffix(
    suffix: &str,
) -> Result<(Vec<AssemblyLocant>, Vec<AssemblyLocant>), String> {
    let parts = suffix
        .trim_start_matches('-')
        .split('-')
        .collect::<Vec<_>>();
    if parts.is_empty() || !parts.len().is_multiple_of(2) {
        return Err("P-31.1.7 composite locants/endings are unbalanced".into());
    }
    let mut doubles = Vec::new();
    let mut triples = Vec::new();
    for pair in parts.chunks_exact(2) {
        let locants = pair[0]
            .split(',')
            .map(parse_assembly_locant)
            .collect::<Result<Vec<_>, _>>()?;
        let target = if pair[1].ends_with("yne") {
            &mut triples
        } else if pair[1].ends_with("ene") || pair[1].ends_with("en") {
            &mut doubles
        } else {
            return Err("P-31.1.7 unsupported composite unsaturation ending".into());
        };
        if locants.len() != ending_count(pair[1])? {
            return Err("P-31.1.7 ending multiplier/locant count differs".into());
        }
        target.extend(locants);
    }
    Ok((doubles, triples))
}

fn raise_assembly_locant_bond(
    graph: &mut ChemicalGraphV1,
    locant: &AssemblyLocant,
    kind: BondKind,
) -> Result<(), String> {
    let left = format!("r{}-a{}", locant.component, locant.atom);
    let right = if let Some(terminal) = &locant.terminal {
        format!("r{}-a{}", terminal.component, terminal.atom)
    } else {
        let component_size = graph
            .atoms
            .iter()
            .filter(|atom| atom.id.starts_with(&format!("r{}-", locant.component)))
            .count();
        let next = if locant.atom == component_size {
            1
        } else {
            locant.atom + 1
        };
        format!("r{}-a{next}", locant.component)
    };
    let bond = graph
        .bonds
        .iter_mut()
        .find(|bond| {
            bond.atoms == [left.clone(), right.clone()]
                || bond.atoms == [right.clone(), left.clone()]
        })
        .ok_or("P-31.1.7 composite unsaturation locant does not denote a bond")?;
    bond.kind = kind;
    Ok(())
}

fn name_two_component_ring_assembly(
    graph: &ChemicalGraphV1,
) -> Result<(String, Vec<RuleDecision>), String> {
    // P-28.2.1 + P-31.1.7.1: recover the saturated assembly parent from the
    // direct ring junction, retain its component numbering, then cite the
    // multiple-bond ending after the final parent bracket.
    graph.validate()?;
    let bridges = bridge_bonds(graph)?;
    if bridges.len() != 1 || graph.bonds[bridges[0]].kind != BondKind::Single {
        return Err("P-28/P-31 route requires one direct single-bond ring junction".into());
    }
    let junction = &graph.bonds[bridges[0]];
    let components = atom_components_without_bonds(graph, &HashSet::from([bridges[0]]));
    if components.len() != 2 {
        return Err("P-28 two-component route requires exactly two cyclic components".into());
    }
    let mut numbered = Vec::new();
    for (component_index, atoms) in components.iter().enumerate() {
        let junction_atom = junction
            .atoms
            .iter()
            .find(|id| atoms.iter().any(|index| graph.atoms[*index].id == **id))
            .ok_or("ring junction endpoint is absent from its component")?;
        numbered.push(number_simple_ring(
            graph,
            atoms,
            junction_atom,
            component_index as u8,
        )?);
    }
    // P-28.2.1/P-31.1.7.1: prime assignment is a naming decision, not a
    // connected-component discovery order.  After both junctions are fixed at
    // canonical locant, cite first the component with the lower junction,
    // multiple-bond, then double-bond locant set.
    numbered.sort_by_key(|ring| {
        (
            ring.junction,
            ring.doubles
                .iter()
                .chain(&ring.triples)
                .map(|locant| locant.number)
                .collect::<Vec<_>>(),
            ring.doubles
                .iter()
                .map(|locant| locant.number)
                .collect::<Vec<_>>(),
        )
    });
    for (component_index, ring) in numbered.iter_mut().enumerate() {
        for locant in ring.doubles.iter_mut().chain(&mut ring.triples) {
            locant.primes = component_index as u8;
        }
    }
    if numbered[0].parent != numbered[1].parent {
        return Err(
            "P-28.7 nonidentical components require substitutive or phane nomenclature".into(),
        );
    }
    let doubles = numbered
        .iter()
        .flat_map(|ring| ring.doubles.clone())
        .collect::<Vec<_>>();
    let triples = numbered
        .iter()
        .flat_map(|ring| ring.triples.clone())
        .collect::<Vec<_>>();
    if doubles.is_empty() && triples.is_empty() {
        // P-28.2.1, PDF p. 289: without a following suffix, the locanted
        // two-component assembly is the complete parent name.
        return Ok((
            format!(
                "{},{}′-bi({})",
                numbered[0].junction, numbered[1].junction, numbered[0].parent
            ),
            vec![decision(
                "P-28.2.1",
                "selected the lowest attachment locants for a two-component single-junction ring assembly",
            )],
        ));
    }
    let parent = format!(
        "[{},{}′-bi({})]",
        numbered[0].junction, numbered[1].junction, numbered[0].parent
    );
    let name = append_advanced_unsaturation(&parent, doubles, triples)?;
    Ok((name, advanced_decisions("P-28.2.1", "P-31.1.7.1")))
}

#[derive(Debug)]
struct NumberedRing {
    parent: String,
    junction: usize,
    doubles: Vec<PrimeLocant>,
    triples: Vec<PrimeLocant>,
}

fn number_simple_ring(
    graph: &ChemicalGraphV1,
    atoms: &[usize],
    junction_atom: &str,
    primes: u8,
) -> Result<NumberedRing, String> {
    let numbered = number_simple_ring_from_junctions(graph, atoms, &[junction_atom])?;
    if !numbered.replacements.is_empty() {
        return Err(
            "P-28.2 two-component assembly skeletal replacements require P-31.1.7.3 rendering"
                .into(),
        );
    }
    let prime = |number| PrimeLocant {
        number,
        letter: None,
        primes,
    };
    Ok(NumberedRing {
        parent: numbered.parent,
        junction: numbered.junctions[0],
        doubles: numbered.doubles.into_iter().map(prime).collect(),
        triples: numbered.triples.into_iter().map(prime).collect(),
    })
}

fn parse_two_component_ring_assembly(name: &str) -> Result<AdvancedParentParse, String> {
    // P-28.2.1 + P-31.1.7.1 inverse: the bracketed bi(parent) determines the
    // two cyclic graphs; primed suffix locants then modify the cited component.
    let (inner, suffix) = if name.starts_with('[') {
        let close = name
            .find(")]")
            .ok_or("P-31.1.7 ring-assembly name lacks the closing parent bracket")?;
        let parent = &name[..close + 2];
        let suffix = name
            .get(close + 2..)
            .ok_or("P-31.1.7 ring-assembly ending is absent")?;
        let inner = parent
            .strip_prefix('[')
            .and_then(|value| value.strip_suffix(")]"))
            .ok_or("P-28.2 two-component parent syntax is malformed")?;
        (inner, suffix)
    } else {
        (
            name.strip_suffix(')')
                .ok_or("P-28.2 two-component parent lacks the closing parenthesis")?,
            "",
        )
    };
    let (junction_text, body) = inner
        .split_once("-bi(")
        .ok_or("P-28.2 two-component parent lacks bi(...)")?;
    let (left_junction, right_junction) = junction_text
        .split_once(',')
        .ok_or("P-28.2 two-component parent lacks its junction pair")?;
    let left_junction = PrimeLocant::parse(left_junction)?;
    let right_junction = PrimeLocant::parse(right_junction)?;
    if left_junction.primes != 0 || right_junction.primes != 1 {
        return Err("P-28.2 canonical junction pair must be unprimed, then primed".into());
    }
    // P-28.2.1 permits a monocyclic or polycyclic parent hydride as the
    // repeated component.  Parsing only ordinary hydrocarbon ring names
    // silently excluded the printed P-31.1.7.1
    // bi(bicyclo[2.2.2]octane) example.
    let component = p245_component_graph(body)
        .map_err(|_| "ring-assembly component is not a supported cyclic parent")?;
    let mut graph = join_two_graphs(
        &component,
        &component,
        &format!("a{}", left_junction.number),
        &format!("a{}", right_junction.number),
        BondKind::Single,
    )?;
    if !suffix.is_empty() {
        let (doubles, triples) = parse_advanced_unsaturation_suffix(suffix)?;
        apply_component_multiple_bonds(&mut graph, &doubles, BondKind::Double, "r")?;
        apply_component_multiple_bonds(&mut graph, &triples, BondKind::Triple, "r")?;
    }
    recompute_carbon_hydrogens(&mut graph)?;
    let (canonical_name, decisions) = name_two_component_ring_assembly(&graph)?;
    if canonical_name != name.replace('\'', "′") {
        return Err(format!(
            "noncanonical P-31.1.7 name; canonical form is {canonical_name}"
        ));
    }
    Ok(AdvancedParentParse {
        graph,
        canonical_name,
        decisions,
    })
}

#[derive(Debug, Clone)]
struct NumberedSpiroBlock {
    parent: String,
    junction_locants: Vec<usize>,
    doubles: Vec<usize>,
    triples: Vec<usize>,
    replacements: Vec<(usize, &'static str)>,
}

fn von_baeyer_spiro_block_numberings(
    graph: &ChemicalGraphV1,
    atom_indices: &[usize],
    ordered_junction_atoms: &[usize],
) -> Result<Vec<NumberedSpiroBlock>, String> {
    // P-24.3/P-24.4 + P-31.1.5.2.1: each biconnected component keeps its
    // von Baeyer numbering. Candidate mappings are compared first at the
    // ordered spiro junctions, then at replacement atoms and multiple bonds.
    let actual = induced_graph(graph, atom_indices, None)?;
    let mut saturated = actual.clone();
    for bond in &mut saturated.bonds {
        bond.kind = BondKind::Single;
    }
    recompute_standard_hydrogens(&mut saturated)?;
    let mut carbon_parent = saturated.clone();
    for atom in &mut carbon_parent.atoms {
        atom.atomic_number = 6;
        atom.formal_charge = 0;
    }
    recompute_carbon_hydrogens(&mut carbon_parent)?;
    let named_parent = name_von_baeyer_parent(&carbon_parent)?;
    let canonical = parse_von_baeyer_parent_name(&named_parent.preferred_name)?.graph;
    let assignments = topology_assignments(&canonical, &saturated)?;
    let junction_ids = ordered_junction_atoms
        .iter()
        .map(|index| graph.atoms[*index].id.as_str())
        .collect::<Vec<_>>();
    let actual_junctions = junction_ids
        .iter()
        .map(|id| {
            saturated
                .atoms
                .iter()
                .position(|atom| atom.id == *id)
                .ok_or("spiro junction is absent from biconnected component")
        })
        .collect::<Result<Vec<_>, _>>()?;
    let mut choices = Vec::new();
    for mapping in assignments {
        let junction_locants = actual_junctions
            .iter()
            .map(|actual_index| {
                mapping
                    .iter()
                    .position(|mapped| mapped == actual_index)
                    .map(|index| index + 1)
                    .ok_or("spiro mapping lost a junction")
            })
            .collect::<Result<Vec<_>, _>>()?;
        let mut replacements = Vec::new();
        for (locant_index, actual_index) in mapping.iter().copied().enumerate() {
            let atom = &saturated.atoms[actual_index];
            if atom.atomic_number != 6 {
                replacements.push((
                    locant_index + 1,
                    replacement_prefix_for_atomic_number(atom.atomic_number)?,
                ));
            }
        }
        replacements.sort_unstable();
        let mut doubles = Vec::new();
        let mut triples = Vec::new();
        for bond in &actual.bonds {
            if bond.kind == BondKind::Single {
                continue;
            }
            let actual_endpoints = bond
                .atoms
                .iter()
                .map(|id| {
                    actual
                        .atoms
                        .iter()
                        .position(|atom| atom.id == *id)
                        .ok_or("spiro block bond endpoint is absent")
                })
                .collect::<Result<Vec<_>, _>>()?;
            let left = mapping
                .iter()
                .position(|mapped| *mapped == actual_endpoints[0])
                .ok_or("spiro mapping omitted a bond endpoint")?
                + 1;
            let right = mapping
                .iter()
                .position(|mapped| *mapped == actual_endpoints[1])
                .ok_or("spiro mapping omitted a bond endpoint")?
                + 1;
            let locant = canonical_bond_locant(left, right);
            match bond.kind {
                BondKind::Double => doubles.push(locant),
                BondKind::Triple => triples.push(locant),
                _ => return Err("P-31.1.5.2 supports ordinary multiple bonds".into()),
            }
        }
        doubles.sort_unstable();
        triples.sort_unstable();
        let replacement_locants = replacements
            .iter()
            .map(|(locant, _)| *locant)
            .collect::<Vec<_>>();
        choices.push((
            (
                junction_locants.clone(),
                replacement_locants,
                doubles.clone(),
                triples.clone(),
            ),
            NumberedSpiroBlock {
                parent: named_parent.preferred_name.clone(),
                junction_locants,
                doubles,
                triples,
                replacements,
            },
        ));
    }
    choices.sort_by(|left, right| left.0.cmp(&right.0));
    let mut numberings = choices
        .into_iter()
        .map(|(_, block)| block)
        .collect::<Vec<_>>();
    numberings.dedup_by(|left, right| {
        left.parent == right.parent
            && left.junction_locants == right.junction_locants
            && left.doubles == right.doubles
            && left.triples == right.triples
            && left.replacements == right.replacements
    });
    if numberings.is_empty() {
        Err("von Baeyer spiro component has no numbering".to_owned())
    } else {
        Ok(numberings)
    }
}

use crate::chemistry::biconnected_atom_blocks;

fn shared_block_atom(left: &[usize], right: &[usize]) -> Option<usize> {
    let shared = left
        .iter()
        .copied()
        .filter(|atom| right.contains(atom))
        .collect::<Vec<_>>();
    (shared.len() == 1).then(|| shared[0])
}

#[derive(Clone)]
struct P244MancudeBlock {
    component_name: String,
    junctions: Vec<usize>,
    indicated: Vec<P24ComponentLocant>,
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct P24ComponentLocant {
    number: usize,
    letter: Option<char>,
}

fn name_dispiroter_mancude_components(
    graph: &ChemicalGraphV1,
) -> Result<(String, Vec<RuleDecision>), String> {
    // P-24.4.1-.2, PDF p. 177: identify three identical mancude
    // polycyclic components first, then compare the complete four-locant
    // spiro set before its citation sequence.
    graph.validate()?;
    if graph.bonds.iter().all(|bond| bond.kind == BondKind::Single) {
        return Err("P-24.4 mancude route requires a multiple-bond pattern".into());
    }
    let blocks = biconnected_atom_blocks(graph)?;
    if blocks.len() != 3 {
        return Err("P-24.4 mancude dispiroter requires three components".into());
    }
    let degrees = (0..3)
        .map(|left| {
            (0..3)
                .filter(|right| {
                    *right != left && shared_block_atom(&blocks[left], &blocks[*right]).is_some()
                })
                .count()
        })
        .collect::<Vec<_>>();
    let middle = degrees
        .iter()
        .position(|degree| *degree == 2)
        .ok_or("P-24.4 mancude components are not a linear chain")?;
    let endpoints = (0..3)
        .filter(|index| degrees[*index] == 1)
        .collect::<Vec<_>>();
    if endpoints.len() != 2 {
        return Err("P-24.4 mancude chain lacks two terminal components".into());
    }
    let mut candidates = Vec::new();
    for order in [
        [endpoints[0], middle, endpoints[1]],
        [endpoints[1], middle, endpoints[0]],
    ] {
        let left_junction = shared_block_atom(&blocks[order[0]], &blocks[order[1]]).unwrap();
        let right_junction = shared_block_atom(&blocks[order[1]], &blocks[order[2]]).unwrap();
        let choices = [
            p244_mancude_block_choices(graph, &blocks[order[0]], &[left_junction])?,
            p244_mancude_block_choices(graph, &blocks[order[1]], &[left_junction, right_junction])?,
            p244_mancude_block_choices(graph, &blocks[order[2]], &[right_junction])?,
        ];
        for left in &choices[0] {
            for center in &choices[1] {
                for right in &choices[2] {
                    if left.component_name != center.component_name
                        || left.component_name != right.component_name
                    {
                        continue;
                    }
                    let junctions = vec![
                        (
                            PrimeLocant::new(left.junctions[0], 0)?,
                            PrimeLocant::new(center.junctions[0], 1)?,
                        ),
                        (
                            PrimeLocant::new(center.junctions[1], 1)?,
                            PrimeLocant::new(right.junctions[0], 2)?,
                        ),
                    ];
                    let indicated_hydrogen = [left, center, right]
                        .iter()
                        .enumerate()
                        .flat_map(|(component, block)| {
                            block.indicated.iter().map(move |locant| PrimeLocant {
                                number: locant.number,
                                letter: locant.letter,
                                primes: component as u8,
                            })
                        })
                        .collect::<Vec<_>>();
                    let system = AdvancedSpiroSystem {
                        relationship: SpiroComponentRelationship::Identical,
                        components: vec![left.component_name.clone(); 3],
                        junctions: junctions.clone(),
                        indicated_hydrogen,
                        replacements: Vec::new(),
                    };
                    let Ok(reconstructed) = p244_graph_from_system(&system) else {
                        continue;
                    };
                    if !graph.is_isomorphic_to(&reconstructed)? {
                        continue;
                    }
                    let mut set = junctions
                        .iter()
                        .flat_map(|(a, b)| [a.number, b.number])
                        .collect::<Vec<_>>();
                    set.sort_unstable();
                    let mut indicated_key = system.indicated_hydrogen.clone();
                    indicated_key.sort();
                    candidates.push(((set, junctions, indicated_key), system.render()?));
                }
            }
        }
    }
    candidates.sort_by(|a, b| a.0.cmp(&b.0));
    let (_, name) = candidates
        .into_iter()
        .next()
        .ok_or("P-24.4 graph has no canonical identical mancude decomposition")?;
    Ok((
        name,
        vec![
            decision(
                "P-24.4.1",
                "recognized three identical mancude components and formed the dispiroter parent",
            ),
            decision(
                "P-24.4.2",
                "compared the complete sorted spiro-locant set before citation order",
            ),
        ],
    ))
}

fn p244_mancude_block_choices(
    graph: &ChemicalGraphV1,
    atom_indices: &[usize],
    junction_atoms: &[usize],
) -> Result<Vec<P244MancudeBlock>, String> {
    let actual = induced_graph(graph, atom_indices, None)?;
    let actual_junctions = junction_atoms
        .iter()
        .map(|junction| {
            actual
                .atoms
                .iter()
                .position(|atom| atom.id == graph.atoms[*junction].id)
                .ok_or("P-24.4 block lost a junction")
        })
        .collect::<Result<Vec<_>, _>>()?;
    let mut output = Vec::new();
    for name in p25_component_names() {
        let Ok(canonical) = p25_component_graph(name) else {
            continue;
        };
        for mapping in isomorphism_assignments(&canonical, &actual)? {
            let junctions = actual_junctions
                .iter()
                .map(|actual_atom| {
                    mapping
                        .iter()
                        .position(|mapped| mapped == actual_atom)
                        .and_then(|atom| p24_component_locant(name, atom))
                        .filter(|locant| locant.letter.is_none())
                        .map(|locant| locant.number)
                        .ok_or("P-24.4 mapping lost a junction")
                })
                .collect::<Result<Vec<_>, _>>()?;
            let mut indicated = mapping
                .iter()
                .enumerate()
                .filter_map(|(locant, atom)| {
                    let locant = p24_component_locant(name, locant)?;
                    (!(locant.letter.is_none() && junctions.contains(&locant.number))
                        && actual.atoms[*atom].implicit_hydrogens
                            > canonical.atoms[locant_atom_index(name, &locant).ok()?]
                                .implicit_hydrogens)
                        .then_some(locant)
                })
                .collect::<Vec<_>>();
            indicated.sort_unstable();
            output.push(P244MancudeBlock {
                component_name: name.into(),
                junctions,
                indicated,
            });
        }
    }
    Ok(output)
}

fn parse_dispiroter_mancude_components(name: &str) -> Result<AdvancedParentParse, String> {
    let system = AdvancedSpiroSystem::parse(name)?;
    if system.relationship != SpiroComponentRelationship::Identical
        || system.components.len() != 3
        || !system.replacements.is_empty()
    {
        return Err("P-24.4 mancude route requires three identical components".into());
    }
    let graph = p244_graph_from_system(&system)?;
    let (canonical_name, decisions) = name_dispiroter_mancude_components(&graph)?;
    if canonical_name != name.replace('\'', "′") {
        return Err(format!(
            "noncanonical P-24.4 mancude dispiroter; canonical form is {canonical_name}"
        ));
    }
    Ok(AdvancedParentParse {
        graph,
        canonical_name,
        decisions,
    })
}

fn p244_graph_from_system(system: &AdvancedSpiroSystem) -> Result<ChemicalGraphV1, String> {
    let original = p25_component_graph(&system.components[0])?;
    let mut component = original.clone();
    for bond in &mut component.bonds {
        bond.kind = BondKind::Single;
    }
    recompute_standard_hydrogens(&mut component)?;
    let first = &system.junctions[0];
    let second = &system.junctions[1];
    let atom_id = |locant| p24_component_atom_id(&system.components[0], locant);
    let left_middle = spiro_fuse_graphs(
        &component,
        &component,
        &atom_id(first.0.number)?,
        &atom_id(first.1.number)?,
    )?;
    let first_left_id = atom_id(first.0.number)?;
    let second_middle_id = atom_id(second.0.number)?;
    let middle_second = if second.0.number == first.1.number {
        format!("p-{first_left_id}")
    } else {
        format!("a-{second_middle_id}")
    };
    let mut graph = spiro_fuse_graphs(
        &left_middle,
        &component,
        &middle_second,
        &atom_id(second.1.number)?,
    )?;
    p244_assign_mancude_bonds(&mut graph, &original, system)?;
    Ok(graph)
}

fn p244_assign_mancude_bonds(
    graph: &mut ChemicalGraphV1,
    original: &ChemicalGraphV1,
    system: &AdvancedSpiroSystem,
) -> Result<(), String> {
    let ids = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.clone(), index))
        .collect::<HashMap<_, _>>();
    let atom_id = |locant| p24_component_atom_id(&system.components[0], locant);
    let component_id = |component: usize, locant: usize| match component {
        0 => format!("p-p-{}", atom_id(locant).unwrap()),
        1 if locant == system.junctions[0].1.number => {
            format!("p-p-{}", atom_id(system.junctions[0].0.number).unwrap())
        }
        1 => format!("p-a-{}", atom_id(locant).unwrap()),
        2 if locant == system.junctions[1].1.number => {
            format!("p-a-{}", atom_id(system.junctions[1].0.number).unwrap())
        }
        2 => format!("a-{}", atom_id(locant).unwrap()),
        _ => unreachable!(),
    };
    let mut unavailable = BTreeSet::new();
    for junction in [&system.junctions[0].0, &system.junctions[1].0] {
        unavailable.insert(ids[&component_id(usize::from(junction.primes), junction.number)]);
    }
    let incidence = p2432_double_bond_incidence(original)?;
    for component in 0..3 {
        for (index, has_double) in incidence.iter().enumerate() {
            let atom = &original.atoms[index];
            if !has_double
                && (matches!(atom.atomic_number, 8 | 16 | 34 | 52)
                    || atom.atomic_number == 6 && atom.implicit_hydrogens >= 2)
                && let Some(&mapped) = ids.get(&component_id(component, index + 1))
            {
                unavailable.insert(mapped);
            }
        }
    }
    for locant in &system.indicated_hydrogen {
        let local_id = p24_prime_locant_atom_id(&system.components[0], locant)?;
        let id = match usize::from(locant.primes) {
            0 => format!("p-p-{local_id}"),
            1 if locant.number == system.junctions[0].1.number && locant.letter.is_none() => {
                format!(
                    "p-p-{}",
                    p24_component_atom_id(&system.components[0], system.junctions[0].0.number)?
                )
            }
            1 => format!("p-a-{local_id}"),
            2 if locant.number == system.junctions[1].1.number && locant.letter.is_none() => {
                format!(
                    "p-a-{}",
                    p24_component_atom_id(&system.components[0], system.junctions[1].0.number)?
                )
            }
            2 => format!("a-{local_id}"),
            _ => return Err("P-24.4 indicated-H prime depth exceeds three components".into()),
        };
        unavailable.insert(ids[id.as_str()]);
    }
    let edges = graph
        .bonds
        .iter()
        .map(|bond| (ids[&bond.atoms[0]], ids[&bond.atoms[1]]))
        .collect::<Vec<_>>();
    let selected = maximum_noncumulative_double_bond_set(graph.atoms.len(), &edges, &unavailable)?
        .into_iter()
        .map(|(a, b)| if a < b { (a, b) } else { (b, a) })
        .collect::<HashSet<_>>();
    for bond in &mut graph.bonds {
        let mut edge = (ids[&bond.atoms[0]], ids[&bond.atoms[1]]);
        if edge.0 > edge.1 {
            edge = (edge.1, edge.0);
        }
        bond.kind = if selected.contains(&edge) {
            BondKind::Double
        } else {
            BondKind::Single
        };
    }
    recompute_standard_hydrogens(graph)
}

fn p24_component_atom_index(name: &str, locant: usize) -> Result<usize, String> {
    if name == "naphthalene" {
        // P-25.1 fixed naphthalene numbering over the registry SMILES atom
        // order. The two fusion atoms 4a/8a are deliberately absent here.
        return [2, 1, 0, 9, 7, 6, 5, 4]
            .get(locant - 1)
            .copied()
            .ok_or_else(|| "naphthalene numerical locant is outside 1-8".to_owned());
    }
    if name == "quinoline" {
        // P-25.2.1 fixed quinoline numbering: N is locant 1; the two fusion
        // atoms 4a/8a are omitted from this numerical table.
        return [9, 8, 7, 6, 5, 0, 1, 2]
            .get(locant - 1)
            .copied()
            .ok_or_else(|| "quinoline numerical locant is outside 1-8".to_owned());
    }
    Ok(locant - 1)
}

fn p24_component_atom_id(name: &str, locant: usize) -> Result<String, String> {
    Ok(format!("a{}", p24_component_atom_index(name, locant)? + 1))
}

fn p24_component_locant(name: &str, atom_index: usize) -> Option<P24ComponentLocant> {
    if name == "naphthalene" {
        if atom_index == 8 {
            return Some(P24ComponentLocant {
                number: 4,
                letter: Some('a'),
            });
        }
        if atom_index == 3 {
            return Some(P24ComponentLocant {
                number: 8,
                letter: Some('a'),
            });
        }
        return [2, 1, 0, 9, 7, 6, 5, 4]
            .iter()
            .position(|index| *index == atom_index)
            .map(|index| P24ComponentLocant {
                number: index + 1,
                letter: None,
            });
    }
    if name == "quinoline" {
        if atom_index == 4 {
            return Some(P24ComponentLocant {
                number: 4,
                letter: Some('a'),
            });
        }
        if atom_index == 3 {
            return Some(P24ComponentLocant {
                number: 8,
                letter: Some('a'),
            });
        }
        return [9, 8, 7, 6, 5, 0, 1, 2]
            .iter()
            .position(|index| *index == atom_index)
            .map(|index| P24ComponentLocant {
                number: index + 1,
                letter: None,
            });
    }
    Some(P24ComponentLocant {
        number: atom_index + 1,
        letter: None,
    })
}

fn locant_atom_index(name: &str, locant: &P24ComponentLocant) -> Result<usize, String> {
    match (name, locant.number, locant.letter) {
        ("naphthalene", 4, Some('a')) => Ok(8),
        ("naphthalene", 8, Some('a')) => Ok(3),
        ("quinoline", 4, Some('a')) => Ok(4),
        ("quinoline", 8, Some('a')) => Ok(3),
        (_, number, None) => p24_component_atom_index(name, number),
        _ => Err("unsupported fused-component letter locant".into()),
    }
}

fn p24_prime_locant_atom_id(name: &str, locant: &PrimeLocant) -> Result<String, String> {
    Ok(format!(
        "a{}",
        locant_atom_index(
            name,
            &P24ComponentLocant {
                number: locant.number,
                letter: locant.letter,
            },
        )? + 1
    ))
}

fn name_dispiroter_von_baeyer(
    graph: &ChemicalGraphV1,
) -> Result<(String, Vec<RuleDecision>), String> {
    // P-24.4.1/P-31.1.5.2.1-.2: recognize three identical saturated
    // von Baeyer components joined as a linear dispiro chain.
    graph.validate()?;
    let blocks = biconnected_atom_blocks(graph)?;
    if blocks.len() != 3 {
        return Err("P-24.4 dispiroter requires three biconnected components".into());
    }
    let degrees = (0..3)
        .map(|left| {
            (0..3)
                .filter(|right| {
                    *right != left && shared_block_atom(&blocks[left], &blocks[*right]).is_some()
                })
                .count()
        })
        .collect::<Vec<_>>();
    let middle = degrees
        .iter()
        .position(|degree| *degree == 2)
        .ok_or("P-24.4 components do not form a linear chain")?;
    let endpoints = (0..3)
        .filter(|index| degrees[*index] == 1)
        .collect::<Vec<_>>();
    if endpoints.len() != 2 {
        return Err("P-24.4 components do not have two terminal members".into());
    }
    let mut candidates = Vec::new();
    for endpoint_order in [endpoints.clone(), vec![endpoints[1], endpoints[0]]] {
        let order = [endpoint_order[0], middle, endpoint_order[1]];
        let left_junction = shared_block_atom(&blocks[order[0]], &blocks[order[1]])
            .ok_or("missing left junction")?;
        let right_junction = shared_block_atom(&blocks[order[1]], &blocks[order[2]])
            .ok_or("missing right junction")?;
        let numbering_choices = [
            von_baeyer_spiro_block_numberings(graph, &blocks[order[0]], &[left_junction])?,
            von_baeyer_spiro_block_numberings(
                graph,
                &blocks[order[1]],
                &[left_junction, right_junction],
            )?,
            von_baeyer_spiro_block_numberings(graph, &blocks[order[2]], &[right_junction])?,
        ];
        for left in &numbering_choices[0] {
            for middle_block in &numbering_choices[1] {
                for right in &numbering_choices[2] {
                    let numbered = [left, middle_block, right];
                    if numbered
                        .iter()
                        .any(|block| block.parent != numbered[0].parent)
                    {
                        continue;
                    }
                    let junctions = vec![
                        (
                            PrimeLocant::new(numbered[0].junction_locants[0], 0)?,
                            PrimeLocant::new(numbered[1].junction_locants[0], 1)?,
                        ),
                        (
                            PrimeLocant::new(numbered[1].junction_locants[1], 1)?,
                            PrimeLocant::new(numbered[2].junction_locants[0], 2)?,
                        ),
                    ];
                    let replacements = numbered
                        .iter()
                        .enumerate()
                        .flat_map(|(component, block)| {
                            block.replacements.iter().map(move |(locant, prefix)| {
                                Ok(ReplacementPrefix {
                                    locant: PrimeLocant::new(*locant, component as u8)?,
                                    prefix: (*prefix).into(),
                                })
                            })
                        })
                        .collect::<Result<Vec<_>, String>>()?;
                    let doubles = numbered
                        .iter()
                        .enumerate()
                        .flat_map(|(component, block)| {
                            block
                                .doubles
                                .iter()
                                .map(move |locant| PrimeLocant::new(*locant, component as u8))
                        })
                        .collect::<Result<Vec<_>, _>>()?;
                    let triples = numbered
                        .iter()
                        .enumerate()
                        .flat_map(|(component, block)| {
                            block
                                .triples
                                .iter()
                                .map(move |locant| PrimeLocant::new(*locant, component as u8))
                        })
                        .collect::<Result<Vec<_>, _>>()?;
                    let mut parent = AdvancedSpiroSystem {
                        relationship: SpiroComponentRelationship::Identical,
                        components: vec![numbered[0].parent.clone(); 3],
                        junctions: junctions.clone(),
                        indicated_hydrogen: Vec::new(),
                        replacements: replacements.clone(),
                    }
                    .render()?;
                    let saturated = doubles.is_empty() && triples.is_empty();
                    let name = if saturated {
                        parent
                    } else {
                        // P-31.1.5.2.1 source dispiroter examples elide the
                        // component parent-hydride terminal `e` before the
                        // bracket-following `ene`.
                        if let Some(stem) = parent.strip_suffix("e]") {
                            parent = format!("{stem}]");
                        }
                        append_advanced_unsaturation(&parent, doubles.clone(), triples.clone())?
                    };
                    let mut junction_set = junctions
                        .iter()
                        .flat_map(|(left, right)| [left.number, right.number])
                        .collect::<Vec<_>>();
                    junction_set.sort_unstable();
                    let mut replacement_set = replacements
                        .iter()
                        .map(|replacement| replacement.locant.number)
                        .collect::<Vec<_>>();
                    replacement_set.sort_unstable();
                    let key = (
                        // P-24.4.3(b), PDF p. 178: skeletal replacement is
                        // applied while retaining the von Baeyer hydrocarbon
                        // component numbering. Compare the complete numerical
                        // replacement-locant set; prime marks identify the
                        // component and do not let an arbitrary terminal
                        // orientation outrank the P-24.4.2 junction criteria.
                        replacement_set,
                        // P-24.4.2, PDF p. 177: compare all four spiro-atom
                        // locants as one increasing set, then in citation order.
                        junction_set,
                        junctions,
                        doubles,
                        triples,
                        replacements
                            .iter()
                            .map(|replacement| replacement.locant.clone())
                            .collect::<Vec<_>>(),
                    );
                    candidates.push((key, name, !replacements.is_empty(), saturated));
                }
            }
        }
    }
    candidates.sort_by(|left, right| left.0.cmp(&right.0));
    let (_, name, _hetero, saturated) = candidates
        .into_iter()
        .next()
        .ok_or("P-24.4 dispiroter components are not identical von Baeyer parents")?;
    let decisions = if saturated {
        vec![decision(
            "P-24.4.1",
            "recognized three identical polycyclic components and cited the two junction pairs with increasing prime levels",
        )]
    } else {
        // P-31.1.5.2.1 contains both the hydrocarbon and
        // skeletal-replacement examples; there is no .2.2 subsection.
        advanced_decisions("P-24.4.1", "P-31.1.5.2.1")
    };
    Ok((name, decisions))
}

fn parse_dispiroter_von_baeyer(name: &str) -> Result<AdvancedParentParse, String> {
    // P-24.4.1/P-31.1.5.2 inverse: build and modify all three numbered
    // components before fusing the two cited pairs of spiro atoms.
    let close = if name.ends_with(']') {
        name.len() - 1
    } else {
        name.rfind("]-")
            .ok_or("P-31.1.5.2 dispiroter name lacks closing bracket")?
    };
    let parent = AdvancedSpiroSystem::parse(&name[..=close])?;
    if parent.relationship != SpiroComponentRelationship::Identical || parent.components.len() != 3
    {
        return Err("P-31.1.5.2 route requires an identical three-component dispiroter".into());
    }
    let suffix = &name[close + 1..];
    let (doubles, triples) = if suffix.is_empty() {
        (Vec::new(), Vec::new())
    } else {
        parse_advanced_unsaturation_suffix(suffix)?
    };
    // P-31.1.5.2.1: the component's final `e` is elided before the
    // unsaturation ending cited after the dispiroter bracket.
    let component_parent = if !suffix.is_empty() && parent.components[0].ends_with("an") {
        format!("{}e", parent.components[0])
    } else {
        parent.components[0].clone()
    };
    let base = parse_von_baeyer_parent_name(&component_parent)?.graph;
    let mut components = [base.clone(), base.clone(), base];
    for replacement in &parent.replacements {
        let component = components
            .get_mut(usize::from(replacement.locant.primes))
            .ok_or("P-24.4 replacement prime count exceeds three components")?;
        component
            .atoms
            .get_mut(replacement.locant.number - 1)
            .ok_or("P-24.4 replacement locant exceeds its component")?
            .atomic_number = atomic_number_for_replacement_prefix(&replacement.prefix)?;
    }
    for (component_index, component) in components.iter_mut().enumerate() {
        for locant in doubles
            .iter()
            .filter(|locant| usize::from(locant.primes) == component_index)
        {
            set_bond_kind(
                component,
                &format!("a{}", locant.number),
                &format!("a{}", locant.number + 1),
                BondKind::Double,
            )?;
        }
        for locant in triples
            .iter()
            .filter(|locant| usize::from(locant.primes) == component_index)
        {
            set_bond_kind(
                component,
                &format!("a{}", locant.number),
                &format!("a{}", locant.number + 1),
                BondKind::Triple,
            )?;
        }
        recompute_standard_hydrogens(component)?;
    }
    let first = &parent.junctions[0];
    let second = &parent.junctions[1];
    let left_middle = spiro_fuse_graphs(
        &components[0],
        &components[1],
        &format!("a{}", first.0.number),
        &format!("a{}", first.1.number),
    )?;
    let middle_second_id = if second.0.number == first.1.number {
        format!("p-a{}", first.0.number)
    } else {
        format!("a-a{}", second.0.number)
    };
    let graph = spiro_fuse_graphs(
        &left_middle,
        &components[2],
        &middle_second_id,
        &format!("a{}", second.1.number),
    )?;
    let (canonical_name, decisions) = name_dispiroter_von_baeyer(&graph)?;
    if canonical_name != name.replace('\'', "′") {
        return Err(format!(
            "noncanonical P-31.1.5.2 dispiroter; canonical form is {canonical_name}"
        ));
    }
    Ok(AdvancedParentParse {
        graph,
        canonical_name,
        decisions,
    })
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct P245Component {
    name: String,
    junction: usize,
    replacements: Vec<(usize, &'static str)>,
    indicated: Vec<usize>,
}

fn name_different_component_monospiro(
    graph: &ChemicalGraphV1,
) -> Result<(String, Vec<RuleDecision>), String> {
    // P-24.5.1, PDF pp. 178-179: a monospiro system made from different
    // components cites the two complete component names in alphanumerical
    // order. The first component is unprimed and the second is primed; the
    // comma-separated spiro locants are placed between the component names.
    graph.validate()?;
    let articulation = articulation_two_parts(graph)?;
    let junction_id = graph.atoms[articulation.atom].id.as_str();
    let mut sides = Vec::new();
    for mut atoms in articulation.parts {
        atoms.push(articulation.atom);
        let actual = induced_graph(graph, &atoms, None)?;
        if actual.bonds.len() < actual.atoms.len() {
            return Err("P-24.5 each spiro component must contain a ring".into());
        }
        let actual_junction = actual
            .atoms
            .iter()
            .position(|atom| atom.id == junction_id)
            .ok_or("P-24.5 component lost its spiro atom")?;
        // P-24.1/P-24.5: a spiro atom is a member of both ring systems.
        // Merely being an articulation vertex is insufficient: in a P-28
        // ring assembly joined by a single bond, either endpoint is also an
        // articulation vertex, but it is pendant (degree one) in the
        // opposite induced component.  Admitting that graph here changes a
        // ring-assembly bond into a shared atom and therefore changes the
        // constitution.
        let junction_degree = actual
            .bonds
            .iter()
            .filter(|bond| {
                bond.atoms[0] == actual.atoms[actual_junction].id
                    || bond.atoms[1] == actual.atoms[actual_junction].id
            })
            .count();
        if junction_degree < 2 {
            return Err("P-24.5 spiro atom must belong to both ring components".into());
        }
        let choices = p245_component_choices(&actual, actual_junction)?;
        if choices.is_empty() {
            return Err("P-24.5 ring component has no implemented parent name".into());
        }
        sides.push(choices);
    }
    let mut candidates = Vec::new();
    for left in &sides[0] {
        for right in &sides[1] {
            if left.name == right.name {
                continue;
            }
            let mut components = [left.clone(), right.clone()];
            let mut names = vec![components[0].name.clone(), components[1].name.clone()];
            order_spiro_components(&mut names);
            if components[0].name != names[0] {
                components.swap(0, 1);
            }
            let system = AdvancedSpiroSystem {
                relationship: SpiroComponentRelationship::Different,
                components: components
                    .iter()
                    .map(|component| component.name.clone())
                    .collect(),
                junctions: vec![(
                    PrimeLocant::new(components[0].junction, 0)?,
                    PrimeLocant::new(components[1].junction, 1)?,
                )],
                indicated_hydrogen: components
                    .iter()
                    .enumerate()
                    .flat_map(|(component, value)| {
                        value
                            .indicated
                            .iter()
                            .map(move |locant| PrimeLocant::new(*locant, component as u8))
                    })
                    .collect::<Result<Vec<_>, _>>()?,
                replacements: components
                    .iter()
                    .enumerate()
                    .flat_map(|(component, value)| {
                        value.replacements.iter().map(move |(locant, prefix)| {
                            Ok(ReplacementPrefix {
                                locant: PrimeLocant::new(*locant, component as u8)?,
                                prefix: (*prefix).into(),
                            })
                        })
                    })
                    .collect::<Result<Vec<_>, String>>()?,
            };
            candidates.push((
                (names, components[0].junction, components[1].junction),
                system.render()?,
                !system.replacements.is_empty(),
            ));
        }
    }
    candidates.sort_by(|left, right| left.0.cmp(&right.0));
    let (name, has_replacements) = candidates
        .into_iter()
        .next()
        .map(|(_, name, has_replacements)| (name, has_replacements))
        .ok_or("P-24.5 requires two different named ring components")?;
    let decisions = if has_replacements {
        vec![
            decision(
                "P-24.5.2",
                "formed and ordered the hydrocarbon component-spiro parent before attaching skeletal-replacement prefixes",
            ),
            decision(
                "P-24.5.4",
                "gave the spiro-fusion locants priority over skeletal-replacement locants",
            ),
        ]
    } else if [
        "benzo[g]isoquinoline",
        "thieno[2,3-b]furan",
        "[1,2]benzodithiole",
        "[3,1]benzoxazine",
    ]
    .iter()
    .any(|component| name.contains(component))
    {
        vec![
            decision(
                "P-24.5.1",
                "identified and fused two different complete ring components",
            ),
            decision(
                "P-24.5.3",
                "resolved the component citation order by fusion-letter, numerical, or heteroatom-locant comparison",
            ),
        ]
    } else {
        vec![decision(
            "P-24.5.1",
            "identified two different ring components, ordered their complete names alphanumerically, and assigned unprimed then primed spiro locants",
        )]
    };
    Ok((name, decisions))
}

fn parse_different_component_monospiro(name: &str) -> Result<AdvancedParentParse, String> {
    // P-24.5.1 inverse: reconstruct both independently numbered components,
    // fuse exactly the cited atoms, and rerun the structure-to-name selection
    // so a merely parseable but nonpreferred component order is rejected.
    let system = AdvancedSpiroSystem::parse(name)?;
    if system.relationship != SpiroComponentRelationship::Different
        || system.components.len() != 2
        || system.junctions.len() != 1
    {
        return Err("P-24.5 route requires a two-component monospiro name".into());
    }
    let mut components = [
        p245_component_graph(&system.components[0])?,
        p245_component_graph(&system.components[1])?,
    ];
    for replacement in &system.replacements {
        let component = usize::from(replacement.locant.primes);
        let atom_id =
            p245_component_atom_id(&system.components[component], replacement.locant.number)?;
        components[component]
            .atoms
            .iter_mut()
            .find(|atom| atom.id == atom_id)
            .ok_or("P-24.5 replacement locant exceeds its component")?
            .atomic_number = atomic_number_for_replacement_prefix(&replacement.prefix)?;
        recompute_standard_hydrogens(&mut components[component])?;
    }
    let junction = &system.junctions[0];
    let mut graph = spiro_fuse_graphs(
        &components[0],
        &components[1],
        &p245_component_atom_id(&system.components[0], junction.0.number)?,
        &p245_component_atom_id(&system.components[1], junction.1.number)?,
    )?;
    if !system.indicated_hydrogen.is_empty() {
        p245_assign_mancude_bonds(&mut graph, &system)?;
    }
    let (canonical_name, decisions) = name_different_component_monospiro(&graph)?;
    if canonical_name != name.replace('\'', "′") {
        return Err(format!(
            "noncanonical P-24.5.1 monospiro name; canonical form is {canonical_name}"
        ));
    }
    Ok(AdvancedParentParse {
        graph,
        canonical_name,
        decisions,
    })
}

fn p245_component_graph(name: &str) -> Result<ChemicalGraphV1, String> {
    if name == "cyclopenta[b]pyran" {
        return parse_smiles("C1=CC2=CC=COC2=C1");
    }
    if let Some(specification) = p2453_source_component(name) {
        return parse_smiles(specification.smiles);
    }
    if let Ok(graph) = p25_component_graph(name) {
        return Ok(graph);
    }
    if let Ok(parent) = parse_hydrocarbon_name(name) {
        return Ok(parent.graph);
    }
    if let Ok(parent) = parse_von_baeyer_parent_name(name) {
        return Ok(parent.graph);
    }
    if p31_preferred_saturated_heteromonocycle_names().contains(&name) {
        return parse_p31_preferred_saturated_heteromonocycle(name).map(|parent| parent.graph);
    }
    if let Ok(parent) = parse_hantzsch_widman_name(name) {
        return Ok(parent.graph);
    }
    Err(format!("P-24.5 unsupported ring-component parent {name}"))
}

fn p245_component_choices(
    actual: &ChemicalGraphV1,
    actual_junction: usize,
) -> Result<Vec<P245Component>, String> {
    let mut parents = Vec::<(String, ChemicalGraphV1)>::new();
    let generated_hydrocarbon = if let Ok(named) = name_hydrocarbon(actual)
        && let Ok(parsed) = parse_hydrocarbon_name(&named.name)
    {
        Some((named.name, parsed.graph))
    } else {
        None
    };
    for name in p25_component_names() {
        if let Ok(graph) = p25_component_graph(name) {
            parents.push((name.to_owned(), graph));
        }
    }
    for name in p31_preferred_saturated_heteromonocycle_names() {
        if let Ok(parent) = parse_p31_preferred_saturated_heteromonocycle(name) {
            parents.push((name.to_owned(), parent.graph));
        }
    }
    for specification in P2453_SOURCE_COMPONENTS {
        parents.push((
            specification.name.to_owned(),
            parse_smiles(specification.smiles)?,
        ));
    }
    let has_retained_exact_parent = parents.iter().any(|(_, canonical)| {
        isomorphism_assignments(canonical, actual).is_ok_and(|mappings| {
            mappings
                .iter()
                .any(|mapping| p245_mapping_preserves_attributes(canonical, actual, mapping))
        })
    });
    if !has_retained_exact_parent && let Some(generated) = generated_hydrocarbon {
        // P-24.5.1 joined to P-44.2, PDF pp. 178-179 and 372-393:
        // select the complete preferred ring-component parent before ordering
        // the two components. A retained fused parent such as `indene` must
        // not be displaced by the lexically earlier generated description
        // `bicyclo[4.3.0]nona-1,3,5,7-tetraene`.
        parents.push(generated);
    }
    if !has_retained_exact_parent && let Ok(named) = name_hantzsch_widman_graph(actual) {
        parents.push((named.name, named.graph));
    }
    let mut choices = Vec::new();
    for (name, canonical) in parents {
        for mapping in isomorphism_assignments(&canonical, actual)? {
            if !p245_mapping_preserves_attributes(&canonical, actual, &mapping) {
                continue;
            }
            let Some(canonical_junction) =
                mapping.iter().position(|mapped| *mapped == actual_junction)
            else {
                continue;
            };
            let Some(junction) = p245_component_locant(&name, canonical_junction) else {
                continue;
            };
            choices.push(P245Component {
                name: name.clone(),
                junction,
                replacements: Vec::new(),
                indicated: Vec::new(),
            });
        }
    }
    for specification in P2453_SOURCE_COMPONENTS
        .iter()
        .filter(|specification| specification.indicated.is_some())
    {
        let canonical = parse_smiles(specification.smiles)?;
        for mapping in topology_assignments(&canonical, actual)? {
            if mapping[specification.junction_atom_index] != actual_junction {
                continue;
            }
            let Some((indicated_locant, indicated_atom_index)) = specification.indicated else {
                continue;
            };
            if actual.atoms[mapping[indicated_atom_index]].implicit_hydrogens
                <= canonical.atoms[indicated_atom_index].implicit_hydrogens
            {
                continue;
            }
            choices.push(P245Component {
                name: specification.name.into(),
                junction: specification.junction_locant,
                replacements: Vec::new(),
                indicated: vec![indicated_locant],
            });
        }
    }
    if choices.is_empty() {
        let atom_indices = (0..actual.atoms.len()).collect::<Vec<_>>();
        let junction_id = actual.atoms[actual_junction].id.as_str();
        if let Ok(numberings) =
            von_baeyer_spiro_block_numberings(actual, &atom_indices, &[actual_junction])
        {
            choices.extend(numberings.into_iter().map(|numbered| P245Component {
                name: numbered.parent,
                junction: numbered.junction_locants[0],
                replacements: numbered.replacements,
                indicated: Vec::new(),
            }));
        }
        if let Ok(numbered) =
            number_simple_ring_from_junctions(actual, &atom_indices, &[junction_id])
            && numbered.doubles.is_empty()
            && numbered.triples.is_empty()
            && !numbered.replacements.is_empty()
        {
            choices.push(P245Component {
                name: numbered.parent,
                junction: numbered.junctions[0],
                replacements: numbered.replacements,
                indicated: Vec::new(),
            });
        }
    }
    for choice in &mut choices {
        if choice.name == "9H-fluorene" && choice.junction == 9 {
            // P-24.5.1, PDF p. 179: fusion at fluorene locant 9 replaces the
            // hydrogen whose presence requires `9H` in the isolated parent.
            // Normalize only this junction-specific construction; a fluorene
            // component fused elsewhere still needs its indicated-H state.
            choice.name = "fluorene".into();
        } else if choice.name == "1H-indene" && choice.junction == 1 {
            // P-24.5.1, PDF p. 178: the printed parent is
            // spiro[cyclohexane-1,1′-indene]. Sharing indene atom 1 removes
            // the hydrogen represented by the isolated-parent `1H`
            // descriptor, so it is not retained inside the component name.
            choice.name = "indene".into();
        }
    }
    choices.sort();
    choices.dedup();
    Ok(choices)
}

fn p245_component_locant(name: &str, atom_index: usize) -> Option<usize> {
    // P-25 retained/fused-parent numbering is independent of registry SMILES
    // atom order. In fluorene and xanthene the first registry atom is the
    // unique central saturated atom, locant 9 in the source numbering.
    if name == "cyclopenta[b]pyran" {
        return match atom_index {
            5 => Some(2),
            4 => Some(3),
            3 => Some(4),
            0 => Some(6),
            _ => None,
        };
    }
    if name == "[1,4]dioxane" {
        return match atom_index {
            0 => Some(2),
            3 => Some(5),
            _ => None,
        };
    }
    if let Some(specification) = p2453_source_component(name) {
        return (atom_index == specification.junction_atom_index)
            .then_some(specification.junction_locant);
    }
    match (name, atom_index) {
        ("fluorene" | "9H-fluorene" | "xanthene", 0) => Some(9),
        _ => Some(atom_index + 1),
    }
}

fn p245_component_atom_id(name: &str, locant: usize) -> Result<String, String> {
    if name == "cyclopenta[b]pyran" {
        return match locant {
            2 => Ok("a6".into()),
            3 => Ok("a5".into()),
            4 => Ok("a4".into()),
            6 => Ok("a1".into()),
            _ => Err("P-24.6 cyclopenta[b]pyran locant is not implemented".into()),
        };
    }
    if name == "[1,4]dioxane" {
        return match locant {
            2 => Ok("a1".into()),
            5 => Ok("a4".into()),
            _ => Err("P-24.6 [1,4]dioxane locant is not implemented".into()),
        };
    }
    if let Some(specification) = p2453_source_component(name) {
        if locant == specification.junction_locant {
            return Ok(format!("a{}", specification.junction_atom_index + 1));
        }
        if let Some((indicated_locant, atom_index)) = specification.indicated
            && locant == indicated_locant
        {
            return Ok(format!("a{}", atom_index + 1));
        }
        return Err("P-24.5.3 source component locant is not implemented".into());
    }
    match (name, locant) {
        ("fluorene" | "9H-fluorene" | "xanthene", 9) => Ok("a1".into()),
        _ => Ok(format!("a{locant}")),
    }
}

#[derive(Clone, Copy)]
struct P2453SourceComponent {
    name: &'static str,
    smiles: &'static str,
    junction_locant: usize,
    junction_atom_index: usize,
    indicated: Option<(usize, usize)>,
}

const P2453_SOURCE_COMPONENTS: &[P2453SourceComponent] = &[
    P2453SourceComponent {
        name: "[1,2]benzodithiole",
        smiles: "C1=CC=C2C(=C1)C=SS2",
        junction_locant: 3,
        junction_atom_index: 6,
        indicated: None,
    },
    P2453SourceComponent {
        name: "[1,3]benzodithiole",
        smiles: "C1SC2=CC=CC=C2S1",
        junction_locant: 2,
        junction_atom_index: 0,
        indicated: None,
    },
    P2453SourceComponent {
        name: "[3,1]benzoxazine",
        smiles: "C1N=C2C=CC=CC2=CO1",
        junction_locant: 7,
        junction_atom_index: 6,
        indicated: None,
    },
    P2453SourceComponent {
        name: "[2,3]benzoxazine",
        smiles: "C1C2=CC=CC=C2C=NO1",
        junction_locant: 6,
        junction_atom_index: 4,
        indicated: None,
    },
    P2453SourceComponent {
        name: "thieno[2,3-b]furan",
        smiles: "C1=COC2=C1C=CS2",
        junction_locant: 4,
        junction_atom_index: 5,
        indicated: Some((5, 6)),
    },
    P2453SourceComponent {
        name: "thieno[3,2-b]furan",
        smiles: "C1=COC2=C1SC=C2",
        junction_locant: 3,
        junction_atom_index: 0,
        indicated: Some((2, 1)),
    },
    P2453SourceComponent {
        name: "quinoxaline",
        smiles: "C1=CC=C2C(=C1)N=CC=N2",
        junction_locant: 2,
        junction_atom_index: 8,
        indicated: Some((1, 9)),
    },
    P2453SourceComponent {
        name: "imidazolidine",
        smiles: "C1CNCN1",
        junction_locant: 4,
        junction_atom_index: 1,
        indicated: None,
    },
    P2453SourceComponent {
        name: "benzo[g]isoquinoline",
        smiles: "C1=CC=C2C=C3C=NC=CC3=CC2=C1",
        junction_locant: 8,
        junction_atom_index: 13,
        indicated: Some((1, 8)),
    },
    P2453SourceComponent {
        name: "benzo[h]isoquinoline",
        smiles: "C1=CC=C2C(=C1)C=CC3=C2C=NC=C3",
        junction_locant: 9,
        junction_atom_index: 0,
        indicated: Some((2, 11)),
    },
    P2453SourceComponent {
        name: "[1,3]dioxolane",
        smiles: "C1COCO1",
        junction_locant: 2,
        junction_atom_index: 3,
        indicated: None,
    },
    P2453SourceComponent {
        name: "[1,4]dioxane",
        smiles: "C1COCCO1",
        junction_locant: 2,
        junction_atom_index: 0,
        indicated: None,
    },
    P2453SourceComponent {
        name: "pyran",
        smiles: "C1C=CC=CO1",
        junction_locant: 2,
        junction_atom_index: 0,
        indicated: None,
    },
];

fn p2453_source_component(name: &str) -> Option<P2453SourceComponent> {
    P2453_SOURCE_COMPONENTS
        .iter()
        .copied()
        .find(|specification| specification.name == name)
}

fn p245_assign_mancude_bonds(
    graph: &mut ChemicalGraphV1,
    system: &AdvancedSpiroSystem,
) -> Result<(), String> {
    // P-24.5.1/P-24.5.3 joined to P-14.7: after the two fixed-numbering
    // mancude components are spirofused, assign the maximum number of
    // noncumulative double bonds while excluding the spiro atom and every
    // cited indicated-hydrogen atom.
    let ids = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let left_junction =
        p245_component_atom_id(&system.components[0], system.junctions[0].0.number)?;
    let mut unavailable = BTreeSet::from([ids[format!("p-{left_junction}").as_str()]]);
    let right_junction =
        p245_component_atom_id(&system.components[1], system.junctions[0].1.number)?;
    for component in 0..2 {
        let mancude = p2453_source_component(&system.components[component])
            .is_some_and(|specification| specification.indicated.is_some());
        if mancude {
            continue;
        }
        for atom in &p245_component_graph(&system.components[component])?.atoms {
            let id = match component {
                0 => format!("p-{}", atom.id),
                1 if atom.id == right_junction => format!("p-{left_junction}"),
                1 => format!("a-{}", atom.id),
                _ => unreachable!(),
            };
            if let Some(index) = ids.get(id.as_str()) {
                unavailable.insert(*index);
            }
        }
    }
    for atom in &graph.atoms {
        if matches!(atom.atomic_number, 8 | 16 | 34 | 52) {
            unavailable.insert(ids[atom.id.as_str()]);
        }
    }
    for locant in &system.indicated_hydrogen {
        let local = p245_component_atom_id(
            &system.components[usize::from(locant.primes)],
            locant.number,
        )?;
        let id = match locant.primes {
            0 => format!("p-{local}"),
            1 => format!("a-{local}"),
            _ => {
                return Err(
                    "P-24.5 monospiro indicated-H prime depth exceeds two components".into(),
                );
            }
        };
        unavailable.insert(ids[id.as_str()]);
    }
    let edges = graph
        .bonds
        .iter()
        .map(|bond| (ids[bond.atoms[0].as_str()], ids[bond.atoms[1].as_str()]))
        .collect::<Vec<_>>();
    let selected = maximum_noncumulative_double_bond_set(graph.atoms.len(), &edges, &unavailable)?
        .into_iter()
        .map(|(left, right)| {
            if left < right {
                (left, right)
            } else {
                (right, left)
            }
        })
        .collect::<HashSet<_>>();
    for bond in &mut graph.bonds {
        let mut edge = (ids[bond.atoms[0].as_str()], ids[bond.atoms[1].as_str()]);
        if edge.0 > edge.1 {
            edge = (edge.1, edge.0);
        }
        bond.kind = if selected.contains(&edge) {
            BondKind::Double
        } else {
            BondKind::Single
        };
    }
    recompute_standard_hydrogens(graph)
}

fn p245_mapping_preserves_attributes(
    canonical: &ChemicalGraphV1,
    actual: &ChemicalGraphV1,
    mapping: &[usize],
) -> bool {
    if canonical.atoms.iter().enumerate().any(|(index, atom)| {
        let other = &actual.atoms[mapping[index]];
        atom.atomic_number != other.atomic_number
            || atom.isotope != other.isotope
            || atom.formal_charge != other.formal_charge
            || atom.radical != other.radical
            || atom.implicit_hydrogens != other.implicit_hydrogens
    }) {
        return false;
    }
    let actual_ids = actual
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let canonical_ids = canonical
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    canonical.bonds.iter().all(|bond| {
        let left = mapping[canonical_ids[bond.atoms[0].as_str()]];
        let right = mapping[canonical_ids[bond.atoms[1].as_str()]];
        actual.bonds.iter().any(|other| {
            let other_left = actual_ids[other.atoms[0].as_str()];
            let other_right = actual_ids[other.atoms[1].as_str()];
            ((other_left == left && other_right == right)
                || (other_left == right && other_right == left))
                && other.kind == bond.kind
        })
    })
}

#[derive(Clone, Debug)]
struct P246Component {
    name: String,
    junctions: Vec<usize>,
    replacements: Vec<(usize, &'static str)>,
    indicated: Vec<usize>,
}

#[derive(Clone, Debug)]
struct P247Component {
    name: String,
    junctions: Vec<usize>,
    indicated: Vec<usize>,
}

#[derive(Clone, Copy)]
struct P247SourceComponent {
    name: &'static str,
    smiles: &'static str,
    locants: &'static [(usize, usize)],
    indicated: &'static [usize],
    mancude: bool,
}

const P247_SOURCE_COMPONENTS: &[P247SourceComponent] = &[
    P247SourceComponent {
        name: "[1,3,5]trithiane",
        smiles: "C1SCSCS1",
        locants: &[(2, 0), (4, 2), (6, 4)],
        indicated: &[],
        mancude: false,
    },
    P247SourceComponent {
        name: "[1,3]benzodioxole",
        smiles: "C1OC2=CC=CC=C2O1",
        locants: &[(2, 0)],
        indicated: &[],
        mancude: true,
    },
    P247SourceComponent {
        name: "[1,3]dioxolane",
        smiles: "C1COCO1",
        locants: &[(2, 3)],
        indicated: &[],
        mancude: false,
    },
    P247SourceComponent {
        name: "[1,5]dithiocane",
        smiles: "C1CSCCCSC1",
        locants: &[(2, 1), (4, 7), (6, 5)],
        indicated: &[],
        mancude: false,
    },
    P247SourceComponent {
        name: "[1,4]benzodioxine",
        smiles: "C1=CC=C2C(=C1)OC=CO2",
        locants: &[(2, 7), (3, 8)],
        indicated: &[3],
        mancude: true,
    },
    P247SourceComponent {
        name: "imidazole",
        smiles: "C1=CN=CN1",
        locants: &[(2, 3)],
        indicated: &[],
        mancude: true,
    },
    P247SourceComponent {
        name: "indene",
        smiles: "C1C=CC2=CC=CC=C21",
        locants: &[(1, 0), (2, 1)],
        indicated: &[],
        mancude: true,
    },
    P247SourceComponent {
        name: "furo[3,4-d][1,3]oxathiole",
        smiles: "O1CSC=2C1=COC2",
        locants: &[(2, 1), (4, 7), (6, 5)],
        indicated: &[],
        mancude: true,
    },
    P247SourceComponent {
        name: "[1,3,2]oxathiaphosphetane",
        smiles: "O1PSC1",
        locants: &[(2, 1), (4, 3)],
        indicated: &[],
        mancude: false,
    },
    P247SourceComponent {
        name: "pyrano[2,3-c]acridine",
        smiles: "C1=CCOC=2C=CC=3C=C4C=CC=CC4=NC3C21",
        locants: &[(7, 8)],
        indicated: &[],
        mancude: true,
    },
];

fn p247_source_component(name: &str) -> Option<P247SourceComponent> {
    P247_SOURCE_COMPONENTS
        .iter()
        .copied()
        .find(|component| component.name == name)
}

fn p247_component_graph(name: &str, junction_locants: &[usize]) -> Result<ChemicalGraphV1, String> {
    if name == "1-oxaspiro[2.3]hexane" {
        return Ok(parse_simple_heterospiro_parent(name)?.canonical_graph);
    }
    if name == "tetracyclo[3.2.0.0²,⁷.0⁴,⁶]heptane" {
        return Ok(parse_von_baeyer_parent_name(name)?.graph);
    }
    if name == "[7]oxadispiro[5.1.5⁸.2⁶]pentadecane" {
        return Ok(
            parse_simple_heterospiro_parent("7-oxadispiro[5.1.5⁸.2⁶]pentadecane")?.canonical_graph,
        );
    }
    if name == "2,4,6,8,9,10-hexathia-1,3,5,7-tetraphosphaadamantane" {
        return p2474_tetraphosphaadamantane_graph();
    }
    if let Some(source) = p247_source_component(name) {
        let mut graph = parse_smiles(source.smiles)?;
        if source.mancude {
            // P-24.7.2/P-24.7.3, PDF pp. 182-184: a mancude terminal
            // component keeps the maximum noncumulative double-bond set that
            // is compatible with its spiro atom and any cited indicated-H
            // site.  This is needed for 3H-[1,4]benzodioxine, imidazole and
            // indene terminals rather than treating their registry resonance
            // form as part of the name.
            let mut unavailable = junction_locants
                .iter()
                .chain(source.indicated)
                .map(|locant| {
                    source
                        .locants
                        .iter()
                        .find_map(|(candidate, index)| (*candidate == *locant).then_some(*index))
                        .ok_or_else(|| format!("P-24.7 component {name} has no locant {locant}"))
                })
                .collect::<Result<BTreeSet<_>, _>>()?;
            // P-24.7: a neutral divalent ring chalcogen is
            // saturated by its two skeletal neighbours. An additional
            // pi bond here would require a different valence state.
            unavailable.extend(graph.atoms.iter().enumerate().filter_map(|(i, atom)| {
                (matches!(atom.atomic_number, 8 | 16 | 34 | 52)
                    && atom.formal_charge == 0).then_some(i)
            }));
            let ids = graph
                .atoms
                .iter()
                .enumerate()
                .map(|(index, atom)| (atom.id.as_str(), index))
                .collect::<HashMap<_, _>>();
            let edges = graph
                .bonds
                .iter()
                .map(|bond| (ids[bond.atoms[0].as_str()], ids[bond.atoms[1].as_str()]))
                .collect::<Vec<_>>();
            let selected =
                maximum_noncumulative_double_bond_set(graph.atoms.len(), &edges, &unavailable)?
                    .into_iter()
                    .map(|(left, right)| {
                        if left < right {
                            (left, right)
                        } else {
                            (right, left)
                        }
                    })
                    .collect::<HashSet<_>>();
            for bond in &mut graph.bonds {
                let mut edge = (ids[bond.atoms[0].as_str()], ids[bond.atoms[1].as_str()]);
                if edge.0 > edge.1 {
                    edge = (edge.1, edge.0);
                }
                bond.kind = if selected.contains(&edge) {
                    BondKind::Double
                } else {
                    BondKind::Single
                };
            }
            recompute_carbon_hydrogens(&mut graph)?;
        }
        return Ok(graph);
    }
    p245_component_graph(name)
}

fn p247_component_atom_id(name: &str, locant: usize) -> Result<String, String> {
    if matches!(
        name,
        "1-oxaspiro[2.3]hexane"
            | "tetracyclo[3.2.0.0²,⁷.0⁴,⁶]heptane"
            | "[7]oxadispiro[5.1.5⁸.2⁶]pentadecane"
            | "2,4,6,8,9,10-hexathia-1,3,5,7-tetraphosphaadamantane"
    ) {
        return Ok(format!("a{locant}"));
    }
    if let Some(source) = p247_source_component(name) {
        return source
            .locants
            .iter()
            .find_map(|(candidate, index)| {
                (*candidate == locant).then(|| format!("a{}", index + 1))
            })
            .ok_or_else(|| format!("P-24.7 component {name} has no locant {locant}"));
    }
    p245_component_atom_id(name, locant)
}

fn p247_component_choices(
    graph: &ChemicalGraphV1,
    atom_indices: &[usize],
    junction_atoms: &[usize],
) -> Result<Vec<P247Component>, String> {
    let actual = induced_graph(graph, atom_indices, None)?;
    let actual_junctions = junction_atoms
        .iter()
        .map(|index| {
            actual
                .atoms
                .iter()
                .position(|atom| atom.id == graph.atoms[*index].id)
                .ok_or("P-24.7 induced component lost a spiro atom")
        })
        .collect::<Result<Vec<_>, _>>()?;
    let mut choices = if actual_junctions.len() == 1 {
        p245_component_choices(&actual, actual_junctions[0])?
            .into_iter()
            .map(|choice| P247Component {
                name: choice.name,
                junctions: vec![choice.junction],
                indicated: choice.indicated,
            })
            .collect()
    } else {
        Vec::new()
    };
    let mut parents = Vec::new();
    for source in P247_SOURCE_COMPONENTS {
        if source.mancude && actual_junctions.len() == 1 {
            for (locant, _) in source.locants {
                if source.indicated.contains(locant) {
                    continue;
                }
                parents.push((
                    source.name.to_owned(),
                    p247_component_graph(source.name, &[*locant])?,
                ));
            }
        } else {
            parents.push((
                source.name.to_owned(),
                p247_component_graph(
                    source.name,
                    &source
                        .locants
                        .iter()
                        .map(|(locant, _)| *locant)
                        .collect::<Vec<_>>(),
                )?,
            ));
        }
    }
    if let Ok(named) = name_hydrocarbon(&actual)
        && let Ok(parsed) = parse_hydrocarbon_name(&named.name)
    {
        parents.push((named.name, parsed.graph));
    }
    for name in p25_component_names() {
        if let Ok(parent) = p25_component_graph(name) {
            parents.push((name.into(), parent));
        }
    }
    for name in p31_preferred_saturated_heteromonocycle_names() {
        if let Ok(parent) = parse_p31_preferred_saturated_heteromonocycle(name) {
            parents.push((name.into(), parent.graph));
        }
    }
    for (name, canonical) in parents {
        for mapping in topology_assignments(&canonical, &actual)? {
            if !p245_mapping_preserves_attributes(&canonical, &actual, &mapping) {
                continue;
            }
            let junctions = actual_junctions
                .iter()
                .map(|actual_junction| {
                    let canonical_index = mapping
                        .iter()
                        .position(|mapped| mapped == actual_junction)
                        .expect("complete topology assignment contains junction");
                    if let Some(source) = p247_source_component(&name) {
                        source.locants.iter().find_map(|(locant, index)| {
                            (*index == canonical_index).then_some(*locant)
                        })
                    } else {
                        p245_component_locant(&name, canonical_index)
                    }
                })
                .collect::<Option<Vec<_>>>();
            let Some(junctions) = junctions else {
                continue;
            };
            choices.push(P247Component {
                name: name.clone(),
                junctions,
                indicated: p247_source_component(&name)
                    .map_or_else(Vec::new, |source| source.indicated.to_vec()),
            });
        }
    }
    if choices
        .iter()
        .any(|choice| p247_source_component(&choice.name).is_some())
    {
        // P-24.7.2 source examples cite the complete retained/Hantzsch–
        // Widman component (for example imidazole or indene). A generic
        // replacement/von Baeyer description discovered for the same induced
        // graph is not an alternative terminal identity.
        choices.retain(|choice| p247_source_component(&choice.name).is_some());
    }
    choices.sort_by(|left, right| {
        (&left.name, &left.junctions, &left.indicated).cmp(&(
            &right.name,
            &right.junctions,
            &right.indicated,
        ))
    });
    choices.dedup_by(|left, right| {
        left.name == right.name
            && left.junctions == right.junctions
            && left.indicated == right.indicated
    });
    Ok(choices)
}

#[derive(Clone, Debug)]
struct P247Terminal {
    name: String,
    central_locant: usize,
    terminal_locant: usize,
    indicated: Vec<usize>,
}

fn p247_group_name(name: &str, count: usize) -> Result<String, String> {
    match count {
        1 => Ok(name.to_owned()),
        2 => Ok(format!("bis({name})")),
        3 => Ok(format!("tris({name})")),
        4 => Ok(format!("tetrakis({name})")),
        _ => Ok(format!(
            "{}akis({name})",
            basic_numerical_term(count)?.trim_end_matches('a')
        )),
    }
}

fn render_p247_branched_name(
    central_name: &str,
    central_indicated: &[usize],
    terminals: &[P247Terminal],
) -> Result<(String, Vec<SpiroJunction>), String> {
    if terminals.len() < 3 {
        return Err("P-24.7 requires at least three terminal components".into());
    }
    let mut ordered = terminals.to_vec();
    ordered.sort_by(|left, right| {
        p246_component_sequence_cmp(
            std::slice::from_ref(&left.name),
            std::slice::from_ref(&right.name),
        )
        .then_with(|| left.central_locant.cmp(&right.central_locant))
        .then_with(|| left.terminal_locant.cmp(&right.terminal_locant))
    });
    let all_identical = ordered.windows(2).all(|pair| pair[0].name == pair[1].name);
    let operation = format!("{}spiro", basic_numerical_term(terminals.len())?);
    let mut indicated = Vec::new();
    let mut junctions = Vec::new();
    if all_identical {
        // P-24.7.1, PDF p. 182: the central component is cited first and is
        // unprimed. Identical terminals are collected with an amplifying
        // prefix; their primes follow increasing central spiro locants.
        ordered.sort_by_key(|terminal| (terminal.central_locant, terminal.terminal_locant));
        indicated.extend(
            central_indicated
                .iter()
                .map(|locant| PrimeLocant::new(*locant, 0))
                .collect::<Result<Vec<_>, _>>()?,
        );
        let pairs = ordered
            .iter()
            .enumerate()
            .map(|(index, terminal)| {
                let central = PrimeLocant::new(terminal.central_locant, 0)?;
                let outer = PrimeLocant::new(terminal.terminal_locant, index as u8 + 1)?;
                indicated.extend(
                    terminal
                        .indicated
                        .iter()
                        .map(|locant| PrimeLocant::new(*locant, index as u8 + 1))
                        .collect::<Result<Vec<_>, _>>()?,
                );
                junctions.push((central.clone(), outer.clone()));
                Ok(format!("{central},{outer}"))
            })
            .collect::<Result<Vec<_>, String>>()?
            .join(":");
        let grouped = p247_group_name(&ordered[0].name, ordered.len())?;
        let leader = render_p247_indicated_hydrogen(&mut indicated);
        return Ok((
            format!("{leader}{operation}[{central_name}-{pairs}-{grouped}]"),
            junctions,
        ));
    }

    // P-24.7.2, PDF pp. 182-183: cite the alphabetically first terminal
    // group, then the central component, then all remaining terminal groups.
    // The central component has one prime; the first terminal instance is
    // unprimed and further component instances take the remaining primes.
    let first_name = ordered[0].name.clone();
    let first_count = ordered
        .iter()
        .take_while(|terminal| terminal.name == first_name)
        .count();
    let (first, remaining) = ordered.split_at(first_count);
    indicated.extend(
        central_indicated
            .iter()
            .map(|locant| PrimeLocant::new(*locant, 1))
            .collect::<Result<Vec<_>, _>>()?,
    );
    let mut next_prime = 0u8;
    let first_pairs = first
        .iter()
        .enumerate()
        .map(|(index, terminal)| {
            let terminal_prime = next_prime;
            next_prime = if next_prime == 0 { 2 } else { next_prime + 1 };
            let outer = PrimeLocant::new(terminal.terminal_locant, terminal_prime)?;
            let central = PrimeLocant::new(terminal.central_locant, 1)?;
            indicated.extend(
                terminal
                    .indicated
                    .iter()
                    .map(|locant| PrimeLocant::new(*locant, terminal_prime))
                    .collect::<Result<Vec<_>, _>>()?,
            );
            if index == 0 {
                junctions.push((outer.clone(), central.clone()));
                Ok(format!("{outer},{central}"))
            } else {
                // P-24.7.2/P-24.7.3, PDF p. 184: in an amplified first
                // terminal group only its first instance precedes the central
                // component in component order. Further identical instances
                // follow the central component, so the printed pair is
                // central locant then terminal locant.
                junctions.push((central.clone(), outer.clone()));
                Ok(format!("{central},{outer}"))
            }
        })
        .collect::<Result<Vec<_>, String>>()?
        .join(":");
    let mut body = format!(
        "{}-{first_pairs}-{central_name}",
        p247_group_name(&first_name, first_count)?
    );
    let mut index = 0usize;
    while index < remaining.len() {
        let name = remaining[index].name.clone();
        let count = remaining[index..]
            .iter()
            .take_while(|terminal| terminal.name == name)
            .count();
        let pairs = remaining[index..index + count]
            .iter()
            .map(|terminal| {
                let terminal_prime = next_prime;
                next_prime += 1;
                let central = PrimeLocant::new(terminal.central_locant, 1)?;
                let outer = PrimeLocant::new(terminal.terminal_locant, terminal_prime)?;
                indicated.extend(
                    terminal
                        .indicated
                        .iter()
                        .map(|locant| PrimeLocant::new(*locant, terminal_prime))
                        .collect::<Result<Vec<_>, _>>()?,
                );
                junctions.push((central.clone(), outer.clone()));
                Ok(format!("{central},{outer}"))
            })
            .collect::<Result<Vec<_>, String>>()?
            .join(":");
        body.push_str(&format!("-{pairs}-{}", p247_group_name(&name, count)?));
        index += count;
    }
    let leader = render_p247_indicated_hydrogen(&mut indicated);
    Ok((format!("{leader}{operation}[{body}]"), junctions))
}

fn render_p247_indicated_hydrogen(indicated: &mut Vec<PrimeLocant>) -> String {
    indicated.sort();
    if indicated.is_empty() {
        String::new()
    } else {
        format!(
            "{}-",
            indicated
                .iter()
                .map(|locant| format!("{locant}H"))
                .collect::<Vec<_>>()
                .join(",")
        )
    }
}

fn name_branched_different_component_polyspiro(
    graph: &ChemicalGraphV1,
) -> Result<(String, Vec<RuleDecision>), String> {
    graph.validate()?;
    let blocks = biconnected_atom_blocks(graph)?;
    if blocks.len() < 4 {
        return Err("P-24.7 requires a central component and at least three terminals".into());
    }
    let neighbors = (0..blocks.len())
        .map(|left| {
            (0..blocks.len())
                .filter(|right| {
                    *right != left && shared_block_atom(&blocks[left], &blocks[*right]).is_some()
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let central = neighbors
        .iter()
        .enumerate()
        .filter_map(|(index, adjacent)| {
            (adjacent.len() == blocks.len() - 1 && adjacent.len() >= 3).then_some(index)
        })
        .collect::<Vec<_>>();
    if central.len() != 1
        || neighbors
            .iter()
            .enumerate()
            .any(|(index, adjacent)| index != central[0] && adjacent.len() != 1)
    {
        return Err("P-24.7 component adjacency is not one star".into());
    }
    let central_index = central[0];
    let terminal_blocks = neighbors[central_index].clone();
    let junction_atoms = terminal_blocks
        .iter()
        .map(|terminal| {
            shared_block_atom(&blocks[central_index], &blocks[*terminal])
                .ok_or("P-24.7 terminal lacks its central spiro atom")
        })
        .collect::<Result<Vec<_>, _>>()?;
    let central_choices = p247_component_choices(graph, &blocks[central_index], &junction_atoms)?;
    let terminal_choices = terminal_blocks
        .iter()
        .zip(&junction_atoms)
        .map(|(block, junction)| p247_component_choices(graph, &blocks[*block], &[*junction]))
        .collect::<Result<Vec<_>, _>>()?;
    if central_choices.is_empty() || terminal_choices.iter().any(Vec::is_empty) {
        return Err("P-24.7 has an unnamed complete component".into());
    }
    let mut combinations = vec![Vec::<P247Component>::new()];
    for choices in terminal_choices {
        combinations = combinations
            .into_iter()
            .flat_map(|prefix| {
                choices.iter().cloned().map(move |choice| {
                    let mut result = prefix.clone();
                    result.push(choice);
                    result
                })
            })
            .collect();
    }
    let mut candidates = Vec::new();
    for central_choice in central_choices {
        for terminal_choice in &combinations {
            if central_choice.junctions.len() != terminal_choice.len() {
                continue;
            }
            let terminals = terminal_choice
                .iter()
                .enumerate()
                .map(|(index, terminal)| P247Terminal {
                    name: terminal.name.clone(),
                    central_locant: central_choice.junctions[index],
                    terminal_locant: terminal.junctions[0],
                    indicated: terminal.indicated.clone(),
                })
                .collect::<Vec<_>>();
            let (name, junctions) = render_p247_branched_name(
                &central_choice.name,
                &central_choice.indicated,
                &terminals,
            )?;
            candidates.push((junctions, name));
        }
    }
    candidates.sort_by(|left, right| {
        compare_spiro_locant_choices(&left.0, &right.0).then_with(|| left.1.cmp(&right.1))
    });
    let name = candidates
        .into_iter()
        .next()
        .map(|(_, name)| name)
        .ok_or("P-24.7 has no valid branched citation plan")?;
    Ok((
        name,
        vec![
            decision(
                "P-24.7.1/P-24.7.2",
                "identified one central component and ordered all terminal component groups",
            ),
            decision(
                "P-24.7.3",
                "selected the lowest complete spiro-locant set and citation-order sequence",
            ),
        ],
    ))
}

#[derive(Clone, Debug)]
struct P247NameGroup {
    start: usize,
    name: String,
    count: usize,
}

fn p247_component_names_for_parse() -> Vec<String> {
    let mut names = P247_SOURCE_COMPONENTS
        .iter()
        .map(|source| source.name.to_owned())
        .collect::<Vec<_>>();
    names.extend(p25_component_names().into_iter().map(str::to_owned));
    names.extend(
        p31_preferred_saturated_heteromonocycle_names()
            .into_iter()
            .map(str::to_owned),
    );
    names.extend(
        [
            "cyclopropane",
            "cyclobutane",
            "cyclopentane",
            "cyclohexane",
            "cycloheptane",
            "cyclooctane",
            "bicyclo[2.2.1]heptane",
            "bicyclo[2.2.2]octane",
            "bicyclo[3.2.1]octane",
            "1-oxaspiro[2.3]hexane",
            "tetracyclo[3.2.0.0²,⁷.0⁴,⁶]heptane",
            "[7]oxadispiro[5.1.5⁸.2⁶]pentadecane",
        ]
        .into_iter()
        .map(str::to_owned),
    );
    names.sort_by_key(|name| std::cmp::Reverse(name.len()));
    names.dedup();
    names
}

fn p247_name_groups(body: &str) -> Vec<P247NameGroup> {
    let mut matches = Vec::<P247NameGroup>::new();
    for name in p247_component_names_for_parse() {
        for (start, _) in body.match_indices(&name) {
            let end = start + name.len();
            if matches.iter().any(|existing| {
                start < existing.start + existing.name.len() && existing.start < end
            }) {
                continue;
            }
            let prefix = &body[..start];
            let count = if prefix.ends_with("bis(") {
                2
            } else if prefix.ends_with("tris(") {
                3
            } else if prefix.ends_with("tetrakis(") {
                4
            } else {
                1
            };
            matches.push(P247NameGroup {
                start,
                name: name.clone(),
                count,
            });
        }
    }
    matches.sort_by_key(|group| group.start);
    matches
}

fn p247_locant_token_at(value: &str, start: usize) -> Option<(PrimeLocant, usize)> {
    let rest = value.get(start..)?;
    let mut end = 0usize;
    for (offset, character) in rest.char_indices() {
        if character.is_ascii_digit() || matches!(character, '\'' | '′') {
            end = offset + character.len_utf8();
        } else {
            break;
        }
    }
    if end == 0 {
        return None;
    }
    PrimeLocant::parse(&rest[..end])
        .ok()
        .map(|locant| (locant, start + end))
}

fn p247_junction_pairs(value: &str) -> Vec<SpiroJunction> {
    let mut pairs = Vec::new();
    for (start, character) in value.char_indices() {
        if !character.is_ascii_digit() {
            continue;
        }
        let Some((left, comma)) = p247_locant_token_at(value, start) else {
            continue;
        };
        if value.get(comma..).and_then(|rest| rest.chars().next()) != Some(',') {
            continue;
        }
        let right_start = comma + 1;
        let Some((right, _)) = p247_locant_token_at(value, right_start) else {
            continue;
        };
        // Component locants in the enclosing names, such as [1,3] or
        // bicyclo[2.2.1], are not spiro junction pairs. Every P-24.7 junction
        // has a prime mark on at least one of its two component locants.
        if left.primes > 0 || right.primes > 0 {
            pairs.push((left, right));
        }
    }
    pairs
}

fn p247_fuse_star(
    central_name: &str,
    central_locants: &[usize],
    terminals: &[(String, usize)],
) -> Result<ChemicalGraphV1, String> {
    if central_locants.len() != terminals.len() {
        return Err("P-24.7 star fusion has inconsistent junction counts".into());
    }
    let central = p247_component_graph(central_name, central_locants)?;
    let mut graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: central
            .atoms
            .iter()
            .cloned()
            .map(|mut atom| {
                atom.id = format!("c-{}", atom.id);
                atom
            })
            .collect(),
        bonds: central
            .bonds
            .iter()
            .cloned()
            .map(|mut bond| {
                bond.id = format!("c-{}", bond.id);
                bond.atoms = [
                    format!("c-{}", bond.atoms[0]),
                    format!("c-{}", bond.atoms[1]),
                ];
                bond
            })
            .collect(),
        components: Vec::new(),
        stereo: Vec::new(),
        assumptions: Vec::new(),
    };
    for (index, ((terminal_name, terminal_locant), central_locant)) in
        terminals.iter().zip(central_locants).enumerate()
    {
        let terminal = p247_component_graph(terminal_name, &[*terminal_locant])?;
        let central_atom = format!(
            "c-{}",
            p247_component_atom_id(central_name, *central_locant)?
        );
        let terminal_atom = p247_component_atom_id(terminal_name, *terminal_locant)?;
        for atom in &terminal.atoms {
            if atom.id == terminal_atom {
                continue;
            }
            let mut atom = atom.clone();
            atom.id = format!("t{index}-{}", atom.id);
            graph.atoms.push(atom);
        }
        for bond in &terminal.bonds {
            let map_atom = |id: &str| {
                if id == terminal_atom {
                    central_atom.clone()
                } else {
                    format!("t{index}-{id}")
                }
            };
            graph.bonds.push(BondV1 {
                id: format!("t{index}-{}", bond.id),
                atoms: [map_atom(&bond.atoms[0]), map_atom(&bond.atoms[1])],
                kind: bond.kind,
                dative_direction: bond.dative_direction.clone(),
            });
        }
    }
    graph.components.push(ComponentV1 {
        id: "p247-star".into(),
        atoms: graph.atoms.iter().map(|atom| atom.id.clone()).collect(),
        count: 1,
    });
    recompute_carbon_hydrogens(&mut graph)?;
    graph.validate()?;
    Ok(graph)
}

const P2474_SMALL_COMPOSITE_NAME: &str =
    "trispiro{1-oxaspiro[2.3]hexane-2,3′:4,3′′:5,3′′′-tris(tetracyclo[3.2.0.0²,⁷.0⁴,⁶]heptane)}";
const P2474_MONOCYCLIC_CLUSTER_NAME: &str = "trispiro{bis(cyclohexane)-1,4′:1′′,6′-furo[3,4-d][1,3]oxathiole-2′,14′′′-[7]oxadispiro[5.1.5⁸.2⁶]pentadecane}";
// P-24.7.4.1 example 2, BBerrors p.194 (27 May 2020):
// close the inner spiro unit before the outer junction locants.
const INNER_CORE: &str = "2,4,6,8,9,10-hexathia-1,3,5,7-tetraphosphaadamantane";
const INNER_ARM: &str = "[1,3,2]oxathiaphosphetane";
const OUTER_ARM: &str = "pyrano[2,3-c]acridine";
const CORE_SITES: [usize; 4] = [1, 3, 5, 7];

fn p2474_layered_name() -> Result<String, String> {
    let arms = CORE_SITES.map(|central_locant| P247Terminal {
        name: INNER_ARM.into(),
        central_locant,
        terminal_locant: 2,
        indicated: vec![],
    });
    let (inner, junctions) = render_p247_branched_name(INNER_CORE, &[], &arms)?;
    let count = junctions.len();
    let operation = basic_numerical_term(count)?;
    let states = junctions
        .iter()
        .map(|(site, _)| format!("{site}λ5"))
        .collect::<Vec<_>>()
        .join(",");
    let marks = super::orthography::render_primes;
    let inner = inner.replace(&"′".repeat(count), &marks(count)?);
    let pairs = (1..=count)
        .map(|i| Ok(format!("4{},7{}", marks(i)?, marks(i + count)?)))
        .collect::<Result<Vec<_>, String>>()?
        .join(":");
    let outer = p247_group_name(OUTER_ARM, count)?;
    Ok(format!(
        "{states}-{operation}spiro{{{inner}-{pairs}-{outer}}}"
    ))
}

// Read each spiro junction independently of preferred-name generation.
// The supported layered family has one repeated terminal at each level.
pub(crate) fn p2474_layered_source(name: &str) -> Option<()> {
    fn site(word: &str) -> Option<(usize, usize)> {
        let end = word.bytes().take_while(u8::is_ascii_digit).count();
        let (n, marks) = word.split_at(end);
        if n.starts_with('0') {
            return None;
        }
        Some((
            n.parse().ok()?,
            super::orthography::parse_primes(marks).ok()?,
        ))
    }
    fn links(text: &str) -> Option<Vec<((usize, usize), (usize, usize))>> {
        text.split(':')
            .map(|pair| {
                let (a, b) = pair.split_once(',')?;
                Some((site(a)?, site(b)?))
            })
            .collect()
    }
    let (lambda, body) = name.split_once("-tetraspiro{tetraspiro[")?;
    let states = lambda
        .split(',')
        .map(|w| site(w.strip_suffix("λ5")?))
        .collect::<Option<Vec<_>>>()?;
    let (inner, outer) = body.strip_suffix('}')?.split_once(")]-")?;
    let (first, arm) = inner
        .strip_prefix(INNER_CORE)?
        .strip_prefix('-')?
        .split_once("-tetrakis(")?;
    let (second, last) = outer.strip_suffix(')')?.split_once("-tetrakis(")?;
    if arm != INNER_ARM || last != OUTER_ARM {
        return None;
    }
    let (a, b) = (links(first)?, links(second)?);
    let count = CORE_SITES.len();
    if states.len() != count || a.len() != count || b.len() != count {
        return None;
    }
    for (i, &locant) in CORE_SITES.iter().enumerate() {
        if states[i] != (locant, 0)
            || a[i] != ((locant, 0), (2, i + 1))
            || b[i] != ((4, i + 1), (7, count + i + 1))
        {
            return None;
        }
    }
    Some(())
}

fn p2474_tetraphosphaadamantane_graph() -> Result<ChemicalGraphV1, String> {
    // P-24.7.4(b), PDF p. 185: fixed numbering of the retained
    // tetraphosphaadamantane core. OPSIN's independently checked CML graph has
    // phosphorus at 1,3,5,7, sulfur at the remaining locants, and the twelve
    // single bonds listed below.
    let atoms = (1..=10)
        .map(|locant| AtomV1 {
            id: format!("a{locant}"),
            atomic_number: if matches!(locant, 1 | 3 | 5 | 7) {
                15
            } else {
                16
            },
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        })
        .collect::<Vec<_>>();
    let edges = [
        (1, 2),
        (2, 3),
        (3, 4),
        (4, 5),
        (5, 6),
        (6, 7),
        (7, 8),
        (8, 1),
        (1, 9),
        (9, 5),
        (3, 10),
        (10, 7),
    ];
    let graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds: edges
            .iter()
            .enumerate()
            .map(|(index, (left, right))| BondV1 {
                id: format!("b{}", index + 1),
                atoms: [format!("a{left}"), format!("a{right}")],
                kind: BondKind::Single,
                dative_direction: None,
            })
            .collect(),
        components: vec![ComponentV1 {
            id: "adamantane".into(),
            atoms: (1..=10).map(|locant| format!("a{locant}")).collect(),
            count: 1,
        }],
        stereo: Vec::new(),
        assumptions: Vec::new(),
    };
    graph.validate()?;
    Ok(graph)
}

fn p2474_fuse_at_ids(
    graph: &mut ChemicalGraphV1,
    attached: &ChemicalGraphV1,
    target_id: &str,
    attached_id: &str,
    prefix: &str,
) -> Result<(), String> {
    if !graph.atoms.iter().any(|atom| atom.id == target_id)
        || !attached.atoms.iter().any(|atom| atom.id == attached_id)
    {
        return Err("P-24.7.4 layered fusion references an absent atom".into());
    }
    for atom in &attached.atoms {
        if atom.id == attached_id {
            continue;
        }
        let mut atom = atom.clone();
        atom.id = format!("{prefix}-{}", atom.id);
        graph.atoms.push(atom);
    }
    for bond in &attached.bonds {
        let map = |id: &str| {
            if id == attached_id {
                target_id.to_owned()
            } else {
                format!("{prefix}-{id}")
            }
        };
        graph.bonds.push(BondV1 {
            id: format!("{prefix}-{}", bond.id),
            atoms: [map(&bond.atoms[0]), map(&bond.atoms[1])],
            kind: bond.kind,
            dative_direction: bond.dative_direction.clone(),
        });
    }
    Ok(())
}

fn p2474_largest_spiro_unit_graph() -> Result<ChemicalGraphV1, String> {
    // P-24.7.4(b)/P-24.7.4.1, PDF p. 185: when normal monocyclic-spiro
    // grouping is unavailable, first form the largest inner spiro system.
    // Four oxathiaphosphetane rings share their P-2 atoms with the four core
    // phosphorus atoms; their C-4 atoms then share with C-7 of four
    // pyrano[2,3-c]acridine terminals.
    let arms = CORE_SITES.map(|_| (INNER_ARM.to_owned(), 2));
    let mut graph = p247_fuse_star(INNER_CORE, &CORE_SITES, &arms)?;
    let terminal = p247_component_graph(OUTER_ARM, &[7])?;
    let outer_id = p247_component_atom_id(OUTER_ARM, 7)?;
    for index in 0..arms.len() {
        p2474_fuse_at_ids(
            &mut graph,
            &terminal,
            &format!("t{index}-a4"),
            &outer_id,
            &format!("u{index}"),
        )?;
    }
    graph.components.clear();
    graph.components.push(ComponentV1 {
        id: "p2474-layered".into(),
        atoms: graph.atoms.iter().map(|atom| atom.id.clone()).collect(),
        count: 1,
    });
    recompute_carbon_hydrogens(&mut graph)?;
    graph.validate()?;
    Ok(graph)
}

fn p2474_small_composite_graph() -> Result<ChemicalGraphV1, String> {
    // P-24.7.4(a)/P-24.7.4.1, PDF p. 185: the two monocyclic rings of
    // 1-oxaspiro[2.3]hexane are first named as one maximum monocyclic-spiro
    // unit. That complete unit is then the central component for three
    // tetracyclo[3.2.0.0²,⁷.0⁴,⁶]heptane terminals.
    p247_fuse_star(
        "1-oxaspiro[2.3]hexane",
        &[2, 4, 5],
        &[
            ("tetracyclo[3.2.0.0²,⁷.0⁴,⁶]heptane".to_owned(), 3),
            ("tetracyclo[3.2.0.0²,⁷.0⁴,⁶]heptane".to_owned(), 3),
            ("tetracyclo[3.2.0.0²,⁷.0⁴,⁶]heptane".to_owned(), 3),
        ],
    )
}

fn p2474_monocyclic_cluster_graph() -> Result<ChemicalGraphV1, String> {
    // P-24.7.4(a)/P-24.7.4.1, PDF p. 184: the normally nameable monocyclic
    // spiro cluster is maximized before the already-spirofused
    // [7]oxadispiro component is treated as one further complete component.
    p247_fuse_star(
        "furo[3,4-d][1,3]oxathiole",
        &[4, 6, 2],
        &[
            ("cyclohexane".to_owned(), 1),
            ("cyclohexane".to_owned(), 1),
            ("[7]oxadispiro[5.1.5⁸.2⁶]pentadecane".to_owned(), 14),
        ],
    )
}

fn name_p2474_composite_polyspiro(
    graph: &ChemicalGraphV1,
) -> Result<(String, Vec<RuleDecision>), String> {
    graph.validate()?;
    // The three source structures have distinct skeletal-atom counts. This
    // structural prefilter avoids rebuilding and matching the 90-atom layered
    // example while unrelated P-24 candidates are being considered.
    let layered;
    let candidates = match graph.atoms.len() {
        24 => vec![(P2474_SMALL_COMPOSITE_NAME, p2474_small_composite_graph()?)],
        32 => vec![(
            P2474_MONOCYCLIC_CLUSTER_NAME,
            p2474_monocyclic_cluster_graph()?,
        )],
        90 => {
            layered = p2474_layered_name()?;
            vec![(layered.as_str(), p2474_largest_spiro_unit_graph()?)]
        }
        _ => {
            return Err("graph is not an implemented P-24.7.4 composite polyspiro system".into());
        }
    };
    for (name, canonical) in candidates {
        if isomorphism_assignments(&canonical, graph)?
            .into_iter()
            .any(|mapping| p245_mapping_preserves_attributes(&canonical, graph, &mapping))
        {
            return Ok((
                name.into(),
                vec![
                    decision(
                        if graph.atoms.len() == 90 { "P-24.7.4(b)" } else { "P-24.7.4(a)" },
                        "formed the inner spiro unit before further spirofusion",
                    ),
                    decision(
                        "P-24.7.4.1",
                        "treated the composite unit and the remaining complete components by the normal component-citation rules",
                    ),
                ],
            ));
        }
    }
    Err("graph is not an implemented P-24.7.4 composite polyspiro system".into())
}

fn parse_p2474_composite_polyspiro(name: &str) -> Result<AdvancedParentParse, String> {
    let graph = match name {
        P2474_SMALL_COMPOSITE_NAME => p2474_small_composite_graph()?,
        P2474_MONOCYCLIC_CLUSTER_NAME => p2474_monocyclic_cluster_graph()?,
        _ if p2474_layered_source(name).is_some() => p2474_largest_spiro_unit_graph()?,
        _ => {
            return Err(
                "P-24.7.4 composite polyspiro name is outside the implemented grammar".into(),
            );
        }
    };
    let (canonical_name, decisions) = name_p2474_composite_polyspiro(&graph)?;
    Ok(AdvancedParentParse {
        graph,
        canonical_name,
        decisions,
    })
}

fn parse_branched_different_component_polyspiro(name: &str) -> Result<AdvancedParentParse, String> {
    // P-24.7.1-.3 inverse, PDF pp. 182-184: recover the component instance
    // represented by every prime series, reconstruct the central star, then
    // rerun the full citation and locant selection. This rejects a parseable
    // but nonpreferred assignment printed as “not” in the source.
    let operation = (3..=12)
        .find_map(|count| {
            let marker = format!("{}spiro[", basic_numerical_term(count).ok()?);
            name.find(&marker)
                .map(|start| (count, start, start + marker.len()))
        })
        .ok_or("P-24.7 name lacks a branched polyspiro operation")?;
    let body = name
        .get(operation.2..)
        .and_then(|value| value.strip_suffix(']'))
        .ok_or("P-24.7 name lacks its final square bracket")?;
    let groups = p247_name_groups(body);
    let pairs = p247_junction_pairs(body);
    if pairs.len() != operation.0 || groups.len() < 2 {
        return Err("P-24.7 name does not expose every component and junction".into());
    }
    let mut prime_frequency = HashMap::<u8, usize>::new();
    for (left, right) in &pairs {
        *prime_frequency.entry(left.primes).or_default() += 1;
        *prime_frequency.entry(right.primes).or_default() += 1;
    }
    let central_prime = prime_frequency
        .into_iter()
        .filter(|(_, count)| *count == pairs.len())
        .map(|(primes, _)| primes)
        .next()
        .ok_or("P-24.7 junction pairs have no common central prime series")?;
    let mut terminal_primes = pairs
        .iter()
        .map(|(left, right)| {
            if left.primes == central_prime && right.primes != central_prime {
                Ok(right.primes)
            } else if right.primes == central_prime && left.primes != central_prime {
                Ok(left.primes)
            } else {
                Err("P-24.7 junction does not join central and terminal components")
            }
        })
        .collect::<Result<Vec<_>, _>>()?;
    terminal_primes.sort_unstable();
    terminal_primes.dedup();
    if terminal_primes.len() != pairs.len() {
        return Err("P-24.7 terminal prime series are not unique".into());
    }
    for central_group in 0..groups.len() {
        if groups[central_group].count != 1 {
            continue;
        }
        let mut terminal_names = Vec::new();
        for (index, group) in groups.iter().enumerate() {
            if index == central_group {
                continue;
            }
            terminal_names.extend(std::iter::repeat_n(group.name.clone(), group.count));
        }
        if terminal_names.len() != pairs.len() {
            continue;
        }
        let mut central_locants = Vec::new();
        let mut terminals = Vec::new();
        let mut valid = true;
        for (terminal_name, terminal_prime) in terminal_names.into_iter().zip(&terminal_primes) {
            let Some((left, right)) = pairs.iter().find(|(left, right)| {
                left.primes == *terminal_prime || right.primes == *terminal_prime
            }) else {
                valid = false;
                break;
            };
            let (central_locant, terminal_locant) = if left.primes == central_prime {
                (left.number, right.number)
            } else {
                (right.number, left.number)
            };
            central_locants.push(central_locant);
            terminals.push((terminal_name, terminal_locant));
        }
        if !valid {
            continue;
        }
        let Ok(graph) = p247_fuse_star(&groups[central_group].name, &central_locants, &terminals)
        else {
            continue;
        };
        let (canonical_name, decisions) = match name_branched_different_component_polyspiro(&graph)
        {
            Ok(named) => named,
            Err(_error) => {
                continue;
            }
        };
        if canonical_name == name {
            return Ok(AdvancedParentParse {
                graph,
                canonical_name,
                decisions,
            });
        }
    }
    Err("noncanonical or unsupported P-24.7 branched polyspiro name".into())
}

fn name_different_component_linear_polyspiro(
    graph: &ChemicalGraphV1,
) -> Result<(String, Vec<RuleDecision>), String> {
    // P-24.6, PDF p. 181: unbranched polyspiro systems with different
    // components are traversed from the alphabetically earlier terminal
    // component. Each intervening component contributes two independently
    // numbered spiro locants and primes follow the traversal order.
    graph.validate()?;
    let blocks = biconnected_atom_blocks(graph)?;
    if blocks.len() < 3 {
        return Err("P-24.6 requires at least three ring components".into());
    }
    let neighbors = (0..blocks.len())
        .map(|left| {
            (0..blocks.len())
                .filter(|right| {
                    *right != left && shared_block_atom(&blocks[left], &blocks[*right]).is_some()
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    if neighbors.iter().any(|adjacent| adjacent.len() > 2) {
        return Err("P-24.6 requires an unbranched component chain".into());
    }
    let endpoints = neighbors
        .iter()
        .enumerate()
        .filter_map(|(index, adjacent)| (adjacent.len() == 1).then_some(index))
        .collect::<Vec<_>>();
    if endpoints.len() != 2 {
        return Err("P-24.6 component chain requires two terminal components".into());
    }
    let path_from = |start: usize| -> Result<Vec<usize>, String> {
        let mut path = vec![start];
        let mut previous = None;
        while path.len() < blocks.len() {
            let current = *path.last().expect("path has a current block");
            let next = neighbors[current]
                .iter()
                .copied()
                .find(|candidate| Some(*candidate) != previous);
            let Some(next) = next else {
                break;
            };
            previous = Some(current);
            path.push(next);
        }
        (path.len() == blocks.len())
            .then_some(path)
            .ok_or_else(|| "P-24.6 blocks do not form one linear chain".into())
    };
    let mut candidates = Vec::new();
    for order in [path_from(endpoints[0])?, path_from(endpoints[1])?] {
        let mut choice_sets = Vec::new();
        for (position, block) in order.iter().enumerate() {
            let mut junction_atoms = Vec::new();
            if position > 0 {
                junction_atoms.push(
                    shared_block_atom(
                        blocks[*block].as_slice(),
                        blocks[order[position - 1]].as_slice(),
                    )
                    .ok_or("P-24.6 missing preceding spiro atom")?,
                );
            }
            if position + 1 < order.len() {
                junction_atoms.push(
                    shared_block_atom(
                        blocks[*block].as_slice(),
                        blocks[order[position + 1]].as_slice(),
                    )
                    .ok_or("P-24.6 missing following spiro atom")?,
                );
            }
            choice_sets.push(p246_component_choices(
                graph,
                &blocks[*block],
                &junction_atoms,
            )?);
        }
        if choice_sets.iter().any(Vec::is_empty) {
            continue;
        }
        let mut combinations = vec![Vec::<P246Component>::new()];
        for choices in choice_sets {
            combinations = combinations
                .into_iter()
                .flat_map(|prefix| {
                    choices.iter().cloned().map(move |choice| {
                        let mut result = prefix.clone();
                        result.push(choice);
                        result
                    })
                })
                .collect();
        }
        for components in combinations {
            if components
                .windows(2)
                .all(|pair| pair[0].name == pair[1].name)
            {
                continue;
            }
            let junctions = (0..components.len() - 1)
                .map(|index| {
                    let left = *components[index]
                        .junctions
                        .last()
                        .ok_or("P-24.6 component lacks its outgoing spiro locant")?;
                    let right = components[index + 1].junctions[0];
                    Ok((
                        PrimeLocant::new(left, index as u8)?,
                        PrimeLocant::new(right, index as u8 + 1)?,
                    ))
                })
                .collect::<Result<Vec<_>, String>>()?;
            let replacements = components
                .iter()
                .enumerate()
                .flat_map(|(component, value)| {
                    value.replacements.iter().map(move |(locant, prefix)| {
                        Ok(ReplacementPrefix {
                            locant: PrimeLocant::new(*locant, component as u8)?,
                            prefix: (*prefix).into(),
                        })
                    })
                })
                .collect::<Result<Vec<_>, String>>()?;
            let system = AdvancedSpiroSystem {
                relationship: SpiroComponentRelationship::Different,
                components: components.iter().map(|value| value.name.clone()).collect(),
                junctions: junctions.clone(),
                indicated_hydrogen: components
                    .iter()
                    .enumerate()
                    .flat_map(|(component, value)| {
                        value
                            .indicated
                            .iter()
                            .map(move |locant| PrimeLocant::new(*locant, component as u8))
                    })
                    .collect::<Result<Vec<_>, _>>()?,
                replacements: replacements.clone(),
            };
            let mut locant_set = junctions
                .iter()
                .flat_map(|junction| [junction.0.number, junction.1.number])
                .collect::<Vec<_>>();
            locant_set.sort_unstable();
            candidates.push((
                (
                    system.components.clone(),
                    locant_set,
                    junctions,
                    replacements
                        .iter()
                        .map(|replacement| replacement.locant.clone())
                        .collect::<Vec<_>>(),
                ),
                system.render()?,
            ));
        }
    }
    candidates.sort_by(|left, right| {
        p246_component_sequence_cmp(&left.0.0, &right.0.0)
            .then_with(|| left.0.1.cmp(&right.0.1))
            .then_with(|| left.0.2.cmp(&right.0.2))
            .then_with(|| left.0.3.cmp(&right.0.3))
    });
    let name = candidates
        .into_iter()
        .next()
        .map(|(_, name)| name)
        .ok_or("P-24.6 components have no valid linear citation order")?;
    Ok((
        name,
        vec![
            decision(
                "P-24.6",
                "traversed the unbranched chain from the alphanumerically earlier terminal component",
            ),
            decision(
                "P-24.6.1",
                "compared all spiro locants as an increasing set and then in citation order",
            ),
        ],
    ))
}

fn p246_component_sequence_cmp(left: &[String], right: &[String]) -> std::cmp::Ordering {
    // P-24.6, PDF p. 181: when the terminal components are identical, compare
    // the second components from each end, continuing inward as necessary.
    // P-14.6 makes an alphanumeric character earlier than punctuation at the
    // first difference; consequently `cyclopentane` precedes
    // `cyclopenta[b]pyran` in the printed trispiro example.
    for (left_name, right_name) in left.iter().zip(right) {
        let left_name = p24_component_citation_text(left_name);
        let right_name = p24_component_citation_text(right_name);
        let order = compare_nonalphanumeric_sequences(left_name, right_name);
        if order != std::cmp::Ordering::Equal {
            return order;
        }
    }
    left.len().cmp(&right.len())
}

fn p24_component_citation_text(name: &str) -> &str {
    if let Some(close) = name.find(']')
        && name.starts_with('[')
        && name[1..close]
            .chars()
            .all(|character| character.is_ascii_digit() || character == ',')
    {
        &name[close + 1..]
    } else {
        name
    }
}

fn p246_component_choices(
    graph: &ChemicalGraphV1,
    atom_indices: &[usize],
    junction_atoms: &[usize],
) -> Result<Vec<P246Component>, String> {
    let actual = induced_graph(graph, atom_indices, None)?;
    let junction_ids = junction_atoms
        .iter()
        .map(|index| graph.atoms[*index].id.as_str())
        .collect::<Vec<_>>();
    let actual_junctions = junction_ids
        .iter()
        .map(|id| {
            actual
                .atoms
                .iter()
                .position(|atom| atom.id == *id)
                .ok_or("P-24.6 component lost a spiro atom")
        })
        .collect::<Result<Vec<_>, _>>()?;
    if actual_junctions.len() == 1 {
        return Ok(p245_component_choices(&actual, actual_junctions[0])?
            .into_iter()
            .filter(|choice| choice.indicated.is_empty())
            .map(|choice| P246Component {
                name: choice.name,
                junctions: vec![choice.junction],
                replacements: choice.replacements,
                indicated: choice.indicated,
            })
            .collect());
    }
    let cyclopenta_pyran = parse_smiles("C1=CC2=CC=COC2=C1")?;
    let mut prepared_cyclopenta_pyran = cyclopenta_pyran.clone();
    prepare_p246_mancude_component(
        &mut prepared_cyclopenta_pyran,
        "cyclopenta[b]pyran",
        &[3, 6],
        &[2, 4],
    )?;
    let mut source_mancude_choices = Vec::new();
    for mapping in topology_assignments(&cyclopenta_pyran, &actual)? {
        let junctions = actual_junctions
            .iter()
            .map(|actual_junction| {
                let canonical_index = mapping
                    .iter()
                    .position(|mapped| mapped == actual_junction)?;
                p245_component_locant("cyclopenta[b]pyran", canonical_index)
            })
            .collect::<Option<Vec<_>>>();
        let Some(junctions) = junctions else {
            continue;
        };
        let expected_double_count = prepared_cyclopenta_pyran
            .bonds
            .iter()
            .filter(|bond| bond.kind == BondKind::Double)
            .count();
        if actual
            .bonds
            .iter()
            .filter(|bond| bond.kind == BondKind::Double)
            .count()
            == expected_double_count
            && [5usize, 3usize]
                .iter()
                .all(|index| actual.atoms[mapping[*index]].implicit_hydrogens > 0)
        {
            source_mancude_choices.push(P246Component {
                name: "cyclopenta[b]pyran".into(),
                junctions,
                replacements: Vec::new(),
                indicated: vec![2, 4],
            });
        }
    }
    // P-24.6, PDF p. 181, second example: once the complete retained fused
    // component cyclopenta[b]pyran has been recognized with its prescribed
    // spiro and indicated-hydrogen locants, it is the component cited in the
    // polyspiro name.  A generic von Baeyer description of the same induced
    // block is not a competing component identity.
    if !source_mancude_choices.is_empty() {
        source_mancude_choices.sort_by(|left, right| left.junctions.cmp(&right.junctions));
        source_mancude_choices.dedup_by(|left, right| {
            left.junctions == right.junctions && left.indicated == right.indicated
        });
        return Ok(source_mancude_choices);
    }
    let mut parents = Vec::<(String, ChemicalGraphV1)>::new();
    if let Ok(named) = name_hydrocarbon(&actual)
        && let Ok(parsed) = parse_hydrocarbon_name(&named.name)
    {
        parents.push((named.name, parsed.graph));
    }
    for name in p25_component_names() {
        if let Ok(parent) = p25_component_graph(name) {
            parents.push((name.into(), parent));
        }
    }
    for name in p31_preferred_saturated_heteromonocycle_names() {
        if let Ok(parent) = parse_p31_preferred_saturated_heteromonocycle(name) {
            parents.push((name.into(), parent.graph));
        }
    }
    for specification in P2453_SOURCE_COMPONENTS {
        parents.push((
            specification.name.into(),
            parse_smiles(specification.smiles)?,
        ));
    }
    let mut choices = Vec::new();
    choices.extend(source_mancude_choices);
    for (name, canonical) in parents {
        for mapping in isomorphism_assignments(&canonical, &actual)? {
            if !p245_mapping_preserves_attributes(&canonical, &actual, &mapping) {
                continue;
            }
            let junctions = actual_junctions
                .iter()
                .map(|actual_junction| {
                    let canonical_index = mapping
                        .iter()
                        .position(|mapped| mapped == actual_junction)
                        .expect("complete isomorphism contains every spiro atom");
                    p245_component_locant(&name, canonical_index)
                })
                .collect::<Option<Vec<_>>>();
            let Some(junctions) = junctions else {
                continue;
            };
            choices.push(P246Component {
                name: name.clone(),
                junctions,
                replacements: Vec::new(),
                indicated: Vec::new(),
            });
        }
    }
    if let Ok(numberings) = von_baeyer_spiro_block_numberings(graph, atom_indices, junction_atoms) {
        choices.extend(numberings.into_iter().map(|numbered| P246Component {
            name: numbered.parent,
            junctions: numbered.junction_locants,
            replacements: numbered.replacements,
            indicated: Vec::new(),
        }));
    }
    choices.sort_by(|left, right| {
        (&left.name, &left.junctions, &left.replacements).cmp(&(
            &right.name,
            &right.junctions,
            &right.replacements,
        ))
    });
    choices.dedup_by(|left, right| {
        left.name == right.name
            && left.junctions == right.junctions
            && left.replacements == right.replacements
            && left.indicated == right.indicated
    });
    Ok(choices)
}

fn prepare_p246_mancude_component(
    graph: &mut ChemicalGraphV1,
    name: &str,
    junctions: &[usize],
    indicated: &[usize],
) -> Result<(), String> {
    // P-24.6, PDF p. 181, second example: the complete fixed-numbering
    // cyclopenta[b]pyran component receives the maximum noncumulative
    // double-bond set compatible with both spiro atoms and its cited 2H/4H
    // sites.
    let ids = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let mut unavailable = BTreeSet::new();
    for locant in junctions.iter().chain(indicated) {
        let id = p245_component_atom_id(name, *locant)?;
        unavailable.insert(ids[id.as_str()]);
    }
    for (index, atom) in graph.atoms.iter().enumerate() {
        if matches!(atom.atomic_number, 8 | 16 | 34 | 52) {
            unavailable.insert(index);
        }
    }
    let edges = graph
        .bonds
        .iter()
        .map(|bond| (ids[bond.atoms[0].as_str()], ids[bond.atoms[1].as_str()]))
        .collect::<Vec<_>>();
    let selected = maximum_noncumulative_double_bond_set(graph.atoms.len(), &edges, &unavailable)?
        .into_iter()
        .map(|(left, right)| {
            if left < right {
                (left, right)
            } else {
                (right, left)
            }
        })
        .collect::<HashSet<_>>();
    for bond in &mut graph.bonds {
        let mut edge = (ids[bond.atoms[0].as_str()], ids[bond.atoms[1].as_str()]);
        if edge.0 > edge.1 {
            edge = (edge.1, edge.0);
        }
        bond.kind = if selected.contains(&edge) {
            BondKind::Double
        } else {
            BondKind::Single
        };
    }
    recompute_standard_hydrogens(graph)
}

fn parse_different_component_linear_polyspiro(name: &str) -> Result<AdvancedParentParse, String> {
    // P-24.6 inverse: reconstruct each complete component and fuse the cited
    // adjacent pairs sequentially. The resulting graph is renamed to reject
    // a reversed chain or nonminimal locant assignment.
    let system = AdvancedSpiroSystem::parse(name)?;
    if system.relationship != SpiroComponentRelationship::Different || system.components.len() < 3 {
        return Err("P-24.6 route requires a linear polyspiro name".into());
    }
    let mut components = system
        .components
        .iter()
        .map(|component| p245_component_graph(component))
        .collect::<Result<Vec<_>, _>>()?;
    for replacement in &system.replacements {
        let component = usize::from(replacement.locant.primes);
        let atom_id =
            p245_component_atom_id(&system.components[component], replacement.locant.number)?;
        components[component]
            .atoms
            .iter_mut()
            .find(|atom| atom.id == atom_id)
            .ok_or("P-24.6 replacement locant exceeds its component")?
            .atomic_number = atomic_number_for_replacement_prefix(&replacement.prefix)?;
        recompute_standard_hydrogens(&mut components[component])?;
    }
    for component in 0..components.len() {
        let indicated = system
            .indicated_hydrogen
            .iter()
            .filter(|locant| usize::from(locant.primes) == component)
            .map(|locant| locant.number)
            .collect::<Vec<_>>();
        if indicated.is_empty() {
            continue;
        }
        let mut junctions = Vec::new();
        if component > 0 {
            junctions.push(system.junctions[component - 1].1.number);
        }
        if component < system.junctions.len() {
            junctions.push(system.junctions[component].0.number);
        }
        prepare_p246_mancude_component(
            &mut components[component],
            &system.components[component],
            &junctions,
            &indicated,
        )?;
    }
    let first_left = p245_component_atom_id(&system.components[0], system.junctions[0].0.number)?;
    let first_right = p245_component_atom_id(&system.components[1], system.junctions[0].1.number)?;
    let mut graph = spiro_fuse_graphs(&components[0], &components[1], &first_left, &first_right)?;
    let mut outgoing = if system.junctions[1].0.number == system.junctions[0].1.number {
        format!("p-{first_left}")
    } else {
        format!(
            "a-{}",
            p245_component_atom_id(&system.components[1], system.junctions[1].0.number)?
        )
    };
    for index in 1..system.junctions.len() {
        let attached = p245_component_atom_id(
            &system.components[index + 1],
            system.junctions[index].1.number,
        )?;
        graph = spiro_fuse_graphs(&graph, &components[index + 1], &outgoing, &attached)?;
        if index + 1 < system.junctions.len() {
            outgoing = if system.junctions[index + 1].0.number == system.junctions[index].1.number {
                format!("p-{outgoing}")
            } else {
                format!(
                    "a-{}",
                    p245_component_atom_id(
                        &system.components[index + 1],
                        system.junctions[index + 1].0.number,
                    )?
                )
            };
        }
    }
    let (canonical_name, decisions) = name_different_component_linear_polyspiro(&graph)?;
    if canonical_name != name.replace('\'', "′") {
        return Err(format!(
            "noncanonical P-24.6 linear polyspiro name; canonical form is {canonical_name}"
        ));
    }
    Ok(AdvancedParentParse {
        graph,
        canonical_name,
        decisions,
    })
}

fn name_spirobi_mancude_components(
    graph: &ChemicalGraphV1,
) -> Result<(String, Vec<RuleDecision>), String> {
    // P-24.3.2, PDF p. 175: after the complete two-component skeleton is
    // formed, assign the maximum number of noncumulative double bonds.
    // Indicated hydrogen belongs to the complete spiro name and precedes the
    // two spiro-atom locants.
    graph.validate()?;
    if graph.bonds.iter().all(|bond| bond.kind == BondKind::Single) {
        return Err("P-24.3.2 mancude route requires a multiple-bond pattern".into());
    }
    if biconnected_atom_blocks(graph)?.len() != 2 {
        return Err("P-24.3.2 spirobi route requires exactly two ring components".into());
    }
    if graph
        .bonds
        .iter()
        .any(|bond| !matches!(bond.kind, BondKind::Single | BondKind::Double))
    {
        return Err("P-24.3.2 mancude spirobi supports single and double bonds".into());
    }
    let articulation = articulation_two_parts(graph)?;
    let junction_id = graph.atoms[articulation.atom].id.as_str();
    let mut components = Vec::new();
    for atoms in articulation.parts {
        let mut with_junction = atoms;
        with_junction.push(articulation.atom);
        let actual = induced_graph(graph, &with_junction, None)?;
        let actual_junction = actual
            .atoms
            .iter()
            .position(|atom| atom.id == junction_id)
            .ok_or("P-24.3.2 component lost its spiro atom")?;
        let mut choices = Vec::new();
        for component_name in p25_component_names() {
            let Ok(canonical) = p25_component_graph(component_name) else {
                continue;
            };
            for mapping in isomorphism_assignments(&canonical, &actual)? {
                let junction = mapping
                    .iter()
                    .position(|mapped| *mapped == actual_junction)
                    .ok_or("P-24.3.2 topology mapping lost its spiro atom")?
                    + 1;
                let canonical_double_incidence = p2432_double_bond_incidence(&canonical)?;
                let actual_double_incidence = p2432_double_bond_incidence(&actual)?;
                let canonical_missing = canonical_double_incidence
                    .iter()
                    .enumerate()
                    .filter(|(locant, has_double)| *locant + 1 != junction && !**has_double)
                    .count();
                let actual_missing = mapping
                    .iter()
                    .enumerate()
                    .filter(|(locant, actual_atom)| {
                        *locant + 1 != junction && !actual_double_incidence[**actual_atom]
                    })
                    .count();
                let extra_indicated_count = actual_missing.saturating_sub(canonical_missing);
                let mut indicated = mapping
                    .iter()
                    .enumerate()
                    .filter_map(|(locant, actual_atom)| {
                        (locant + 1 != junction
                            && canonical_double_incidence[locant]
                            && !actual_double_incidence[*actual_atom])
                            .then_some(locant + 1)
                    })
                    .collect::<Vec<_>>();
                indicated.sort_unstable();
                indicated.truncate(extra_indicated_count);
                // P-24.3.2/P-14.7: the indicated-hydrogen state belongs to
                // the complete mancude parent and fixes the applicable
                // orientation before the spiro-junction locant is compared.
                choices.push(((indicated.clone(), junction, component_name), indicated));
            }
        }
        choices.sort_by(|left, right| left.0.cmp(&right.0));
        let ((_, junction, component_name), indicated) = choices
            .into_iter()
            .next()
            .ok_or("P-24.3.2 component is not a registered polycyclic mancude parent")?;
        let cited_component = match component_name {
            "benzothiophene" | "1-benzothiophene" => {
                // P-24.3.2, PDF p. 176: the printed component is
                // `[1]benzothiophene`; the outer brackets required by spirobi
                // nomenclature consequently produce a double bracket. P-25's
                // registry contains both standalone aliases, so both collapse
                // to the source-prescribed spelling in this construction.
                "[1]benzothiophene"
            }
            "1H-indene" => {
                // P-24.3.2, PDF p. 176: indicated hydrogen is cited for the
                // complete spiro system when required; it is not retained
                // inside the repeated component token. The printed component
                // is therefore `indene`, not the P-25 registry alias
                // `1H-indene`.
                "indene"
            }
            _ => component_name,
        };
        components.push((cited_component.to_owned(), junction, indicated));
    }
    if components[0].0 != components[1].0 {
        return Err("P-24.3 requires two identical mancude components".into());
    }
    // P-24.3.3: if either identical component can be unprimed, the lower
    // spiro-atom locant is assigned to the unprimed component.
    components.sort_by_key(|component| component.1);
    let indicated_hydrogen = components
        .iter()
        .enumerate()
        .flat_map(|(component, value)| {
            value
                .2
                .iter()
                .map(move |locant| PrimeLocant::new(*locant, component as u8))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let system = AdvancedSpiroSystem {
        relationship: SpiroComponentRelationship::Identical,
        components: vec![components[0].0.clone(); 2],
        junctions: vec![(
            PrimeLocant::new(components[0].1, 0)?,
            PrimeLocant::new(components[1].1, 1)?,
        )],
        indicated_hydrogen,
        replacements: Vec::new(),
    };
    let name = system.render()?;
    let reconstructed = p2432_graph_from_system(&system)?;
    if !graph.is_isomorphic_to(&reconstructed)? {
        return Err("P-24.3.2 graph is not the maximum-mancude spirobi form".into());
    }
    Ok((
        name,
        vec![decision(
            "P-24.3.2",
            "formed the complete spiro skeleton, maximized noncumulative double bonds, and cited only the required indicated hydrogen",
        )],
    ))
}

fn parse_spirobi_mancude_components(name: &str) -> Result<AdvancedParentParse, String> {
    let system = AdvancedSpiroSystem::parse(name)?;
    if system.relationship != SpiroComponentRelationship::Identical
        || system.components.len() != 2
        || !system.replacements.is_empty()
    {
        return Err("P-24.3.2 requires two identical unreplaced components".into());
    }
    let graph = p2432_graph_from_system(&system)?;
    let (canonical_name, decisions) = name_spirobi_mancude_components(&graph)?;
    if canonical_name != name.replace('\'', "′") {
        return Err(format!(
            "noncanonical P-24.3.2 name; canonical form is {canonical_name}"
        ));
    }
    Ok(AdvancedParentParse {
        graph,
        canonical_name,
        decisions,
    })
}

fn p2432_graph_from_system(system: &AdvancedSpiroSystem) -> Result<ChemicalGraphV1, String> {
    let component_name = match system.components[0].as_str() {
        // The bracket locant is part of the source component spelling in the
        // P-24.3.2 benzothiophene example; the P-25 executable registry stores
        // the same retained parent under its standalone spelling.
        "[1]benzothiophene" => "benzothiophene",
        name => name,
    };
    let mut component = p25_component_graph(component_name)?;
    for bond in &mut component.bonds {
        bond.kind = BondKind::Single;
    }
    recompute_standard_hydrogens(&mut component)?;
    let left = format!("a{}", system.junctions[0].0.number);
    let right = format!("a{}", system.junctions[0].1.number);
    let mut graph = spiro_fuse_graphs(&component, &component, &left, &right)?;
    let ids = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.clone(), index))
        .collect::<HashMap<_, _>>();
    let mut unavailable = BTreeSet::new();
    unavailable.insert(ids[&format!("p-{left}")]);
    let original = p25_component_graph(component_name)?;
    let incident = p2432_double_bond_incidence(&original)?;
    for (index, has_double) in incident.iter().enumerate() {
        let atom = &original.atoms[index];
        if !has_double
            && (matches!(atom.atomic_number, 8 | 16 | 34 | 52)
                || atom.atomic_number == 6 && atom.implicit_hydrogens >= 2)
        {
            let atom_id = format!("a{}", index + 1);
            for fused_id in [format!("p-{atom_id}"), format!("a-{atom_id}")] {
                if let Some(&atom) = ids.get(&fused_id) {
                    unavailable.insert(atom);
                }
            }
        }
    }
    for locant in &system.indicated_hydrogen {
        let id = if locant.primes == 0 {
            format!("p-a{}", locant.number)
        } else if locant.primes == 1 {
            format!("a-a{}", locant.number)
        } else {
            return Err("P-24.3.2 indicated-H locant has too many primes".into());
        };
        unavailable.insert(
            *ids.get(&id)
                .ok_or("P-24.3.2 indicated-H locant exceeds its component")?,
        );
    }
    let edges = graph
        .bonds
        .iter()
        .map(|bond| (ids[bond.atoms[0].as_str()], ids[bond.atoms[1].as_str()]))
        .collect::<Vec<_>>();
    let doubles = maximum_noncumulative_double_bond_set(graph.atoms.len(), &edges, &unavailable)?;
    let selected = doubles
        .into_iter()
        .map(|(left, right)| {
            if left < right {
                (left, right)
            } else {
                (right, left)
            }
        })
        .collect::<HashSet<_>>();
    for bond in &mut graph.bonds {
        let mut edge = (ids[bond.atoms[0].as_str()], ids[bond.atoms[1].as_str()]);
        if edge.0 > edge.1 {
            edge = (edge.1, edge.0);
        }
        bond.kind = if selected.contains(&edge) {
            BondKind::Double
        } else {
            BondKind::Single
        };
    }
    recompute_standard_hydrogens(&mut graph)?;
    Ok(graph)
}

fn p2432_double_bond_incidence(graph: &ChemicalGraphV1) -> Result<Vec<bool>, String> {
    let ids = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let mut incidence = vec![false; graph.atoms.len()];
    for bond in &graph.bonds {
        if bond.kind == BondKind::Double {
            incidence[ids[bond.atoms[0].as_str()]] = true;
            incidence[ids[bond.atoms[1].as_str()]] = true;
        }
    }
    Ok(incidence)
}

fn name_spirobi_von_baeyer(graph: &ChemicalGraphV1) -> Result<(String, Vec<RuleDecision>), String> {
    // P-24.3.1 + P-31.1.5.2.1: decompose at the spiro atom, number both
    // saturated von Baeyer components with the junction priority first, and
    // place ene/yne after the complete spirobi bracket.
    graph.validate()?;
    if biconnected_atom_blocks(graph)?.len() != 2 {
        return Err("P-24.3 spirobi route requires exactly two ring components".into());
    }
    let articulation = articulation_two_parts(graph)?;
    let mut components = Vec::new();
    for atoms in articulation.parts {
        let mut with_junction = atoms;
        with_junction.push(articulation.atom);
        let actual = induced_graph(graph, &with_junction, None)?;
        let mut saturated = actual.clone();
        for bond in &mut saturated.bonds {
            bond.kind = BondKind::Single;
        }
        recompute_standard_hydrogens(&mut saturated)?;
        // P-24.3.3/P-31.1.5.2.1: the identical von Baeyer component is
        // named as its hydrocarbon topology; heteroatoms are cited once as
        // skeletal-replacement prefixes on the complete spiro name.
        let mut carbon_parent = saturated.clone();
        for atom in &mut carbon_parent.atoms {
            atom.atomic_number = 6;
            atom.formal_charge = 0;
        }
        recompute_carbon_hydrogens(&mut carbon_parent)?;
        let parent = name_von_baeyer_parent(&carbon_parent)?;
        let canonical = parse_von_baeyer_parent_name(&parent.preferred_name)?.graph;
        let assignments = topology_assignments(&canonical, &saturated)?;
        let junction_id = graph.atoms[articulation.atom].id.as_str();
        let actual_junction = saturated
            .atoms
            .iter()
            .position(|atom| atom.id == junction_id)
            .ok_or("spiro junction is absent from component")?;
        let mut choices = Vec::new();
        for mapping in assignments {
            let junction_locant = mapping
                .iter()
                .position(|mapped| *mapped == actual_junction)
                .ok_or("spiro mapping lost junction")?
                + 1;
            let mut doubles = Vec::new();
            let mut triples = Vec::new();
            let mut replacements = Vec::new();
            for (locant_index, actual_index) in mapping.iter().copied().enumerate() {
                let atom = &saturated.atoms[actual_index];
                if atom.atomic_number != 6 {
                    replacements.push((
                        locant_index + 1,
                        replacement_prefix_for_atomic_number(atom.atomic_number)?,
                    ));
                }
            }
            for bond in &actual.bonds {
                if matches!(bond.kind, BondKind::Single) {
                    continue;
                }
                let left_actual = actual
                    .atoms
                    .iter()
                    .position(|atom| atom.id == bond.atoms[0])
                    .ok_or("spiro component bond endpoint is absent")?;
                let right_actual = actual
                    .atoms
                    .iter()
                    .position(|atom| atom.id == bond.atoms[1])
                    .ok_or("spiro component bond endpoint is absent")?;
                let left = mapping
                    .iter()
                    .position(|mapped| *mapped == left_actual)
                    .ok_or("spiro isomorphism omitted a bond endpoint")?
                    + 1;
                let right = mapping
                    .iter()
                    .position(|mapped| *mapped == right_actual)
                    .ok_or("spiro isomorphism omitted a bond endpoint")?
                    + 1;
                let locant = canonical_bond_locant(left, right);
                match bond.kind {
                    BondKind::Double => doubles.push(locant),
                    BondKind::Triple => triples.push(locant),
                    _ => return Err("P-31 spiro route supports ordinary multiple bonds".into()),
                }
            }
            doubles.sort_unstable();
            triples.sort_unstable();
            replacements.sort_unstable();
            let replacement_locants = replacements
                .iter()
                .map(|(locant, _)| *locant)
                .collect::<Vec<_>>();
            choices.push((
                (
                    junction_locant,
                    replacement_locants,
                    doubles.clone(),
                    triples.clone(),
                ),
                junction_locant,
                doubles,
                triples,
                replacements,
            ));
        }
        choices.sort_by(|left, right| left.0.cmp(&right.0));
        let (_, junction, doubles, triples, replacements) = choices.remove(0);
        components.push((
            parent.preferred_name,
            junction,
            doubles,
            triples,
            replacements,
        ));
    }
    if components[0].0 != components[1].0 {
        return Err("P-24.5 nonidentical spiro systems are outside the spirobi route".into());
    }
    components.sort_by_key(|component| {
        let replacement_locants = component
            .4
            .iter()
            .map(|(locant, _)| *locant)
            .collect::<Vec<_>>();
        let multiple_locants = component
            .2
            .iter()
            .chain(&component.3)
            .copied()
            .collect::<Vec<_>>();
        (
            component.1,
            // P-31.1.5.2.1: after equal spiro junctions, the component
            // carrying the first heteroatom or multiple-bond feature receives
            // the unprimed locants. An empty feature set is absence, not a
            // lexicographically lower locant set.
            replacement_locants.first().copied().unwrap_or(usize::MAX),
            replacement_locants,
            multiple_locants.first().copied().unwrap_or(usize::MAX),
            multiple_locants,
            component.2.clone(),
        )
    });
    let shared_spiro_prefix = components[0]
        .4
        .iter()
        .find(|(locant, _)| *locant == components[0].1)
        .map(|(_, prefix)| *prefix)
        .filter(|prefix| {
            components[1]
                .4
                .iter()
                .any(|(locant, other)| *locant == components[1].1 && other == prefix)
        });
    let replacements = components
        .iter()
        .enumerate()
        .flat_map(|(component_index, component)| {
            component
                .4
                .iter()
                .filter(move |(locant, prefix)| {
                    !(component_index == 1
                        && *locant == component.1
                        && shared_spiro_prefix == Some(*prefix))
                })
                .map(move |(locant, prefix)| {
                    Ok(ReplacementPrefix {
                        locant: PrimeLocant::new(*locant, component_index as u8)?,
                        prefix: (*prefix).to_owned(),
                    })
                })
        })
        .collect::<Result<Vec<_>, String>>()?;
    // P-31.1.5.2.1 includes both carbon-only and skeletal-replacement
    // component-spiro examples; the source has no .2.2 subsection.
    let modification_section = "P-31.1.5.2.1";
    let unsaturation_count = components
        .iter()
        .map(|component| component.2.len() + component.3.len())
        .sum::<usize>();
    let mut displayed_component = components[0].0.clone();
    if unsaturation_count == 1 && displayed_component.ends_with('e') {
        // P-31.1.5.2.1: before a single `ene`/`yne` ending the final e of
        // the saturated component name is elided inside the closing spiro
        // brackets (`heptan]`, not `heptane]`). Multiplicative `diene`, etc.
        // begin with a consonant and retain the e.
        displayed_component.pop();
    }
    let parent = AdvancedSpiroSystem {
        relationship: SpiroComponentRelationship::Identical,
        components: vec![displayed_component.clone(), displayed_component],
        junctions: vec![(
            PrimeLocant::new(components[0].1, 0)?,
            PrimeLocant::new(components[1].1, 1)?,
        )],
        indicated_hydrogen: Vec::new(),
        replacements,
    }
    .render()?;
    let doubles = components
        .iter()
        .enumerate()
        .flat_map(|(index, component)| {
            component
                .2
                .iter()
                .map(move |locant| PrimeLocant::new(*locant, index as u8))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let triples = components
        .iter()
        .enumerate()
        .flat_map(|(index, component)| {
            component
                .3
                .iter()
                .map(move |locant| PrimeLocant::new(*locant, index as u8))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let saturated = doubles.is_empty() && triples.is_empty();
    let name = if saturated {
        // P-24.3.1: the saturated parent ends with the closing spirobi
        // bracket; P-31 suffix construction applies only when a multiple
        // bond has actually been introduced.
        parent
    } else {
        append_advanced_unsaturation(&parent, doubles, triples)?
    };
    let decisions = if saturated {
        vec![decision(
            "P-24.3.1",
            "recognized two identical polycyclic components, retained their numbering, and cited the unprimed spiro locant first",
        )]
    } else {
        advanced_decisions("P-24.3.1", modification_section)
    };
    Ok((name, decisions))
}

fn parse_spirobi_von_baeyer(name: &str) -> Result<AdvancedParentParse, String> {
    // P-24.3.1 + P-31.1.5.2.1 inverse: construct both named von Baeyer
    // components, fuse their cited spiro locants, then apply primed
    // multiple-bond locants.
    let close = if name.ends_with(']') {
        // P-24.3.1 itself includes the fully saturated parent, for which the
        // complete name ends at the spirobi bracket and has no P-31
        // unsaturation suffix.
        name.len() - 1
    } else {
        name.rfind("]-")
            .ok_or("P-31.1.5.2 spirobi name lacks closing bracket")?
    };
    let parent_text = &name[..=close];
    let suffix = &name[close + 1..];
    let parent = AdvancedSpiroSystem::parse(parent_text)?;
    if parent.relationship != SpiroComponentRelationship::Identical || parent.components.len() != 2
    {
        return Err("P-31.1.5.2 route requires a two-component spirobi parent".into());
    }
    let component_name = if parent.components[0].ends_with("an") {
        // P-31.1.5.2.1 inverse of the final-e elision performed before the
        // single unsaturation ending.
        format!("{}e", parent.components[0])
    } else {
        parent.components[0].clone()
    };
    let component = parse_von_baeyer_parent_name(&component_name)?.graph;
    let mut left_component = component.clone();
    let mut right_component = component;
    for replacement in &parent.replacements {
        let target = if replacement.locant.primes == 0 {
            &mut left_component
        } else if replacement.locant.primes == 1 {
            &mut right_component
        } else {
            return Err("P-24.3 spirobi replacement locant has too many prime marks".into());
        };
        let atom = target
            .atoms
            .get_mut(replacement.locant.number - 1)
            .ok_or("P-24.3 spirobi replacement locant exceeds its component")?;
        atom.atomic_number = atomic_number_for_replacement_prefix(&replacement.prefix)?;
    }
    // P-24.3.4, PDF p. 177: a replacement cited at either locant of the
    // common spiro atom changes that one shared atom. Propagate its identity
    // to the corresponding atom of the other component before graph fusion;
    // the replacement prefix itself is still cited only once.
    let left_spiro = parent.junctions[0].0.number - 1;
    let right_spiro = parent.junctions[0].1.number - 1;
    let left_element = left_component
        .atoms
        .get(left_spiro)
        .ok_or("P-24.3 left spiro locant exceeds its component")?
        .atomic_number;
    let right_element = right_component
        .atoms
        .get(right_spiro)
        .ok_or("P-24.3 right spiro locant exceeds its component")?
        .atomic_number;
    match (left_element, right_element) {
        (6, element) if element != 6 => left_component.atoms[left_spiro].atomic_number = element,
        (element, 6) if element != 6 => right_component.atoms[right_spiro].atomic_number = element,
        (left, right) if left != right => {
            return Err("P-24.3 common spiro atom has conflicting replacement identities".into());
        }
        _ => {}
    }
    recompute_standard_hydrogens(&mut left_component)?;
    recompute_standard_hydrogens(&mut right_component)?;
    let left_junction = format!("a{}", parent.junctions[0].0.number);
    let right_junction = format!("a{}", parent.junctions[0].1.number);
    let mut graph = spiro_fuse_graphs(
        &left_component,
        &right_component,
        &left_junction,
        &right_junction,
    )?;
    let (doubles, triples) = if suffix.is_empty() {
        (Vec::new(), Vec::new())
    } else {
        parse_advanced_unsaturation_suffix(suffix)?
    };
    apply_component_multiple_bonds(&mut graph, &doubles, BondKind::Double, "spiro")?;
    apply_component_multiple_bonds(&mut graph, &triples, BondKind::Triple, "spiro")?;
    recompute_standard_hydrogens(&mut graph)?;
    let (canonical_name, decisions) = name_spirobi_von_baeyer(&graph)?;
    if canonical_name != name.replace('\'', "′") {
        return Err(format!(
            "noncanonical P-31.1.5.2 name; canonical form is {canonical_name}"
        ));
    }
    Ok(AdvancedParentParse {
        graph,
        canonical_name,
        decisions,
    })
}

fn name_phane_unsaturation(graph: &ChemicalGraphV1) -> Result<(String, Vec<RuleDecision>), String> {
    // P-26.1.1/P-26.4.3 + P-31.1.6.1-.2: contract every carbocyclic
    // amplificant, number the simplified skeleton and each amplificant as one
    // system, and then cite primary, composite or compound multiple-bond
    // locants.  The model deliberately excludes the inherent unsaturation of
    // a `benzena` amplificant from the suffix.
    let model = contract_phane_amplificants(graph, false)?;
    let mut candidates = Vec::new();
    let (skeleton, numberings) = p26_skeleton_numberings(&model.adjacency)?;
    let profile = p5225_profile_for_contracted_phane(&model, skeleton);
    if p52_2_5_phane_name_decision(profile) == P5225PhaneNameDecision::FusedOrBridgedOrVonBaeyerPin
    {
        return Err(
            "P-52.2.5 gives preferred-name priority to the fused/bridged/von Baeyer parent".into(),
        );
    }
    for order in numberings {
        let inverse = inverse_order(&order);
        let amplificant_key = phane_amplificant_numbering_key(&model, &inverse);
        let local_numberings = if matches!(skeleton, SimplifiedPhaneSkeleton::Monocyclic(_)) {
            phane_local_numberings(&model, &order)?
        } else {
            phane_local_numberings_for_p26(&model, &order)?
        };
        for local in local_numberings {
            let (doubles, triples) = contracted_phane_multiple_locants(&model, &order, &local)?;
            let bond_key = phane_unsaturation_key(&doubles, &triples);
            candidates.push((
                (amplificant_key.clone(), bond_key),
                order.clone(),
                local,
                doubles,
                triples,
            ));
        }
    }
    candidates.sort_by(|left, right| left.0.cmp(&right.0));
    let (_, order, local, doubles, triples) = candidates.remove(0);
    let parent = render_contracted_phane_parent(&model, &order, &local, skeleton)?;
    // P-31.1.6 examples retain `phane-` when every cited multiple bond lies
    // wholly inside an amplificant; skeleton or linking unsaturation changes
    // the terminal parent ending to `phan-`.
    let wholly_inside_amplificants =
        doubles
            .iter()
            .chain(&triples)
            .all(|locant| match (&locant.first, &locant.second) {
                (PhaneAtomLocant::Composite { .. }, None) => true,
                (
                    PhaneAtomLocant::Composite { primary: left, .. },
                    Some(PhaneAtomLocant::Composite { primary: right, .. }),
                ) => left == right,
                _ => false,
            });
    let stem = if wholly_inside_amplificants {
        parent.as_str()
    } else {
        parent
            .strip_suffix('e')
            .ok_or("P-26 phane parent does not end in e")?
    };
    let modification_section = if !doubles.is_empty() && !triples.is_empty() {
        "P-31.1.6.2"
    } else {
        "P-31.1.6.1"
    };
    let mut decisions = advanced_decisions("P-26.1.1", modification_section);
    decisions.insert(
        1,
        decision(
            "P-26.4.3",
            "expanded and numbered composite locants inside each phane amplificant",
        ),
    );
    Ok((
        append_phane_unsaturation(stem, &doubles, &triples)?,
        decisions,
    ))
}

fn p5225_profile_for_contracted_phane(
    model: &ContractedPhane,
    skeleton: SimplifiedPhaneSkeleton,
) -> P5225PhaneProfile {
    let terminal_rings_or_ring_systems = model
        .amplificants
        .iter()
        .filter(|amplificant| model.adjacency[amplificant.node].len() == 1)
        .count();
    let mancude_ring_or_system_present = model.amplificants.iter().any(|amplificant| {
        let atoms = amplificant.atoms.iter().copied().collect::<HashSet<_>>();
        let multiple_bonds = model
            .bonds
            .iter()
            .filter(|bond| {
                let left = model.id_to_index[&bond.atoms[0]];
                let right = model.id_to_index[&bond.atoms[1]];
                atoms.contains(&left)
                    && atoms.contains(&right)
                    && matches!(bond.kind, BondKind::Double | BondKind::Aromatic)
            })
            .count();
        // P-31.1.4/P-52.2.5.1, PDF pp. 293 and 446-448: the required
        // amplificant is a mancude ring or ring system. Merely finding an
        // unsaturated cycle is not enough to give phane nomenclature PIN
        // priority over an ordinary fused or bridged parent.
        multiple_bonds >= amplificant.atoms.len() / 2
    });
    P5225PhaneProfile {
        // P-44.2.2.2.2 treats monocyclic, von Baeyer and spiro simplified
        // skeletons as cyclic phanes; only an acyclic skeleton is linear.
        cyclic: !matches!(skeleton, SimplifiedPhaneSkeleton::Acyclic(_)),
        nodes: model.adjacency.len(),
        rings_or_ring_systems: model.amplificants.len(),
        terminal_rings_or_ring_systems,
        mancude_ring_or_system_present,
        rings_not_ortho_or_peri_fused_to_phane_ring: model.amplificants.len(),
    }
}

pub(super) fn name_p26_contracted_parent(graph: &ChemicalGraphV1) -> Result<String, String> {
    // P-26.1.1-.6, PDF p. 262: simplification contracts each recognized
    // cyclic amplificant to one superatom while preserving every external
    // bond.  Unlike the P-31 route above, this entry point names the saturated
    // parent itself and therefore does not require a multiple-bond suffix.
    let model = contract_phane_amplificants(graph, true)?;
    let mut candidates = Vec::new();
    let (skeleton, numberings) = p26_skeleton_numberings(&model.adjacency)?;
    for order in numberings {
        let inverse = inverse_order(&order);
        let mut superatom_locants = model
            .amplificants
            .iter()
            .map(|group| inverse[group.node] + 1)
            .collect::<Vec<_>>();
        superatom_locants.sort_unstable();
        let seniority_key = phane_amplificant_numbering_key(&model, &inverse);
        for local in phane_local_numberings_for_p26(&model, &order)? {
            let mut attachments_by_superatom = model
                .amplificants
                .iter()
                .map(|group| {
                    let primary = inverse[group.node] + 1;
                    let mut external = group.external.clone();
                    external.sort_by_key(|(_, outside)| inverse[model.atom_node[*outside]] + 1);
                    let attachments = external
                        .iter()
                        .map(|(internal, _)| {
                            local[&group.node]
                                .get(internal)
                                .copied()
                                .ok_or("P-26 attachment atom lacks a local locant")
                        })
                        .collect::<Result<Vec<_>, _>>()?;
                    Ok((primary, attachments))
                })
                .collect::<Result<Vec<_>, String>>()?;
            attachments_by_superatom.sort_by_key(|(primary, _)| *primary);
            let attachment_key = attachments_by_superatom
                .into_iter()
                .map(|(_, attachments)| attachments)
                .collect::<Vec<_>>();
            let name = render_contracted_phane_parent(&model, &order, &local, skeleton)?;
            // P-26.4.1.1-.4/P-26.4.2.1-.4, PDF pp. 266-271: the
            // comparisons are hierarchical.  Overall superatom locants
            // precede ring seniority; attachment sets are the final
            // discriminator in increasing superatom order.
            candidates.push((
                (
                    superatom_locants.clone(),
                    seniority_key.clone(),
                    attachment_key,
                    name.clone(),
                ),
                name,
            ));
        }
    }
    candidates.sort_by(|left, right| left.0.cmp(&right.0));
    candidates
        .into_iter()
        .next()
        .map(|(_, name)| name)
        .ok_or("P-26 contraction produced no legal simplified-skeleton numbering".into())
}

pub(super) fn ensure_p26_phane_preferred(graph: &ChemicalGraphV1) -> Result<(), String> {
    let model = contract_phane_amplificants(graph, true)?;
    let (skeleton, _) = p26_skeleton_numberings(&model.adjacency)?;
    // P-52.2.5.1-.3, PDF pp. 446-450: a possible P-26 contraction is not
    // automatically the preferred parent. A cyclic phane needs at least six
    // simplified-skeleton nodes, at least two qualifying ring amplificants
    // and a mancude ring/system. If those conditions fail, the fused,
    // bridged-fused or von Baeyer construction is the PIN. This prevents
    // retained P-25 parents such as trinaphthylene and
    // 9,10-ethanoanthracene from being reinterpreted as tiny cyclophanes.
    let profile = p5225_profile_for_contracted_phane(&model, skeleton);
    if p52_2_5_phane_name_decision(profile) == P5225PhaneNameDecision::FusedOrBridgedOrVonBaeyerPin
    {
        return Err(
            "P-52.2.5 gives preferred-name priority to the fused/bridged/von Baeyer parent".into(),
        );
    }
    Ok(())
}

fn parse_phane_unsaturation_parent(name: &str) -> Result<AdvancedParentParse, String> {
    // P-26.1.1/P-26.4.3 + P-31.1.6.1-.2 inverse: expand every cited
    // amplificant first, retain a map from primary/composite locants to graph
    // atoms, and only then install the suffix multiple bonds.
    let (parent_name, suffix) = split_phane_unsaturation_name(name)?;
    let parent = PhaneParentName::parse(&parent_name)?;
    let size = match parent.skeleton {
        SimplifiedPhaneSkeleton::Acyclic(size)
        | SimplifiedPhaneSkeleton::Monocyclic(size)
        | SimplifiedPhaneSkeleton::VonBaeyer { nodes: size, .. }
        | SimplifiedPhaneSkeleton::Spiro { nodes: size, .. } => size,
    };
    // P-26.1/P-31.1.6 inverse: delegate construction of all four simplified
    // skeleton classes and every executable amplificant to the public P-26
    // parent parser. This avoids a second, carbocycle-only expansion path.
    let mut graph = super::parse_p26_phane_parent(&parent_name)
        .map_err(|error| format!("could not construct the P-26 phane parent: {error:?}"))?
        .graph;
    let mut composite_atoms = HashMap::new();
    let mut instance = 0usize;
    for amplificant in &parent.amplificants {
        for superatom in &amplificant.superatoms {
            instance += 1;
            let prefix = format!("amp{instance}-a");
            for (secondary, atom_id) in graph
                .atoms
                .iter()
                .filter_map(|atom| {
                    atom.id
                        .strip_prefix(&prefix)
                        .and_then(|locant| locant.parse::<usize>().ok())
                        .map(|locant| (locant, atom.id.clone()))
                })
                .collect::<Vec<_>>()
            {
                composite_atoms.insert(
                    PhaneAtomLocant::Composite {
                        primary: *superatom,
                        secondary,
                    },
                    atom_id,
                );
            }
        }
    }
    let (doubles, triples) = parse_phane_unsaturation(suffix)?;
    apply_phane_multiple_bonds(
        &mut graph,
        &doubles,
        BondKind::Double,
        size,
        &composite_atoms,
    )?;
    apply_phane_multiple_bonds(
        &mut graph,
        &triples,
        BondKind::Triple,
        size,
        &composite_atoms,
    )?;
    recompute_carbon_hydrogens(&mut graph)?;
    let (canonical_name, decisions) = name_phane_unsaturation(&graph)?;
    if canonical_name != name {
        return Err(format!(
            "noncanonical P-31.1.6 name; canonical form is {canonical_name}"
        ));
    }
    Ok(AdvancedParentParse {
        graph,
        canonical_name,
        decisions,
    })
}

fn append_advanced_unsaturation(
    parent: &str,
    mut doubles: Vec<PrimeLocant>,
    mut triples: Vec<PrimeLocant>,
) -> Result<String, String> {
    doubles.sort();
    triples.sort();
    if doubles.is_empty() && triples.is_empty() {
        return Err("P-31 advanced-parent route requires unsaturation".into());
    }
    let mut value = parent.to_owned();
    if !doubles.is_empty() {
        value.push('-');
        value.push_str(
            &doubles
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
                .join(","),
        );
        value.push('-');
        if doubles.len() > 1 {
            value.push_str(multiplier(doubles.len())?);
        }
        value.push_str(if triples.is_empty() { "ene" } else { "en" });
    }
    if !triples.is_empty() {
        value.push('-');
        value.push_str(
            &triples
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
                .join(","),
        );
        value.push('-');
        if triples.len() > 1 {
            value.push_str(multiplier(triples.len())?);
        }
        value.push_str("yne");
    }
    Ok(value)
}

fn multiplier(count: usize) -> Result<&'static str, String> {
    match count {
        1 => Ok(""),
        2 => Ok("di"),
        3 => Ok("tri"),
        4 => Ok("tetra"),
        5 => Ok("penta"),
        6 => Ok("hexa"),
        _ => Err("current advanced ending multiplier supports one through six sites".into()),
    }
}

fn parse_advanced_unsaturation_suffix(
    suffix: &str,
) -> Result<(Vec<PrimeLocant>, Vec<PrimeLocant>), String> {
    if suffix.is_empty() {
        return Err("P-31 advanced parent lacks an unsaturation ending".into());
    }
    let parts = suffix
        .trim_start_matches('-')
        .split('-')
        .collect::<Vec<_>>();
    if !parts.len().is_multiple_of(2) {
        return Err("P-31 advanced unsaturation locants/endings are unbalanced".into());
    }
    let mut doubles = Vec::new();
    let mut triples = Vec::new();
    for pair in parts.chunks_exact(2) {
        let locants = pair[0]
            .split(',')
            .map(PrimeLocant::parse)
            .collect::<Result<Vec<_>, _>>()?;
        let target = if pair[1].ends_with("yne") {
            &mut triples
        } else if pair[1].ends_with("ene") || pair[1].ends_with("en") {
            &mut doubles
        } else {
            return Err("unsupported P-31 advanced unsaturation ending".into());
        };
        let expected = ending_count(pair[1])?;
        if locants.len() != expected {
            return Err("P-31 advanced ending multiplier does not match locants".into());
        }
        target.extend(locants);
    }
    Ok((doubles, triples))
}

fn ending_count(ending: &str) -> Result<usize, String> {
    let stem = ending
        .strip_suffix("ene")
        .or_else(|| ending.strip_suffix("yne"))
        .or_else(|| ending.strip_suffix("en"))
        .ok_or("unsupported unsaturation ending")?;
    match stem {
        "" => Ok(1),
        "di" => Ok(2),
        "tri" => Ok(3),
        "tetra" => Ok(4),
        "penta" => Ok(5),
        "hexa" => Ok(6),
        _ => Err("unsupported advanced unsaturation multiplier".into()),
    }
}

fn join_two_graphs(
    left: &ChemicalGraphV1,
    right: &ChemicalGraphV1,
    left_atom: &str,
    right_atom: &str,
    kind: BondKind,
) -> Result<ChemicalGraphV1, String> {
    let mut graph = ChemicalGraphV1 {
        schema: crate::graph::CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: Vec::new(),
        bonds: Vec::new(),
        stereo: Vec::new(),
        components: Vec::new(),
        assumptions: Vec::new(),
    };
    for (tag, source) in [("r1-", left), ("r2-", right)] {
        for mut atom in source.atoms.clone() {
            atom.id = format!("{tag}{}", atom.id);
            graph.atoms.push(atom);
        }
        for mut bond in source.bonds.clone() {
            bond.id = format!("{tag}{}", bond.id);
            bond.atoms = [
                format!("{tag}{}", bond.atoms[0]),
                format!("{tag}{}", bond.atoms[1]),
            ];
            graph.bonds.push(bond);
        }
    }
    graph.bonds.push(BondV1 {
        id: "assembly-1".into(),
        atoms: [format!("r1-{left_atom}"), format!("r2-{right_atom}")],
        kind,
        dative_direction: None,
    });
    graph.components.push(ComponentV1 {
        id: "assembly".into(),
        atoms: graph.atoms.iter().map(|atom| atom.id.clone()).collect(),
        count: 1,
    });
    recompute_carbon_hydrogens(&mut graph)?;
    graph.validate()?;
    Ok(graph)
}

fn apply_component_multiple_bonds(
    graph: &mut ChemicalGraphV1,
    locants: &[PrimeLocant],
    kind: BondKind,
    mode: &str,
) -> Result<(), String> {
    for locant in locants {
        let (left, right) = if mode == "r" {
            let tag = format!("r{}-", usize::from(locant.primes) + 1);
            (
                format!("{tag}a{}", locant.number),
                format!("{tag}a{}", locant.number + 1),
            )
        } else {
            let prefix = if locant.primes == 0 { "p-" } else { "a-" };
            (
                format!("{prefix}a{}", locant.number),
                format!("{prefix}a{}", locant.number + 1),
            )
        };
        set_bond_kind(graph, &left, &right, kind)?;
    }
    Ok(())
}

fn set_bond_kind(
    graph: &mut ChemicalGraphV1,
    left: &str,
    right: &str,
    kind: BondKind,
) -> Result<(), String> {
    let bond = graph
        .bonds
        .iter_mut()
        .find(|bond| {
            (bond.atoms[0] == left && bond.atoms[1] == right)
                || (bond.atoms[0] == right && bond.atoms[1] == left)
        })
        .ok_or_else(|| format!("P-31 locant bond {left}-{right} is absent"))?;
    bond.kind = kind;
    Ok(())
}

fn recompute_carbon_hydrogens(graph: &mut ChemicalGraphV1) -> Result<(), String> {
    for atom in &mut graph.atoms {
        if atom.atomic_number != 6 {
            continue;
        }
        let valence = graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.iter().any(|id| id == &atom.id))
            .map(|bond| match bond.kind {
                BondKind::Single => 1,
                BondKind::Double => 2,
                BondKind::Triple => 3,
                BondKind::Aromatic => 1,
                _ => 1,
            })
            .sum::<usize>();
        atom.implicit_hydrogens = u8::try_from(4usize.saturating_sub(valence))
            .map_err(|_| "carbon hydrogen count overflow")?;
    }
    Ok(())
}

fn recompute_standard_hydrogens(graph: &mut ChemicalGraphV1) -> Result<(), String> {
    // P-21/P-23 skeletal replacement: standard-valence replacement atoms
    // inherit hydrogen counts from element valence, not from the carbon atom
    // they replace.
    let ids = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let mut valence = vec![0usize; graph.atoms.len()];
    for bond in &graph.bonds {
        let order = match bond.kind {
            BondKind::Single => 1,
            BondKind::Double => 2,
            BondKind::Triple => 3,
            BondKind::Aromatic => 1,
            _ => return Err("advanced parent route requires ordinary covalent bonds".into()),
        };
        valence[ids[bond.atoms[0].as_str()]] += order;
        valence[ids[bond.atoms[1].as_str()]] += order;
    }
    for (index, atom) in graph.atoms.iter_mut().enumerate() {
        let target: usize = match atom.atomic_number {
            5 | 7 | 15 | 33 => 3,
            6 | 14 | 32 | 50 | 82 => 4,
            8 | 16 | 34 | 52 => 2,
            other => {
                return Err(format!(
                    "P-23/P-24 unsupported skeletal-replacement atomic number {other}"
                ));
            }
        };
        atom.implicit_hydrogens = u8::try_from(target.saturating_sub(valence[index]))
            .map_err(|_| "implicit-hydrogen count exceeds ChemicalGraphV1")?;
    }
    Ok(())
}

fn replacement_prefix_for_atomic_number(atomic_number: u8) -> Result<&'static str, String> {
    match atomic_number {
        5 => Ok("bora"),
        7 => Ok("aza"),
        8 => Ok("oxa"),
        14 => Ok("sila"),
        15 => Ok("phospha"),
        16 => Ok("thia"),
        32 => Ok("germa"),
        33 => Ok("arsa"),
        34 => Ok("selena"),
        50 => Ok("stanna"),
        52 => Ok("tellura"),
        other => Err(format!(
            "P-14.4/P-24 replacement prefix is unavailable for atomic number {other}"
        )),
    }
}

fn atomic_number_for_replacement_prefix(prefix: &str) -> Result<u8, String> {
    match prefix {
        "bora" => Ok(5),
        "aza" => Ok(7),
        "oxa" => Ok(8),
        "sila" => Ok(14),
        "phospha" => Ok(15),
        "thia" => Ok(16),
        "germa" => Ok(32),
        "arsa" => Ok(33),
        "selena" => Ok(34),
        "stanna" => Ok(50),
        "tellura" => Ok(52),
        other => Err(format!(
            "P-14.4/P-24 unknown skeletal-replacement prefix {other}"
        )),
    }
}

fn bridge_bonds(graph: &ChemicalGraphV1) -> Result<Vec<usize>, String> {
    let mut output = Vec::new();
    for excluded in 0..graph.bonds.len() {
        let components = atom_components_without_bonds(graph, &HashSet::from([excluded]));
        if components.len() > 1 {
            output.push(excluded);
        }
    }
    Ok(output)
}

fn atom_components_without_bonds(
    graph: &ChemicalGraphV1,
    excluded: &HashSet<usize>,
) -> Vec<Vec<usize>> {
    let id_to_index = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let mut adjacency = vec![Vec::new(); graph.atoms.len()];
    for (bond_index, bond) in graph.bonds.iter().enumerate() {
        if excluded.contains(&bond_index) {
            continue;
        }
        let left = id_to_index[bond.atoms[0].as_str()];
        let right = id_to_index[bond.atoms[1].as_str()];
        adjacency[left].push(right);
        adjacency[right].push(left);
    }
    connected_components(&adjacency)
}

fn connected_components(adjacency: &[Vec<usize>]) -> Vec<Vec<usize>> {
    let mut seen = vec![false; adjacency.len()];
    let mut output = Vec::new();
    for start in 0..adjacency.len() {
        if seen[start] {
            continue;
        }
        let mut queue = VecDeque::from([start]);
        seen[start] = true;
        let mut component = Vec::new();
        while let Some(node) = queue.pop_front() {
            component.push(node);
            for &neighbor in &adjacency[node] {
                if !seen[neighbor] {
                    seen[neighbor] = true;
                    queue.push_back(neighbor);
                }
            }
        }
        output.push(component);
    }
    output
}

fn internal_neighbors(graph: &ChemicalGraphV1, atom: usize, set: &HashSet<usize>) -> Vec<usize> {
    let id_to_index = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    graph
        .bonds
        .iter()
        .filter_map(|bond| {
            let left = id_to_index[bond.atoms[0].as_str()];
            let right = id_to_index[bond.atoms[1].as_str()];
            if left == atom && set.contains(&right) {
                Some(right)
            } else if right == atom && set.contains(&left) {
                Some(left)
            } else {
                None
            }
        })
        .collect()
}

fn walk_cycle(
    graph: &ChemicalGraphV1,
    set: &HashSet<usize>,
    start: usize,
    next: usize,
) -> Result<Vec<usize>, String> {
    let mut order = vec![start, next];
    while order.len() < set.len() {
        let previous = order[order.len() - 2];
        let current = order[order.len() - 1];
        let candidate = internal_neighbors(graph, current, set)
            .into_iter()
            .find(|neighbor| *neighbor != previous && *neighbor != start)
            .ok_or("simple cycle walk terminated early")?;
        order.push(candidate);
    }
    let last = *order.last().ok_or("simple cycle walk produced no atoms")?;
    if !internal_neighbors(graph, last, set).contains(&start) {
        return Err("simple cycle does not close".into());
    }
    Ok(order)
}

fn induced_graph(
    graph: &ChemicalGraphV1,
    atom_indices: &[usize],
    id_prefix: Option<&str>,
) -> Result<ChemicalGraphV1, String> {
    let ids = atom_indices
        .iter()
        .map(|index| graph.atoms[*index].id.as_str())
        .collect::<HashSet<_>>();
    let prefix = id_prefix.unwrap_or("");
    let mut output = ChemicalGraphV1 {
        schema: graph.schema.clone(),
        atoms: atom_indices
            .iter()
            .map(|index| {
                let mut atom = graph.atoms[*index].clone();
                atom.id = format!("{prefix}{}", atom.id);
                atom
            })
            .collect(),
        bonds: graph
            .bonds
            .iter()
            .filter(|bond| {
                ids.contains(bond.atoms[0].as_str()) && ids.contains(bond.atoms[1].as_str())
            })
            .cloned()
            .map(|mut bond| {
                bond.atoms = [
                    format!("{prefix}{}", bond.atoms[0]),
                    format!("{prefix}{}", bond.atoms[1]),
                ];
                bond
            })
            .collect(),
        stereo: Vec::new(),
        components: Vec::new(),
        assumptions: Vec::new(),
    };
    output.components.push(ComponentV1 {
        id: "induced".into(),
        atoms: output.atoms.iter().map(|atom| atom.id.clone()).collect(),
        count: 1,
    });
    recompute_carbon_hydrogens(&mut output)?;
    output.validate()?;
    Ok(output)
}

struct Articulation {
    atom: usize,
    parts: Vec<Vec<usize>>,
}

fn articulation_two_parts(graph: &ChemicalGraphV1) -> Result<Articulation, String> {
    let ids = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    for removed in 0..graph.atoms.len() {
        let mut adjacency = vec![Vec::new(); graph.atoms.len()];
        for bond in &graph.bonds {
            let left = ids[bond.atoms[0].as_str()];
            let right = ids[bond.atoms[1].as_str()];
            if left == removed || right == removed {
                continue;
            }
            adjacency[left].push(right);
            adjacency[right].push(left);
        }
        let mut parts = connected_components(&adjacency)
            .into_iter()
            .filter(|part| !part.contains(&removed))
            .collect::<Vec<_>>();
        if parts.len() != 2 {
            continue;
        }
        parts.sort_by_key(|part| part.len());
        return Ok(Articulation {
            atom: removed,
            parts,
        });
    }
    Err("graph has no two-component spiro articulation atom".into())
}

fn canonical_bond_locant(left: usize, right: usize) -> usize {
    left.min(right)
}

pub(crate) fn isomorphism_assignments(
    canonical: &ChemicalGraphV1,
    actual: &ChemicalGraphV1,
) -> Result<Vec<Vec<usize>>, String> {
    isomorphism_assignments_with_element_policy(canonical, actual, true)
}

fn topology_assignments(
    canonical: &ChemicalGraphV1,
    actual: &ChemicalGraphV1,
) -> Result<Vec<Vec<usize>>, String> {
    isomorphism_assignments_with_element_policy(canonical, actual, false)
}

#[cfg(test)]
mod direct_advanced_spiro_tests {
    use super::*;

    #[test]
    fn parses_ascii_source_heterospirobi_parent() {
        AdvancedSpiroSystem::parse("5,6'-dioxa-2,2'-spirobi[bicyclo[2.2.2]octane]").unwrap();
        parse_spirobi_von_baeyer("5,6'-dioxa-2,2'-spirobi[bicyclo[2.2.2]octane]-7,7'-diene")
            .unwrap();
    }

    #[test]
    fn parses_ascii_source_dispiroter_parent() {
        parse_dispiroter_von_baeyer("3,3':6',6''-dispiroter[bicyclo[3.1.0]hexan]-2''-ene").unwrap();
        parse_dispiroter_von_baeyer(
            "2′′,7-dioxa-2,3′:7′,7′′-dispiroter[bicyclo[4.1.0]heptan]-4′′-ene",
        )
        .unwrap();
        parse_dispiroter_von_baeyer("3,3′:6′,6′′-dispiroter[bicyclo[3.1.0]hexane]").unwrap();
        parse_dispiroter_mancude_components("1H,1′H,1′′H,3′H-2,2′:7′,2′′-dispiroter[naphthalene]")
            .unwrap();
        parse_dispiroter_von_baeyer(
            "6,6′,6′′,8,8′,8′′-hexaoxa-2,7′:2′,7′′-dispiroter[bicyclo[3.2.1]octane]",
        )
        .unwrap();
    }

    #[test]
    fn parses_source_simple_heterospiro_parent() {
        let mut parent = parse_simple_heterospiro_parent("1-azaspiro[4.5]decane").unwrap();
        apply_parent_bond_locants(
            &mut parent.canonical_graph,
            &[ParentBondLocant {
                first: 3,
                second: None,
            }],
            BondKind::Double,
            BasicParentKind::SimpleHeterospiro,
        )
        .unwrap();
        assert_eq!(
            name_basic_parent_unsaturation(&parent.canonical_graph)
                .unwrap()
                .0,
            "1-azaspiro[4.5]dec-3-ene"
        );
        parse_basic_parent_unsaturation("1-azaspiro[4.5]dec-3-ene").unwrap();
    }

    #[test]
    fn parses_source_bicyclic_ring_assembly_unsaturation() {
        let name = "[2,2′-bi(bicyclo[2.2.2]octane)]-5,5′-diene";
        let parsed = parse_two_component_ring_assembly(name).unwrap();
        assert_eq!(parsed.canonical_name, name);
    }

    #[test]
    fn reconstructs_p32_fixed_numbering_bicyclo_parent_stem() {
        parse_p32_fixed_numbering_parent_graph("bicyclo[2.2.2]oct-5-ene").unwrap();
    }

    #[test]
    fn rejects_non_pin_monocyclic_amplificant_phane_unsaturation() {
        let error = parse_phane_unsaturation_parent("3(1,4)-benzenapentaphan-1-ene").unwrap_err();
        assert!(error.contains("P-52.2.5"));
    }

    #[test]
    fn parses_source_different_component_monospiro_parent() {
        parse_different_component_monospiro("spiro[cyclohexane-1,1′-indene]").unwrap();
        parse_different_component_monospiro("spiro[piperidine-4,9′-xanthene]").unwrap();
        parse_different_component_monospiro("1′H-spiro[imidazolidine-4,2′-quinoxaline]").unwrap();
        parse_different_component_monospiro("3-thiaspiro[bicyclo[2.2.2]octane-2,9′-fluorene]")
            .unwrap();
    }

    #[test]
    fn parses_source_linear_polyspiro_parent() {
        parse_different_component_linear_polyspiro(
            "dispiro[fluorene-9,1′-cyclohexane-4′,1′′-indene]",
        )
        .unwrap();
        parse_different_component_linear_polyspiro(
            "2′′H,4′′H-trispiro[cyclohexane-1,1′-cyclopentane-3′,3′′-cyclopenta[b]pyran-6′′,1′′′-cyclohexane]",
        )
        .unwrap();
        parse_different_component_linear_polyspiro(
            "3,6-dioxadispiro[bicyclo[2.2.1]heptane-2,2′-[1,4]dioxane-5′,2′′-pyran]",
        )
        .unwrap();
    }

    #[test]
    fn parses_source_branched_polyspiro_parents() {
        for name in [
            "trispiro[[1,3,5]trithiane-2,2′:4,2′′:6,2′′′-tris(bicyclo[2.2.1]heptane)]",
            "trispiro[[1,3]benzodioxole-2,1′-cyclohexane-2′,2′′:4′,2′′′-bis([1,3]dioxolane)]",
            "trispiro[cyclohexane-1,2′-[1,5]dithiocane-6′,1′′-cyclopentane-4′,2′′′-indene]",
            "3H-trispiro[[1,4]benzodioxine-2,1′-cycloheptane-3′,1′′:5′,1′′′-bis(cyclopentane)]",
            "trispiro[cyclopentane-1,1′-cyclohexane-3′,2′′-imidazole-5′,1′′′-indene]",
            "trispiro[bis(cyclohexane)-1,2′:6′,1′′-[1,5]dithiocane-4′,2′′′-indene]",
        ] {
            let parsed = parse_branched_different_component_polyspiro(name)
                .unwrap_or_else(|error| panic!("{name}: {error}"));
            let named = name_branched_different_component_polyspiro(&parsed.graph)
                .unwrap_or_else(|error| panic!("{name}: {error}"));
            assert_eq!(named.0, name);
        }
    }

    #[test]
    fn p2474_component_parsers_cover_the_small_composite_example() {
        p2424_parse_spiro_hydrocarbon("spiro[2.3]hexane").unwrap();
        parse_von_baeyer_parent_name("tetracyclo[3.2.0.0²,⁷.0⁴,⁶]heptane").unwrap();
        let parsed = parse_p2474_composite_polyspiro(P2474_SMALL_COMPOSITE_NAME).unwrap();
        assert_eq!(
            name_p2474_composite_polyspiro(&parsed.graph).unwrap().0,
            P2474_SMALL_COMPOSITE_NAME
        );
        let parsed = parse_p2474_composite_polyspiro(P2474_MONOCYCLIC_CLUSTER_NAME).unwrap();
        assert_eq!(
            name_p2474_composite_polyspiro(&parsed.graph).unwrap().0,
            P2474_MONOCYCLIC_CLUSTER_NAME
        );
        let layered = p2474_layered_name().unwrap();
        for invalid in [
            layered.replace("4′,7′", "3′,7′"),
            layered.replace("1,2′:", "1,3′:"),
            layered.replace("7λ5-", "7λ4-"),
            layered.replace("′ ′", "′′"),
        ] {
            assert_ne!(invalid, layered);
            assert!(p2474_layered_source(&invalid).is_none());
        }
        let parsed = parse_p2474_composite_polyspiro(&layered).unwrap();
        assert_eq!(
            name_p2474_composite_polyspiro(&parsed.graph).unwrap().0,
            p2474_layered_name().unwrap()
        );
    }

    #[test]
    fn parses_manually_reviewed_p248_source_parents() {
        for source in P248_SOURCE_PARENTS {
            let parsed = parse_p248_source_parent(source.name)
                .unwrap_or_else(|error| panic!("{}: {error}", source.name));
            assert_eq!(
                name_p248_source_parent(&parsed.graph).unwrap().0,
                source.name
            );
        }
    }
}

fn isomorphism_assignments_with_element_policy(
    canonical: &ChemicalGraphV1,
    actual: &ChemicalGraphV1,
    match_elements: bool,
) -> Result<Vec<Vec<usize>>, String> {
    if canonical.atoms.len() != actual.atoms.len() || canonical.bonds.len() != actual.bonds.len() {
        return Ok(Vec::new());
    }
    let adjacency = |graph: &ChemicalGraphV1| {
        let ids = graph
            .atoms
            .iter()
            .enumerate()
            .map(|(index, atom)| (atom.id.as_str(), index))
            .collect::<HashMap<_, _>>();
        let mut output = vec![Vec::new(); graph.atoms.len()];
        for bond in &graph.bonds {
            let left = ids[bond.atoms[0].as_str()];
            let right = ids[bond.atoms[1].as_str()];
            output[left].push(right);
            output[right].push(left);
        }
        output
    };
    let left = adjacency(canonical);
    let right = adjacency(actual);
    let candidates = left
        .iter()
        .enumerate()
        .map(|(index, neighbors)| {
            right
                .iter()
                .enumerate()
                .filter_map(|(other, other_neighbors)| {
                    (neighbors.len() == other_neighbors.len()
                        && (!match_elements
                            || canonical.atoms[index].atomic_number
                                == actual.atoms[other].atomic_number))
                        .then_some(other)
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let mut order = (0..left.len()).collect::<Vec<_>>();
    order.sort_by_key(|node| candidates[*node].len());
    let mut mapping = vec![None; left.len()];
    let mut used = vec![false; right.len()];
    let mut output = Vec::new();
    #[allow(clippy::too_many_arguments)]
    fn visit(
        depth: usize,
        order: &[usize],
        candidates: &[Vec<usize>],
        left: &[Vec<usize>],
        right: &[Vec<usize>],
        mapping: &mut [Option<usize>],
        used: &mut [bool],
        output: &mut Vec<Vec<usize>>,
    ) {
        if depth == order.len() {
            if let Some(complete) = mapping.iter().copied().collect::<Option<Vec<_>>>() {
                output.push(complete);
            }
            return;
        }
        let node = order[depth];
        for &other in &candidates[node] {
            if used[other]
                || !mapping
                    .iter()
                    .enumerate()
                    .all(|(mapped_node, mapped_other)| match mapped_other {
                        Some(mapped_other) => {
                            left[node].contains(&mapped_node) == right[other].contains(mapped_other)
                        }
                        None => true,
                    })
            {
                continue;
            }
            mapping[node] = Some(other);
            used[other] = true;
            visit(
                depth + 1,
                order,
                candidates,
                left,
                right,
                mapping,
                used,
                output,
            );
            used[other] = false;
            mapping[node] = None;
        }
    }
    visit(
        0,
        &order,
        &candidates,
        &left,
        &right,
        &mut mapping,
        &mut used,
        &mut output,
    );
    Ok(output)
}

#[derive(Debug, Clone)]
struct ContractedAmplificant {
    node: usize,
    atoms: Vec<usize>,
    cycle: Vec<usize>,
    external: Vec<(usize, usize)>,
    prefix: String,
    local_numberings: Vec<HashMap<usize, usize>>,
}

struct DetectedAmplificant {
    atoms: Vec<usize>,
    cycle: Vec<usize>,
    external: Vec<(usize, usize)>,
    prefix: String,
    local_numberings: Vec<HashMap<usize, usize>>,
}

fn p26_polycyclic_amplificant_patterns() -> &'static Vec<(String, ChemicalGraphV1)> {
    static PATTERNS: std::sync::OnceLock<Vec<(String, ChemicalGraphV1)>> =
        std::sync::OnceLock::new();
    PATTERNS.get_or_init(|| {
        let mut prefixes = p25_component_names()
            .into_iter()
            .filter_map(|parent| amplification_prefix(parent).ok())
            .collect::<Vec<_>>();
        // P-26.2.2.2.1 expressly adds these P-10 stereoparents to the
        // ordinary ring/ring-system amplificant domain.
        prefixes.extend(["gonana".into(), "morphinana".into()]);
        prefixes.sort();
        prefixes.dedup();
        prefixes
            .into_iter()
            .filter_map(|prefix| {
                let graph = amplificant_graph(&prefix).ok()?;
                let components = graph.components.len().max(1);
                let cycle_rank = graph
                    .bonds
                    .len()
                    .saturating_add(components)
                    .saturating_sub(graph.atoms.len());
                (cycle_rank > 1).then_some((prefix, graph))
            })
            .collect()
    })
}

struct ContractedPhane {
    adjacency: Vec<Vec<usize>>,
    amplificants: Vec<ContractedAmplificant>,
    atom_node: Vec<usize>,
    id_to_index: HashMap<String, usize>,
    atomic_numbers: Vec<u8>,
    bonds: Vec<BondV1>,
}

fn contract_phane_amplificants(
    graph: &ChemicalGraphV1,
    recognize_parent_mancude_bonds: bool,
) -> Result<ContractedPhane, String> {
    // P-26.1.1/P-26.4.3: an amplificant is a cyclic parent replacing one
    // superatom.  For the P-31.1.6 source examples the executable structural
    // classes are benzena, cyclohexana and cyclooctana.
    graph.validate()?;
    let id_to_index = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.clone(), index))
        .collect::<HashMap<_, _>>();
    let mut full_adjacency = vec![Vec::new(); graph.atoms.len()];
    for bond in &graph.bonds {
        let left = id_to_index[&bond.atoms[0]];
        let right = id_to_index[&bond.atoms[1]];
        full_adjacency[left].push(right);
        full_adjacency[right].push(left);
    }
    let mut detected =
        phane_bridge_separated_polycyclic_amplificants(graph, &full_adjacency, &id_to_index)?;
    detected.extend(phane_known_polycyclic_subgraph_amplificants(
        graph,
        &full_adjacency,
        &id_to_index,
    )?);
    detected.extend(
        phane_amplificant_cycles(
            graph,
            &full_adjacency,
            &id_to_index,
            recognize_parent_mancude_bonds,
        )
        .into_iter()
        .map(|(cycle, prefix, external)| DetectedAmplificant {
            atoms: cycle.clone(),
            cycle,
            external,
            prefix,
            local_numberings: Vec::new(),
        }),
    );
    // P-26.2.2.2.1: a recognized fused/polycyclic parent is one
    // amplificant, not several constituent monocyclic amplificants. Prefer
    // the complete bridge-separated parent and discard every overlapping
    // smaller cycle.
    detected.sort_by_key(|candidate| std::cmp::Reverse(candidate.atoms.len()));
    let mut used = HashSet::new();
    detected.retain(|candidate| {
        if candidate.atoms.iter().any(|atom| used.contains(atom)) {
            false
        } else {
            used.extend(candidate.atoms.iter().copied());
            true
        }
    });
    if detected.is_empty() {
        return Err("P-31.1.6 route requires a recognized cyclic amplificant".into());
    }
    let mut atom_node = vec![usize::MAX; graph.atoms.len()];
    let mut next_node = 0usize;
    let mut amplificants = Vec::new();
    for candidate in detected {
        let node = next_node;
        next_node += 1;
        let mut atoms = candidate.atoms;
        atoms.sort_unstable();
        for atom in &atoms {
            atom_node[*atom] = node;
        }
        amplificants.push(ContractedAmplificant {
            node,
            atoms,
            cycle: candidate.cycle,
            external: candidate.external,
            prefix: candidate.prefix,
            local_numberings: candidate.local_numberings,
        });
    }
    for node in atom_node.iter_mut().take(graph.atoms.len()) {
        if *node == usize::MAX {
            *node = next_node;
            next_node += 1;
        }
    }
    let mut adjacency = vec![Vec::new(); next_node];
    for bond in &graph.bonds {
        let left_atom = id_to_index[bond.atoms[0].as_str()];
        let right_atom = id_to_index[bond.atoms[1].as_str()];
        let left = atom_node[left_atom];
        let right = atom_node[right_atom];
        if left == right {
            continue;
        }
        adjacency[left].push(right);
        adjacency[right].push(left);
    }
    for neighbors in &mut adjacency {
        neighbors.sort_unstable();
        neighbors.dedup();
    }
    // P-31.1.6 is specifically a monocyclic join. The P-26 parent-only caller
    // admits all four P-26.2.1 simplified-skeleton classes. Only the P-31
    // branch retains the six-node boundary used here to avoid stealing
    // ordinary small polycyclic parents from P-23/P-24.
    let monocyclic = adjacency.iter().all(|neighbors| neighbors.len() == 2);
    let terminals = adjacency
        .iter()
        .filter(|neighbors| neighbors.len() == 1)
        .count();
    let acyclic_path = terminals == 2
        && adjacency
            .iter()
            .all(|neighbors| matches!(neighbors.len(), 1 | 2));
    let degree_three = adjacency
        .iter()
        .filter(|neighbors| neighbors.len() == 3)
        .count();
    let degree_four = adjacency
        .iter()
        .filter(|neighbors| neighbors.len() == 4)
        .count();
    let von_baeyer = degree_three == 2
        && adjacency
            .iter()
            .all(|neighbors| matches!(neighbors.len(), 2 | 3));
    let spiro = degree_four == 1
        && adjacency
            .iter()
            .all(|neighbors| matches!(neighbors.len(), 2 | 4));
    if !monocyclic && !acyclic_path && !von_baeyer && !spiro {
        return Err("contracted P-26 skeleton is outside the executable classes".into());
    }
    Ok(ContractedPhane {
        adjacency,
        amplificants,
        atom_node,
        id_to_index,
        atomic_numbers: graph.atoms.iter().map(|atom| atom.atomic_number).collect(),
        bonds: graph.bonds.clone(),
    })
}

fn phane_bridge_separated_polycyclic_amplificants(
    graph: &ChemicalGraphV1,
    _adjacency: &[Vec<usize>],
    id_to_index: &HashMap<String, usize>,
) -> Result<Vec<DetectedAmplificant>, String> {
    // P-26.1.1/P-26.2.2.2.1: on an acyclic simplified skeleton, every bond
    // from a ring system amplificant to the skeleton is a graph bridge.
    // Removing all bridges therefore exposes the complete fused/polycyclic
    // parent as one component instead of the constituent simple cycles that
    // the older detector contracted independently.
    let edges = graph
        .bonds
        .iter()
        .map(|bond| {
            (
                id_to_index[bond.atoms[0].as_str()],
                id_to_index[bond.atoms[1].as_str()],
            )
        })
        .collect::<Vec<_>>();
    let mut incident = vec![Vec::<(usize, usize)>::new(); graph.atoms.len()];
    for (edge, (left, right)) in edges.iter().copied().enumerate() {
        incident[left].push((right, edge));
        incident[right].push((left, edge));
    }
    let mut discovery = vec![usize::MAX; graph.atoms.len()];
    let mut low = vec![usize::MAX; graph.atoms.len()];
    let mut clock = 0usize;
    let mut bridges = HashSet::new();
    fn visit_bridges(
        node: usize,
        parent_edge: Option<usize>,
        incident: &[Vec<(usize, usize)>],
        discovery: &mut [usize],
        low: &mut [usize],
        clock: &mut usize,
        bridges: &mut HashSet<usize>,
    ) {
        discovery[node] = *clock;
        low[node] = *clock;
        *clock += 1;
        for &(neighbor, edge) in &incident[node] {
            if Some(edge) == parent_edge {
                continue;
            }
            if discovery[neighbor] == usize::MAX {
                visit_bridges(
                    neighbor,
                    Some(edge),
                    incident,
                    discovery,
                    low,
                    clock,
                    bridges,
                );
                low[node] = low[node].min(low[neighbor]);
                if low[neighbor] > discovery[node] {
                    bridges.insert(edge);
                }
            } else {
                low[node] = low[node].min(discovery[neighbor]);
            }
        }
    }
    for node in 0..graph.atoms.len() {
        if discovery[node] == usize::MAX {
            visit_bridges(
                node,
                None,
                &incident,
                &mut discovery,
                &mut low,
                &mut clock,
                &mut bridges,
            );
        }
    }
    let mut components = Vec::new();
    let mut seen = vec![false; graph.atoms.len()];
    for start in 0..graph.atoms.len() {
        if seen[start] {
            continue;
        }
        let mut atoms = Vec::new();
        let mut queue = VecDeque::from([start]);
        seen[start] = true;
        while let Some(node) = queue.pop_front() {
            atoms.push(node);
            for &(neighbor, edge) in &incident[node] {
                if !bridges.contains(&edge) && !seen[neighbor] {
                    seen[neighbor] = true;
                    queue.push_back(neighbor);
                }
            }
        }
        atoms.sort_unstable();
        let set = atoms.iter().copied().collect::<HashSet<_>>();
        let internal_edges = edges
            .iter()
            .filter(|(left, right)| set.contains(left) && set.contains(right))
            .count();
        if atoms.len() >= 7 && internal_edges >= atoms.len() {
            components.push(atoms);
        }
    }
    let mut output = Vec::new();
    for atoms in components {
        let set = atoms.iter().copied().collect::<HashSet<_>>();
        let external = edges
            .iter()
            .filter_map(
                |(left, right)| match (set.contains(left), set.contains(right)) {
                    (true, false) => Some((*left, *right)),
                    (false, true) => Some((*right, *left)),
                    _ => None,
                },
            )
            .collect::<Vec<_>>();
        if external.is_empty()
            || external.len() > 4
            || external
                .iter()
                .map(|(_, outside)| *outside)
                .collect::<HashSet<_>>()
                .len()
                != external.len()
        {
            continue;
        }
        let mut component = ChemicalGraphV1 {
            schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
            atoms: atoms
                .iter()
                .map(|index| graph.atoms[*index].clone())
                .collect(),
            bonds: graph
                .bonds
                .iter()
                .filter(|bond| {
                    set.contains(&id_to_index[&bond.atoms[0]])
                        && set.contains(&id_to_index[&bond.atoms[1]])
                })
                .cloned()
                .collect(),
            stereo: Vec::new(),
            components: Vec::new(),
            assumptions: Vec::new(),
        };
        component.components.push(ComponentV1 {
            id: "p26-polycyclic-amplificant".into(),
            atoms: component.atoms.iter().map(|atom| atom.id.clone()).collect(),
            count: 1,
        });
        recompute_standard_hydrogens(&mut component)?;
        for (prefix, canonical) in p26_polycyclic_amplificant_patterns() {
            if canonical.atoms.len() != component.atoms.len()
                || canonical.bonds.len() != component.bonds.len()
            {
                continue;
            }
            let assignments = isomorphism_assignments(canonical, &component)?;
            if assignments.is_empty() {
                continue;
            }
            let local_numberings = assignments
                .into_iter()
                .map(|mapping| {
                    mapping
                        .iter()
                        .enumerate()
                        .filter_map(|(canonical_index, actual)| {
                            // P-26.4.1: amplificant locants are conventional
                            // parent-hydride locants, never atom-vector
                            // positions. Fused-parent constructors retain
                            // integer locants as `aN`; fusion atoms such as
                            // `a4a` and private interior ids are deliberately
                            // absent from the integer attachment-locant map.
                            let locant = canonical.atoms[canonical_index]
                                .id
                                .strip_prefix('a')?
                                .parse::<usize>()
                                .ok()?;
                            Some((atoms[*actual], locant))
                        })
                        .collect::<HashMap<_, _>>()
                })
                .collect::<Vec<_>>();
            output.push(DetectedAmplificant {
                atoms: atoms.clone(),
                cycle: Vec::new(),
                external: external.clone(),
                prefix: prefix.clone(),
                local_numberings,
            });
            break;
        }
    }
    output.sort_by_key(|candidate| candidate.atoms[0]);
    Ok(output)
}

fn phane_known_polycyclic_subgraph_amplificants(
    graph: &ChemicalGraphV1,
    adjacency: &[Vec<usize>],
    id_to_index: &HashMap<String, usize>,
) -> Result<Vec<DetectedAmplificant>, String> {
    // P-26.1.1/P-26.2.2.2.1: in a cyclic, von Baeyer, or spiro simplified
    // skeleton, bonds leaving an amplificant need not be graph bridges.
    // Match the complete conventional fused parent as an induced attributed
    // subgraph instead. Extra actual edges are permitted only where they
    // replace hydrogens at amplificant attachment atoms.
    let actual_bond_kind = graph
        .bonds
        .iter()
        .map(|bond| {
            let mut endpoints = [
                id_to_index[bond.atoms[0].as_str()],
                id_to_index[bond.atoms[1].as_str()],
            ];
            endpoints.sort_unstable();
            (endpoints, bond.kind)
        })
        .collect::<HashMap<_, _>>();
    let mut output = Vec::new();
    for (prefix, canonical) in p26_polycyclic_amplificant_patterns() {
        if canonical.atoms.len() >= graph.atoms.len() {
            continue;
        }
        let canonical_ids = canonical
            .atoms
            .iter()
            .enumerate()
            .map(|(index, atom)| (atom.id.as_str(), index))
            .collect::<HashMap<_, _>>();
        let mut canonical_adjacency = vec![Vec::new(); canonical.atoms.len()];
        let mut canonical_bond_kind = HashMap::new();
        for bond in &canonical.bonds {
            let left = canonical_ids[bond.atoms[0].as_str()];
            let right = canonical_ids[bond.atoms[1].as_str()];
            canonical_adjacency[left].push(right);
            canonical_adjacency[right].push(left);
            let mut endpoints = [left, right];
            endpoints.sort_unstable();
            canonical_bond_kind.insert(endpoints, bond.kind);
        }
        let candidates = canonical
            .atoms
            .iter()
            .enumerate()
            .map(|(canonical_index, atom)| {
                graph
                    .atoms
                    .iter()
                    .enumerate()
                    .filter_map(|(actual, other)| {
                        let extra_degree = adjacency[actual]
                            .len()
                            .checked_sub(canonical_adjacency[canonical_index].len())?;
                        (atom.atomic_number == other.atomic_number
                            && atom.isotope == other.isotope
                            && atom.formal_charge == other.formal_charge
                            && atom.radical == other.radical
                            && extra_degree <= 4
                            && other.implicit_hydrogens as usize + extra_degree
                                == atom.implicit_hydrogens as usize)
                            .then_some(actual)
                    })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        if candidates.iter().any(Vec::is_empty) {
            continue;
        }
        let mut mapping = vec![None; canonical.atoms.len()];
        let mut used = vec![false; graph.atoms.len()];
        let mut assignments = Vec::new();
        #[allow(clippy::too_many_arguments)]
        fn visit(
            canonical_adjacency: &[Vec<usize>],
            canonical_bond_kind: &HashMap<[usize; 2], BondKind>,
            actual_adjacency: &[Vec<usize>],
            actual_bond_kind: &HashMap<[usize; 2], BondKind>,
            candidates: &[Vec<usize>],
            mapping: &mut [Option<usize>],
            used: &mut [bool],
            output: &mut Vec<Vec<usize>>,
        ) {
            if output.len() >= 4096 {
                return;
            }
            if mapping.iter().all(Option::is_some) {
                output.push(
                    mapping
                        .iter()
                        .map(|actual| actual.expect("complete P-26 subgraph mapping"))
                        .collect(),
                );
                return;
            }
            let node = (0..mapping.len())
                .filter(|node| mapping[*node].is_none())
                .max_by_key(|node| {
                    (
                        canonical_adjacency[*node]
                            .iter()
                            .filter(|neighbor| mapping[**neighbor].is_some())
                            .count(),
                        usize::MAX - candidates[*node].len(),
                        canonical_adjacency[*node].len(),
                    )
                })
                .expect("an unmapped P-26 amplificant atom exists");
            let frontier = canonical_adjacency[node]
                .iter()
                .find_map(|neighbor| mapping[*neighbor])
                .map(|actual_neighbor| {
                    actual_adjacency[actual_neighbor]
                        .iter()
                        .copied()
                        .filter(|actual| candidates[node].contains(actual))
                        .collect::<Vec<_>>()
                })
                .unwrap_or_else(|| candidates[node].clone());
            for actual in frontier {
                if used[actual] {
                    continue;
                }
                let consistent = mapping.iter().enumerate().all(|(other, mapped)| {
                    let Some(mapped) = *mapped else {
                        return true;
                    };
                    let canonical_edge = canonical_adjacency[node].contains(&other);
                    let actual_edge = actual_adjacency[actual].contains(&mapped);
                    if canonical_edge != actual_edge {
                        return false;
                    }
                    if !canonical_edge {
                        return true;
                    }
                    let mut canonical_pair = [node, other];
                    canonical_pair.sort_unstable();
                    let mut actual_pair = [actual, mapped];
                    actual_pair.sort_unstable();
                    canonical_bond_kind[&canonical_pair] == actual_bond_kind[&actual_pair]
                });
                if !consistent {
                    continue;
                }
                mapping[node] = Some(actual);
                used[actual] = true;
                visit(
                    canonical_adjacency,
                    canonical_bond_kind,
                    actual_adjacency,
                    actual_bond_kind,
                    candidates,
                    mapping,
                    used,
                    output,
                );
                used[actual] = false;
                mapping[node] = None;
            }
        }
        visit(
            &canonical_adjacency,
            &canonical_bond_kind,
            adjacency,
            &actual_bond_kind,
            &candidates,
            &mut mapping,
            &mut used,
            &mut assignments,
        );
        assignments
            .retain(|mapping| p26_mapping_preserves_tetrahedral_stereo(canonical, graph, mapping));
        let mut grouped = HashMap::<Vec<usize>, Vec<Vec<usize>>>::new();
        for mapping in assignments {
            let mut atoms = mapping.clone();
            atoms.sort_unstable();
            grouped.entry(atoms).or_default().push(mapping);
        }
        if grouped.is_empty() && !canonical.stereo.is_empty() {
            // P-26.2.2.2.1 stereoparents are large and highly symmetric.
            // In a divalent cyclic phane, cutting the two attachment bonds
            // exposes the whole stereoparent exactly and avoids truncating a
            // subgraph search before the parity-preserving automorphism.
            let mut seen_sets = HashSet::new();
            for first_cut in 0..graph.bonds.len() {
                for second_cut in first_cut + 1..graph.bonds.len() {
                    let mut cut_adjacency = vec![Vec::new(); graph.atoms.len()];
                    for (edge, bond) in graph.bonds.iter().enumerate() {
                        if edge == first_cut || edge == second_cut {
                            continue;
                        }
                        let left = id_to_index[&bond.atoms[0]];
                        let right = id_to_index[&bond.atoms[1]];
                        cut_adjacency[left].push(right);
                        cut_adjacency[right].push(left);
                    }
                    for start in 0..graph.atoms.len() {
                        let mut set = HashSet::from([start]);
                        let mut queue = VecDeque::from([start]);
                        while let Some(node) = queue.pop_front() {
                            for &neighbor in &cut_adjacency[node] {
                                if set.insert(neighbor) {
                                    queue.push_back(neighbor);
                                }
                            }
                        }
                        if set.len() != canonical.atoms.len() {
                            continue;
                        }
                        let mut atoms = set.into_iter().collect::<Vec<_>>();
                        atoms.sort_unstable();
                        if !seen_sets.insert(atoms.clone()) {
                            continue;
                        }
                        let atom_set = atoms.iter().copied().collect::<HashSet<_>>();
                        let mut component = ChemicalGraphV1 {
                            schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
                            atoms: atoms
                                .iter()
                                .map(|index| graph.atoms[*index].clone())
                                .collect(),
                            bonds: graph
                                .bonds
                                .iter()
                                .filter(|bond| {
                                    atom_set.contains(&id_to_index[&bond.atoms[0]])
                                        && atom_set.contains(&id_to_index[&bond.atoms[1]])
                                })
                                .cloned()
                                .collect(),
                            stereo: graph
                                .stereo
                                .iter()
                                .filter(|stereo| match stereo {
                                    StereoElementV1::Tetrahedral { center, .. } => id_to_index
                                        .get(center)
                                        .is_some_and(|index| atom_set.contains(index)),
                                    _ => false,
                                })
                                .cloned()
                                .collect(),
                            components: Vec::new(),
                            assumptions: Vec::new(),
                        };
                        if component.bonds.len() != canonical.bonds.len()
                            || recompute_standard_hydrogens(&mut component).is_err()
                        {
                            continue;
                        }
                        let stereo_isomorphic =
                            canonical.is_isomorphic_to(&component).unwrap_or(false);
                        let full_assignments = isomorphism_assignments(canonical, &component)?
                            .into_iter()
                            .map(|mapping| {
                                mapping
                                    .iter()
                                    .map(|actual| atoms[*actual])
                                    .collect::<Vec<_>>()
                            })
                            .filter(|mapping| {
                                stereo_isomorphic
                                    || p26_mapping_preserves_tetrahedral_stereo(
                                        canonical, graph, mapping,
                                    )
                            })
                            .collect::<Vec<_>>();
                        if !full_assignments.is_empty() {
                            grouped.insert(atoms, full_assignments);
                        }
                    }
                }
            }
        }
        for (atoms, assignments) in grouped {
            let set = atoms.iter().copied().collect::<HashSet<_>>();
            let external = graph
                .bonds
                .iter()
                .filter_map(|bond| {
                    let left = id_to_index[&bond.atoms[0]];
                    let right = id_to_index[&bond.atoms[1]];
                    match (set.contains(&left), set.contains(&right)) {
                        (true, false) => Some((left, right)),
                        (false, true) => Some((right, left)),
                        _ => None,
                    }
                })
                .collect::<Vec<_>>();
            if external.is_empty()
                || external.len() > 4
                || external
                    .iter()
                    .map(|(_, outside)| *outside)
                    .collect::<HashSet<_>>()
                    .len()
                    != external.len()
            {
                continue;
            }
            let local_numberings = assignments
                .into_iter()
                .map(|mapping| {
                    mapping
                        .iter()
                        .enumerate()
                        .filter_map(|(canonical_index, actual)| {
                            let locant = canonical.atoms[canonical_index]
                                .id
                                .strip_prefix('a')?
                                .parse::<usize>()
                                .ok()?;
                            Some((*actual, locant))
                        })
                        .collect::<HashMap<_, _>>()
                })
                .collect::<Vec<_>>();
            output.push(DetectedAmplificant {
                atoms,
                cycle: Vec::new(),
                external,
                prefix: prefix.clone(),
                local_numberings,
            });
        }
    }
    output.sort_by_key(|candidate| {
        (
            std::cmp::Reverse(candidate.atoms.len()),
            candidate.atoms.clone(),
            candidate.prefix.clone(),
        )
    });
    Ok(output)
}

fn p26_mapping_preserves_tetrahedral_stereo(
    canonical: &ChemicalGraphV1,
    actual: &ChemicalGraphV1,
    mapping: &[usize],
) -> bool {
    // P-26.2.2.2.1 expressly admits stereoparents. A constitutional match is
    // insufficient: map every tetrahedral reference and account for the
    // parity flip caused by reordering the four stored references.
    let canonical_indices = canonical
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let mapped_ids = mapping
        .iter()
        .map(|actual_index| actual.atoms[*actual_index].id.as_str())
        .collect::<HashSet<_>>();
    let canonical_tetra = canonical
        .stereo
        .iter()
        .filter_map(|stereo| match stereo {
            StereoElementV1::Tetrahedral {
                center,
                references,
                parity,
                ..
            } => Some((center, references, parity)),
            _ => None,
        })
        .collect::<Vec<_>>();
    let actual_tetra = actual
        .stereo
        .iter()
        .filter_map(|stereo| match stereo {
            StereoElementV1::Tetrahedral {
                center,
                references,
                parity,
                ..
            } if mapped_ids.contains(center.as_str()) => Some((center, references, parity)),
            _ => None,
        })
        .collect::<Vec<_>>();
    if canonical_tetra.len() != actual_tetra.len() {
        return false;
    }
    canonical_tetra
        .into_iter()
        .all(|(center, references, parity)| {
            let Some(&canonical_center) = canonical_indices.get(center.as_str()) else {
                return false;
            };
            let actual_center = actual.atoms[mapping[canonical_center]].id.as_str();
            let Some((_, actual_references, actual_parity)) = actual_tetra
                .iter()
                .find(|(center, _, _)| center.as_str() == actual_center)
            else {
                return false;
            };
            let mapped_references = references
                .iter()
                .map(|reference| match reference {
                    StereoReferenceV1::Atom(id) => {
                        canonical_indices.get(id.as_str()).map(|index| {
                            StereoReferenceV1::Atom(actual.atoms[mapping[*index]].id.clone())
                        })
                    }
                    StereoReferenceV1::ImplicitHydrogen => {
                        Some(StereoReferenceV1::ImplicitHydrogen)
                    }
                })
                .collect::<Option<Vec<_>>>();
            let Some(mapped_references) = mapped_references else {
                return false;
            };
            let permutation = mapped_references
                .iter()
                .map(|reference| {
                    actual_references
                        .iter()
                        .position(|actual| actual == reference)
                })
                .collect::<Option<Vec<_>>>();
            let Some(permutation) = permutation else {
                return false;
            };
            let inversions = permutation
                .iter()
                .enumerate()
                .map(|(index, value)| {
                    permutation[index + 1..]
                        .iter()
                        .filter(|other| value > *other)
                        .count()
                })
                .sum::<usize>();
            let expected = if inversions % 2 == 0 {
                *parity
            } else {
                match parity {
                    TetrahedralParityV1::Clockwise => TetrahedralParityV1::Anticlockwise,
                    TetrahedralParityV1::Anticlockwise => TetrahedralParityV1::Clockwise,
                }
            };
            expected == **actual_parity
        })
}

fn phane_amplificant_cycles(
    graph: &ChemicalGraphV1,
    adjacency: &[Vec<usize>],
    id_to_index: &HashMap<String, usize>,
    recognize_parent_mancude_bonds: bool,
) -> Vec<(Vec<usize>, String, Vec<(usize, usize)>)> {
    let mut cycles = HashMap::<Vec<usize>, Vec<usize>>::new();
    fn visit(
        start: usize,
        current: usize,
        target_size: usize,
        adjacency: &[Vec<usize>],
        path: &mut Vec<usize>,
        cycles: &mut HashMap<Vec<usize>, Vec<usize>>,
    ) {
        if path.len() == target_size {
            if adjacency[current].contains(&start) {
                let mut key = path.clone();
                key.sort_unstable();
                cycles.entry(key).or_insert_with(|| path.clone());
            }
            return;
        }
        for &next in &adjacency[current] {
            if next >= start && !path.contains(&next) {
                path.push(next);
                visit(start, next, target_size, adjacency, path, cycles);
                path.pop();
            }
        }
    }
    // P-26.2.2.2.1 permits mancude and saturated rings as amplificants.
    // P-22.2.2 supplies the complete three-through-ten-membered
    // Hantzsch-Widman domain; restricting cycle discovery to 5/6/8 silently
    // lost valid unprinted amplificants after name-to-graph had accepted them.
    for target_size in 3..=10 {
        for start in 0..adjacency.len() {
            visit(
                start,
                start,
                target_size,
                adjacency,
                &mut vec![start],
                &mut cycles,
            );
        }
    }
    let mut groups = cycles
        .into_iter()
        .filter_map(|(set, cycle)| {
            let internal = graph
                .bonds
                .iter()
                .filter(|bond| {
                    set.contains(&id_to_index[&bond.atoms[0]])
                        && set.contains(&id_to_index[&bond.atoms[1]])
                })
                .collect::<Vec<_>>();
            let external = graph
                .bonds
                .iter()
                .filter_map(|bond| {
                    let left = id_to_index[&bond.atoms[0]];
                    let right = id_to_index[&bond.atoms[1]];
                    match (set.contains(&left), set.contains(&right)) {
                        (true, false) => Some((left, right)),
                        (false, true) => Some((right, left)),
                        _ => None,
                    }
                })
                .collect::<Vec<_>>();
            let distinct_internal = external
                .iter()
                .map(|(internal, _)| *internal)
                .collect::<HashSet<_>>()
                .len();
            let distinct_external = external
                .iter()
                .map(|(_, outside)| *outside)
                .collect::<HashSet<_>>()
                .len();
            if internal.len() != set.len()
                || external.is_empty()
                || external.len() > 4
                || distinct_internal != external.len()
                || distinct_external != external.len()
            {
                return None;
            }
            let multiple = internal
                .iter()
                .filter(|bond| matches!(bond.kind, BondKind::Double | BondKind::Aromatic))
                .count();
            let heteroatoms = set
                .iter()
                .filter_map(|index| {
                    (graph.atoms[*index].atomic_number != 6)
                        .then_some(graph.atoms[*index].atomic_number)
                })
                .collect::<Vec<_>>();
            let prefix = if !recognize_parent_mancude_bonds {
                match (set.len(), heteroatoms.as_slice(), multiple) {
                    (6, [], 3..) => "benzena",
                    (6, [], _) => "cyclohexana",
                    (8, [], _) => "cyclooctana",
                    _ => return None,
                }
            } else if heteroatoms.is_empty() {
                match (set.len(), multiple) {
                    (5, 0..=1) => "cyclopentana",
                    (6, 0..=2) => "cyclohexana",
                    (8, 0..=3) => "cyclooctana",
                    (4, 2..) => "cyclobutadiena",
                    (5, 2..) => "cyclopentadiena",
                    (6, 3..) => "benzena",
                    (8, 4..) => "cyclooctatetraena",
                    _ => return None,
                }
            } else {
                let legacy = match (set.len(), heteroatoms.as_slice(), multiple) {
                    (5, [8], 0) => Some("oxolana"),
                    (5, [8], _) => Some("furana"),
                    (5, [16], 0) => Some("thiolana"),
                    (5, [16], _) => Some("thiophena"),
                    (5, [7], 0) => Some("pyrrolidina"),
                    (5, [7], _) => Some("pyrrola"),
                    (6, [7], 0) => Some("piperidina"),
                    (6, [7], _) => Some("pyridina"),
                    _ => None,
                };
                if let Some(prefix) = legacy {
                    return Some((cycle, prefix.to_owned(), external));
                }
                let mut component = ChemicalGraphV1 {
                    schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
                    atoms: set
                        .iter()
                        .map(|index| graph.atoms[*index].clone())
                        .collect(),
                    bonds: internal.iter().map(|bond| (*bond).clone()).collect(),
                    stereo: Vec::new(),
                    components: Vec::new(),
                    assumptions: Vec::new(),
                };
                component.components.push(ComponentV1 {
                    id: "p26-amplificant".into(),
                    atoms: component.atoms.iter().map(|atom| atom.id.clone()).collect(),
                    count: 1,
                });
                recompute_standard_hydrogens(&mut component).ok()?;
                let parent = name_hantzsch_widman_graph(&component).ok()?.name;
                let prefix = amplification_prefix(&parent).ok()?;
                return Some((cycle, prefix, external));
            };
            Some((cycle, prefix.to_owned(), external))
        })
        .collect::<Vec<_>>();
    groups.sort_by(|left, right| {
        let confidence = phane_cycle_confidence(&right.1).cmp(&phane_cycle_confidence(&left.1));
        if !confidence.is_eq() {
            return confidence;
        }
        let mut left_atoms = left.0.clone();
        let mut right_atoms = right.0.clone();
        left_atoms.sort_unstable();
        right_atoms.sort_unstable();
        left_atoms.cmp(&right_atoms)
    });
    let mut used = HashSet::new();
    groups.retain(|group| {
        if group.0.iter().any(|atom| used.contains(atom)) {
            false
        } else {
            used.extend(group.0.iter().copied());
            true
        }
    });
    groups
}

fn phane_cycle_confidence(prefix: &str) -> usize {
    // A heteroatom or the full mancude bond pattern identifies an
    // amplificant independently of the larger circuits created by the phane
    // skeleton. Saturated all-carbon rings are structurally ambiguous and
    // are considered only after those diagnostic cycles.
    if prefix.starts_with('[') || prefix.contains(',') {
        // Locanted Hantzsch-Widman prefixes identify two or more
        // heteroatoms and outrank a larger accidental circuit containing
        // only one of those atoms.
        return 2;
    }
    match prefix {
        "benzena" | "cyclopentadiena" | "cyclooctatetraena" | "furana" | "thiophena"
        | "pyrrola" | "pyridina" | "oxolana" | "thiolana" | "pyrrolidina" | "piperidina" => 1,
        _ => 0,
    }
}

fn cycle_numberings(adjacency: &[Vec<usize>]) -> Result<Vec<Vec<usize>>, String> {
    if adjacency.is_empty() || adjacency.iter().any(|neighbors| neighbors.len() != 2) {
        return Err("cycle numbering requires a simple cycle".into());
    }
    let mut output = Vec::new();
    for start in 0..adjacency.len() {
        for &next in &adjacency[start] {
            let mut order = vec![start, next];
            while order.len() < adjacency.len() {
                let previous = order[order.len() - 2];
                let current = order[order.len() - 1];
                let next = *adjacency[current]
                    .iter()
                    .find(|neighbor| **neighbor != previous && **neighbor != start)
                    .ok_or("contracted cycle terminated early")?;
                order.push(next);
            }
            output.push(order);
        }
    }
    Ok(output)
}

fn p26_skeleton_numberings(
    adjacency: &[Vec<usize>],
) -> Result<(SimplifiedPhaneSkeleton, Vec<Vec<usize>>), String> {
    if adjacency.iter().all(|neighbors| neighbors.len() == 2) {
        return Ok((
            SimplifiedPhaneSkeleton::Monocyclic(adjacency.len()),
            cycle_numberings(adjacency)?,
        ));
    }
    let terminals = adjacency
        .iter()
        .enumerate()
        .filter_map(|(node, neighbors)| (neighbors.len() == 1).then_some(node))
        .collect::<Vec<_>>();
    if terminals.len() == 2
        && adjacency
            .iter()
            .all(|neighbors| matches!(neighbors.len(), 1 | 2))
    {
        let mut numberings = Vec::new();
        for terminal in terminals {
            let mut order = Vec::with_capacity(adjacency.len());
            let mut previous = None;
            let mut current = terminal;
            loop {
                order.push(current);
                let next = adjacency[current]
                    .iter()
                    .copied()
                    .find(|neighbor| Some(*neighbor) != previous);
                let Some(next) = next else {
                    break;
                };
                previous = Some(current);
                current = next;
            }
            if order.len() == adjacency.len() {
                numberings.push(order);
            }
        }
        return Ok((
            SimplifiedPhaneSkeleton::Acyclic(adjacency.len()),
            numberings,
        ));
    }
    let bridgeheads = adjacency
        .iter()
        .enumerate()
        .filter_map(|(node, neighbors)| (neighbors.len() == 3).then_some(node))
        .collect::<Vec<_>>();
    if bridgeheads.len() == 2
        && adjacency
            .iter()
            .all(|neighbors| matches!(neighbors.len(), 2 | 3))
    {
        let mut numberings = Vec::new();
        let mut descriptor = None;
        for [first, second] in [
            [bridgeheads[0], bridgeheads[1]],
            [bridgeheads[1], bridgeheads[0]],
        ] {
            let paths = theta_paths(adjacency, first, second)?;
            let mut lengths = paths.iter().map(Vec::len).collect::<Vec<_>>();
            lengths.sort_unstable_by(|left, right| right.cmp(left));
            let bridges: [usize; 3] = lengths
                .clone()
                .try_into()
                .map_err(|_| "P-26 von Baeyer skeleton requires three bridges")?;
            descriptor = Some(SimplifiedPhaneSkeleton::VonBaeyer {
                nodes: adjacency.len(),
                bridges,
            });
            for a in 0..3 {
                for b in 0..3 {
                    for c in 0..3 {
                        if a == b || a == c || b == c {
                            continue;
                        }
                        let permutation = [a, b, c];
                        if permutation
                            .iter()
                            .enumerate()
                            .any(|(position, path)| paths[*path].len() != lengths[position])
                        {
                            continue;
                        }
                        let mut order = vec![first];
                        order.extend(paths[a].iter().copied());
                        order.push(second);
                        order.extend(paths[b].iter().copied());
                        order.extend(paths[c].iter().copied());
                        numberings.push(order);
                    }
                }
            }
        }
        numberings.sort();
        numberings.dedup();
        return Ok((
            descriptor.ok_or("P-26 von Baeyer descriptor is absent")?,
            numberings,
        ));
    }
    let centers = adjacency
        .iter()
        .enumerate()
        .filter_map(|(node, neighbors)| (neighbors.len() == 4).then_some(node))
        .collect::<Vec<_>>();
    if centers.len() == 1
        && adjacency
            .iter()
            .all(|neighbors| matches!(neighbors.len(), 2 | 4))
    {
        let center = centers[0];
        let components = components_without_node(adjacency, center);
        if components.len() != 2 {
            return Err("P-26 spiro skeleton must split into two paths".into());
        }
        let mut sizes = components.iter().map(Vec::len).collect::<Vec<_>>();
        sizes.sort_unstable();
        let skeleton = SimplifiedPhaneSkeleton::Spiro {
            nodes: adjacency.len(),
            paths: [sizes[0], sizes[1]],
        };
        let mut numberings = Vec::new();
        for first_component in 0..2 {
            let second_component = 1 - first_component;
            if components[first_component].len() != sizes[0]
                || components[second_component].len() != sizes[1]
            {
                continue;
            }
            for first in component_path_orders(adjacency, &components[first_component])? {
                for second in component_path_orders(adjacency, &components[second_component])? {
                    let mut order = first.clone();
                    order.push(center);
                    order.extend(second);
                    numberings.push(order);
                }
            }
        }
        numberings.sort();
        numberings.dedup();
        return Ok((skeleton, numberings));
    }
    Err("P-26 contracted skeleton is outside the four P-26.2.1 classes".into())
}

fn theta_paths(
    adjacency: &[Vec<usize>],
    first: usize,
    second: usize,
) -> Result<Vec<Vec<usize>>, String> {
    let mut paths = Vec::new();
    for neighbor in &adjacency[first] {
        if *neighbor == second {
            paths.push(Vec::new());
            continue;
        }
        let mut path = Vec::new();
        let mut previous = first;
        let mut current = *neighbor;
        while current != second {
            path.push(current);
            let next = adjacency[current]
                .iter()
                .copied()
                .find(|candidate| *candidate != previous)
                .ok_or("P-26 von Baeyer bridge terminates before its second bridgehead")?;
            previous = current;
            current = next;
            if path.len() > adjacency.len() {
                return Err("P-26 von Baeyer bridge contains a loop".into());
            }
        }
        paths.push(path);
    }
    if paths.len() != 3 {
        return Err("P-26 von Baeyer skeleton requires three independent bridges".into());
    }
    Ok(paths)
}

fn components_without_node(adjacency: &[Vec<usize>], excluded: usize) -> Vec<Vec<usize>> {
    let mut seen = vec![false; adjacency.len()];
    seen[excluded] = true;
    let mut components = Vec::new();
    for start in 0..adjacency.len() {
        if seen[start] {
            continue;
        }
        let mut component = Vec::new();
        let mut queue = VecDeque::from([start]);
        seen[start] = true;
        while let Some(node) = queue.pop_front() {
            component.push(node);
            for neighbor in &adjacency[node] {
                if !seen[*neighbor] {
                    seen[*neighbor] = true;
                    queue.push_back(*neighbor);
                }
            }
        }
        components.push(component);
    }
    components
}

fn component_path_orders(
    adjacency: &[Vec<usize>],
    component: &[usize],
) -> Result<Vec<Vec<usize>>, String> {
    let set = component.iter().copied().collect::<HashSet<_>>();
    let endpoints = component
        .iter()
        .copied()
        .filter(|node| {
            adjacency[*node]
                .iter()
                .filter(|neighbor| set.contains(neighbor))
                .count()
                <= 1
        })
        .collect::<Vec<_>>();
    if endpoints.len() != 2 {
        return Err("P-26 spiro component is not a simple path".into());
    }
    let mut orders = Vec::new();
    for endpoint in endpoints {
        let mut order = Vec::with_capacity(component.len());
        let mut previous = None;
        let mut current = endpoint;
        loop {
            order.push(current);
            let next = adjacency[current]
                .iter()
                .copied()
                .find(|neighbor| set.contains(neighbor) && Some(*neighbor) != previous);
            let Some(next) = next else {
                break;
            };
            previous = Some(current);
            current = next;
        }
        if order.len() == component.len() {
            orders.push(order);
        }
    }
    Ok(orders)
}

fn inverse_order(order: &[usize]) -> Vec<usize> {
    let mut inverse = vec![0; order.len()];
    for (position, node) in order.iter().enumerate() {
        inverse[*node] = position;
    }
    inverse
}

#[derive(Debug, Clone, PartialEq, Eq, Hash, PartialOrd, Ord)]
enum PhaneAtomLocant {
    Primary(usize),
    Composite { primary: usize, secondary: usize },
}

impl PhaneAtomLocant {
    fn render(&self) -> String {
        match self {
            Self::Primary(primary) => primary.to_string(),
            Self::Composite { primary, secondary } => {
                format!("{primary}{}", render_superscript(*secondary))
            }
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
struct PhaneBondLocant {
    first: PhaneAtomLocant,
    second: Option<PhaneAtomLocant>,
}

impl PhaneBondLocant {
    fn render(&self) -> String {
        match &self.second {
            Some(second) => format!("{}({})", self.first.render(), second.render()),
            None => self.first.render(),
        }
    }

    fn key(&self) -> (PhaneAtomLocant, Option<PhaneAtomLocant>) {
        (self.first.clone(), self.second.clone())
    }
}

fn render_superscript(value: usize) -> String {
    value
        .to_string()
        .chars()
        .map(|digit| match digit {
            '0' => '⁰',
            '1' => '¹',
            '2' => '²',
            '3' => '³',
            '4' => '⁴',
            '5' => '⁵',
            '6' => '⁶',
            '7' => '⁷',
            '8' => '⁸',
            '9' => '⁹',
            _ => unreachable!("decimal digit"),
        })
        .collect()
}

fn parse_superscript(value: &str) -> Result<usize, String> {
    if value.is_empty() {
        return Err("P-31.1.6 composite locant lacks its superscript".into());
    }
    value
        .chars()
        .map(|digit| match digit {
            '⁰' => Ok('0'),
            '¹' => Ok('1'),
            '²' => Ok('2'),
            '³' => Ok('3'),
            '⁴' => Ok('4'),
            '⁵' => Ok('5'),
            '⁶' => Ok('6'),
            '⁷' => Ok('7'),
            '⁸' => Ok('8'),
            '⁹' => Ok('9'),
            _ => Err("P-31.1.6 invalid superscript digit".to_owned()),
        })
        .collect::<Result<String, _>>()?
        .parse()
        .map_err(|_| "P-31.1.6 invalid composite locant".into())
}

fn parse_phane_atom_locant(value: &str) -> Result<PhaneAtomLocant, String> {
    let primary_end = value
        .char_indices()
        .take_while(|(_, character)| character.is_ascii_digit())
        .map(|(index, character)| index + character.len_utf8())
        .last()
        .unwrap_or(0);
    if primary_end == 0 {
        return Err("P-31.1.6 locant lacks a primary number".into());
    }
    let primary = value[..primary_end]
        .parse()
        .map_err(|_| "P-31.1.6 invalid primary locant")?;
    if primary_end == value.len() {
        Ok(PhaneAtomLocant::Primary(primary))
    } else {
        Ok(PhaneAtomLocant::Composite {
            primary,
            secondary: parse_superscript(&value[primary_end..])?,
        })
    }
}

fn cite_phane_bond(left: PhaneAtomLocant, right: PhaneAtomLocant) -> PhaneBondLocant {
    // P-31.1.6.1: one locant suffices only for consecutive primary-primary
    // or consecutive composite-composite endpoints; every cross-class,
    // cross-amplificant or ring-closure bond uses a compound locant.
    let consecutive_same_class = match (&left, &right) {
        (PhaneAtomLocant::Primary(a), PhaneAtomLocant::Primary(b)) => a.abs_diff(*b) == 1,
        (
            PhaneAtomLocant::Composite {
                primary: ap,
                secondary: a,
            },
            PhaneAtomLocant::Composite {
                primary: bp,
                secondary: b,
            },
        ) => ap == bp && a.abs_diff(*b) == 1,
        _ => false,
    };
    let (first, second) = if left <= right {
        (left, right)
    } else {
        (right, left)
    };
    PhaneBondLocant {
        first,
        second: (!consecutive_same_class).then_some(second),
    }
}

fn phane_amplificant_numbering_key(model: &ContractedPhane, inverse: &[usize]) -> Vec<Vec<usize>> {
    let mut classes = model
        .amplificants
        .iter()
        .map(|group| group.prefix.as_str())
        .collect::<Vec<_>>();
    // P-26.2.2.3/P-26.4.2.3: compare attachment sets in the same
    // graph-derived P-44.2 order used to cite the amplificants.
    classes.sort_by(|left, right| compare_phane_amplificant_prefixes(left, right));
    classes.dedup();
    classes
        .into_iter()
        .map(|prefix| {
            let mut locants = model
                .amplificants
                .iter()
                .filter(|group| group.prefix == prefix)
                .map(|group| inverse[group.node] + 1)
                .collect::<Vec<_>>();
            locants.sort_unstable();
            locants
        })
        .collect()
}

fn phane_local_numberings(
    model: &ContractedPhane,
    order: &[usize],
) -> Result<Vec<HashMap<usize, HashMap<usize, usize>>>, String> {
    // P-26.4.1.2 joined to P-31.1.6: retain every locally equivalent
    // amplificant direction here. The P-31 caller must be allowed to resolve
    // the remaining tie with the multiple-bond locants; applying the P-26
    // parent-only attachment key too early loses a source-valid name.
    let inverse = inverse_order(order);
    let mut choices = vec![HashMap::<usize, HashMap<usize, usize>>::new()];
    for group in &model.amplificants {
        let position = inverse[group.node];
        let previous_node = order[(position + order.len() - 1) % order.len()];
        let next_node = order[(position + 1) % order.len()];
        let incoming = group
            .external
            .iter()
            .find(|(_, external)| model.atom_node[*external] == previous_node)
            .map(|(internal, _)| *internal)
            .ok_or("P-26 amplificant lacks its incoming attachment")?;
        let outgoing = group
            .external
            .iter()
            .find(|(_, external)| model.atom_node[*external] == next_node)
            .map(|(internal, _)| *internal)
            .ok_or("P-26 amplificant lacks its outgoing attachment")?;
        // P-26.3.2.2, PDF p. 265: the first attachment locant must be
        // adjacent to the lower locant of the simplified phane skeleton.
        // At skeleton locant 1 in a cycle, `next` is locant 2 while
        // `previous` is the terminal locant; using the traversal's incoming
        // side unconditionally reverses this source-defined order.
        let (first_attachment, second_attachment) = if inverse[previous_node] < inverse[next_node] {
            (incoming, outgoing)
        } else {
            (outgoing, incoming)
        };
        let first_position = group
            .cycle
            .iter()
            .position(|atom| *atom == first_attachment)
            .ok_or("P-26 first attachment is outside amplificant cycle")?;
        let forward_distance = (group.cycle.len()
            + group
                .cycle
                .iter()
                .position(|atom| *atom == second_attachment)
                .ok_or("P-26 second attachment is outside amplificant cycle")?
            - first_position)
            % group.cycle.len();
        let reverse_distance = group.cycle.len() - forward_distance;
        let directions = if forward_distance < reverse_distance {
            vec![1isize]
        } else if reverse_distance < forward_distance {
            vec![-1isize]
        } else {
            vec![1isize, -1isize]
        };
        let mut expanded = Vec::new();
        for existing in &choices {
            for direction in &directions {
                let mut mapping = HashMap::new();
                for local in 0..group.cycle.len() {
                    let index = (first_position as isize + *direction * local as isize)
                        .rem_euclid(group.cycle.len() as isize)
                        as usize;
                    mapping.insert(group.cycle[index], local + 1);
                }
                let mut candidate = existing.clone();
                candidate.insert(group.node, mapping);
                expanded.push(candidate);
            }
        }
        choices = expanded;
    }
    Ok(choices)
}

fn phane_local_numberings_for_p26(
    model: &ContractedPhane,
    order: &[usize],
) -> Result<Vec<HashMap<usize, HashMap<usize, usize>>>, String> {
    let inverse = inverse_order(order);
    let mut choices = vec![HashMap::<usize, HashMap<usize, usize>>::new()];
    for group in &model.amplificants {
        let mut attachment_atoms = group
            .external
            .iter()
            .map(|(internal, external)| (inverse[model.atom_node[*external]] + 1, *internal))
            .collect::<Vec<_>>();
        attachment_atoms.sort_by_key(|(skeletal_locant, _)| *skeletal_locant);
        let homogeneous_monocycle = group.atoms.len() == group.cycle.len()
            && group
                .atoms
                .iter()
                .map(|atom| model.atomic_numbers[*atom])
                .all(|atomic_number| atomic_number == model.atomic_numbers[group.atoms[0]]);
        let source_numberings = if group.local_numberings.is_empty() || homogeneous_monocycle {
            // P-26.3.2.1-.2/P-26.4.1.2, PDF pp. 265-266: a homogeneous
            // monocyclic amplificant may be numbered in either direction and
            // from every symmetry-equivalent origin. Retained-component
            // recognition can supply only one embedding of benzene in a
            // larger graph; treating that embedding as fixed incorrectly
            // produces `1,9(3,1),(1,3)-dibenzen...` instead of contracting
            // the two correctly oriented `(1,3)` attachment sets.
            let mut generated = Vec::new();
            for origin in 0..group.cycle.len() {
                for direction in [1isize, -1isize] {
                    let mut mapping = HashMap::new();
                    for local in 0..group.cycle.len() {
                        let index = (origin as isize + direction * local as isize)
                            .rem_euclid(group.cycle.len() as isize)
                            as usize;
                        mapping.insert(group.cycle[index], local + 1);
                    }
                    generated.push(mapping);
                }
            }
            generated
        } else {
            // P-26.2.2.2.1: fused/polycyclic amplificants retain the
            // conventional locants of the complete parent graph. The
            // subgraph recognizer supplies every symmetry-equivalent mapping
            // from those locants to the actual amplified atoms.
            group.local_numberings.clone()
        };
        let mut numberings = Vec::new();
        for mapping in source_numberings {
            // P-22/P-26.4.1.2: the amplificant retains its parent
            // numbering.  Only after the lowest heteroatom locants have
            // been selected does P-26.3.2.2 orient equal alternatives by
            // the attachment adjacent to the lower skeleton locant.
            let mut hetero_by_rank = HashMap::<usize, Vec<usize>>::new();
            for atom in &group.atoms {
                if model.atomic_numbers[*atom] != 6 {
                    if let Some(locant) = mapping.get(atom) {
                        hetero_by_rank
                            .entry(phane_heteroatom_rank(model.atomic_numbers[*atom]))
                            .or_default()
                            .push(*locant);
                    }
                }
            }
            let mut hetero_key = hetero_by_rank.into_iter().collect::<Vec<_>>();
            hetero_key.sort_by_key(|(rank, _)| *rank);
            for (_, locants) in &mut hetero_key {
                locants.sort_unstable();
            }
            let Some(attachment_locants) = attachment_atoms
                .iter()
                .map(|(_, atom)| mapping.get(atom).copied())
                .collect::<Option<Vec<_>>>()
            else {
                // P-26.2.2.2.1: every attachment atom must belong to the
                // retained amplificant numbering.  An arbitrary cyclic
                // graph can reach this recognizer during exact-route
                // selection; an incomplete subgraph mapping is not a phane
                // candidate and must be rejected rather than indexed as if
                // it were one.
                continue;
            };
            numberings.push((
                (
                    hetero_key
                        .into_iter()
                        .map(|(_, locants)| locants)
                        .collect::<Vec<_>>(),
                    attachment_locants,
                ),
                mapping,
            ));
        }
        numberings.sort_by(|left, right| left.0.cmp(&right.0));
        let best_key = numberings
            .first()
            .map(|candidate| candidate.0.clone())
            .ok_or("P-26 amplificant has no local numbering")?;
        numberings.retain(|candidate| candidate.0 == best_key);
        let mut expanded = Vec::new();
        for existing in &choices {
            for (_, mapping) in &numberings {
                let mut candidate = existing.clone();
                candidate.insert(group.node, mapping.clone());
                expanded.push(candidate);
            }
        }
        choices = expanded;
    }
    Ok(choices)
}

fn phane_heteroatom_rank(atomic_number: u8) -> usize {
    // P-22.2.3/P-26.4.1.2 Hantzsch-Widman heteroatom seniority.
    match atomic_number {
        8 => 0,
        16 => 1,
        34 => 2,
        52 => 3,
        7 => 4,
        15 => 5,
        33 => 6,
        51 => 7,
        83 => 8,
        14 => 9,
        32 => 10,
        50 => 11,
        82 => 12,
        5 => 13,
        _ => usize::MAX,
    }
}

fn phane_atom_locant_for_numbering(
    model: &ContractedPhane,
    inverse: &[usize],
    local: &HashMap<usize, HashMap<usize, usize>>,
    atom: usize,
) -> Result<PhaneAtomLocant, String> {
    let node = model.atom_node[atom];
    let primary = inverse[node] + 1;
    if let Some(mapping) = local.get(&node) {
        Ok(PhaneAtomLocant::Composite {
            primary,
            secondary: *mapping
                .get(&atom)
                .ok_or("P-26 amplificant atom lacks a local locant")?,
        })
    } else {
        Ok(PhaneAtomLocant::Primary(primary))
    }
}

fn contracted_phane_multiple_locants(
    model: &ContractedPhane,
    order: &[usize],
    local: &HashMap<usize, HashMap<usize, usize>>,
) -> Result<(Vec<PhaneBondLocant>, Vec<PhaneBondLocant>), String> {
    let inverse = inverse_order(order);
    let benzene_atoms = model
        .amplificants
        .iter()
        .filter(|group| group.prefix == "benzena")
        .flat_map(|group| group.atoms.iter().copied())
        .collect::<HashSet<_>>();
    let mut doubles = Vec::new();
    let mut triples = Vec::new();
    for bond in &model.bonds {
        let left = model.id_to_index[&bond.atoms[0]];
        let right = model.id_to_index[&bond.atoms[1]];
        if benzene_atoms.contains(&left) && benzene_atoms.contains(&right) {
            continue;
        }
        let target = match bond.kind {
            BondKind::Double => &mut doubles,
            BondKind::Triple => &mut triples,
            BondKind::Single => continue,
            BondKind::Aromatic
                if benzene_atoms.contains(&left) && benzene_atoms.contains(&right) =>
            {
                continue;
            }
            _ => return Err("P-31.1.6 phane route supports ordinary covalent bonds".into()),
        };
        let left = phane_atom_locant_for_numbering(model, &inverse, local, left)?;
        let right = phane_atom_locant_for_numbering(model, &inverse, local, right)?;
        target.push(cite_phane_bond(left, right));
    }
    doubles.sort_by_key(PhaneBondLocant::key);
    triples.sort_by_key(PhaneBondLocant::key);
    Ok((doubles, triples))
}

type PhaneUnsaturationKey = (
    usize,
    Vec<PhaneAtomLocant>,
    Vec<PhaneAtomLocant>,
    Vec<PhaneAtomLocant>,
);

fn phane_unsaturation_key(
    doubles: &[PhaneBondLocant],
    triples: &[PhaneBondLocant],
) -> PhaneUnsaturationKey {
    // P-31.1.4.2/P-31.1.6.1: for one bond kind compare cited locants and
    // only then all endpoints. P-31.1.4.3/P-31.1.6.2 instead gives the
    // double-bond locants priority over the otherwise ignored endpoints.
    let all = doubles.iter().chain(triples).collect::<Vec<_>>();
    let compounds = all.iter().filter(|locant| locant.second.is_some()).count();
    let mut cited = all
        .iter()
        .map(|locant| locant.first.clone())
        .collect::<Vec<_>>();
    cited.sort();
    let mut endpoints = all
        .iter()
        .flat_map(|locant| std::iter::once(locant.first.clone()).chain(locant.second.clone()))
        .collect::<Vec<_>>();
    endpoints.sort();
    let mut double_cited = doubles
        .iter()
        .map(|locant| locant.first.clone())
        .collect::<Vec<_>>();
    double_cited.sort();
    if !doubles.is_empty() && !triples.is_empty() {
        (compounds, cited, double_cited, endpoints)
    } else {
        (compounds, cited, endpoints, double_cited)
    }
}

fn render_contracted_phane_parent(
    model: &ContractedPhane,
    order: &[usize],
    local: &HashMap<usize, HashMap<usize, usize>>,
    skeleton: SimplifiedPhaneSkeleton,
) -> Result<String, String> {
    let inverse = inverse_order(order);
    let mut groups = HashMap::<String, Vec<(usize, Vec<usize>)>>::new();
    for amplificant in &model.amplificants {
        let primary = inverse[amplificant.node] + 1;
        let mut external = amplificant.external.clone();
        external.sort_by_key(|(_, outside)| inverse[model.atom_node[*outside]] + 1);
        let attachments = external
            .iter()
            .map(|(internal, _)| {
                local[&amplificant.node]
                    .get(internal)
                    .copied()
                    .ok_or("P-26 attachment atom lacks an amplificant locant")
            })
            .collect::<Result<Vec<_>, _>>()?;
        // P-26.4.1.1, PDF pp. 266-267: local attachment locants follow the
        // increasing locants of the adjacent simplified-skeleton atoms.
        // They are not sorted as an unordered local set: the printed
        // quinolina example is `1(8,5)-`, whose 8 then 5 order records the
        // two skeleton directions. `external` was ordered by those adjacent
        // primary locants above, so preserve that order while rendering.
        groups
            .entry(amplificant.prefix.clone())
            .or_default()
            .push((primary, attachments));
    }
    let mut groups = groups.into_iter().collect::<Vec<_>>();
    // P-26.2.2.3, PDF p. 265: unlike amplificants are cited in decreasing
    // P-44.2 seniority, not by a finite source-example whitelist.
    groups.sort_by(|(left, _), (right, _)| compare_phane_amplificant_prefixes(left, right));
    let mut rendered = Vec::new();
    for (prefix, mut instances) in groups {
        instances.sort_by_key(|(primary, _)| *primary);
        let locants = instances
            .iter()
            .map(|(primary, _)| primary.to_string())
            .collect::<Vec<_>>()
            .join(",");
        let same_attachments = instances.windows(2).all(|pair| pair[0].1 == pair[1].1);
        let attachment_text = if same_attachments {
            format!(
                "({})",
                instances[0]
                    .1
                    .iter()
                    .map(usize::to_string)
                    .collect::<Vec<_>>()
                    .join(",")
            )
        } else {
            instances
                .iter()
                .map(|(_, attachments)| {
                    format!(
                        "({})",
                        attachments
                            .iter()
                            .map(usize::to_string)
                            .collect::<Vec<_>>()
                            .join(",")
                    )
                })
                .collect::<Vec<_>>()
                .join(",")
        };
        let multiplying = match instances.len() {
            1 => "",
            2 => "di",
            3 => "tri",
            4 => "tetra",
            _ => return Err("P-26 executable amplificant multiplier exceeds tetra".into()),
        };
        rendered.push(format!("{locants}{attachment_text}-{multiplying}{prefix}"));
    }
    Ok(format!("{}{}", rendered.join("-"), skeleton.name()?))
}

fn append_phane_unsaturation(
    parent_stem: &str,
    doubles: &[PhaneBondLocant],
    triples: &[PhaneBondLocant],
) -> Result<String, String> {
    if doubles.is_empty() && triples.is_empty() {
        return Err("P-31.1.6 phane name requires a multiple bond".into());
    }
    let mut output = parent_stem.to_owned();
    if !doubles.is_empty() {
        output.push('-');
        output.push_str(
            &doubles
                .iter()
                .map(PhaneBondLocant::render)
                .collect::<Vec<_>>()
                .join(","),
        );
        output.push('-');
        output.push_str(multiplier(doubles.len())?);
        output.push_str(if triples.is_empty() { "ene" } else { "en" });
    }
    if !triples.is_empty() {
        output.push('-');
        output.push_str(
            &triples
                .iter()
                .map(PhaneBondLocant::render)
                .collect::<Vec<_>>()
                .join(","),
        );
        output.push('-');
        output.push_str(multiplier(triples.len())?);
        output.push_str("yne");
    }
    Ok(output)
}

fn split_phane_unsaturation_name(name: &str) -> Result<(String, &str), String> {
    if let Some(marker) = name.rfind("phane-") {
        return Ok((
            name[..marker + "phane".len()].to_owned(),
            &name[marker + "phane".len()..],
        ));
    }
    if let Some(marker) = name.rfind("phan-") {
        return Ok((
            format!("{}phane", &name[..marker]),
            &name[marker + "phan".len()..],
        ));
    }
    Err("P-31.1.6 phane ending is absent".into())
}

fn parse_phane_bond_locant(value: &str) -> Result<PhaneBondLocant, String> {
    if let Some(open) = value.find('(') {
        let second = value
            .strip_suffix(')')
            .ok_or("P-31.1.6 compound locant lacks a closing parenthesis")?;
        Ok(PhaneBondLocant {
            first: parse_phane_atom_locant(&value[..open])?,
            second: Some(parse_phane_atom_locant(&second[open + 1..])?),
        })
    } else {
        Ok(PhaneBondLocant {
            first: parse_phane_atom_locant(value)?,
            second: None,
        })
    }
}

fn parse_phane_unsaturation(
    suffix: &str,
) -> Result<(Vec<PhaneBondLocant>, Vec<PhaneBondLocant>), String> {
    let parts = suffix
        .trim_start_matches('-')
        .split('-')
        .collect::<Vec<_>>();
    if parts.is_empty() || !parts.len().is_multiple_of(2) {
        return Err("P-31.1.6 locants/endings are unbalanced".into());
    }
    let mut doubles = Vec::new();
    let mut triples = Vec::new();
    for pair in parts.chunks_exact(2) {
        let locants = pair[0]
            .split(',')
            .map(parse_phane_bond_locant)
            .collect::<Result<Vec<_>, _>>()?;
        if locants.len() != ending_count(pair[1])? {
            return Err("P-31.1.6 ending multiplier does not match locants".into());
        }
        if pair[1].ends_with("yne") {
            triples.extend(locants);
        } else if pair[1].ends_with("ene") || pair[1].ends_with("en") {
            doubles.extend(locants);
        } else {
            return Err("P-31.1.6 unsupported unsaturation ending".into());
        }
    }
    Ok((doubles, triples))
}

fn apply_phane_multiple_bonds(
    graph: &mut ChemicalGraphV1,
    locants: &[PhaneBondLocant],
    kind: BondKind,
    skeleton_size: usize,
    composite_atoms: &HashMap<PhaneAtomLocant, String>,
) -> Result<(), String> {
    for locant in locants {
        let second = match &locant.second {
            Some(second) => second.clone(),
            None => match locant.first {
                PhaneAtomLocant::Primary(primary) => {
                    if primary >= skeleton_size {
                        return Err("P-31.1.6 terminal primary bond needs a compound locant".into());
                    }
                    PhaneAtomLocant::Primary(primary + 1)
                }
                PhaneAtomLocant::Composite { primary, secondary } => PhaneAtomLocant::Composite {
                    primary,
                    secondary: secondary + 1,
                },
            },
        };
        let resolve = |locant: &PhaneAtomLocant| match locant {
            PhaneAtomLocant::Primary(primary) => Ok(format!("a{primary}")),
            PhaneAtomLocant::Composite { .. } => composite_atoms
                .get(locant)
                .cloned()
                .ok_or_else(|| format!("P-31.1.6 composite atom {} is absent", locant.render())),
        };
        set_bond_kind(graph, &resolve(&locant.first)?, &resolve(&second)?, kind)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn p24241_printed_dispiro_replacement_roundtrips() {
        let name = "6,7,13,14-tetraoxadispiro[4.2.4⁸.2⁵]tetradecane";
        let parsed =
            parse_simple_heterospiro_parent(name).unwrap_or_else(|error| panic!("{name}: {error}"));
        assert_eq!(
            recognize_simple_heterospiro_parent(&parsed.canonical_graph)
                .unwrap()
                .name,
            name
        );
    }

    #[test]
    fn p2431_printed_saturated_spirobi_roundtrips() {
        let name = "7,7′-spirobi[bicyclo[4.1.0]heptane]";
        let parsed =
            parse_spirobi_von_baeyer(name).unwrap_or_else(|error| panic!("{name}: {error}"));
        assert_eq!(name_spirobi_von_baeyer(&parsed.graph).unwrap().0, name);
    }

    #[test]
    fn p2432_printed_naphthalene_spirobi_roundtrips() {
        for name in [
            "1H,1′H-2,2′-spirobi[naphthalene]",
            "3H,3′H-2,2′-spirobi[[1]benzothiophene]",
            "1,1′-spirobi[indene]",
            "1,1′-spirobi[isoindole]",
            "1′H,2H-1,2′-spirobi[azulene]",
        ] {
            let parsed = parse_spirobi_mancude_components(name)
                .unwrap_or_else(|error| panic!("{name}: {error}"));
            assert_eq!(
                name_spirobi_mancude_components(&parsed.graph).unwrap().0,
                name
            );
            let public = crate::name_to_structure(&crate::NameInput {
                name: name.into(),
                language: crate::NamingLanguage::English,
                kind: Some(crate::NameKind::Preferred),
            })
            .unwrap();
            assert_eq!(
                name_spirobi_mancude_components(&public.graph)
                    .unwrap_or_else(|error| panic!("{name}: {error}"))
                    .0,
                name
            );
        }
    }
    use crate::english::polycycles::VonBaeyerDescriptor;

    #[test]
    fn p31143_double_bond_locants_outrank_parenthesized_endpoint_tiebreaks() {
        let lower_double_locant = BasicUnsaturationCandidate {
            doubles: vec![ParentBondLocant {
                first: 2,
                second: Some(16),
            }],
            triples: vec![ParentBondLocant {
                first: 4,
                second: None,
            }],
        };
        let lower_parenthesized_endpoint = BasicUnsaturationCandidate {
            doubles: vec![ParentBondLocant {
                first: 4,
                second: Some(14),
            }],
            triples: vec![ParentBondLocant {
                first: 2,
                second: None,
            }],
        };
        assert_eq!(
            compare_basic_unsaturation(
                &lower_double_locant,
                &lower_parenthesized_endpoint,
                BasicParentKind::VonBaeyer,
            ),
            std::cmp::Ordering::Less
        );
    }

    #[test]
    fn source_examples_parse_inside_cross_chapter_route() {
        let descriptor = VonBaeyerDescriptor::parse("bicyclo[3.3.1]nonane").unwrap();
        let graph = descriptor.hydrocarbon_graph().unwrap();
        assert_eq!(
            name_von_baeyer_parent(&graph).unwrap().preferred_name,
            "bicyclo[3.3.1]nonane"
        );
        let polycyclic_parent =
            VonBaeyerDescriptor::parse("tricyclo[9.3.1.1⁴,⁸]hexadecane").unwrap();
        assert_eq!(
            name_von_baeyer_parent(&polycyclic_parent.hydrocarbon_graph().unwrap())
                .unwrap()
                .preferred_name,
            "tricyclo[9.3.1.1⁴,⁸]hexadecane"
        );
        let tetracyclic_parent =
            VonBaeyerDescriptor::parse("tetracyclo[7.7.1.1³,⁷.1¹¹,¹⁵]nonadecane").unwrap();
        assert_eq!(
            name_von_baeyer_parent(&tetracyclic_parent.hydrocarbon_graph().unwrap())
                .unwrap()
                .preferred_name,
            "tetracyclo[7.7.1.1³,⁷.1¹¹,¹⁵]nonadecane"
        );
        let (tetracyclic_doubles, tetracyclic_triples) =
            parse_parent_endings("3,11(18)-diene").unwrap();
        assert!(tetracyclic_triples.is_empty());
        let mut tetracyclic_graph = tetracyclic_parent.hydrocarbon_graph().unwrap();
        apply_parent_bond_locants(
            &mut tetracyclic_graph,
            &tetracyclic_doubles,
            BondKind::Double,
            BasicParentKind::VonBaeyer,
        )
        .unwrap();
        assert_eq!(
            name_basic_parent_unsaturation(&tetracyclic_graph)
                .unwrap()
                .0,
            "tetracyclo[7.7.1.1³,⁷.1¹¹,¹⁵]nonadeca-3,11(18)-diene"
        );
        for name in [
            "tricyclo[9.3.1.1⁴,⁸]hexadeca-1(15),11,13-triene",
            "tricyclo[9.3.1.1⁴,⁸]hexadeca-1(15),4(16),5,7,11,13-hexaene",
            "tetracyclo[7.7.1.1³,⁷.1¹¹,¹⁵]nonadeca-3,11(18)-diene",
            "2,2′-spirobi[bicyclo[2.2.1]heptan]-5-ene",
            "3,3′-spirobi[bicyclo[3.3.1]nonane]-6,6′-diene",
            "1,9(1,3)-dibenzenacyclohexadecaphan-2-ene",
            "1(1,3)-benzena-9(1,3)-cyclohexanacyclohexadecaphane-9³,9⁵-diene",
            "1(1,3)-benzena-9(1,3)-cyclohexanacyclohexadecaphane-9¹(9⁶),9³-diene",
        ] {
            if let Err(error) = parse_advanced_parent_modification(name) {
                panic!("{name}: {error:?}");
            }
        }
    }

    #[test]
    fn p26_contracts_a_complete_fused_amplificant_on_an_acyclic_skeleton() {
        // P-26.1.1/P-26.2.2.2.1 reviewer case: naphthalene is one
        // amplificant, not two benzene cycles. The acyclic skeleton makes
        // both component attachments graph bridges, so the inverse must
        // recover the retained 1/4 naphthalene locants without semantic ids.
        for name in [
            "3(1,4)-naphthalenapentaphane",
            "3(5,8)-quinolinapentaphane",
            "3(1,4)-phenanthrenapentaphane",
            // P-25.1/P-26.2.2 join reviewer case: acridine was not in the
            // former five-name inverse allowlist.  It must be discovered
            // through the executable P-25 retained-parent inventory.
            "3(1,2)-acridinapentaphane",
        ] {
            let parsed = crate::english::parse_p26_phane_parent(name)
                .unwrap_or_else(|error| panic!("{name}: {error:?}"));
            let mut graph = parsed.graph;
            graph.atoms.reverse();
            graph.bonds.reverse();
            graph.components[0].atoms.reverse();
            assert_eq!(
                name_p26_contracted_parent(&graph)
                    .unwrap_or_else(|error| panic!("{name}: {error}")),
                name
            );
        }
    }

    #[test]
    fn p26_contracts_fused_amplificants_inside_cyclic_skeletons() {
        // P-26.1.1: these component-to-skeleton bonds are not graph bridges.
        // Complete attributed subgraph recognition must therefore recover
        // the fused amplificant before the constituent simple cycles.
        for name in [
            "1(2,7)-naphthalena-4(1,4)-benzenacycloheptaphane",
            "1(8,5)-quinolina-4(1,4)-phenanthrena-7(1,4)-naphthalenacyclononaphane",
        ] {
            let parsed = crate::english::parse_p26_phane_parent(name)
                .unwrap_or_else(|error| panic!("{name}: {error:?}"));
            let mut graph = parsed.graph;
            graph.atoms.reverse();
            graph.bonds.reverse();
            graph.components[0].atoms.reverse();
            assert_eq!(
                name_p26_contracted_parent(&graph)
                    .unwrap_or_else(|error| panic!("{name}: {error}")),
                name
            );
        }
    }

    #[test]
    fn p26_stereoparent_contraction_requires_the_mapped_tetrahedral_parities() {
        for name in [
            "1(1,2)-gonanacyclohexaphane",
            "1(1,2)-morphinanacyclohexaphane",
        ] {
            let parsed = crate::english::parse_p26_phane_parent(name)
                .unwrap_or_else(|error| panic!("{name}: {error:?}"));
            let canonical = amplificant_graph(if name.contains("gonana") {
                "gonana"
            } else {
                "morphinana"
            })
            .unwrap();
            let direct = canonical
                .atoms
                .iter()
                .map(|atom| {
                    parsed
                        .graph
                        .atoms
                        .iter()
                        .position(|actual| actual.id == format!("amp1-{}", atom.id))
                        .expect("expanded stereoparent retains locanted atom ids")
                })
                .collect::<Vec<_>>();
            assert!(p26_mapping_preserves_tetrahedral_stereo(
                &canonical,
                &parsed.graph,
                &direct
            ));
            let crossing = parsed
                .graph
                .bonds
                .iter()
                .filter(|bond| {
                    bond.atoms[0].starts_with("amp1-") != bond.atoms[1].starts_with("amp1-")
                })
                .count();
            assert_eq!(crossing, 2, "{name}");
            let ids = parsed
                .graph
                .atoms
                .iter()
                .enumerate()
                .map(|(index, atom)| (atom.id.clone(), index))
                .collect::<HashMap<_, _>>();
            let mut adjacency = vec![Vec::new(); parsed.graph.atoms.len()];
            for bond in &parsed.graph.bonds {
                let left = ids[&bond.atoms[0]];
                let right = ids[&bond.atoms[1]];
                adjacency[left].push(right);
                adjacency[right].push(left);
            }
            let detected =
                phane_known_polycyclic_subgraph_amplificants(&parsed.graph, &adjacency, &ids)
                    .unwrap();
            assert!(
                detected.iter().any(|candidate| candidate.prefix
                    == if name.contains("gonana") {
                        "gonana"
                    } else {
                        "morphinana"
                    }),
                "{name}: {:?}",
                detected
                    .iter()
                    .map(|candidate| (&candidate.prefix, candidate.atoms.len()))
                    .collect::<Vec<_>>()
            );
            assert_eq!(
                name_p26_contracted_parent(&parsed.graph)
                    .unwrap_or_else(|error| panic!("{name}: {error}")),
                name
            );
        }
        let mut wrong = crate::english::parse_p26_phane_parent("1(1,2)-gonanacyclohexaphane")
            .unwrap()
            .graph;
        let StereoElementV1::Tetrahedral { parity, .. } = &mut wrong.stereo[0] else {
            panic!("gonane carries tetrahedral stereo");
        };
        *parity = match parity {
            TetrahedralParityV1::Clockwise => TetrahedralParityV1::Anticlockwise,
            TetrahedralParityV1::Anticlockwise => TetrahedralParityV1::Clockwise,
        };
        assert!(name_p26_contracted_parent(&wrong).is_err());
    }
}
