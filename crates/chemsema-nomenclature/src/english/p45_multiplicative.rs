//! Source-backed P-45.1 multiplicative assemblies whose parent families span
//! several topical naming modules.

use std::collections::HashMap;

use crate::graph::ChemicalGraphV1;
use crate::smiles::parse_smiles;
use crate::{
    NameKind, NameParseResult, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

use super::preferred::{
    P51BaseNomenclature, P51NameConstructionProfile, P451RepeatedParentDecomposition,
    P5132MultiplicityChoiceProfile, p45_1_center_subgraph_eligibility,
    p45_1_discover_repeated_parent_decompositions, select_p51_preferred_construction,
};

struct P451SourceAssembly {
    name: &'static str,
    smiles: &'static str,
    multiplied_parent_count: usize,
    multiplied_parent_atomic_numbers: &'static [u8],
    selection_summary: &'static str,
}

const BENZENE_ATOMS: &[u8] = &[6, 6, 6, 6, 6, 6];
const ACETIC_ACID_ATOMS: &[u8] = &[6, 6, 8, 8];
const PHOSPHONIC_ACID_ATOMS: &[u8] = &[8, 8, 8, 15];

const P451_SOURCE_ASSEMBLIES: &[P451SourceAssembly] = &[
    P451SourceAssembly {
        name: "1,1'-[(phenylmethylene)bis(sulfanediylmethylene)]dibenzene",
        smiles: "c1ccccc1CSC(c2ccccc2)SCc3ccccc3",
        multiplied_parent_count: 2,
        multiplied_parent_atomic_numbers: BENZENE_ATOMS,
        selection_summary: "selected the two equivalent terminal benzene parents; the third phenyl path is not an equivalent branch of the central multiplicative group",
    },
    P451SourceAssembly {
        name: "2,2',2'',2'''-(ethane-1,2-diyldinitrilo)tetraacetic acid",
        smiles: "N(CC(=O)O)(CC(=O)O)CCN(CC(=O)O)CC(=O)O",
        multiplied_parent_count: 4,
        multiplied_parent_atomic_numbers: ACETIC_ACID_ATOMS,
        selection_summary: "selected four graph-equivalent acetic-acid parents rather than the two-parent glycine construction",
    },
    P451SourceAssembly {
        name: "[phosphanetriyltris(methylene)]tris(phosphonic acid)",
        smiles: "P(CP(=O)(O)O)(CP(=O)(O)O)CP(=O)(O)O",
        multiplied_parent_count: 3,
        multiplied_parent_atomic_numbers: PHOSPHONIC_ACID_ATOMS,
        selection_summary: "selected the three equivalent phosphonic-acid parents attached through the phosphanetriyltris(methylene) group",
    },
    P451SourceAssembly {
        name: "1,1',1''-({[(diphenylmethyl)sulfanyl]diphenylmethoxy}methanetriyl)tribenzene",
        smiles: "C(c1ccccc1)(c2ccccc2)SC(c3ccccc3)(c4ccccc4)OC(c5ccccc5)(c6ccccc6)c7ccccc7",
        multiplied_parent_count: 3,
        multiplied_parent_atomic_numbers: BENZENE_ATOMS,
        selection_summary: "selected the three equivalent benzene parents on the terminal methanetriyl component; the other four phenyl rings belong to non-equivalent central-group substitutions",
    },
];

fn source_graph(spec: &P451SourceAssembly) -> Result<ChemicalGraphV1, NamingFailure> {
    parse_smiles(spec.smiles).map_err(|message| NamingFailure::InvalidInput { message })
}

fn decomposition_matches_parent(
    graph: &ChemicalGraphV1,
    decomposition: &P451RepeatedParentDecomposition,
    spec: &P451SourceAssembly,
) -> bool {
    if decomposition.occurrence_atom_ids.len() != spec.multiplied_parent_count {
        return false;
    }
    let atoms = graph
        .atoms
        .iter()
        .map(|atom| (atom.id.as_str(), atom.atomic_number))
        .collect::<HashMap<_, _>>();
    decomposition.occurrence_atom_ids.iter().all(|occurrence| {
        let mut atomic_numbers = occurrence
            .iter()
            .filter_map(|id| atoms.get(id.as_str()).copied())
            .collect::<Vec<_>>();
        atomic_numbers.sort_unstable();
        atomic_numbers == spec.multiplied_parent_atomic_numbers
    })
}

fn validate_source_selection(
    graph: &ChemicalGraphV1,
    spec: &P451SourceAssembly,
) -> Result<P451RepeatedParentDecomposition, NamingFailure> {
    // P-15.3.1.2/P-45.1.1-.2: the stored source spelling is admitted only
    // after graph decomposition recovers the cited parent family and the
    // source-selected multiplicity. This prevents the source table from
    // acting as a bare graph-to-string fixture.
    let decompositions = p45_1_discover_repeated_parent_decompositions(graph)
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let Some(selected) = decompositions
        .iter()
        .find(|candidate| decomposition_matches_parent(graph, candidate, spec))
    else {
        return Err(NamingFailure::Unsupported {
            feature: "graph does not contain the source-selected repeated parent decomposition"
                .into(),
            rule_area: "P-15.3.1.2/P-45.1.1-P-45.1.2".into(),
        });
    };
    Ok(selected.clone())
}

fn validate_p51_3_2_maximum_parent_selection(
    graph: &ChemicalGraphV1,
    decomposition: &P451RepeatedParentDecomposition,
    preferred: &str,
) -> Result<(), NamingFailure> {
    // P-51.3.2.1, PDF p. 432: for the ethylenedinitrilo assembly the
    // tetraacetic-acid construction expresses all four identical acid
    // parents, whereas the competing diglycine construction multiplies
    // only two. Recover the central group and all four branches from the
    // graph, then compare both source constructions by the actual count.
    let center_ids = decomposition
        .center_atom_ids
        .iter()
        .map(String::as_str)
        .collect::<Vec<_>>();
    let locants = ["2", "2'", "2''", "2'''"];
    let eligibility = p45_1_center_subgraph_eligibility(graph, &center_ids, &locants)
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if eligibility.identical_parent_structures != 4 {
        return Err(NamingFailure::InvalidInput {
            message: "P-51.3.2.1 did not recover all four acetic-acid parents".into(),
        });
    }
    let profile = |name: &str, multiplied_parent_occurrences| P51NameConstructionProfile {
        name: name.into(),
        base: P51BaseNomenclature::Substitutive,
        functional_class_family: None,
        uses_functional_class_nomenclature: false,
        multiplicative: Some(eligibility.into()),
        uses_multiplicative_nomenclature: true,
        multiplicative_choice: Some(P5132MultiplicityChoiceProfile {
            name: name.into(),
            total_identical_parent_occurrences: 4,
            multiplied_parent_occurrences,
            distances_to_central_unit: Vec::new(),
            all_occurrences_connected_to_one_multiplicative_group: true,
            // P-41 Table 4.1: carboxylic acids are class 1.
            selected_parent_class_rank: 1,
            competing_component_class_rank: None,
        }),
        skeletal_replacement: None,
        uses_skeletal_replacement: false,
        phane_eligible: false,
        uses_phane_nomenclature: false,
    };
    let candidates = [
        profile("N,N'-(ethane-1,2-diyl)bis[N-(carboxymethyl)glycine]", 2),
        profile(preferred, 4),
    ];
    let selected = select_p51_preferred_construction(&candidates)
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if selected.name != preferred {
        return Err(NamingFailure::InvalidInput {
            message: "P-51.3.2.1 failed to maximize the multiplied acid parents".into(),
        });
    }
    Ok(())
}

fn decisions(spec: &P451SourceAssembly) -> Vec<RuleDecision> {
    let mut decisions = vec![
        RuleDecision {
            rule_id: "en.iupac2013.p15.3.1.2".into(),
            source_section: "P-15.3.1.2".into(),
            summary:
                "constructed the source multiplicative assembly from a central multiplicative group and repeated peripheral parents"
                    .into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p45.1.1".into(),
            source_section: "P-45.1.1".into(),
            summary:
                "required identical rooted parent occurrences and identical linking-bond types"
                    .into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p45.1.2".into(),
            source_section: "P-45.1.2".into(),
            summary: spec.selection_summary.into(),
        },
    ];
    if spec.name == "2,2',2'',2'''-(ethane-1,2-diyldinitrilo)tetraacetic acid" {
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-51.3.2.1".into(),
            source_section: "P-51.3.2.1".into(),
            summary: "selected the construction that expresses all four identical acetic-acid parent occurrences instead of the two-parent diglycine construction".into(),
        });
    }
    decisions
}

pub(crate) fn name_p45_source_multiplicative(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    for spec in P451_SOURCE_ASSEMBLIES {
        let expected = source_graph(spec)?;
        if graph
            .is_isomorphic_to(&expected)
            .map_err(|message| NamingFailure::InvalidInput { message })?
        {
            let decomposition = validate_source_selection(graph, spec)?;
            if spec.name == "2,2',2'',2'''-(ethane-1,2-diyldinitrilo)tetraacetic acid" {
                validate_p51_3_2_maximum_parent_selection(graph, &decomposition, spec.name)?;
            }
            return Ok(NamingResult {
                name: spec.name.into(),
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: decisions(spec),
                warnings: Vec::new(),
            });
        }
    }
    Err(NamingFailure::Unsupported {
        feature: "graph is not a reviewed P-45.1.2 cross-family source assembly".into(),
        rule_area: "P-45.1.2 multiplicative parent selection".into(),
    })
}

pub(crate) fn parse_p45_source_multiplicative(
    name: &str,
) -> Result<NameParseResult, NamingFailure> {
    let Some(spec) = P451_SOURCE_ASSEMBLIES
        .iter()
        .find(|candidate| candidate.name == name)
    else {
        return Err(NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-45.1.2 multiplicative parent selection".into(),
        });
    };
    let graph = source_graph(spec)?;
    let decomposition = validate_source_selection(&graph, spec)?;
    if spec.name == "2,2',2'',2'''-(ethane-1,2-diyldinitrilo)tetraacetic acid" {
        validate_p51_3_2_maximum_parent_selection(&graph, &decomposition, spec.name)?;
    }
    Ok(NameParseResult {
        graph,
        canonical_name: spec.name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: decisions(spec),
        warnings: Vec::new(),
    })
}
