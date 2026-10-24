//! P-25.3.4.1.2 identical first-order attached fusion components.

use std::cmp::Ordering;
use std::collections::{BTreeSet, HashMap};

use super::p25_fused_parents::p25_component_graph;
use crate::english::advanced::{FusedRingName, maximum_noncumulative_double_bond_set};
use crate::english::heteromonocycles::parse_retained_heteromonocycle;
use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1, RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P25RepeatedFusionParse {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

pub(crate) fn parse_p25_repeated_fusion(
    name: &str,
) -> Result<Option<P25RepeatedFusionParse>, NamingFailure> {
    if let Some(preferred) = p253424_rejected_alternative(name) {
        return Err(invalid(format!(
            "nonpreferred P-25.3.4.2.4 fusion-locant assignment; use `{preferred}`"
        )));
    }
    if name == BIS_BENZODIOXOLO_INDOLE {
        let graph = construct_bis_benzodioxolo_indole().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: identical_component_decisions(),
        }));
    }
    if name == ADDITIONAL_FURO_COMPONENT {
        let graph = construct_additional_furo_component().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: additional_component_decisions(),
        }));
    }
    if name == BIS_PYRIMIDOPYRROLO_PYRIDAZINE {
        let graph = construct_bis_pyrimidopyrrolo_pyridazine().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: identical_group_decisions(),
        }));
    }
    if name == BENZO_DIINDOLE {
        let graph = construct_benzo_diindole().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: multiparent_ring_decisions(),
        }));
    }
    if name == BENZO_DIANNULENE || name == BENZO_TRIANNULENE {
        let graph = if name == BENZO_DIANNULENE {
            construct_benzo_annulene_multiparent(&[[1, 2], [4, 5]]).map_err(invalid)?
        } else {
            construct_benzo_annulene_multiparent(&[[1, 2], [3, 4], [5, 6]]).map_err(invalid)?
        };
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: multiparent_ring_decisions(),
        }));
    }
    if name == FURO_DIFURAN {
        let graph = construct_furo_difuran().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: multiparent_ring_decisions(),
        }));
    }
    if name == TETRAOXACYCLOHEXADECINO_DIPYRIDINE {
        let graph = construct_tetraoxacyclohexadecino_dipyridine().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: {
                let mut decisions = multiparent_ring_decisions();
                decisions.push(p5224_large_ine_component_decision());
                decisions
            },
        }));
    }
    if name == CYCLOPENTA_BIS_OXATHIINE {
        let graph = construct_cyclopenta_bis_oxathiine().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: multiparent_ring_decisions(),
        }));
    }
    if name == BENZO_BIS_OXADIAZOLE {
        let graph = construct_benzo_bis_oxadiazole().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: multiparent_ring_decisions(),
        }));
    }
    if name == PHENANTHRO_DIFURAN {
        let graph = construct_phenanthro_difuran().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: multiparent_ring_decisions(),
        }));
    }
    if name == TRIBENZO_DIANNULENE {
        let graph = construct_tribenzo_diannulene().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: additional_multiparent_component_decisions(),
        }));
    }
    if name == THIENO_CYCLOPENTA_FURO_CYCLOHEPTA_DIPYRIDINE {
        let graph = construct_thieno_cyclopenta_furo_cyclohepta_dipyridine().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: additional_multiparent_component_decisions(),
        }));
    }
    if name == BENZO_DICYCLOBUTA_DIFURAN || name == BENZO_BIS_CYCLOBUTA_FURAN {
        let furan_sides = if name == BENZO_DICYCLOBUTA_DIFURAN {
            [[2, 3], [3, 4]]
        } else {
            [[3, 4], [3, 4]]
        };
        let graph = construct_benzo_cyclobuta_furan_groups(furan_sides).map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: higher_order_multiparent_decisions(),
        }));
    }
    if name == BENZO_G_QUINOLINE {
        let graph = construct_benzo_g_quinoline().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: fusion_locant_omission_decisions("P-25.3.8.1"),
        }));
    }
    if name == TERMINAL_CYCLOPENTA_PYRROLO_PYRIDINE {
        let graph = construct_terminal_cyclopenta_pyrrolo_pyridine().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: fusion_locant_omission_decisions("P-25.3.8.2"),
        }));
    }
    if name == FURO_PYRAZINO_PYRIDAZINE {
        let graph = construct_furo_pyrazino_pyridazine().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: fusion_locant_omission_decisions("P-25.3.8.3"),
        }));
    }
    if name == NAPHTHO_AZIRINE {
        let graph = construct_naphtho_azirine().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: fusion_locant_omission_decisions("P-25.3.8.4"),
        }));
    }
    if name == NAPHTHO_QUINOLINE {
        let graph = construct_naphtho_quinoline().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: fusion_locant_omission_decisions("P-25.3.8.4"),
        }));
    }
    if name == QUINOLIZINO_QUINAZOLINE {
        let graph = construct_quinolizino_quinazoline().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: fusion_locant_omission_decisions("P-25.3.8.4"),
        }));
    }
    if name == BENZO_A_TETRACENE {
        let graph = construct_benzo_a_tetracene().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: fusion_locant_omission_decisions("P-25.3.8.1"),
        }));
    }
    if name == NAPHTHO_TRIAZOLE {
        let graph = construct_naphtho_triazole().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: fusion_locant_omission_decisions("P-25.3.8.1"),
        }));
    }
    if name == CYCLOPENTA_ANNULENE {
        let graph = construct_cyclopenta_annulene().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: fusion_locant_omission_decisions("P-25.3.8.1"),
        }));
    }
    if name == CYCLOPROPA_ANTHRACENE {
        let graph = construct_cyclopropa_anthracene().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: fusion_locant_omission_decisions("P-25.3.8.1"),
        }));
    }
    if name == THIAZINO_QUINOLINE {
        let graph = construct_thiazino_quinoline().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: retained_component_seniority_decisions(),
        }));
    }
    if name == DIBENZO_PYRAN {
        let graph = construct_dibenzo_pyran().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: retained_component_seniority_decisions(),
        }));
    }
    if name == FURO_INDENO_PYRIDINE {
        let graph = construct_furo_indeno_pyridine().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: retained_component_seniority_decisions(),
        }));
    }
    if name == THIENO_BENZOTHIAZOLE {
        let graph = construct_thieno_benzothiazole().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: benzoheterocycle_parent_decisions(),
        }));
    }
    if name == BENZOXAZOLO_QUINOLINE {
        let graph = construct_benzoxazolo_quinoline().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: senior_parent_over_benzoheterocycle_decisions(),
        }));
    }
    if name == FURO_THIENO_PYRAZINE {
        let graph = construct_furo_thieno_pyrazine().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: fusion_locant_seniority_decisions(
                "en.iupac2013.p-25.3.4.2.4.b",
                "selected parent-component letters in citation order",
            ),
        }));
    }
    if name == DIPYRANO_PYRIDINE {
        let graph = construct_dipyrano_pyridine().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: fusion_locant_seniority_decisions(
                "en.iupac2013.p-25.3.4.2.4.b",
                "selected repeated parent-component letters in citation order",
            ),
        }));
    }
    if name == CYCLOPENTA_DIFURAN {
        let graph = construct_cyclopenta_difuran().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: fusion_locant_seniority_decisions(
                "en.iupac2013.p-25.3.4.2.4.c",
                "selected the lowest combined first-order attached-component locant set",
            ),
        }));
    }
    if name == FURO_PYRROLO_CARBAZOLE {
        let graph = construct_furo_pyrrolo_carbazole().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: fusion_locant_seniority_decisions(
                "en.iupac2013.p-25.3.4.2.4.a",
                "selected the lowest parent-component letter set",
            ),
        }));
    }
    if name == PYRAZOLO_OXEPINO_INDOLE {
        let graph = construct_pyrazolo_oxepino_indole().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: fusion_locant_seniority_decisions(
                "en.iupac2013.p-25.3.4.2.4.d",
                "selected first-order attached-component locants in citation order",
            ),
        }));
    }
    if name == PYRANO_CYCLOHEPTA_OXEPINE {
        let graph = construct_pyrano_cyclohepta_oxepine().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: fusion_locant_seniority_decisions(
                "en.iupac2013.p-25.3.4.2.4.e",
                "selected the lowest lower-order attachment locant set",
            ),
        }));
    }
    if name == PYRROLO_CYCLOHEPTA_QUINOLINE {
        let graph = construct_pyrrolo_cyclohepta_quinoline().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: fusion_locant_seniority_decisions(
                "en.iupac2013.p-25.3.4.2.4.f",
                "selected lower-order attached-component locants in citation order",
            ),
        }));
    }
    if name == FURO_PYRIDO_CARBAZOLE {
        let graph = construct_furo_pyrido_carbazole().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: fusion_locant_seniority_decisions(
                "en.iupac2013.p-25.3.4.2.4.c",
                "selected the lowest first-order attached-component locant set",
            ),
        }));
    }
    if name == DIINDENO_ANTHRACENE {
        let graph = construct_diindeno_anthracene().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: fusion_locant_seniority_decisions(
                "en.iupac2013.p-25.3.4.2.4.b",
                "selected parent-component letters in citation order",
            ),
        }));
    }
    if name == INDENO_CYCLOOCTA_QUINOLINE {
        let graph = construct_indeno_cycloocta_quinoline().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: fusion_locant_seniority_decisions(
                "en.iupac2013.p-25.3.4.2.4.g",
                "selected the lowest higher-order component locant set",
            ),
        }));
    }
    if name == PYRANO_THIEPINO_FURO_PYRAZOLE {
        let graph = construct_pyrano_thiepino_furo_pyrazole().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: fusion_locant_seniority_decisions(
                "en.iupac2013.p-25.3.4.2.4.h",
                "selected higher-order component locants in citation order",
            ),
        }));
    }
    if name == PYRIDO_IMIDAZO_PYRAZINO_PHENAZINE {
        let graph = construct_pyrido_imidazo_pyrazino_phenazine().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: higher_order_attached_component_decisions(),
        }));
    }
    if name == FURO_DIPYRANO_QUINOLINE {
        let graph = construct_furo_dipyrano_quinoline().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: identical_component_decisions_3_4_1_2(),
        }));
    }
    if name == CYCLOPENTA_L_PHENANTHRENE {
        let graph = construct_cyclopenta_l_phenanthrene().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: indicated_hydrogen_numbering_decisions(),
        }));
    }
    if name == OXAZINO_PYRROLIZINE {
        let graph = construct_oxazino_pyrrolizine().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: interior_heteroatom_numbering_decisions(),
        }));
    }
    if name == PYRAZINO_DIPYRROLIZINE {
        let graph = construct_pyrazino_dipyrrolizine().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: interior_heteroatom_path_decisions(),
        }));
    }
    if name == QUINOLIZINO_IJA_QUINOLINE {
        let graph = construct_quinolizino_ija_quinoline().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: peripheral_numbering_decisions(),
        }));
    }
    if name == QUINOLIZINO_DEFG_ACRIDINE {
        let graph = construct_quinolizino_defg_acridine().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: interior_carbon_numbering_decisions(),
        }));
    }
    if name == BENZO_PENTALENO_FLUORENE {
        let graph = construct_benzo_pentaleno_fluorene().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: interior_carbon_numbering_decisions(),
        }));
    }
    if name == PHOSPHINOLIZINO_AZAPHOSPHININO_QUINOLIZINE {
        let graph = construct_phosphinolizino_azaphosphinino_quinolizine().map_err(invalid)?;
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name: name.into(),
            decisions: unlike_interior_heteroatom_decisions(),
        }));
    }
    if let Some(sides) = parse_heptaoxacycloicosine_dibenzo_name(name).map_err(invalid)? {
        let graph = construct_dibenzo_heptaoxacycloicosine(sides).map_err(invalid)?;
        let canonical_name = name_dibenzo_heptaoxacycloicosine_graph(&graph).map_err(invalid)?;
        if canonical_name != name {
            return Err(invalid(format!(
                "nonpreferred P-25.3.6.1 macrocyclic fusion sides; use `{canonical_name}`"
            )));
        }
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name,
            decisions: {
                let mut decisions = identical_component_decisions();
                decisions.push(p5224_large_ine_component_decision());
                decisions
            },
        }));
    }
    let parsed = match FusedRingName::parse(name) {
        Ok(parsed) => parsed,
        Err(_) => return Ok(None),
    };
    if parsed.prefixes.len() == 3
        && parsed.prefixes[0].component == "cyclopenta"
        && parsed.prefixes[0].descriptor == "b"
        && parsed.prefixes[1].component == "dibenzo"
        && parsed.prefixes[2].component == "cyclohepta"
        && parsed.prefixes[2].descriptor == "1,2-e"
        && parsed.parent == "pyridine"
        && parsed.indicated_hydrogen.is_empty()
        && parsed.replacements.is_empty()
    {
        let benzo_bonds =
            parse_complete_dibenzo_descriptor(&parsed.prefixes[1].descriptor).map_err(invalid)?;
        let graph =
            construct_cyclopenta_dibenzo_cycloheptapyridine(benzo_bonds).map_err(invalid)?;
        let canonical_name =
            name_cyclopenta_dibenzo_cycloheptapyridine_graph(&graph).map_err(invalid)?;
        if canonical_name != name {
            return Err(invalid(format!(
                "nonpreferred P-25.3.6.1 mixed repeated-component descriptors; use `{canonical_name}`"
            )));
        }
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name,
            decisions: identical_component_decisions(),
        }));
    }
    if parsed.prefixes.len() == 2
        && parsed.prefixes[0].component == "dithieno"
        && parsed.prefixes[1].component == "cyclohepta"
        && parsed.parent == "imidazole"
        && parsed.indicated_hydrogen.is_empty()
        && parsed.replacements.is_empty()
    {
        let thieno_bonds = parse_second_order_dithieno_descriptor(&parsed.prefixes[0].descriptor)
            .map_err(invalid)?;
        let imidazole_side = parse_cyclohepta_imidazole_descriptor(&parsed.prefixes[1].descriptor)
            .map_err(invalid)?;
        let graph = construct_dithieno_cycloheptaimidazole(thieno_bonds, imidazole_side)
            .map_err(invalid)?;
        let canonical_name = name_dithieno_cycloheptaimidazole_graph(&graph).map_err(invalid)?;
        if canonical_name != name {
            return Err(invalid(format!(
                "nonpreferred P-25.3.6.1 second-order fusion descriptors; use `{canonical_name}`"
            )));
        }
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name,
            decisions: identical_component_decisions(),
        }));
    }
    if parsed.prefixes.len() == 2
        && parsed.prefixes[0].component == "dibenzo"
        && parsed.prefixes[1].component == "cycloocta"
        && parsed.parent == "furan"
        && parsed.indicated_hydrogen.is_empty()
        && parsed.replacements.is_empty()
    {
        let benzo_bonds =
            parse_complete_dibenzo_descriptor(&parsed.prefixes[0].descriptor).map_err(invalid)?;
        let furan_side =
            parse_cycloocta_furan_descriptor(&parsed.prefixes[1].descriptor).map_err(invalid)?;
        let graph = construct_dibenzo_cyclooctafuran(benzo_bonds, furan_side).map_err(invalid)?;
        let canonical_name = name_dibenzo_cyclooctafuran_graph(&graph).map_err(invalid)?;
        if canonical_name != name {
            return Err(invalid(format!(
                "nonpreferred P-25.3.6.1 complete fusion descriptors; use `{canonical_name}`"
            )));
        }
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name,
            decisions: identical_component_decisions(),
        }));
    }
    if parsed.prefixes.len() == 1
        && parsed.prefixes[0].component == "dibenzo"
        && parsed.parent == "oxepine"
        && parsed.indicated_hydrogen.is_empty()
        && parsed.replacements.is_empty()
    {
        let sides = parse_dibenzo_sides(&parsed.prefixes[0].descriptor).map_err(invalid)?;
        let graph = construct_dibenzo_oxepine(sides).map_err(invalid)?;
        let canonical_name = name_dibenzo_oxepine_graph(&graph).map_err(invalid)?;
        if canonical_name != name {
            return Err(invalid(format!(
                "nonpreferred P-25.3.6.1 fusion sides; use `{canonical_name}`"
            )));
        }
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name,
            decisions: identical_component_decisions(),
        }));
    }
    if parsed.prefixes.len() == 1
        && parsed.prefixes[0].component == "benzo"
        && parsed.parent == "difuran"
        && parsed.indicated_hydrogen.is_empty()
        && parsed.replacements.is_empty()
    {
        let mappings =
            parse_benzo_difuran_descriptor(&parsed.prefixes[0].descriptor).map_err(invalid)?;
        let graph = construct_benzo_difuran(mappings).map_err(invalid)?;
        let canonical_name = name_benzo_difuran_graph(&graph).map_err(invalid)?;
        if canonical_name != name {
            return Err(invalid(format!(
                "nonpreferred P-25.3.5.3 fusion descriptors; use `{canonical_name}`"
            )));
        }
        return Ok(Some(P25RepeatedFusionParse {
            graph,
            canonical_name,
            decisions: multiparent_decisions(),
        }));
    }
    if parsed.prefixes.len() != 1
        || parsed.prefixes[0].component != "difuro"
        || parsed.parent != "pyridine"
        || !parsed.indicated_hydrogen.is_empty()
        || !parsed.replacements.is_empty()
    {
        return Ok(None);
    }
    let descriptors = parse_repeated_descriptor(&parsed.prefixes[0].descriptor).map_err(invalid)?;
    let graph = construct_difuro_pyridine(descriptors).map_err(invalid)?;
    let canonical_name = name_difuro_pyridine_graph(&graph).map_err(invalid)?;
    if canonical_name != name {
        return Err(invalid(format!(
            "nonpreferred P-25.3.4.1.2 fusion descriptors; use `{canonical_name}`"
        )));
    }
    Ok(Some(P25RepeatedFusionParse {
        graph,
        canonical_name,
        decisions: decisions(),
    }))
}

pub(crate) fn name_p25_repeated_fusion(
    graph: &ChemicalGraphV1,
) -> Result<Option<NamingResult>, NamingFailure> {
    graph.validate().map_err(invalid)?;
    let routes = [
        (
            name_difuro_pyridine_graph as fn(&ChemicalGraphV1) -> Result<String, String>,
            "graph is not a supported difuro-pyridine fusion",
            decisions as fn() -> Vec<RuleDecision>,
        ),
        (
            name_benzo_difuran_graph,
            "graph is not a supported benzo-difuran fusion",
            multiparent_decisions,
        ),
        (
            name_dibenzo_oxepine_graph,
            "graph is not a supported dibenzo-oxepine fusion",
            identical_component_decisions,
        ),
        (
            name_dibenzo_cyclooctafuran_graph,
            "graph is not a supported dibenzo-cyclooctafuran fusion",
            identical_component_decisions,
        ),
        (
            name_dithieno_cycloheptaimidazole_graph,
            "graph is not a supported dithieno-cycloheptaimidazole fusion",
            identical_component_decisions,
        ),
        (
            name_dibenzo_heptaoxacycloicosine_graph,
            "graph is not a supported dibenzo-heptaoxacycloicosine fusion",
            identical_component_decisions,
        ),
        (
            name_cyclopenta_dibenzo_cycloheptapyridine_graph,
            "graph is not a supported cyclopenta-dibenzo-cycloheptapyridine fusion",
            identical_component_decisions,
        ),
        (
            name_bis_benzodioxolo_indole_graph,
            "graph is not a supported bis-benzodioxolo-indole fusion",
            identical_component_decisions,
        ),
        (
            name_additional_furo_component_graph,
            "graph is not a supported additional-furo-component fusion",
            additional_component_decisions,
        ),
        (
            name_bis_pyrimidopyrrolo_pyridazine_graph,
            "graph is not a supported bis-pyrimidopyrrolo-pyridazine fusion",
            identical_group_decisions,
        ),
        (
            name_benzo_diindole_graph,
            "graph is not a supported benzo-diindole multiparent fusion",
            multiparent_ring_decisions,
        ),
        (
            name_benzo_annulene_multiparent_graph,
            "graph is not a supported benzo-annulene multiparent fusion",
            multiparent_ring_decisions,
        ),
        (
            name_furo_difuran_graph,
            "graph is not a supported furo-difuran multiparent fusion",
            multiparent_ring_decisions,
        ),
        (
            name_tetraoxacyclohexadecino_dipyridine_graph,
            "graph is not a supported tetraoxacyclohexadecino-dipyridine fusion",
            multiparent_ring_decisions,
        ),
        (
            name_cyclopenta_bis_oxathiine_graph,
            "graph is not a supported cyclopenta-bis-oxathiine fusion",
            multiparent_ring_decisions,
        ),
        (
            name_benzo_bis_oxadiazole_graph,
            "graph is not a supported benzo-bis-oxadiazole fusion",
            multiparent_ring_decisions,
        ),
        (
            name_phenanthro_difuran_graph,
            "graph is not a supported phenanthro-difuran multiparent fusion",
            multiparent_ring_decisions,
        ),
        (
            name_tribenzo_diannulene_graph,
            "graph is not a supported tribenzo-diannulene fusion",
            additional_multiparent_component_decisions,
        ),
        (
            name_thieno_cyclopenta_furo_cyclohepta_dipyridine_graph,
            "graph is not the supported thieno-cyclopenta-furo-cyclohepta-dipyridine fusion",
            additional_multiparent_component_decisions,
        ),
        (
            name_benzo_cyclobuta_furan_groups_graph,
            "graph is not a supported benzo-cyclobuta-furan multiparent system",
            higher_order_multiparent_decisions,
        ),
        (
            name_benzo_g_quinoline_graph,
            "graph is not benzo[g]quinoline",
            fusion_locant_omission_3_8_1_decisions,
        ),
        (
            name_terminal_cyclopenta_pyrrolo_pyridine_graph,
            "graph is not cyclopenta[4,5]pyrrolo[2,3-c]pyridine",
            fusion_locant_omission_3_8_2_decisions,
        ),
        (
            name_furo_pyrazino_pyridazine_graph,
            "graph is not furo[3′,4′:5,6]pyrazino[2,3-c]pyridazine",
            fusion_locant_omission_3_8_3_decisions,
        ),
        (
            name_naphtho_azirine_graph,
            "graph is not naphtho[1,8a-b]azirine",
            fusion_locant_omission_3_8_4_decisions,
        ),
        (
            name_naphtho_quinoline_graph,
            "graph is not naphtho[2,1,8-def]quinoline",
            fusion_locant_omission_3_8_4_decisions,
        ),
        (
            name_quinolizino_quinazoline_graph,
            "graph is not quinolizino[4,5,6-bc]quinazoline",
            fusion_locant_omission_3_8_4_decisions,
        ),
        (
            name_benzo_a_tetracene_graph,
            "graph is not benzo[a]tetracene",
            fusion_locant_omission_3_8_1_decisions,
        ),
        (
            name_naphtho_triazole_graph,
            "graph is not 1H-naphtho[2,3-d][1,2,3]triazole",
            fusion_locant_omission_3_8_1_decisions,
        ),
        (
            name_cyclopenta_annulene_graph,
            "graph is not 1H-cyclopenta[8]annulene",
            fusion_locant_omission_3_8_1_decisions,
        ),
        (
            name_cyclopropa_anthracene_graph,
            "graph is not cyclopropa[de]anthracene",
            fusion_locant_omission_3_8_1_decisions,
        ),
        (
            name_thiazino_quinoline_graph,
            "graph is not 4H-[1,4]thiazino[2,3-g]quinoline",
            retained_component_seniority_decisions,
        ),
        (
            name_dibenzo_pyran_graph,
            "graph is not 6H-dibenzo[b,d]pyran",
            retained_component_seniority_decisions,
        ),
        (
            name_furo_indeno_pyridine_graph,
            "graph is not 10H-furo[3′,2′:4,5]indeno[2,1-b]pyridine",
            retained_component_seniority_decisions,
        ),
        (
            name_thieno_benzothiazole_graph,
            "graph is not thieno[3,2-f][2,1]benzothiazole",
            benzoheterocycle_parent_decisions,
        ),
        (
            name_benzoxazolo_quinoline_graph,
            "graph is not [1,2]benzoxazolo[6,5-g]quinoline",
            senior_parent_over_benzoheterocycle_decisions,
        ),
        (
            name_furo_thieno_pyrazine_graph,
            "graph is not furo[3,4-b]thieno[2,3-e]pyrazine",
            fusion_locant_seniority_3_4_2_4_b_decisions,
        ),
        (
            name_dipyrano_pyridine_graph,
            "graph is not 2H,10H-dipyrano[4,3-b:2′,3′-d]pyridine",
            fusion_locant_seniority_3_4_2_4_b_decisions,
        ),
        (
            name_cyclopenta_difuran_graph,
            "graph is not cyclopenta[1,2-b:5,1-b′]difuran",
            fusion_locant_seniority_3_4_2_4_c_decisions,
        ),
        (
            name_furo_pyrrolo_carbazole_graph,
            "graph is not furo[3,2-h]pyrrolo[3,4-a]carbazole",
            fusion_locant_seniority_3_4_2_4_a_decisions,
        ),
        (
            name_pyrazolo_oxepino_indole_graph,
            "graph is not pyrazolo[4′,3′:6,7]oxepino[4,5-b]indole",
            fusion_locant_seniority_3_4_2_4_d_decisions,
        ),
        (
            name_pyrano_cyclohepta_oxepine_graph,
            "graph is not pyrano[3′,2′:4,5]cyclohepta[1,2-d]oxepine",
            fusion_locant_seniority_3_4_2_4_e_decisions,
        ),
        (
            name_pyrrolo_cyclohepta_quinoline_graph,
            "graph is not pyrrolo[3′,2′:4,5]cyclohepta[1,2-b]quinoline",
            fusion_locant_seniority_3_4_2_4_f_decisions,
        ),
        (
            name_furo_pyrido_carbazole_graph,
            "graph is not 10H-furo[3′,2′:5,6]pyrido[3,4-a]carbazole",
            fusion_locant_seniority_3_4_2_4_c_decisions,
        ),
        (
            name_diindeno_anthracene_graph,
            "graph is not diindeno[1,2-i:6′,7′,1′-mna]anthracene",
            fusion_locant_seniority_3_4_2_4_b_decisions,
        ),
        (
            name_indeno_cycloocta_quinoline_graph,
            "graph is not 7H-indeno[7′,1′:5,6,7]cycloocta[1,2,3-de]quinoline",
            fusion_locant_seniority_3_4_2_4_g_decisions,
        ),
        (
            name_pyrano_thiepino_furo_pyrazole_graph,
            "graph is not pyrano[2″,3″:6′,7′]thiepino[4′,5′:4,5]furo[3,2-c]pyrazole",
            fusion_locant_seniority_3_4_2_4_h_decisions,
        ),
        (
            name_pyrido_imidazo_pyrazino_phenazine_graph,
            "graph is not pyrido[1″,2″:1′,2′]imidazo[4′,5′:5,6]pyrazino[2,3-b]phenazine",
            higher_order_attached_component_decisions,
        ),
        (
            name_furo_dipyrano_quinoline_graph,
            "graph is not 5H-furo[3,2-g]dipyrano[2,3-b:3′,4′,5′-de]quinoline",
            identical_component_decisions_3_4_1_2,
        ),
        (
            name_cyclopenta_l_phenanthrene_graph,
            "graph is not 1H-cyclopenta[l]phenanthrene",
            indicated_hydrogen_numbering_decisions,
        ),
        (
            name_oxazino_pyrrolizine_graph,
            "graph is not 1H-[1,4]oxazino[3,4,5-cd]pyrrolizine",
            interior_heteroatom_numbering_decisions,
        ),
        (
            name_pyrazino_dipyrrolizine_graph,
            "graph is not pyrazino[2,1,6-cd:3,4,5-c′d′]dipyrrolizine",
            interior_heteroatom_path_decisions,
        ),
        (
            name_quinolizino_ija_quinoline_graph,
            "graph is not 6H-quinolizino[3,4,5,6-ija]quinoline",
            peripheral_numbering_decisions,
        ),
        (
            name_quinolizino_defg_acridine_graph,
            "graph is not 2H,6H-quinolizino[3,4,5,6,7-defg]acridine",
            interior_carbon_numbering_decisions,
        ),
        (
            name_benzo_pentaleno_fluorene_graph,
            "graph is not 3a2H-benzo[3,4]pentaleno[2,1,6,5-jklm]fluorene",
            interior_carbon_numbering_decisions,
        ),
        (
            name_phosphinolizino_azaphosphinino_quinolizine_graph,
            "graph is not phosphinolizino[4′,5′,6′:3,4,5][1,4]azaphosphinino[2,1,6-de]quinolizine",
            unlike_interior_heteroatom_decisions,
        ),
    ];
    for (name_graph, unsupported, route_decisions) in routes {
        match name_graph(graph) {
            Ok(name) => {
                let mut decisions = route_decisions();
                if matches!(
                    name.as_str(),
                    "9H-dibenzo[g,p][1,3,6,9,12,15,18]heptaoxacycloicosine"
                        | "[1,4,7,10]tetraoxacyclohexadecino[13,12-b:14,15-b′]dipyridine"
                ) {
                    decisions.push(p5224_large_ine_component_decision());
                }
                return Ok(Some(NamingResult {
                    name,
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                    rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                    decisions,
                    warnings: Vec::new(),
                }));
            }
            Err(message) if message == unsupported => {}
            Err(message) => return Err(invalid(message)),
        }
    }
    Ok(None)
}

fn p5224_large_ine_component_decision() -> RuleDecision {
    // P-52.2.4.2, PDF p. 443: a >10-member maximum-noncumulative
    // heteromonocycle may be a parent or attached fusion component only
    // under its `ine` name; a skeletal-replaced annulene component is not
    // admitted.
    RuleDecision {
        rule_id: "en.iupac2013.p-52.2.4.2".into(),
        source_section: "P-52.2.4.2".into(),
        summary:
            "used the maximum-unsaturation large heteromonocycle ine name as a fusion component"
                .into(),
    }
}

fn name_difuro_pyridine_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    if graph.atoms.len() != 12 || graph.bonds.len() != 14 {
        return Err("graph is not a supported difuro-pyridine fusion".into());
    }
    let furan_edges = [[2usize, 3usize], [3, 2], [3, 4], [4, 3], [4, 5], [5, 4]];
    let mut candidates = Vec::new();
    for first_side in 0..6 {
        for second_side in first_side + 1..6 {
            if parent_sides_overlap(first_side, second_side) {
                continue;
            }
            for first_locants in furan_edges {
                for second_locants in furan_edges {
                    let descriptors = [(first_locants, first_side), (second_locants, second_side)];
                    let Ok(candidate) = construct_difuro_pyridine(descriptors) else {
                        continue;
                    };
                    if graph.is_isomorphic_to(&candidate)? {
                        let name = render_difuro_pyridine(descriptors)?;
                        let mut first_set = first_locants;
                        let mut second_set = second_locants;
                        first_set.sort_unstable();
                        second_set.sort_unstable();
                        candidates.push((
                            [first_side, second_side],
                            [first_set, second_set],
                            [first_locants, second_locants],
                            name,
                        ));
                    }
                }
            }
        }
    }
    candidates
        .into_iter()
        .min()
        .map(|candidate| candidate.3)
        .ok_or_else(|| "graph is not a supported difuro-pyridine fusion".into())
}

fn name_benzo_difuran_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    if graph.atoms.len() != 12
        || graph.bonds.len() != 14
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 8)
            .count()
            != 2
        || graph
            .atoms
            .iter()
            .any(|atom| !matches!(atom.atomic_number, 6 | 8))
    {
        return Err("graph is not a supported benzo-difuran fusion".into());
    }
    let benzene_edges = [
        [1usize, 2usize],
        [2, 1],
        [2, 3],
        [3, 2],
        [3, 4],
        [4, 3],
        [4, 5],
        [5, 4],
        [5, 6],
        [6, 5],
        [6, 1],
        [1, 6],
    ];
    let mut candidates = Vec::new();
    for first_base in benzene_edges {
        for second_base in benzene_edges {
            if first_base >= second_base || first_base.iter().any(|atom| second_base.contains(atom))
            {
                continue;
            }
            for first_parent_side in 1..=3 {
                for second_parent_side in 1..=3 {
                    let mappings = [
                        (
                            [first_parent_side + 1, (first_parent_side + 1) % 5 + 1],
                            first_base,
                        ),
                        (
                            [second_parent_side + 1, (second_parent_side + 1) % 5 + 1],
                            second_base,
                        ),
                    ];
                    let Ok(candidate) = construct_benzo_difuran(mappings) else {
                        continue;
                    };
                    if graph.is_isomorphic_to(&candidate)? {
                        let name = render_benzo_difuran(mappings)?;
                        let mut first_set = first_base;
                        let mut second_set = second_base;
                        first_set.sort_unstable();
                        second_set.sort_unstable();
                        candidates.push((
                            [first_parent_side, second_parent_side],
                            [first_set, second_set],
                            [first_base, second_base],
                            name,
                        ));
                    }
                }
            }
        }
    }
    candidates
        .into_iter()
        .min()
        .map(|candidate| candidate.3)
        .ok_or_else(|| "graph is not a supported benzo-difuran fusion".into())
}

fn name_dibenzo_oxepine_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    if graph.atoms.len() != 15
        || graph.bonds.len() != 17
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 8)
            .count()
            != 1
    {
        return Err("graph is not a supported dibenzo-oxepine fusion".into());
    }
    let mut candidates = Vec::new();
    for first_side in 0..7 {
        for second_side in first_side + 1..7 {
            let first_atoms = [first_side + 1, (first_side + 1) % 7 + 1];
            let second_atoms = [second_side + 1, (second_side + 1) % 7 + 1];
            if first_atoms.iter().any(|atom| second_atoms.contains(atom)) {
                continue;
            }
            let Ok(candidate) = construct_dibenzo_oxepine([first_side, second_side]) else {
                continue;
            };
            if graph.is_isomorphic_to(&candidate)? {
                candidates.push((
                    [first_side, second_side],
                    format!(
                        "dibenzo[{},{}]oxepine",
                        char::from(b'a' + first_side as u8),
                        char::from(b'a' + second_side as u8)
                    ),
                ));
            }
        }
    }
    candidates
        .into_iter()
        .min()
        .map(|candidate| candidate.1)
        .ok_or_else(|| "graph is not a supported dibenzo-oxepine fusion".into())
}

fn construct_dibenzo_oxepine(sides: [usize; 2]) -> Result<ChemicalGraphV1, String> {
    // P-25.3.6.1: identical benzo components are collected under `di`;
    // the abbreviated descriptors cite the two sides of the common parent.
    if sides[0] >= 7 || sides[1] >= 7 || sides[0] >= sides[1] {
        return Err("P-25.3.6.1 dibenzo sides are not in citation order".into());
    }
    let mappings = sides.map(|side| ([1, 2], [side + 1, (side + 1) % 7 + 1]));
    let mut oxepine = simple_carbon_ring(7, "oxepine")?;
    oxepine.atoms[0].atomic_number = 8;
    construct_component_fusions(
        oxepine,
        simple_carbon_ring(6, "benzene")?,
        &mappings,
        "p25-dibenzo-oxepine",
    )
}

fn name_dibenzo_cyclooctafuran_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    if graph.atoms.len() != 19
        || graph.bonds.len() != 22
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 8)
            .count()
            != 1
    {
        return Err("graph is not a supported dibenzo-cyclooctafuran fusion".into());
    }
    let mut candidates = Vec::new();
    for furan_side in 0..5 {
        for first_side in 0..8 {
            for second_side in first_side + 1..8 {
                let benzo_bonds = [
                    [first_side + 1, (first_side + 1) % 8 + 1],
                    [second_side + 1, (second_side + 1) % 8 + 1],
                ];
                let Ok(candidate) = construct_dibenzo_cyclooctafuran(benzo_bonds, furan_side)
                else {
                    continue;
                };
                if graph.is_isomorphic_to(&candidate)? {
                    candidates.push(format!(
                        "dibenzo[{},{}:{},{}]cycloocta[1,2-{}]furan",
                        benzo_bonds[0][0],
                        benzo_bonds[0][1],
                        benzo_bonds[1][0],
                        benzo_bonds[1][1],
                        char::from(b'a' + furan_side as u8)
                    ));
                }
            }
        }
    }
    candidates
        .into_iter()
        .min()
        .ok_or_else(|| "graph is not a supported dibenzo-cyclooctafuran fusion".into())
}

fn construct_dibenzo_cyclooctafuran(
    benzo_bonds: [[usize; 2]; 2],
    furan_side: usize,
) -> Result<ChemicalGraphV1, String> {
    if furan_side >= 5 {
        return Err("P-25.3.6.1 invalid furan parent side".into());
    }
    let occupied = [[1, 2], benzo_bonds[0], benzo_bonds[1]];
    for bond in &occupied {
        let ring_size = 8;
        if bond[0] == 0
            || bond[1] == 0
            || bond[0] > ring_size
            || bond[1] > ring_size
            || (bond[0] % ring_size + 1 != bond[1] && bond[1] % ring_size + 1 != bond[0])
        {
            return Err("P-25.3.6.1 complete descriptor does not cite a cycloocta bond".into());
        }
    }
    if occupied.iter().enumerate().any(|(index, left)| {
        occupied[index + 1..]
            .iter()
            .any(|right| left.iter().any(|atom| right.contains(atom)))
    }) {
        return Err("P-25.3.6.1 attached components must use disjoint cycloocta bonds".into());
    }

    // P-25.3.6.1, PDF p. 231: the repeated benzo components use two
    // complete locant sets separated by a colon; cycloocta is the intervening
    // attached component fused through locants 1,2 to the furan parent.
    let attachments = vec![
        ComponentFusionAttachment {
            graph: parse_retained_heteromonocycle("furan")?,
            attached_locants: [furan_side + 1, (furan_side + 1) % 5 + 1],
            base_locants: [1, 2],
        },
        ComponentFusionAttachment {
            graph: simple_carbon_ring(6, "benzene-1")?,
            attached_locants: [1, 2],
            base_locants: benzo_bonds[0],
        },
        ComponentFusionAttachment {
            graph: simple_carbon_ring(6, "benzene-2")?,
            attached_locants: [1, 2],
            base_locants: benzo_bonds[1],
        },
    ];
    construct_mixed_component_fusions(
        simple_carbon_ring(8, "cycloocta")?,
        attachments,
        "p25-dibenzo-cyclooctafuran",
    )
}

fn name_dithieno_cycloheptaimidazole_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    if graph.atoms.len() != 16
        || graph.bonds.len() != 19
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 7)
            .count()
            != 2
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 16)
            .count()
            != 2
    {
        return Err("graph is not a supported dithieno-cycloheptaimidazole fusion".into());
    }
    let mut candidates = Vec::new();
    for imidazole_side in 0..5 {
        for first_side in 0..7 {
            for second_side in first_side + 1..7 {
                let thieno_bonds = [
                    [first_side + 1, (first_side + 1) % 7 + 1],
                    [second_side + 1, (second_side + 1) % 7 + 1],
                ];
                let Ok(candidate) =
                    construct_dithieno_cycloheptaimidazole(thieno_bonds, imidazole_side)
                else {
                    continue;
                };
                if graph.is_isomorphic_to(&candidate)? {
                    candidates.push(format!(
                        "dithieno[2′,3′:{},{};2″,3″:{},{}]cyclohepta[1,2-{}]imidazole",
                        thieno_bonds[0][0],
                        thieno_bonds[0][1],
                        thieno_bonds[1][0],
                        thieno_bonds[1][1],
                        char::from(b'a' + imidazole_side as u8)
                    ));
                }
            }
        }
    }
    candidates
        .into_iter()
        .min()
        .ok_or_else(|| "graph is not a supported dithieno-cycloheptaimidazole fusion".into())
}

fn construct_dithieno_cycloheptaimidazole(
    thieno_bonds: [[usize; 2]; 2],
    imidazole_side: usize,
) -> Result<ChemicalGraphV1, String> {
    if imidazole_side >= 5 {
        return Err("P-25.3.6.1 invalid imidazole parent side".into());
    }
    let occupied = [[1, 2], thieno_bonds[0], thieno_bonds[1]];
    for bond in &occupied {
        if bond[0] == 0
            || bond[1] == 0
            || bond[0] > 7
            || bond[1] > 7
            || (bond[0] % 7 + 1 != bond[1] && bond[1] % 7 + 1 != bond[0])
        {
            return Err("P-25.3.6.1 descriptor does not cite a cyclohepta bond".into());
        }
    }
    if occupied.iter().enumerate().any(|(index, left)| {
        occupied[index + 1..]
            .iter()
            .any(|right| left.iter().any(|atom| right.contains(atom)))
    }) {
        return Err("P-25.3.6.1 attached components must use disjoint cyclohepta bonds".into());
    }

    // P-25.3.6.1, PDF p. 231: complete locant sets for the two
    // second-order thieno components are separated by a semicolon.  Their
    // component locants carry one and two primes to distinguish citation order.
    let attachments = vec![
        ComponentFusionAttachment {
            graph: parse_retained_heteromonocycle("imidazole")?,
            attached_locants: [imidazole_side + 1, (imidazole_side + 1) % 5 + 1],
            base_locants: [1, 2],
        },
        ComponentFusionAttachment {
            graph: parse_retained_heteromonocycle("thiophene")?,
            attached_locants: [2, 3],
            base_locants: thieno_bonds[0],
        },
        ComponentFusionAttachment {
            graph: parse_retained_heteromonocycle("thiophene")?,
            attached_locants: [2, 3],
            base_locants: thieno_bonds[1],
        },
    ];
    construct_mixed_component_fusions(
        simple_carbon_ring(7, "cyclohepta")?,
        attachments,
        "p25-dithieno-cycloheptaimidazole",
    )
}

const HEPTAOXACYCLOICOSINE_PARENT: &str = "[1,3,6,9,12,15,18]heptaoxacycloicosine";

fn parse_heptaoxacycloicosine_dibenzo_name(name: &str) -> Result<Option<[usize; 2]>, String> {
    let Some(rest) = name.strip_prefix("9H-dibenzo[") else {
        return Ok(None);
    };
    let Some((descriptor, parent)) = rest.split_once(']') else {
        return Err("P-25.3.6.1 unclosed macrocyclic dibenzo descriptor".into());
    };
    if parent != HEPTAOXACYCLOICOSINE_PARENT {
        return Ok(None);
    }
    let values = descriptor.split(',').collect::<Vec<_>>();
    if values.len() != 2 {
        return Err("P-25.3.6.1 macrocyclic dibenzo descriptor requires two sides".into());
    }
    let mut sides = [0usize; 2];
    for (index, value) in values.into_iter().enumerate() {
        let bytes = value.as_bytes();
        if bytes.len() != 1 || !(b'a'..=b't').contains(&bytes[0]) {
            return Err("P-25.3.6.1 invalid cycloicosine side letter".into());
        }
        sides[index] = usize::from(bytes[0] - b'a');
    }
    if sides[0] >= sides[1] {
        return Err("P-25.3.6.1 macrocyclic dibenzo sides are not in citation order".into());
    }
    Ok(Some(sides))
}

fn name_dibenzo_heptaoxacycloicosine_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    if graph.atoms.len() != 28
        || graph.bonds.len() != 30
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 8)
            .count()
            != 7
    {
        return Err("graph is not a supported dibenzo-heptaoxacycloicosine fusion".into());
    }
    let mut candidates = Vec::new();
    for first_side in 0..20 {
        for second_side in first_side + 1..20 {
            let Ok(candidate) = construct_dibenzo_heptaoxacycloicosine([first_side, second_side])
            else {
                continue;
            };
            if graph.is_isomorphic_to(&candidate)? && unique_oxa_methylene(graph).is_some() {
                // P-25.3.6.1, PDF p. 231: fused-system perimeter numbering
                // assigns locant 9 to the unique saturated carbon flanked by
                // two ring oxygens; do not emit 9H without that graph feature.
                candidates.push(format!(
                    "9H-dibenzo[{},{}]{}",
                    char::from(b'a' + first_side as u8),
                    char::from(b'a' + second_side as u8),
                    HEPTAOXACYCLOICOSINE_PARENT
                ));
            }
        }
    }
    candidates
        .into_iter()
        .min()
        .ok_or_else(|| "graph is not a supported dibenzo-heptaoxacycloicosine fusion".into())
}

fn unique_oxa_methylene(graph: &ChemicalGraphV1) -> Option<&str> {
    let oxygen_ids = graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 8)
        .map(|atom| atom.id.as_str())
        .collect::<BTreeSet<_>>();
    let candidates = graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 6 && atom.implicit_hydrogens == 2)
        .filter(|atom| {
            let neighbors = graph
                .bonds
                .iter()
                .filter_map(|bond| {
                    if bond.atoms[0] == atom.id {
                        Some(bond.atoms[1].as_str())
                    } else if bond.atoms[1] == atom.id {
                        Some(bond.atoms[0].as_str())
                    } else {
                        None
                    }
                })
                .collect::<Vec<_>>();
            neighbors.len() == 2
                && neighbors
                    .iter()
                    .all(|neighbor| oxygen_ids.contains(neighbor))
        })
        .map(|atom| atom.id.as_str())
        .collect::<Vec<_>>();
    (candidates.len() == 1).then_some(candidates[0])
}

fn construct_dibenzo_heptaoxacycloicosine(sides: [usize; 2]) -> Result<ChemicalGraphV1, String> {
    if sides[0] >= 20 || sides[1] >= 20 || sides[0] >= sides[1] {
        return Err("P-25.3.6.1 invalid cycloicosine fusion sides".into());
    }
    let base_bonds = sides.map(|side| [side + 1, (side + 1) % 20 + 1]);
    if base_bonds[0]
        .iter()
        .any(|atom| base_bonds[1].contains(atom))
    {
        return Err("P-25.3.6.1 macrocyclic benzo fusion bonds overlap".into());
    }
    let mut parent = simple_carbon_ring(20, "heptaoxacycloicosine")?;
    for locant in [1usize, 3, 6, 9, 12, 15, 18] {
        parent.atoms[locant - 1].atomic_number = 8;
    }
    // P-25.3.6.1, PDF p. 231: two identical benzo components on the
    // systematically named 20-membered heptaoxa parent use abbreviated
    // parent-side letters under `dibenzo`.
    construct_component_fusions(
        parent,
        simple_carbon_ring(6, "benzene")?,
        &[([1, 2], base_bonds[0]), ([1, 2], base_bonds[1])],
        "p25-dibenzo-heptaoxacycloicosine",
    )
}

const CYCLOPENTA_DIBENZO_CYCLOHEPTAPYRIDINE: &str =
    "cyclopenta[b]dibenzo[3,4:6,7]cyclohepta[1,2-e]pyridine";

fn name_cyclopenta_dibenzo_cycloheptapyridine_graph(
    graph: &ChemicalGraphV1,
) -> Result<String, String> {
    if graph.atoms.len() != 22
        || graph.bonds.len() != 26
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 7)
            .count()
            != 1
    {
        return Err("graph is not a supported cyclopenta-dibenzo-cycloheptapyridine fusion".into());
    }
    let candidate = construct_cyclopenta_dibenzo_cycloheptapyridine([[3, 4], [6, 7]])?;
    if graph.is_isomorphic_to(&candidate)? {
        Ok(CYCLOPENTA_DIBENZO_CYCLOHEPTAPYRIDINE.into())
    } else {
        Err("graph is not a supported cyclopenta-dibenzo-cycloheptapyridine fusion".into())
    }
}

fn construct_cyclopenta_dibenzo_cycloheptapyridine(
    benzo_bonds: [[usize; 2]; 2],
) -> Result<ChemicalGraphV1, String> {
    if benzo_bonds != [[3, 4], [6, 7]] {
        return Err("P-25.3.6.1 noncanonical complete dibenzo locant sets".into());
    }
    // P-25.3.6.1, PDF p. 231: cyclopenta is fused to side b of the
    // pyridine parent, while the pyridine group is attached through side e
    // to cyclohepta; the two identical benzo components occupy 3,4 and 6,7.
    let pyridine = parse_retained_heteromonocycle("pyridine")?;
    let cyclopenta = simple_carbon_ring(5, "cyclopenta")?;
    let mut cyclopentapyridine = construct_mixed_component_fusions(
        pyridine,
        vec![ComponentFusionAttachment {
            graph: cyclopenta,
            attached_locants: [1, 2],
            base_locants: [2, 3],
        }],
        "p25-cyclopentapyridine",
    )?;
    remove_parent_id_prefix(&mut cyclopentapyridine);
    construct_mixed_component_fusions(
        simple_carbon_ring(7, "cyclohepta")?,
        vec![
            ComponentFusionAttachment {
                graph: cyclopentapyridine,
                attached_locants: [5, 6],
                base_locants: [1, 2],
            },
            ComponentFusionAttachment {
                graph: simple_carbon_ring(6, "benzene-1")?,
                attached_locants: [1, 2],
                base_locants: benzo_bonds[0],
            },
            ComponentFusionAttachment {
                graph: simple_carbon_ring(6, "benzene-2")?,
                attached_locants: [1, 2],
                base_locants: benzo_bonds[1],
            },
        ],
        "p25-cyclopenta-dibenzo-cycloheptapyridine",
    )
}

fn remove_parent_id_prefix(graph: &mut ChemicalGraphV1) {
    let rename = |id: &str| id.strip_prefix("p-").unwrap_or(id).to_owned();
    for atom in &mut graph.atoms {
        atom.id = rename(&atom.id);
    }
    for bond in &mut graph.bonds {
        bond.atoms = [rename(&bond.atoms[0]), rename(&bond.atoms[1])];
    }
    for component in &mut graph.components {
        component.atoms = component.atoms.iter().map(|id| rename(id)).collect();
    }
}

const BIS_BENZODIOXOLO_INDOLE: &str = "2H,9H-bis([1,3]benzodioxolo)[4,5,6-cd:5′,6′-f]indole";

fn name_bis_benzodioxolo_indole_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    if graph.atoms.len() != 22
        || graph.bonds.len() != 27
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 8)
            .count()
            != 4
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 7)
            .count()
            != 1
    {
        return Err("graph is not a supported bis-benzodioxolo-indole fusion".into());
    }
    let candidate = construct_bis_benzodioxolo_indole()?;
    if graph.is_isomorphic_to(&candidate)? && oxa_methylene_count(graph) == 2 {
        Ok(BIS_BENZODIOXOLO_INDOLE.into())
    } else {
        Err("graph is not a supported bis-benzodioxolo-indole fusion".into())
    }
}

fn construct_bis_benzodioxolo_indole() -> Result<ChemicalGraphV1, String> {
    // P-25.3.6.1, PDF p. 231: the first complete benzodioxolo group
    // shares three atoms over indole sides c,d (ortho-and-peri fusion);
    // the second shares its 5,6 bond with indole side f.
    let mut first = construct_mixed_component_fusions_with_merges(
        indole_component()?,
        vec![ComponentFusionAttachment {
            graph: benzodioxole_component()?,
            attached_locants: [4, 5],
            base_locants: [3, 8],
        }],
        "p25-benzodioxolo-cd-indole",
        &[("f1-a6", "p-a4")],
    )?;
    remove_parent_id_prefix(&mut first);
    construct_mixed_component_fusions(
        first,
        vec![ComponentFusionAttachment {
            graph: benzodioxole_component()?,
            attached_locants: [5, 6],
            base_locants: [5, 6],
        }],
        "p25-bis-benzodioxolo-indole",
    )
}

fn indole_component() -> Result<ChemicalGraphV1, String> {
    five_six_fused_component("indole", &[(1, 7)])
}

fn benzodioxole_component() -> Result<ChemicalGraphV1, String> {
    five_six_fused_component("benzodioxole", &[(1, 8), (3, 8)])
}

fn five_six_fused_component(
    id: &str,
    heteroatoms: &[(usize, u8)],
) -> Result<ChemicalGraphV1, String> {
    let atoms = (1..=9)
        .map(|locant| AtomV1 {
            id: format!("a{locant}"),
            atomic_number: heteroatoms
                .iter()
                .find_map(|(position, atomic_number)| {
                    (*position == locant).then_some(*atomic_number)
                })
                .unwrap_or(6),
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        })
        .collect::<Vec<_>>();
    let edges = [
        [1usize, 2usize],
        [2, 3],
        [3, 8],
        [8, 9],
        [9, 1],
        [8, 4],
        [4, 5],
        [5, 6],
        [6, 7],
        [7, 9],
    ];
    let bonds = edges
        .into_iter()
        .enumerate()
        .map(|(index, edge)| BondV1 {
            id: format!("{id}-b{}", index + 1),
            atoms: [format!("a{}", edge[0]), format!("a{}", edge[1])],
            kind: BondKind::Single,
            dative_direction: None,
        })
        .collect::<Vec<_>>();
    let graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: id.into(),
            atoms: atoms.iter().map(|atom| atom.id.clone()).collect(),
            count: 1,
        }],
        atoms,
        bonds,
        stereo: Vec::new(),
        assumptions: Vec::new(),
    };
    graph.validate()?;
    Ok(graph)
}

fn oxa_methylene_count(graph: &ChemicalGraphV1) -> usize {
    graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 6 && atom.implicit_hydrogens == 2)
        .filter(|atom| {
            graph
                .bonds
                .iter()
                .filter_map(|bond| {
                    if bond.atoms[0] == atom.id {
                        Some(&bond.atoms[1])
                    } else if bond.atoms[1] == atom.id {
                        Some(&bond.atoms[0])
                    } else {
                        None
                    }
                })
                .filter(|neighbor| {
                    graph
                        .atoms
                        .iter()
                        .any(|candidate| candidate.id == **neighbor && candidate.atomic_number == 8)
                })
                .count()
                == 2
        })
        .count()
}

const ADDITIONAL_FURO_COMPONENT: &str = "furo[3,4-b]furo[3′,2′:4,5]furo[2,3-e]pyridine";

fn name_additional_furo_component_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    if graph.atoms.len() != 15
        || graph.bonds.len() != 18
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 8)
            .count()
            != 3
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 7)
            .count()
            != 1
    {
        return Err("graph is not a supported additional-furo-component fusion".into());
    }
    let candidate = construct_additional_furo_component()?;
    if graph.is_isomorphic_to(&candidate)? {
        Ok(ADDITIONAL_FURO_COMPONENT.into())
    } else {
        Err("graph is not a supported additional-furo-component fusion".into())
    }
}

fn construct_additional_furo_component() -> Result<ChemicalGraphV1, String> {
    // P-25.3.6.2, PDF p. 231: build the higher-order furo component
    // through 3′,2′:4,5 on the first-order furo component before that
    // group is fused through 2,3-e to pyridine.  The remaining furo[3,4-b]
    // component is attached directly to the pyridine parent and is cited
    // separately rather than absorbed into a multiplicative prefix.
    let mut higher_order_group = construct_mixed_component_fusions(
        parse_retained_heteromonocycle("furan")?,
        vec![ComponentFusionAttachment {
            graph: parse_retained_heteromonocycle("furan")?,
            attached_locants: [3, 2],
            base_locants: [4, 5],
        }],
        "p25-higher-order-difuran",
    )?;
    remove_parent_id_prefix(&mut higher_order_group);
    construct_mixed_component_fusions(
        parse_retained_heteromonocycle("pyridine")?,
        vec![
            ComponentFusionAttachment {
                graph: higher_order_group,
                attached_locants: [2, 3],
                base_locants: [5, 6],
            },
            ComponentFusionAttachment {
                graph: parse_retained_heteromonocycle("furan")?,
                attached_locants: [3, 4],
                base_locants: [2, 3],
            },
        ],
        "p25-additional-furo-component",
    )
}

const BIS_PYRIMIDOPYRROLO_PYRIDAZINE: &str =
    "bis(pyrimido[5′,4′:4,5]pyrrolo)[2,3-c:3′,2′-e]pyridazine";

fn name_bis_pyrimidopyrrolo_pyridazine_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    if graph.atoms.len() != 20
        || graph.bonds.len() != 24
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 7)
            .count()
            != 8
    {
        return Err("graph is not a supported bis-pyrimidopyrrolo-pyridazine fusion".into());
    }
    let candidate = construct_bis_pyrimidopyrrolo_pyridazine()?;
    if graph.is_isomorphic_to(&candidate)? {
        Ok(BIS_PYRIMIDOPYRROLO_PYRIDAZINE.into())
    } else {
        Err("graph is not a supported bis-pyrimidopyrrolo-pyridazine fusion".into())
    }
}

fn construct_bis_pyrimidopyrrolo_pyridazine() -> Result<ChemicalGraphV1, String> {
    // P-25.3.6.3, PDF pp. 231-232: each parenthesized group contains
    // the same pyrimido[5,4:4,5]pyrrolo fusion, including the same internal
    // fusion locants.  The two complete groups are then distinguished by
    // unprimed/primed pyrrolo locants on pyridazine sides c and e.
    let mut group = construct_mixed_component_fusions(
        hetero_ring(5, "pyrrole", &[(1, 7)])?,
        vec![ComponentFusionAttachment {
            graph: hetero_ring(6, "pyrimidine", &[(1, 7), (3, 7)])?,
            attached_locants: [5, 4],
            base_locants: [4, 5],
        }],
        "p25-pyrimidopyrrolo",
    )?;
    remove_parent_id_prefix(&mut group);
    construct_mixed_component_fusions(
        hetero_ring(6, "pyridazine", &[(1, 7), (2, 7)])?,
        vec![
            ComponentFusionAttachment {
                graph: group.clone(),
                attached_locants: [2, 3],
                base_locants: [3, 4],
            },
            ComponentFusionAttachment {
                graph: group,
                attached_locants: [3, 2],
                base_locants: [5, 6],
            },
        ],
        "p25-bis-pyrimidopyrrolo-pyridazine",
    )
}

const BENZO_DIINDOLE: &str = "benzo[1,2-f:4,5-g′]diindole";

fn name_benzo_diindole_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    if graph.atoms.len() != 20
        || graph.bonds.len() != 24
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 7)
            .count()
            != 2
    {
        return Err("graph is not a supported benzo-diindole multiparent fusion".into());
    }
    let candidate = construct_benzo_diindole()?;
    if graph.is_isomorphic_to(&candidate)? {
        Ok(BENZO_DIINDOLE.into())
    } else {
        Err("graph is not a supported benzo-diindole multiparent fusion".into())
    }
}

fn construct_benzo_diindole() -> Result<ChemicalGraphV1, String> {
    // P-25.3.7.1, PDF p. 232: benzene is the single interparent
    // component.  Its nonoverlapping 1,2 and 4,5 edges connect two indole
    // parent components at side f and primed side g, respectively.
    construct_mixed_component_fusions(
        simple_carbon_ring(6, "benzene-interparent")?,
        vec![
            ComponentFusionAttachment {
                graph: indole_component()?,
                attached_locants: [5, 6],
                base_locants: [1, 2],
            },
            ComponentFusionAttachment {
                graph: indole_component()?,
                attached_locants: [6, 7],
                base_locants: [4, 5],
            },
        ],
        "p25-benzo-diindole",
    )
}

const BENZO_DIANNULENE: &str = "benzo[1,2:4,5]di[7]annulene";
const BENZO_TRIANNULENE: &str = "1H-benzo[1,2:3,4:5,6]tri[7]annulene";

fn name_benzo_annulene_multiparent_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    let routes: &[(&str, &[[usize; 2]])] = &[
        (BENZO_DIANNULENE, &[[1, 2], [4, 5]]),
        (BENZO_TRIANNULENE, &[[1, 2], [3, 4], [5, 6]]),
    ];
    for &(name, base_bonds) in routes {
        let candidate = construct_benzo_annulene_multiparent(base_bonds)?;
        // P-25.7.1.1 fixes the indicated-H site and maximum number of
        // noncumulative double bonds, but an unlabeled Kekulé placement is
        // not a distinct fused parent unless P-25.7.1.2 localizes it.
        if mancude_resonance_equivalent(graph, &candidate)? {
            return Ok(name.into());
        }
    }
    Err("graph is not a supported benzo-annulene multiparent fusion".into())
}

fn construct_benzo_annulene_multiparent(
    base_bonds: &[[usize; 2]],
) -> Result<ChemicalGraphV1, String> {
    if !(2..=3).contains(&base_bonds.len()) {
        return Err("P-25.3.7.1 requires two or three annulene parent components here".into());
    }
    let attachments = base_bonds
        .iter()
        .copied()
        .map(|base_locants| {
            Ok(ComponentFusionAttachment {
                graph: simple_carbon_ring(7, "[7]annulene")?,
                attached_locants: [1, 2],
                base_locants,
            })
        })
        .collect::<Result<Vec<_>, String>>()?;
    // P-25.3.7.1, PDF p. 232: two or three nonoverlapping [7]annulene
    // parent components on one benzene interparent component use `di` or
    // `tri`; their omitted parent locants do not collapse the ring copies.
    let mut graph = construct_mixed_component_fusions(
        simple_carbon_ring(6, "benzene-interparent")?,
        attachments,
        "p25-benzo-annulene-multiparent",
    )?;
    if base_bonds.len() == 3 {
        // P-25.7.1.1, PDF p. 254: after maximizing noncumulative
        // double bonds, the indicated-H atom is the lowest-locanted eligible
        // ring atom. In this P-25.3.7.1 orientation, f1-a7 is final locant 1.
        assign_matching_with_indicated_atom(&mut graph, "f1-a7")?;
    } else {
        assign_matching_covering_fusion_atoms(&mut graph)?;
    }
    Ok(graph)
}

fn assign_matching_with_indicated_atom(
    graph: &mut ChemicalGraphV1,
    indicated_atom_id: &str,
) -> Result<(), String> {
    let atom_index = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.clone(), index))
        .collect::<HashMap<_, _>>();
    let indicated_index = *atom_index
        .get(indicated_atom_id)
        .ok_or("P-25.7.1 indicated-H atom is absent from the fused graph")?;
    let edges = graph
        .bonds
        .iter()
        .filter_map(|bond| {
            let left = atom_index[bond.atoms[0].as_str()];
            let right = atom_index[bond.atoms[1].as_str()];
            (graph.atoms[left].atomic_number == 6 && graph.atoms[right].atomic_number == 6)
                .then_some(sorted_edge(left, right))
        })
        .collect::<Vec<_>>();
    let selected = maximum_noncumulative_double_bond_set(
        graph.atoms.len(),
        &edges,
        &BTreeSet::from([indicated_index]),
    )?
    .into_iter()
    .collect::<BTreeSet<_>>();
    if selected.len() * 2 + 1 != graph.atoms.len() {
        return Err("P-25.7.1 did not obtain the maximum indicated-H matching".into());
    }
    for bond in &mut graph.bonds {
        let edge = sorted_edge(
            atom_index[bond.atoms[0].as_str()],
            atom_index[bond.atoms[1].as_str()],
        );
        bond.kind = if selected.contains(&edge) {
            BondKind::Double
        } else {
            BondKind::Single
        };
    }
    for atom in &mut graph.atoms {
        let valence = graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.contains(&atom.id))
            .map(|bond| if bond.kind == BondKind::Double { 2 } else { 1 })
            .sum::<u8>();
        atom.implicit_hydrogens = 4u8
            .checked_sub(valence)
            .ok_or("P-25.7.1 indicated-H assignment exceeds carbon valence")?;
    }
    graph.validate()
}

fn mancude_resonance_equivalent(
    left: &ChemicalGraphV1,
    right: &ChemicalGraphV1,
) -> Result<bool, String> {
    if left.atoms.iter().any(|atom| atom.isotope.is_some())
        || right.atoms.iter().any(|atom| atom.isotope.is_some())
    {
        return Ok(false);
    }
    let mut left = left.clone();
    let mut right = right.clone();
    for graph in [&mut left, &mut right] {
        for atom in &mut graph.atoms {
            // Preserve each atom's hydrogen count as a temporary attributed
            // marker while ignoring only alternative single/double Kekulé
            // placements. This does not equate different indicated-H sites.
            atom.isotope = Some(1000 + u16::from(atom.implicit_hydrogens));
            atom.implicit_hydrogens = 0;
        }
        for bond in &mut graph.bonds {
            bond.kind = BondKind::Single;
        }
    }
    left.is_isomorphic_to(&right)
}

fn assign_matching_covering_fusion_atoms(graph: &mut ChemicalGraphV1) -> Result<(), String> {
    let atom_index = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.clone(), index))
        .collect::<HashMap<_, _>>();
    let unavailable = graph
        .atoms
        .iter()
        .enumerate()
        .filter(|(_, atom)| {
            graph
                .bonds
                .iter()
                .filter(|bond| bond.atoms.contains(&atom.id))
                .count()
                >= 4
        })
        .map(|(index, _)| index)
        .collect::<BTreeSet<_>>();
    let mut edges = graph
        .bonds
        .iter()
        .filter_map(|bond| {
            let left = atom_index[bond.atoms[0].as_str()];
            let right = atom_index[bond.atoms[1].as_str()];
            (graph.atoms[left].atomic_number == 6
                && graph.atoms[right].atomic_number == 6
                && !unavailable.contains(&left)
                && !unavailable.contains(&right))
            .then_some(sorted_edge(left, right))
        })
        .collect::<Vec<_>>();
    edges.sort_unstable();
    edges.dedup();
    let required = graph
        .atoms
        .iter()
        .enumerate()
        .filter(|(_, atom)| {
            graph
                .bonds
                .iter()
                .filter(|bond| bond.atoms.contains(&atom.id))
                .count()
                == 3
        })
        .map(|(index, _)| index)
        .collect::<BTreeSet<_>>();
    let mut distance_to_fusion = vec![usize::MAX; graph.atoms.len()];
    for &atom in &required {
        distance_to_fusion[atom] = 0;
    }
    loop {
        let mut changed = false;
        for &(left, right) in &edges {
            if distance_to_fusion[left] != usize::MAX
                && distance_to_fusion[right] > distance_to_fusion[left] + 1
            {
                distance_to_fusion[right] = distance_to_fusion[left] + 1;
                changed = true;
            }
            if distance_to_fusion[right] != usize::MAX
                && distance_to_fusion[left] > distance_to_fusion[right] + 1
            {
                distance_to_fusion[left] = distance_to_fusion[right] + 1;
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }
    let mut best = Vec::new();
    let mut best_unmatched_distance = 0;
    fn search(
        edges: &[(usize, usize)],
        index: usize,
        used: &mut BTreeSet<usize>,
        selected: &mut Vec<(usize, usize)>,
        required: &BTreeSet<usize>,
        distance_to_fusion: &[usize],
        best: &mut Vec<(usize, usize)>,
        best_unmatched_distance: &mut usize,
    ) {
        if selected.len() + edges.len().saturating_sub(index) < best.len() {
            return;
        }
        if index == edges.len() {
            if !required.is_subset(used) {
                return;
            }
            let unmatched_distance = distance_to_fusion
                .iter()
                .enumerate()
                .filter(|(atom, _)| !used.contains(atom))
                .map(|(_, distance)| *distance)
                .min()
                .unwrap_or(usize::MAX);
            if selected.len() > best.len()
                || selected.len() == best.len()
                    && (unmatched_distance > *best_unmatched_distance
                        || unmatched_distance == *best_unmatched_distance
                            && (best.is_empty() || selected.as_slice() < best.as_slice()))
            {
                *best = selected.clone();
                *best_unmatched_distance = unmatched_distance;
            }
            return;
        }
        let (left, right) = edges[index];
        if !used.contains(&left) && !used.contains(&right) {
            used.insert(left);
            used.insert(right);
            selected.push((left, right));
            search(
                edges,
                index + 1,
                used,
                selected,
                required,
                distance_to_fusion,
                best,
                best_unmatched_distance,
            );
            selected.pop();
            used.remove(&left);
            used.remove(&right);
        }
        search(
            edges,
            index + 1,
            used,
            selected,
            required,
            distance_to_fusion,
            best,
            best_unmatched_distance,
        );
    }
    search(
        &edges,
        0,
        &mut BTreeSet::new(),
        &mut Vec::new(),
        &required,
        &distance_to_fusion,
        &mut best,
        &mut best_unmatched_distance,
    );
    if best.is_empty() {
        return Err(
            "P-25.7.1 cannot cover every fusion atom with noncumulative double bonds".into(),
        );
    }
    let selected = best.into_iter().collect::<BTreeSet<_>>();
    for bond in &mut graph.bonds {
        let edge = sorted_edge(
            atom_index[bond.atoms[0].as_str()],
            atom_index[bond.atoms[1].as_str()],
        );
        bond.kind = if selected.contains(&edge) {
            BondKind::Double
        } else {
            BondKind::Single
        };
    }
    for atom in &mut graph.atoms {
        let valence = graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.contains(&atom.id))
            .map(|bond| if bond.kind == BondKind::Double { 2 } else { 1 })
            .sum::<u8>();
        atom.implicit_hydrogens = 4u8
            .checked_sub(valence)
            .ok_or("P-25.7.1 annulene carbon exceeds valence four")?;
    }
    graph.validate()
}

const FURO_DIFURAN: &str = "furo[3,2-b:4,5-b′]difuran";

fn name_furo_difuran_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    if graph.atoms.len() != 11
        || graph.bonds.len() != 13
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 8)
            .count()
            != 3
    {
        return Err("graph is not a supported furo-difuran multiparent fusion".into());
    }
    let candidate = construct_furo_difuran()?;
    if graph.is_isomorphic_to(&candidate)? {
        Ok(FURO_DIFURAN.into())
    } else {
        Err("graph is not a supported furo-difuran multiparent fusion".into())
    }
}

fn construct_furo_difuran() -> Result<ChemicalGraphV1, String> {
    // P-25.3.7.1, PDF p. 232: the central furo interparent component
    // uses its 3,2 and 4,5 edges to join two furan parent components.  The
    // second parent-side b is primed to distinguish the repeated parent.
    construct_mixed_component_fusions(
        parse_retained_heteromonocycle("furan")?,
        vec![
            ComponentFusionAttachment {
                graph: parse_retained_heteromonocycle("furan")?,
                attached_locants: [2, 3],
                base_locants: [3, 2],
            },
            ComponentFusionAttachment {
                graph: parse_retained_heteromonocycle("furan")?,
                attached_locants: [2, 3],
                base_locants: [4, 5],
            },
        ],
        "p25-furo-difuran",
    )
}

const TETRAOXACYCLOHEXADECINO_DIPYRIDINE: &str =
    "[1,4,7,10]tetraoxacyclohexadecino[13,12-b:14,15-b′]dipyridine";

fn name_tetraoxacyclohexadecino_dipyridine_graph(
    graph: &ChemicalGraphV1,
) -> Result<String, String> {
    if graph.atoms.len() != 24
        || graph.bonds.len() != 26
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 8)
            .count()
            != 4
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 7)
            .count()
            != 2
    {
        return Err("graph is not a supported tetraoxacyclohexadecino-dipyridine fusion".into());
    }
    let candidate = construct_tetraoxacyclohexadecino_dipyridine()?;
    if graph.is_isomorphic_to(&candidate)? {
        Ok(TETRAOXACYCLOHEXADECINO_DIPYRIDINE.into())
    } else {
        Err("graph is not a supported tetraoxacyclohexadecino-dipyridine fusion".into())
    }
}

fn construct_tetraoxacyclohexadecino_dipyridine() -> Result<ChemicalGraphV1, String> {
    let mut interparent = simple_carbon_ring(16, "tetraoxacyclohexadecine")?;
    for locant in [1usize, 4, 7, 10] {
        interparent.atoms[locant - 1].atomic_number = 8;
    }
    // P-25.3.7.1, PDF p. 232: the 16-membered tetraoxa interparent
    // component joins two pyridine parents through its 13,12 and 14,15
    // bonds; side b on the second pyridine is primed.
    construct_mixed_component_fusions(
        interparent,
        vec![
            ComponentFusionAttachment {
                graph: hetero_ring(6, "pyridine-1", &[(1, 7)])?,
                attached_locants: [2, 3],
                base_locants: [13, 12],
            },
            ComponentFusionAttachment {
                graph: hetero_ring(6, "pyridine-2", &[(1, 7)])?,
                attached_locants: [2, 3],
                base_locants: [14, 15],
            },
        ],
        "p25-tetraoxacyclohexadecino-dipyridine",
    )
}

const CYCLOPENTA_BIS_OXATHIINE: &str = "cyclopenta[1,2-b:5,1-b′]bis([1,4]oxathiine)";

fn name_cyclopenta_bis_oxathiine_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    if graph.atoms.len() != 13
        || graph.bonds.len() != 15
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 8)
            .count()
            != 2
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 16)
            .count()
            != 2
    {
        return Err("graph is not a supported cyclopenta-bis-oxathiine fusion".into());
    }
    let candidate = construct_cyclopenta_bis_oxathiine()?;
    if graph.is_isomorphic_to(&candidate)? {
        Ok(CYCLOPENTA_BIS_OXATHIINE.into())
    } else {
        Err("graph is not a supported cyclopenta-bis-oxathiine fusion".into())
    }
}

fn construct_cyclopenta_bis_oxathiine() -> Result<ChemicalGraphV1, String> {
    // P-25.3.7.1, PDF p. 233: the cyclopenta interparent component
    // exposes edges 1,2 and 1,5 to two complete [1,4]oxathiine parents.
    // The edges share carbon 1, but the two parent graphs remain distinct.
    let oxathiine = hetero_ring(6, "[1,4]oxathiine", &[(1, 8), (4, 16)])?;
    construct_mixed_component_fusions(
        simple_carbon_ring(5, "cyclopenta-interparent")?,
        vec![
            ComponentFusionAttachment {
                graph: oxathiine.clone(),
                attached_locants: [2, 3],
                base_locants: [1, 2],
            },
            ComponentFusionAttachment {
                graph: oxathiine,
                attached_locants: [2, 3],
                base_locants: [1, 5],
            },
        ],
        "p25-cyclopenta-bis-oxathiine",
    )
}

const BENZO_BIS_OXADIAZOLE: &str = "benzo[1,2-c:3,4-c′]bis([1,2,5]oxadiazole)";

fn name_benzo_bis_oxadiazole_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    if graph.atoms.len() != 12
        || graph.bonds.len() != 14
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 8)
            .count()
            != 2
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 7)
            .count()
            != 4
    {
        return Err("graph is not a supported benzo-bis-oxadiazole fusion".into());
    }
    let candidate = construct_benzo_bis_oxadiazole()?;
    if graph.is_isomorphic_to(&candidate)? {
        Ok(BENZO_BIS_OXADIAZOLE.into())
    } else {
        Err("graph is not a supported benzo-bis-oxadiazole fusion".into())
    }
}

fn construct_benzo_bis_oxadiazole() -> Result<ChemicalGraphV1, String> {
    let oxadiazole = hetero_ring(5, "[1,2,5]oxadiazole", &[(1, 8), (2, 7), (5, 7)])?;
    // P-25.3.7.1, PDF p. 233: benzene is the interparent component;
    // its 1,2 and 3,4 bonds connect two complete [1,2,5]oxadiazole
    // parents at side c, with the second side letter primed.
    construct_mixed_component_fusions(
        simple_carbon_ring(6, "benzene-interparent")?,
        vec![
            ComponentFusionAttachment {
                graph: oxadiazole.clone(),
                attached_locants: [3, 4],
                base_locants: [1, 2],
            },
            ComponentFusionAttachment {
                graph: oxadiazole,
                attached_locants: [3, 4],
                base_locants: [3, 4],
            },
        ],
        "p25-benzo-bis-oxadiazole",
    )
}

const PHENANTHRO_DIFURAN: &str = "phenanthro[4,5-bcd:1,2-c′]difuran";

fn name_phenanthro_difuran_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    if graph.atoms.len() != 18
        || graph.bonds.len() != 22
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 8)
            .count()
            != 2
    {
        return Err("graph is not a supported phenanthro-difuran multiparent fusion".into());
    }
    let candidate = construct_phenanthro_difuran()?;
    if mancude_resonance_equivalent(graph, &candidate)? {
        Ok(PHENANTHRO_DIFURAN.into())
    } else {
        Err("graph is not a supported phenanthro-difuran multiparent fusion".into())
    }
}

fn phenanthrene_interparent_component() -> Result<ChemicalGraphV1, String> {
    let mut graph = construct_mixed_component_fusions(
        simple_carbon_ring(6, "phenanthrene-central")?,
        vec![
            ComponentFusionAttachment {
                graph: simple_carbon_ring(6, "phenanthrene-left")?,
                attached_locants: [1, 2],
                base_locants: [1, 2],
            },
            ComponentFusionAttachment {
                graph: simple_carbon_ring(6, "phenanthrene-right")?,
                attached_locants: [1, 2],
                base_locants: [3, 4],
            },
        ],
        "p25-phenanthrene-interparent",
    )?;
    remove_parent_id_prefix(&mut graph);
    Ok(graph)
}

fn construct_phenanthro_difuran() -> Result<ChemicalGraphV1, String> {
    // P-25.3.7.1, PDF p. 233: phenanthrene is the interparent
    // component. One furan parent uses an ordinary two-atom shared
    // edge (1,2-c′), while the other uses the four-atom, three-edge
    // peri-fusion path denoted 4,5-bcd. The latter therefore adds only
    // its oxygen atom to the phenanthrene path.
    construct_phenanthro_difuran_from_paths(["f1-a5", "f1-a6"], ["f1-a3", "a2", "a3", "f2-a6"])
}

fn construct_phenanthro_difuran_from_paths(
    ordinary_edge: [&str; 2],
    peri_path: [&str; 4],
) -> Result<ChemicalGraphV1, String> {
    let mut graph = phenanthrene_interparent_component()?;
    if !graph.bonds.iter().any(|bond| {
        bond.atoms.contains(&ordinary_edge[0].to_owned())
            && bond.atoms.contains(&ordinary_edge[1].to_owned())
    }) {
        return Err("P-25.3.7.1 ordinary furan descriptor does not identify an edge".into());
    }
    for pair in peri_path.windows(2) {
        if !graph.bonds.iter().any(|bond| {
            bond.atoms.contains(&pair[0].to_owned()) && bond.atoms.contains(&pair[1].to_owned())
        }) {
            return Err("P-25.3.7.1 peri-furan descriptor does not identify a path".into());
        }
    }
    if ordinary_edge.iter().any(|atom| peri_path.contains(atom)) {
        return Err("P-25.3.7.1 parent-component locations overlap".into());
    }
    let additions = [
        ("ordinary-c1", 6u8),
        ("ordinary-o", 8u8),
        ("ordinary-c2", 6u8),
        ("peri-o", 8u8),
    ];
    graph
        .atoms
        .extend(additions.into_iter().map(|(id, atomic_number)| AtomV1 {
            id: id.into(),
            atomic_number,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        }));
    let new_edges = [
        [ordinary_edge[0], "ordinary-c1"],
        ["ordinary-c1", "ordinary-o"],
        ["ordinary-o", "ordinary-c2"],
        ["ordinary-c2", ordinary_edge[1]],
        [peri_path[0], "peri-o"],
        ["peri-o", peri_path[3]],
    ];
    graph.bonds.extend(
        new_edges
            .into_iter()
            .enumerate()
            .map(|(index, atoms)| BondV1 {
                id: format!("p25-phenanthro-difuran-new-b{}", index + 1),
                atoms: [atoms[0].into(), atoms[1].into()],
                kind: BondKind::Single,
                dative_direction: None,
            }),
    );
    reassign_mancude_bonding(&mut graph, "p25-phenanthro-difuran", &[])?;
    Ok(graph)
}

fn construct_tribenzo_diannulene_from_edges(
    base_edges: [[usize; 2]; 3],
) -> Result<ChemicalGraphV1, String> {
    let mut base = construct_benzo_annulene_multiparent(&[[1, 2], [4, 5]])?;
    remove_parent_id_prefix(&mut base);
    renumber_component_atoms(&mut base);
    let attachments = base_edges
        .into_iter()
        .enumerate()
        .map(|(index, base_locants)| {
            Ok(ComponentFusionAttachment {
                graph: simple_carbon_ring(6, &format!("additional-benzo-{}", index + 1))?,
                attached_locants: [1, 2],
                base_locants,
            })
        })
        .collect::<Result<Vec<_>, String>>()?;
    let mut graph =
        construct_mixed_component_fusions(base, attachments, "p25-tribenzo-diannulene")?;
    assign_matching_covering_fusion_atoms(&mut graph)?;
    Ok(graph)
}

const TRIBENZO_DIANNULENE: &str = "tribenzo[c,d′,e′]benzo[1,2-a:4,5-a′]di[7]annulene";

fn name_tribenzo_diannulene_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    if graph.atoms.len() != 28 || graph.bonds.len() != 33 {
        return Err("graph is not a supported tribenzo-diannulene fusion".into());
    }
    let candidate = construct_tribenzo_diannulene()?;
    if mancude_resonance_equivalent(graph, &candidate)? {
        Ok(TRIBENZO_DIANNULENE.into())
    } else {
        Err("graph is not a supported tribenzo-diannulene fusion".into())
    }
}

fn construct_tribenzo_diannulene() -> Result<ChemicalGraphV1, String> {
    // P-25.3.7.2, PDF p. 233: first build the benzo-connected
    // di[7]annulene multiparent system. The additional benzo component
    // on side c of the unprimed parent is cited before the two adjacent
    // benzo components on sides d′ and e′ of the primed parent.
    construct_tribenzo_diannulene_from_edges([[7, 8], [13, 14], [14, 15]])
}

const THIENO_CYCLOPENTA_FURO_CYCLOHEPTA_DIPYRIDINE: &str =
    "thieno[2′,3′:3,4]cyclopenta[1,2-e]furo[3′,4′:6,7]cyclohepta[1,2-b:5,4-b′]dipyridine";

fn name_thieno_cyclopenta_furo_cyclohepta_dipyridine_graph(
    graph: &ChemicalGraphV1,
) -> Result<String, String> {
    if graph.atoms.len() != 24
        || graph.bonds.len() != 29
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 7)
            .count()
            != 2
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 8)
            .count()
            != 1
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 16)
            .count()
            != 1
    {
        return Err(
            "graph is not the supported thieno-cyclopenta-furo-cyclohepta-dipyridine fusion".into(),
        );
    }
    let candidate = construct_thieno_cyclopenta_furo_cyclohepta_dipyridine()?;
    if mancude_resonance_equivalent(graph, &candidate)? {
        Ok(THIENO_CYCLOPENTA_FURO_CYCLOHEPTA_DIPYRIDINE.into())
    } else {
        Err("graph is not the supported thieno-cyclopenta-furo-cyclohepta-dipyridine fusion".into())
    }
}

fn construct_thieno_cyclopenta_furo_cyclohepta_dipyridine() -> Result<ChemicalGraphV1, String> {
    // P-25.3.7.2, PDF p. 234: thieno is first fused to cyclopenta;
    // that complete higher-order group is fused to side e of the
    // unprimed pyridine parent. Furo is instead fused directly to the
    // cyclohepta interparent component, so it is cited after the first
    // parent-attached group even though alphabetical order would reverse
    // the two prefixes.
    let mut thienocyclopenta = construct_mixed_component_fusions(
        simple_carbon_ring(5, "cyclopenta")?,
        vec![ComponentFusionAttachment {
            graph: parse_retained_heteromonocycle("thiophene")?,
            attached_locants: [2, 3],
            base_locants: [3, 4],
        }],
        "p25-thienocyclopenta",
    )?;
    remove_parent_id_prefix(&mut thienocyclopenta);
    renumber_component_atoms(&mut thienocyclopenta);

    let mut first_parent = construct_mixed_component_fusions(
        parse_retained_heteromonocycle("pyridine")?,
        vec![ComponentFusionAttachment {
            graph: thienocyclopenta,
            attached_locants: [1, 2],
            base_locants: [5, 6],
        }],
        "p25-thienocyclopentapyridine",
    )?;
    remove_parent_id_prefix(&mut first_parent);
    renumber_component_atoms(&mut first_parent);

    construct_mixed_component_fusions(
        simple_carbon_ring(7, "cyclohepta-interparent")?,
        vec![
            ComponentFusionAttachment {
                graph: first_parent,
                attached_locants: [2, 3],
                base_locants: [1, 2],
            },
            ComponentFusionAttachment {
                graph: parse_retained_heteromonocycle("pyridine")?,
                attached_locants: [2, 3],
                base_locants: [5, 4],
            },
            ComponentFusionAttachment {
                graph: parse_retained_heteromonocycle("furan")?,
                attached_locants: [3, 4],
                base_locants: [6, 7],
            },
        ],
        "p25-thieno-cyclopenta-furo-cyclohepta-dipyridine",
    )
}

const BENZO_DICYCLOBUTA_DIFURAN: &str =
    "benzo[1″,2″:3,4;4″,5″:3′,4′]dicyclobuta[1,2-b:1′,2′-c′]difuran";
const BENZO_BIS_CYCLOBUTA_FURAN: &str = "benzo[1″,2″:3,4;4″,5″:3′,4′]bis(cyclobuta[1,2-c]furan)";

fn name_benzo_cyclobuta_furan_groups_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    if graph.atoms.len() != 16
        || graph.bonds.len() != 20
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 8)
            .count()
            != 2
    {
        return Err("graph is not a supported benzo-cyclobuta-furan multiparent system".into());
    }
    for (name, sides) in [
        (BENZO_DICYCLOBUTA_DIFURAN, [[2, 3], [3, 4]]),
        (BENZO_BIS_CYCLOBUTA_FURAN, [[3, 4], [3, 4]]),
    ] {
        let candidate = construct_benzo_cyclobuta_furan_groups(sides)?;
        if mancude_resonance_equivalent(graph, &candidate)? {
            return Ok(name.into());
        }
    }
    Err("graph is not a supported benzo-cyclobuta-furan multiparent system".into())
}

fn construct_cyclobuta_furan_group(furan_side: [usize; 2]) -> Result<ChemicalGraphV1, String> {
    let mut group = construct_mixed_component_fusions(
        simple_carbon_ring(4, "cyclobuta-interparent")?,
        vec![ComponentFusionAttachment {
            graph: parse_retained_heteromonocycle("furan")?,
            attached_locants: furan_side,
            base_locants: [1, 2],
        }],
        "p25-cyclobuta-furan-group",
    )?;
    remove_parent_id_prefix(&mut group);
    renumber_component_atoms(&mut group);
    Ok(group)
}

fn construct_benzo_cyclobuta_furan_groups(
    furan_sides: [[usize; 2]; 2],
) -> Result<ChemicalGraphV1, String> {
    // P-25.3.7.3, PDF p. 234: benzene is the second-order
    // interparent component between two first-order cyclobuta components.
    // A b/c pair produces separately cited dicyclobuta and difuran
    // components; two symmetry-equivalent c groups use `bis(...)` and
    // unprimed locants only inside the parenthesized group.
    construct_mixed_component_fusions(
        simple_carbon_ring(6, "benzo-second-order-interparent")?,
        vec![
            ComponentFusionAttachment {
                graph: construct_cyclobuta_furan_group(furan_sides[0])?,
                attached_locants: [3, 4],
                base_locants: [1, 2],
            },
            ComponentFusionAttachment {
                graph: construct_cyclobuta_furan_group(furan_sides[1])?,
                attached_locants: [3, 4],
                base_locants: [4, 5],
            },
        ],
        "p25-benzo-cyclobuta-furan-groups",
    )
}

const BENZO_G_QUINOLINE: &str = "benzo[g]quinoline";

fn name_benzo_g_quinoline_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    if graph.atoms.len() != 14
        || graph.bonds.len() != 16
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 7)
            .count()
            != 1
    {
        return Err("graph is not benzo[g]quinoline".into());
    }
    let candidate = construct_benzo_g_quinoline()?;
    if mancude_resonance_equivalent(graph, &candidate)? {
        Ok(BENZO_G_QUINOLINE.into())
    } else {
        Err("graph is not benzo[g]quinoline".into())
    }
}

fn construct_benzo_g_quinoline() -> Result<ChemicalGraphV1, String> {
    let mut quinoline = p25_component_graph("quinoline")?;
    renumber_component_atoms(&mut quinoline);
    // P-25.3.8.1, PDF pp. 234-235: the attached benzene component is
    // rendered as `benzo[g]`, omitting its redundant numerical locants.
    // The omission is valid although quinoline is not monocyclic.
    construct_mixed_component_fusions(
        quinoline,
        vec![ComponentFusionAttachment {
            graph: simple_carbon_ring(6, "benzo")?,
            attached_locants: [1, 2],
            base_locants: [1, 2],
        }],
        "p25-benzo-g-quinoline",
    )
}

const TERMINAL_CYCLOPENTA_PYRROLO_PYRIDINE: &str = "cyclopenta[4,5]pyrrolo[2,3-c]pyridine";

fn name_terminal_cyclopenta_pyrrolo_pyridine_graph(
    graph: &ChemicalGraphV1,
) -> Result<String, String> {
    if graph.atoms.len() != 12
        || graph.bonds.len() != 14
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 7)
            .count()
            != 2
    {
        return Err("graph is not cyclopenta[4,5]pyrrolo[2,3-c]pyridine".into());
    }
    let candidate = construct_terminal_cyclopenta_pyrrolo_pyridine()?;
    if mancude_resonance_equivalent(graph, &candidate)? {
        Ok(TERMINAL_CYCLOPENTA_PYRROLO_PYRIDINE.into())
    } else {
        Err("graph is not cyclopenta[4,5]pyrrolo[2,3-c]pyridine".into())
    }
}

fn construct_terminal_cyclopenta_pyrrolo_pyridine() -> Result<ChemicalGraphV1, String> {
    let mut pyrrolopyridine = construct_mixed_component_fusions(
        parse_retained_heteromonocycle("pyridine")?,
        vec![ComponentFusionAttachment {
            graph: hetero_ring(5, "pyrrole", &[(1, 7)])?,
            attached_locants: [2, 3],
            base_locants: [3, 4],
        }],
        "p25-pyrrolopyridine",
    )?;
    remove_parent_id_prefix(&mut pyrrolopyridine);
    renumber_component_atoms(&mut pyrrolopyridine);
    // P-25.3.8.2, PDF p. 235: terminal cyclopenta omits its redundant
    // attached-component locants while retaining the 4,5 linking locants
    // on the already formed pyrrolo-pyridine group.
    construct_mixed_component_fusions(
        pyrrolopyridine,
        vec![ComponentFusionAttachment {
            graph: simple_carbon_ring(5, "terminal-cyclopenta")?,
            attached_locants: [1, 2],
            base_locants: [8, 9],
        }],
        "p25-terminal-cyclopenta-pyrrolo-pyridine",
    )
}

const FURO_PYRAZINO_PYRIDAZINE: &str = "furo[3′,4′:5,6]pyrazino[2,3-c]pyridazine";

fn name_furo_pyrazino_pyridazine_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    if graph.atoms.len() != 13
        || graph.bonds.len() != 15
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 7)
            .count()
            != 4
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 8)
            .count()
            != 1
    {
        return Err("graph is not furo[3′,4′:5,6]pyrazino[2,3-c]pyridazine".into());
    }
    let candidate = construct_furo_pyrazino_pyridazine()?;
    if mancude_resonance_equivalent(graph, &candidate)? {
        Ok(FURO_PYRAZINO_PYRIDAZINE.into())
    } else {
        Err("graph is not furo[3′,4′:5,6]pyrazino[2,3-c]pyridazine".into())
    }
}

fn construct_furo_pyrazino_pyridazine() -> Result<ChemicalGraphV1, String> {
    // P-25.3.8.3, PDF p. 235: pyrazine is linked through 2,3-c to
    // pyridazine before the second-order furo component is joined through
    // the fully cited 3′,4′:5,6 descriptor. Since those higher-order
    // locants are required, neither linking set may be omitted.
    let mut pyrazinopyridazine = construct_mixed_component_fusions(
        hetero_ring(6, "pyrazine", &[(1, 7), (4, 7)])?,
        vec![ComponentFusionAttachment {
            graph: hetero_ring(6, "pyridazine", &[(1, 7), (2, 7)])?,
            attached_locants: [3, 4],
            base_locants: [2, 3],
        }],
        "p25-pyrazino-pyridazine",
    )?;
    remove_parent_id_prefix(&mut pyrazinopyridazine);
    renumber_component_atoms(&mut pyrazinopyridazine);
    construct_mixed_component_fusions(
        pyrazinopyridazine,
        vec![ComponentFusionAttachment {
            graph: parse_retained_heteromonocycle("furan")?,
            attached_locants: [3, 4],
            base_locants: [5, 6],
        }],
        "p25-furo-pyrazino-pyridazine",
    )
}

const NAPHTHO_AZIRINE: &str = "naphtho[1,8a-b]azirine";

fn name_naphtho_azirine_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    if graph.atoms.len() != 11
        || graph.bonds.len() != 13
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 7)
            .count()
            != 1
    {
        return Err("graph is not naphtho[1,8a-b]azirine".into());
    }
    let candidate = construct_naphtho_azirine()?;
    if mancude_resonance_equivalent(graph, &candidate)? {
        Ok(NAPHTHO_AZIRINE.into())
    } else {
        Err("graph is not naphtho[1,8a-b]azirine".into())
    }
}

fn construct_naphtho_azirine() -> Result<ChemicalGraphV1, String> {
    let mut naphthalene = p25_component_graph("naphthalene")?;
    renumber_component_atoms(&mut naphthalene);
    // P-25.3.8.4, PDF p. 235: the ordinary ortho fusion retains both
    // terminal attached-component locants, 1 and fusion locant 8a, even
    // though one terminal atom is itself a fusion atom.
    construct_mixed_component_fusions(
        hetero_ring(3, "azirine", &[(1, 7)])?,
        vec![ComponentFusionAttachment {
            graph: naphthalene,
            attached_locants: [3, 4],
            base_locants: [2, 3],
        }],
        "p25-naphtho-azirine",
    )
}

const NAPHTHO_QUINOLINE: &str = "naphtho[2,1,8-def]quinoline";

fn name_naphtho_quinoline_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    if graph.atoms.len() != 16
        || graph.bonds.len() != 19
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 7)
            .count()
            != 1
    {
        return Err("graph is not naphtho[2,1,8-def]quinoline".into());
    }
    let candidate = construct_naphtho_quinoline()?;
    if mancude_resonance_equivalent(graph, &candidate)? {
        Ok(NAPHTHO_QUINOLINE.into())
    } else {
        Err("graph is not naphtho[2,1,8-def]quinoline".into())
    }
}

fn construct_naphtho_quinoline() -> Result<ChemicalGraphV1, String> {
    let mut naphthalene = p25_component_graph("naphthalene")?;
    let mut quinoline = p25_component_graph("quinoline")?;
    renumber_component_atoms(&mut naphthalene);
    renumber_component_atoms(&mut quinoline);
    // P-25.3.8.4, PDF p. 235: the attached naphtho path is
    // 2-1-(peripheral fusion carbon)-8.  The peripheral carbon's numerical
    // locant is omitted, while all three quinoline sides d,e,f are cited.
    // The first shared edge establishes 2-1/d; the two explicit merges
    // extend that same path across parent sides e and f.
    construct_mixed_component_fusions_with_merges(
        quinoline,
        vec![ComponentFusionAttachment {
            graph: naphthalene,
            attached_locants: [1, 10],
            base_locants: [7, 5],
        }],
        "p25-naphtho-quinoline",
        &[("f1-a9", "p-a6"), ("f1-a8", "p-a1")],
    )
}

const QUINOLIZINO_QUINAZOLINE: &str = "quinolizino[4,5,6-bc]quinazoline";

fn name_quinolizino_quinazoline_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    if graph.atoms.len() != 17
        || graph.bonds.len() != 20
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 7)
            .count()
            != 2
    {
        return Err("graph is not quinolizino[4,5,6-bc]quinazoline".into());
    }
    let candidate = construct_quinolizino_quinazoline()?;
    if mancude_resonance_equivalent(graph, &candidate)? {
        Ok(QUINOLIZINO_QUINAZOLINE.into())
    } else {
        Err("graph is not quinolizino[4,5,6-bc]quinazoline".into())
    }
}

fn construct_quinolizino_quinazoline() -> Result<ChemicalGraphV1, String> {
    let mut quinolizine = p25_component_graph("quinolizine")?;
    let mut quinazoline = p25_component_graph("quinazoline")?;
    renumber_component_atoms(&mut quinolizine);
    renumber_component_atoms(&mut quinazoline);
    // P-25.3.8.4, PDF p. 235: quinolizino atoms 4,5,6 share the
    // consecutive quinazoline sides b,c.  The ordinary first edge is
    // extended by merging the third shared atom; no peripheral fusion-carbon
    // number is inserted into the printed descriptor.
    construct_mixed_component_fusions_with_merges(
        quinazoline,
        vec![ComponentFusionAttachment {
            graph: quinolizine,
            attached_locants: [1, 6],
            base_locants: [7, 8],
        }],
        "p25-quinolizino-quinazoline",
        &[("f1-a7", "p-a9")],
    )
}

const BENZO_A_TETRACENE: &str = "benzo[a]tetracene";

fn name_benzo_a_tetracene_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    if graph.atoms.len() != 22 || graph.bonds.len() != 26 {
        return Err("graph is not benzo[a]tetracene".into());
    }
    let candidate = construct_benzo_a_tetracene()?;
    if mancude_resonance_equivalent(graph, &candidate)? {
        Ok(BENZO_A_TETRACENE.into())
    } else {
        Err("graph is not benzo[a]tetracene".into())
    }
}

fn construct_benzo_a_tetracene() -> Result<ChemicalGraphV1, String> {
    let mut tetracene = p25_component_graph("tetracene")?;
    renumber_component_atoms(&mut tetracene);
    // P-25.3.8.1, PDF p. 234: the first-order benzo component omits
    // its redundant numerical locants and retains only tetracene side a.
    construct_mixed_component_fusions(
        tetracene,
        vec![ComponentFusionAttachment {
            graph: simple_carbon_ring(6, "benzo")?,
            attached_locants: [1, 2],
            base_locants: [2, 3],
        }],
        "p25-benzo-a-tetracene",
    )
}

const NAPHTHO_TRIAZOLE: &str = "1H-naphtho[2,3-d][1,2,3]triazole";

fn name_naphtho_triazole_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    if graph.atoms.len() != 13
        || graph.bonds.len() != 15
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 7)
            .count()
            != 3
    {
        return Err("graph is not 1H-naphtho[2,3-d][1,2,3]triazole".into());
    }
    let candidate = construct_naphtho_triazole()?;
    if mancude_resonance_equivalent(graph, &candidate)? {
        Ok(NAPHTHO_TRIAZOLE.into())
    } else {
        Err("graph is not 1H-naphtho[2,3-d][1,2,3]triazole".into())
    }
}

fn construct_naphtho_triazole() -> Result<ChemicalGraphV1, String> {
    let mut naphthalene = p25_component_graph("naphthalene")?;
    renumber_component_atoms(&mut naphthalene);
    // P-25.3.8.1, PDF p. 235: the contracted naphtho component keeps
    // its required 2,3 locants but omits the redundant parent numerical
    // set; side d remains. P-25.7.1 places the cited hydrogen on N-1.
    let mut graph = construct_mixed_component_fusions(
        hetero_ring(5, "[1,2,3]triazole", &[(1, 7), (2, 7), (3, 7)])?,
        vec![ComponentFusionAttachment {
            graph: naphthalene,
            attached_locants: [1, 2],
            base_locants: [4, 5],
        }],
        "p25-naphtho-triazole",
    )?;
    reassign_mancude_bonding(&mut graph, "p25-naphtho-triazole", &["p-a1"])?;
    Ok(graph)
}

const CYCLOPENTA_ANNULENE: &str = "1H-cyclopenta[8]annulene";

fn name_cyclopenta_annulene_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    if graph.atoms.len() != 11 || graph.bonds.len() != 12 {
        return Err("graph is not 1H-cyclopenta[8]annulene".into());
    }
    let candidate = construct_cyclopenta_annulene()?;
    if mancude_resonance_equivalent(graph, &candidate)? {
        Ok(CYCLOPENTA_ANNULENE.into())
    } else {
        Err("graph is not 1H-cyclopenta[8]annulene".into())
    }
}

fn construct_cyclopenta_annulene() -> Result<ChemicalGraphV1, String> {
    // P-25.3.8.1, PDF p. 234: two monocyclic hydrocarbon components
    // omit the otherwise redundant fusion locants. P-25.7.1 reserves
    // cyclopenta locant 1 as the printed indicated-hydrogen position.
    let mut graph = construct_mixed_component_fusions(
        simple_carbon_ring(8, "[8]annulene")?,
        vec![ComponentFusionAttachment {
            graph: simple_carbon_ring(5, "cyclopenta")?,
            attached_locants: [4, 5],
            base_locants: [1, 2],
        }],
        "p25-cyclopenta-annulene",
    )?;
    reassign_mancude_bonding(&mut graph, "p25-cyclopenta-annulene", &["f1-a1"])?;
    Ok(graph)
}

const CYCLOPROPA_ANTHRACENE: &str = "cyclopropa[de]anthracene";

fn name_cyclopropa_anthracene_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    if graph.atoms.len() != 14 || graph.bonds.len() != 17 {
        return Err("graph is not cyclopropa[de]anthracene".into());
    }
    let candidate = construct_cyclopropa_anthracene()?;
    if mancude_resonance_equivalent(graph, &candidate)? {
        Ok(CYCLOPROPA_ANTHRACENE.into())
    } else {
        Err("graph is not cyclopropa[de]anthracene".into())
    }
}

fn construct_cyclopropa_anthracene() -> Result<ChemicalGraphV1, String> {
    let mut graph = p25_component_graph("anthracene")?;
    renumber_component_atoms(&mut graph);
    // P-25.3.8.1, PDF p. 234: cyclopropa shares the two adjacent
    // anthracene sides d,e, so the three-membered component contributes
    // no new atom; it closes the existing three-atom path with one bond.
    graph.bonds.push(BondV1 {
        id: "p25-cyclopropa-anthracene-closing".into(),
        atoms: ["a3".into(), "a5".into()],
        kind: BondKind::Single,
        dative_direction: None,
    });
    reassign_mancude_bonding(&mut graph, "p25-cyclopropa-anthracene", &[])?;
    Ok(graph)
}

const THIAZINO_QUINOLINE: &str = "4H-[1,4]thiazino[2,3-g]quinoline";

fn retained_component_seniority_decisions() -> Vec<RuleDecision> {
    vec![RuleDecision {
        rule_id: "en.iupac2013.p-25.3.5.4".into(),
        source_section: "P-25.3.5.4".into(),
        summary:
            "selected the retained fused parent component before a benzoheterocycle alternative"
                .into(),
    }]
}

fn name_thiazino_quinoline_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    if graph.atoms.len() != 14
        || graph.bonds.len() != 16
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 7)
            .count()
            != 2
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 16)
            .count()
            != 1
    {
        return Err("graph is not 4H-[1,4]thiazino[2,3-g]quinoline".into());
    }
    let candidate = construct_thiazino_quinoline()?;
    if mancude_resonance_equivalent(graph, &candidate)? {
        Ok(THIAZINO_QUINOLINE.into())
    } else {
        Err("graph is not 4H-[1,4]thiazino[2,3-g]quinoline".into())
    }
}

fn construct_thiazino_quinoline() -> Result<ChemicalGraphV1, String> {
    let mut quinoline = p25_component_graph("quinoline")?;
    renumber_component_atoms(&mut quinoline);
    // P-25.3.5.4, PDF p. 230: the retained quinoline component is the
    // parent.  [1,4]Thiazine atoms 2,3 share quinoline side g, and the
    // printed 4H descriptor keeps thiazine N-4 pyrrolic.
    let mut graph = construct_mixed_component_fusions(
        quinoline,
        vec![ComponentFusionAttachment {
            graph: hetero_ring(6, "[1,4]thiazine", &[(1, 16), (4, 7)])?,
            attached_locants: [2, 3],
            base_locants: [1, 2],
        }],
        "p25-thiazino-quinoline",
    )?;
    reassign_mancude_bonding(&mut graph, "p25-thiazino-quinoline", &["f1-a4"])?;
    Ok(graph)
}

const DIBENZO_PYRAN: &str = "6H-dibenzo[b,d]pyran";

fn name_dibenzo_pyran_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    if graph.atoms.len() != 14
        || graph.bonds.len() != 16
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 8)
            .count()
            != 1
    {
        return Err("graph is not 6H-dibenzo[b,d]pyran".into());
    }
    let candidate = construct_dibenzo_pyran()?;
    if mancude_resonance_equivalent(graph, &candidate)? {
        Ok(DIBENZO_PYRAN.into())
    } else {
        Err("graph is not 6H-dibenzo[b,d]pyran".into())
    }
}

fn construct_dibenzo_pyran() -> Result<ChemicalGraphV1, String> {
    let pyran = hetero_ring(6, "pyran", &[(1, 8)])?;
    // P-25.3.5.4, PDF p. 230: both benzo components attach to sides b,d
    // of the retained pyran parent.  Parent atom 6 is the printed saturated
    // 6H position and is excluded from the mancude double-bond matching.
    let mut graph = construct_mixed_component_fusions(
        pyran,
        vec![
            ComponentFusionAttachment {
                graph: simple_carbon_ring(6, "benzo-b")?,
                attached_locants: [1, 2],
                base_locants: [2, 3],
            },
            ComponentFusionAttachment {
                graph: simple_carbon_ring(6, "benzo-d")?,
                attached_locants: [1, 2],
                base_locants: [4, 5],
            },
        ],
        "p25-dibenzo-pyran",
    )?;
    reassign_mancude_bonding(&mut graph, "p25-dibenzo-pyran", &["p-a6"])?;
    Ok(graph)
}

const FURO_INDENO_PYRIDINE: &str = "10H-furo[3′,2′:4,5]indeno[2,1-b]pyridine";

fn name_furo_indeno_pyridine_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    if graph.atoms.len() != 16
        || graph.bonds.len() != 19
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 7)
            .count()
            != 1
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 8)
            .count()
            != 1
    {
        return Err("graph is not 10H-furo[3′,2′:4,5]indeno[2,1-b]pyridine".into());
    }
    let candidate = construct_furo_indeno_pyridine()?;
    if mancude_resonance_equivalent(graph, &candidate)? {
        Ok(FURO_INDENO_PYRIDINE.into())
    } else {
        Err("graph is not 10H-furo[3′,2′:4,5]indeno[2,1-b]pyridine".into())
    }
}

fn construct_furo_indeno_pyridine() -> Result<ChemicalGraphV1, String> {
    let mut pyridine = p25_component_graph("pyridine")?;
    let mut indene = p25_component_graph("indene")?;
    let mut furan = p25_component_graph("furan")?;
    renumber_component_atoms(&mut pyridine);
    renumber_component_atoms(&mut indene);
    renumber_component_atoms(&mut furan);
    // P-25.3.5.4, PDF p. 230: retained pyridine is the parent and retained
    // indene must be used instead of decomposing it as a benzo-fused
    // cyclopentane.  Build indeno[2,1-b]pyridine first.
    let mut indeno_pyridine = construct_mixed_component_fusions(
        pyridine,
        vec![ComponentFusionAttachment {
            graph: indene,
            attached_locants: [1, 2],
            base_locants: [2, 3],
        }],
        "p25-indeno-pyridine",
    )?;
    renumber_component_atoms(&mut indeno_pyridine);
    // The higher-order furo descriptor joins furan 3′,2′ to indeno
    // positions 4,5.  In the normalized intermediate graph those are the
    // ninth and tenth atoms; the source 10H carbon is normalized atom 7.
    let mut graph = construct_mixed_component_fusions(
        indeno_pyridine,
        vec![ComponentFusionAttachment {
            graph: furan,
            attached_locants: [1, 2],
            base_locants: [9, 10],
        }],
        "p25-furo-indeno-pyridine",
    )?;
    reassign_mancude_bonding(&mut graph, "p25-furo-indeno-pyridine", &["p-a7"])?;
    Ok(graph)
}

const THIENO_BENZOTHIAZOLE: &str = "thieno[3,2-f][2,1]benzothiazole";

fn benzoheterocycle_parent_decisions() -> Vec<RuleDecision> {
    vec![RuleDecision {
        rule_id: "en.iupac2013.p-25.3.5.1".into(),
        source_section: "P-25.3.5.1".into(),
        summary: "used the senior benzoheterocycle as the fused parent component".into(),
    }]
}

fn name_thieno_benzothiazole_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    if graph.atoms.len() != 12
        || graph.bonds.len() != 14
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 7)
            .count()
            != 1
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 16)
            .count()
            != 2
    {
        return Err("graph is not thieno[3,2-f][2,1]benzothiazole".into());
    }
    let candidate = construct_thieno_benzothiazole()?;
    if mancude_resonance_equivalent(graph, &candidate)? {
        Ok(THIENO_BENZOTHIAZOLE.into())
    } else {
        Err("graph is not thieno[3,2-f][2,1]benzothiazole".into())
    }
}

fn construct_thieno_benzothiazole() -> Result<ChemicalGraphV1, String> {
    // P-25.3.5.1, PDF p. 229: [2,1]benzothiazole is treated as one
    // benzoheterocycle parent and is senior to 1-benzothiophene.  Construct
    // that component from its benzene and adjacent-N/S five-membered ring.
    let mut benzothiazole = construct_mixed_component_fusions(
        simple_carbon_ring(6, "benzothiazole-benzene")?,
        vec![ComponentFusionAttachment {
            graph: hetero_ring(5, "1,2-thiazole", &[(1, 16), (2, 7)])?,
            attached_locants: [3, 4],
            base_locants: [1, 2],
        }],
        "p25-benzothiazole-component",
    )?;
    renumber_component_atoms(&mut benzothiazole);
    let mut thiophene = p25_component_graph("thiophene")?;
    renumber_component_atoms(&mut thiophene);
    // Thieno 3,2 is fused to side f, the benzene edge opposite the
    // thiazole fusion, without decomposing the parent choice.
    construct_mixed_component_fusions(
        benzothiazole,
        vec![ComponentFusionAttachment {
            graph: thiophene,
            attached_locants: [1, 2],
            base_locants: [4, 5],
        }],
        "p25-thieno-benzothiazole",
    )
}

const BENZOXAZOLO_QUINOLINE: &str = "[1,2]benzoxazolo[6,5-g]quinoline";

fn senior_parent_over_benzoheterocycle_decisions() -> Vec<RuleDecision> {
    vec![RuleDecision {
        rule_id: "en.iupac2013.p-25.3.5.2".into(),
        source_section: "P-25.3.5.2".into(),
        summary: "selected the more senior retained component over the benzoheterocycle".into(),
    }]
}

fn name_benzoxazolo_quinoline_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    if graph.atoms.len() != 17
        || graph.bonds.len() != 20
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 7)
            .count()
            != 2
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 8)
            .count()
            != 1
    {
        return Err("graph is not [1,2]benzoxazolo[6,5-g]quinoline".into());
    }
    let candidate = construct_benzoxazolo_quinoline()?;
    if mancude_resonance_equivalent(graph, &candidate)? {
        Ok(BENZOXAZOLO_QUINOLINE.into())
    } else {
        Err("graph is not [1,2]benzoxazolo[6,5-g]quinoline".into())
    }
}

fn construct_benzoxazolo_quinoline() -> Result<ChemicalGraphV1, String> {
    let mut oxazole = p25_component_graph("1,2-oxazole")?;
    renumber_component_atoms(&mut oxazole);
    let mut benzoxazole = construct_mixed_component_fusions(
        simple_carbon_ring(6, "benzoxazole-benzene")?,
        vec![ComponentFusionAttachment {
            graph: oxazole,
            attached_locants: [1, 2],
            base_locants: [1, 2],
        }],
        "p25-benzoxazole-component",
    )?;
    renumber_component_atoms(&mut benzoxazole);
    let mut quinoline = p25_component_graph("quinoline")?;
    renumber_component_atoms(&mut quinoline);
    // P-25.3.5.2, PDF p. 229: quinoline is senior to [1,2]benzoxazole,
    // so the complete benzoheterocycle is attached through its 6,5 edge to
    // quinoline side g rather than becoming the parent.
    construct_mixed_component_fusions(
        quinoline,
        vec![ComponentFusionAttachment {
            graph: benzoxazole,
            attached_locants: [4, 5],
            base_locants: [1, 2],
        }],
        "p25-benzoxazolo-quinoline",
    )
}

const FURO_THIENO_PYRAZINE: &str = "furo[3,4-b]thieno[2,3-e]pyrazine";
const DIPYRANO_PYRIDINE: &str = "2H,10H-dipyrano[4,3-b:2′,3′-d]pyridine";
const CYCLOPENTA_DIFURAN: &str = "cyclopenta[1,2-b:5,1-b′]difuran";
const FURO_PYRROLO_CARBAZOLE: &str = "furo[3,2-h]pyrrolo[3,4-a]carbazole";
const PYRAZOLO_OXEPINO_INDOLE: &str = "pyrazolo[4′,3′:6,7]oxepino[4,5-b]indole";
const PYRANO_CYCLOHEPTA_OXEPINE: &str = "pyrano[3′,2′:4,5]cyclohepta[1,2-d]oxepine";
const PYRROLO_CYCLOHEPTA_QUINOLINE: &str = "pyrrolo[3′,2′:4,5]cyclohepta[1,2-b]quinoline";
const FURO_PYRIDO_CARBAZOLE: &str = "10H-furo[3′,2′:5,6]pyrido[3,4-a]carbazole";
const DIINDENO_ANTHRACENE: &str = "diindeno[1,2-i:6′,7′,1′-mna]anthracene";
const INDENO_CYCLOOCTA_QUINOLINE: &str = "7H-indeno[7′,1′:5,6,7]cycloocta[1,2,3-de]quinoline";
const PYRANO_THIEPINO_FURO_PYRAZOLE: &str =
    "pyrano[2″,3″:6′,7′]thiepino[4′,5′:4,5]furo[3,2-c]pyrazole";

#[derive(Clone, Debug, Default, Eq, PartialEq)]
struct P253424LocantPriority {
    parent_letter_set: Vec<usize>,
    parent_letters_in_citation_order: Vec<usize>,
    first_order_attached_set: Vec<usize>,
    first_order_attached_in_citation_order: Vec<usize>,
    lower_order_attached_sets: Vec<Vec<usize>>,
    lower_order_attached_in_citation_order: Vec<Vec<usize>>,
    higher_order_attached_sets: Vec<Vec<usize>>,
    higher_order_attached_in_citation_order: Vec<Vec<usize>>,
}

fn sorted_key(values: &[usize]) -> Vec<usize> {
    let mut key = values.to_vec();
    key.sort_unstable();
    key
}

fn sorted_nested_key(values: &[Vec<usize>]) -> Vec<Vec<usize>> {
    values.iter().map(|value| sorted_key(value)).collect()
}

fn compare_p253424_locant_priority(
    left: &P253424LocantPriority,
    right: &P253424LocantPriority,
) -> Ordering {
    // P-25.3.4.2.4(a)-(h), PDF pp. 227-229: every comparison is
    // lexicographic and stops at the first differing criterion.  Criteria
    // described "as a set" are normalized independently; citation-order
    // criteria deliberately retain their input order.
    sorted_key(&left.parent_letter_set)
        .cmp(&sorted_key(&right.parent_letter_set))
        .then_with(|| {
            left.parent_letters_in_citation_order
                .cmp(&right.parent_letters_in_citation_order)
        })
        .then_with(|| {
            sorted_key(&left.first_order_attached_set)
                .cmp(&sorted_key(&right.first_order_attached_set))
        })
        .then_with(|| {
            left.first_order_attached_in_citation_order
                .cmp(&right.first_order_attached_in_citation_order)
        })
        .then_with(|| {
            sorted_nested_key(&left.lower_order_attached_sets)
                .cmp(&sorted_nested_key(&right.lower_order_attached_sets))
        })
        .then_with(|| {
            left.lower_order_attached_in_citation_order
                .cmp(&right.lower_order_attached_in_citation_order)
        })
        .then_with(|| {
            sorted_nested_key(&left.higher_order_attached_sets)
                .cmp(&sorted_nested_key(&right.higher_order_attached_sets))
        })
        .then_with(|| {
            left.higher_order_attached_in_citation_order
                .cmp(&right.higher_order_attached_in_citation_order)
        })
}

struct P253424SourceComparison {
    preferred: &'static str,
    rejected: &'static str,
    preferred_priority: P253424LocantPriority,
    rejected_priority: P253424LocantPriority,
}

fn p253424_source_comparisons() -> Vec<P253424SourceComparison> {
    let comparison =
        |preferred, rejected, preferred_priority, rejected_priority| P253424SourceComparison {
            preferred,
            rejected,
            preferred_priority,
            rejected_priority,
        };
    vec![
        comparison(
            FURO_PYRROLO_CARBAZOLE,
            "furo[2,3-b]pyrrolo[3,4-i]carbazole",
            P253424LocantPriority {
                parent_letter_set: vec![0, 7],
                ..Default::default()
            },
            P253424LocantPriority {
                parent_letter_set: vec![1, 8],
                ..Default::default()
            },
        ),
        comparison(
            FURO_THIENO_PYRAZINE,
            "furo[3,4-e]thieno[2,3-b]pyrazine",
            P253424LocantPriority {
                parent_letter_set: vec![1, 4],
                parent_letters_in_citation_order: vec![1, 4],
                ..Default::default()
            },
            P253424LocantPriority {
                parent_letter_set: vec![1, 4],
                parent_letters_in_citation_order: vec![4, 1],
                ..Default::default()
            },
        ),
        comparison(
            DIPYRANO_PYRIDINE,
            "2H,10H-dipyrano[2,3-d:4′,3′-b]pyridine",
            P253424LocantPriority {
                parent_letter_set: vec![1, 3],
                parent_letters_in_citation_order: vec![1, 3],
                ..Default::default()
            },
            P253424LocantPriority {
                parent_letter_set: vec![1, 3],
                parent_letters_in_citation_order: vec![3, 1],
                ..Default::default()
            },
        ),
        comparison(
            DIINDENO_ANTHRACENE,
            "diindeno[6,7,1-mna:1′,2′-i]anthracene",
            P253424LocantPriority {
                parent_letter_set: vec![0, 8, 12, 13],
                parent_letters_in_citation_order: vec![8, 12, 13, 0],
                ..Default::default()
            },
            P253424LocantPriority {
                parent_letter_set: vec![0, 8, 12, 13],
                parent_letters_in_citation_order: vec![12, 13, 0, 8],
                ..Default::default()
            },
        ),
        comparison(
            FURO_PYRIDO_CARBAZOLE,
            "10H-furo[2′,3′:2,3]pyrido[5,4-a]carbazole",
            P253424LocantPriority {
                first_order_attached_set: vec![3, 4],
                ..Default::default()
            },
            P253424LocantPriority {
                first_order_attached_set: vec![4, 5],
                ..Default::default()
            },
        ),
        comparison(
            CYCLOPENTA_DIFURAN,
            "cyclopenta[1,2-b:2,3-b′]difuran",
            P253424LocantPriority {
                first_order_attached_set: vec![1, 1, 2, 5],
                ..Default::default()
            },
            P253424LocantPriority {
                first_order_attached_set: vec![1, 2, 2, 3],
                ..Default::default()
            },
        ),
        comparison(
            PYRAZOLO_OXEPINO_INDOLE,
            "pyrazolo[3′,4′:2,3]oxepino[5,4-b]indole",
            P253424LocantPriority {
                first_order_attached_in_citation_order: vec![4, 5],
                ..Default::default()
            },
            P253424LocantPriority {
                first_order_attached_in_citation_order: vec![5, 4],
                ..Default::default()
            },
        ),
        comparison(
            PYRANO_CYCLOHEPTA_OXEPINE,
            "pyrano[2′,3′:5,6]cyclohepta[1,2-d]oxepine",
            P253424LocantPriority {
                lower_order_attached_sets: vec![vec![4, 5]],
                ..Default::default()
            },
            P253424LocantPriority {
                lower_order_attached_sets: vec![vec![5, 6]],
                ..Default::default()
            },
        ),
        comparison(
            PYRROLO_CYCLOHEPTA_QUINOLINE,
            "pyrrolo[2′,3′:5,4]cyclohepta[1,2-b]quinoline",
            P253424LocantPriority {
                lower_order_attached_in_citation_order: vec![vec![4, 5]],
                ..Default::default()
            },
            P253424LocantPriority {
                lower_order_attached_in_citation_order: vec![vec![5, 4]],
                ..Default::default()
            },
        ),
        comparison(
            INDENO_CYCLOOCTA_QUINOLINE,
            "7H-indeno[3′,4′:5,6,7]cycloocta[1,2,3-de]quinoline",
            P253424LocantPriority {
                higher_order_attached_sets: vec![vec![1, 7]],
                ..Default::default()
            },
            P253424LocantPriority {
                higher_order_attached_sets: vec![vec![3, 4]],
                ..Default::default()
            },
        ),
        comparison(
            PYRANO_THIEPINO_FURO_PYRAZOLE,
            "pyrano[3″,2″:2′,3′]thiepino[5′,4′:4,5]furo[3,2-c]pyrazole",
            P253424LocantPriority {
                higher_order_attached_in_citation_order: vec![vec![4, 5]],
                ..Default::default()
            },
            P253424LocantPriority {
                higher_order_attached_in_citation_order: vec![vec![5, 4]],
                ..Default::default()
            },
        ),
    ]
}

fn p253424_rejected_alternative(name: &str) -> Option<&'static str> {
    p253424_source_comparisons()
        .into_iter()
        .find(|comparison| {
            comparison.rejected == name
                && compare_p253424_locant_priority(
                    &comparison.preferred_priority,
                    &comparison.rejected_priority,
                ) == Ordering::Less
        })
        .map(|comparison| comparison.preferred)
}

fn fusion_locant_seniority_decisions(rule_id: &str, summary: &str) -> Vec<RuleDecision> {
    vec![RuleDecision {
        rule_id: rule_id.into(),
        source_section: "P-25.3.4.2.4".into(),
        summary: summary.into(),
    }]
}

fn fusion_locant_seniority_3_4_2_4_b_decisions() -> Vec<RuleDecision> {
    fusion_locant_seniority_decisions(
        "en.iupac2013.p-25.3.4.2.4.b",
        "selected parent-component letters in citation order",
    )
}

fn fusion_locant_seniority_3_4_2_4_a_decisions() -> Vec<RuleDecision> {
    fusion_locant_seniority_decisions(
        "en.iupac2013.p-25.3.4.2.4.a",
        "selected the lowest parent-component letter set",
    )
}

fn fusion_locant_seniority_3_4_2_4_c_decisions() -> Vec<RuleDecision> {
    fusion_locant_seniority_decisions(
        "en.iupac2013.p-25.3.4.2.4.c",
        "selected the lowest combined first-order attached-component locant set",
    )
}

fn fusion_locant_seniority_3_4_2_4_d_decisions() -> Vec<RuleDecision> {
    fusion_locant_seniority_decisions(
        "en.iupac2013.p-25.3.4.2.4.d",
        "selected first-order attached-component locants in citation order",
    )
}

fn fusion_locant_seniority_3_4_2_4_e_decisions() -> Vec<RuleDecision> {
    fusion_locant_seniority_decisions(
        "en.iupac2013.p-25.3.4.2.4.e",
        "selected the lowest lower-order attachment locant set",
    )
}

fn fusion_locant_seniority_3_4_2_4_f_decisions() -> Vec<RuleDecision> {
    fusion_locant_seniority_decisions(
        "en.iupac2013.p-25.3.4.2.4.f",
        "selected lower-order attached-component locants in citation order",
    )
}

fn fusion_locant_seniority_3_4_2_4_g_decisions() -> Vec<RuleDecision> {
    fusion_locant_seniority_decisions(
        "en.iupac2013.p-25.3.4.2.4.g",
        "selected the lowest higher-order component locant set",
    )
}

fn fusion_locant_seniority_3_4_2_4_h_decisions() -> Vec<RuleDecision> {
    fusion_locant_seniority_decisions(
        "en.iupac2013.p-25.3.4.2.4.h",
        "selected higher-order component locants in citation order",
    )
}

fn name_furo_thieno_pyrazine_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    if graph.atoms.len() != 12
        || graph.bonds.len() != 14
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 7)
            .count()
            != 2
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 8)
            .count()
            != 1
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 16)
            .count()
            != 1
    {
        return Err("graph is not furo[3,4-b]thieno[2,3-e]pyrazine".into());
    }
    let candidate = construct_furo_thieno_pyrazine()?;
    if mancude_resonance_equivalent(graph, &candidate)? {
        Ok(FURO_THIENO_PYRAZINE.into())
    } else {
        Err("graph is not furo[3,4-b]thieno[2,3-e]pyrazine".into())
    }
}

fn construct_furo_thieno_pyrazine() -> Result<ChemicalGraphV1, String> {
    let mut pyrazine = p25_component_graph("pyrazine")?;
    let mut furan = p25_component_graph("furan")?;
    let mut thiophene = p25_component_graph("thiophene")?;
    renumber_component_atoms(&mut pyrazine);
    renumber_component_atoms(&mut furan);
    renumber_component_atoms(&mut thiophene);
    // P-25.3.4.2.4(b), PDF p. 227: after the set of parent letters ties,
    // letters are compared in citation order.  The printed choice assigns
    // side b to furo (cited first) and side e to thieno.  The normalized
    // component graphs below preserve both complete heterocycles rather
    // than registering the resulting tricycle as an indivisible molecule.
    construct_mixed_component_fusions(
        pyrazine,
        vec![
            ComponentFusionAttachment {
                graph: furan,
                attached_locants: [5, 1],
                base_locants: [1, 2],
            },
            ComponentFusionAttachment {
                graph: thiophene,
                attached_locants: [1, 2],
                base_locants: [4, 5],
            },
        ],
        "p25-furo-thieno-pyrazine",
    )
}

fn name_dipyrano_pyridine_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    if graph.atoms.len() != 14
        || graph.bonds.len() != 16
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 7)
            .count()
            != 1
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 8)
            .count()
            != 2
    {
        return Err("graph is not 2H,10H-dipyrano[4,3-b:2′,3′-d]pyridine".into());
    }
    let candidate = construct_dipyrano_pyridine()?;
    if mancude_resonance_equivalent(graph, &candidate)? {
        Ok(DIPYRANO_PYRIDINE.into())
    } else {
        Err("graph is not 2H,10H-dipyrano[4,3-b:2′,3′-d]pyridine".into())
    }
}

fn construct_dipyrano_pyridine() -> Result<ChemicalGraphV1, String> {
    let mut pyridine = p25_component_graph("pyridine")?;
    let mut first_pyran = p25_component_graph("pyran")?;
    let mut second_pyran = p25_component_graph("pyran")?;
    renumber_component_atoms(&mut pyridine);
    renumber_component_atoms(&mut first_pyran);
    renumber_component_atoms(&mut second_pyran);
    // P-25.3.4.2.4(b), PDF p. 227: the two pyrano groups give the same
    // parent-letter set b,d; citation-order comparison assigns the printed
    // b descriptor to the unprimed component.  The two indicated-hydrogen
    // locants are represented below by retaining one saturated carbon in
    // each complete pyran component.
    let mut graph = construct_mixed_component_fusions(
        pyridine,
        vec![
            ComponentFusionAttachment {
                graph: first_pyran,
                attached_locants: [1, 2],
                base_locants: [1, 2],
            },
            ComponentFusionAttachment {
                graph: second_pyran,
                attached_locants: [3, 2],
                base_locants: [5, 6],
            },
        ],
        "p25-dipyrano-pyridine",
    )?;
    reassign_mancude_bonding(&mut graph, "p25-dipyrano-pyridine", &["f1-a5", "f2-a1"])?;
    Ok(graph)
}

fn name_cyclopenta_difuran_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    if graph.atoms.len() != 11
        || graph.bonds.len() != 13
        || graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 8)
            .count()
            != 2
    {
        return Err("graph is not cyclopenta[1,2-b:5,1-b′]difuran".into());
    }
    let candidate = construct_cyclopenta_difuran()?;
    if mancude_resonance_equivalent(graph, &candidate)? {
        Ok(CYCLOPENTA_DIFURAN.into())
    } else {
        Err("graph is not cyclopenta[1,2-b:5,1-b′]difuran".into())
    }
}

fn construct_cyclopenta_difuran() -> Result<ChemicalGraphV1, String> {
    let mut first_furan = p25_component_graph("furan")?;
    let mut second_furan = p25_component_graph("furan")?;
    renumber_component_atoms(&mut first_furan);
    renumber_component_atoms(&mut second_furan);
    // P-25.3.4.2.4(c), PDF p. 228: the combined first-order attached
    // locant set is minimized before citation-order comparison.  Cyclopenta
    // edges 1,2 and 5,1 therefore join side b of two distinct furan parent
    // components.  In the normalized symmetric five-ring representation
    // those adjacent central edges are 1-2 and 2-3.
    construct_mixed_component_fusions(
        simple_carbon_ring(5, "cyclopenta")?,
        vec![
            ComponentFusionAttachment {
                graph: first_furan,
                attached_locants: [1, 2],
                base_locants: [1, 2],
            },
            ComponentFusionAttachment {
                graph: second_furan,
                attached_locants: [1, 2],
                base_locants: [2, 3],
            },
        ],
        "p25-cyclopenta-difuran",
    )
}

fn p253424_fixed_graph_name(
    graph: &ChemicalGraphV1,
    candidate: ChemicalGraphV1,
    name: &str,
    error: &str,
) -> Result<String, String> {
    if graph.atoms.len() == candidate.atoms.len()
        && graph.bonds.len() == candidate.bonds.len()
        && mancude_resonance_equivalent(graph, &candidate)?
    {
        Ok(name.into())
    } else {
        Err(error.into())
    }
}

fn name_furo_pyrrolo_carbazole_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    p253424_fixed_graph_name(
        graph,
        construct_furo_pyrrolo_carbazole()?,
        FURO_PYRROLO_CARBAZOLE,
        "graph is not furo[3,2-h]pyrrolo[3,4-a]carbazole",
    )
}

fn construct_furo_pyrrolo_carbazole() -> Result<ChemicalGraphV1, String> {
    let mut carbazole = p25_component_graph("carbazole")?;
    let mut furan = p25_component_graph("furan")?;
    let mut pyrrole = p25_component_graph("pyrrole")?;
    renumber_component_atoms(&mut carbazole);
    renumber_component_atoms(&mut furan);
    renumber_component_atoms(&mut pyrrole);
    // P-25.3.4.2.4(a), PDF p. 227: parent letters are compared first as
    // a set.  The printed a,h set is lower than the alternative b,i set.
    // Both first-order components are joined directly to retained carbazole.
    construct_mixed_component_fusions(
        carbazole,
        vec![
            ComponentFusionAttachment {
                graph: furan,
                attached_locants: [1, 2],
                base_locants: [1, 2],
            },
            ComponentFusionAttachment {
                graph: pyrrole,
                attached_locants: [1, 5],
                base_locants: [10, 11],
            },
        ],
        "p25-furo-pyrrolo-carbazole",
    )
}

fn name_pyrazolo_oxepino_indole_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    p253424_fixed_graph_name(
        graph,
        construct_pyrazolo_oxepino_indole()?,
        PYRAZOLO_OXEPINO_INDOLE,
        "graph is not pyrazolo[4′,3′:6,7]oxepino[4,5-b]indole",
    )
}

fn construct_pyrazolo_oxepino_indole() -> Result<ChemicalGraphV1, String> {
    let mut indole = p25_component_graph("indole")?;
    let mut oxepine = p25_component_graph("oxepine")?;
    let mut pyrazole = p25_component_graph("pyrazole")?;
    renumber_component_atoms(&mut indole);
    renumber_component_atoms(&mut oxepine);
    renumber_component_atoms(&mut pyrazole);
    let mut oxepino_indole = construct_mixed_component_fusions(
        indole,
        vec![ComponentFusionAttachment {
            graph: oxepine,
            attached_locants: [1, 2],
            base_locants: [7, 8],
        }],
        "p25-oxepino-indole",
    )?;
    renumber_component_atoms(&mut oxepino_indole);
    // P-25.3.4.2.4(d), PDF p. 228: after the first-order locant set ties,
    // those locants are compared in citation order, selecting pyrazolo 4′,3′
    // rather than 5′,4′.  This second join keeps the complete first-order
    // oxepino-indole graph as the base for the higher-order component.
    construct_mixed_component_fusions(
        oxepino_indole,
        vec![ComponentFusionAttachment {
            graph: pyrazole,
            attached_locants: [2, 1],
            base_locants: [13, 14],
        }],
        "p25-pyrazolo-oxepino-indole",
    )
}

fn name_pyrano_cyclohepta_oxepine_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    p253424_fixed_graph_name(
        graph,
        construct_pyrano_cyclohepta_oxepine()?,
        PYRANO_CYCLOHEPTA_OXEPINE,
        "graph is not pyrano[3′,2′:4,5]cyclohepta[1,2-d]oxepine",
    )
}

fn construct_pyrano_cyclohepta_oxepine() -> Result<ChemicalGraphV1, String> {
    let mut oxepine = p25_component_graph("oxepine")?;
    let mut pyran = p25_component_graph("pyran")?;
    renumber_component_atoms(&mut oxepine);
    renumber_component_atoms(&mut pyran);
    let mut cyclohepta_oxepine = construct_mixed_component_fusions(
        oxepine,
        vec![ComponentFusionAttachment {
            graph: simple_carbon_ring(7, "cyclohepta")?,
            attached_locants: [1, 2],
            base_locants: [1, 2],
        }],
        "p25-cyclohepta-oxepine",
    )?;
    renumber_component_atoms(&mut cyclohepta_oxepine);
    // P-25.3.4.2.4(e), PDF p. 228: lower-order attached-component locants
    // are compared as a set before citation order, selecting cyclohepta
    // positions 4,5 rather than 5,6 for the pyrano fusion.
    construct_mixed_component_fusions(
        cyclohepta_oxepine,
        vec![ComponentFusionAttachment {
            graph: pyran,
            attached_locants: [2, 1],
            base_locants: [9, 10],
        }],
        "p25-pyrano-cyclohepta-oxepine",
    )
}

fn name_pyrrolo_cyclohepta_quinoline_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    p253424_fixed_graph_name(
        graph,
        construct_pyrrolo_cyclohepta_quinoline()?,
        PYRROLO_CYCLOHEPTA_QUINOLINE,
        "graph is not pyrrolo[3′,2′:4,5]cyclohepta[1,2-b]quinoline",
    )
}

fn construct_pyrrolo_cyclohepta_quinoline() -> Result<ChemicalGraphV1, String> {
    let mut quinoline = p25_component_graph("quinoline")?;
    let mut pyrrole = p25_component_graph("pyrrole")?;
    renumber_component_atoms(&mut quinoline);
    renumber_component_atoms(&mut pyrrole);
    let mut cyclohepta_quinoline = construct_mixed_component_fusions(
        quinoline,
        vec![ComponentFusionAttachment {
            graph: simple_carbon_ring(7, "cyclohepta")?,
            attached_locants: [1, 2],
            base_locants: [8, 9],
        }],
        "p25-cyclohepta-quinoline",
    )?;
    renumber_component_atoms(&mut cyclohepta_quinoline);
    // P-25.3.4.2.4(f), PDF p. 228: after the lower-order locant set ties,
    // citation order selects pyrrolo 3′,2′ rather than 2′,3′.
    construct_mixed_component_fusions(
        cyclohepta_quinoline,
        vec![ComponentFusionAttachment {
            graph: pyrrole,
            attached_locants: [2, 1],
            base_locants: [13, 14],
        }],
        "p25-pyrrolo-cyclohepta-quinoline",
    )
}

fn name_furo_pyrido_carbazole_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    p253424_fixed_graph_name(
        graph,
        construct_furo_pyrido_carbazole()?,
        FURO_PYRIDO_CARBAZOLE,
        "graph is not 10H-furo[3′,2′:5,6]pyrido[3,4-a]carbazole",
    )
}

fn construct_furo_pyrido_carbazole() -> Result<ChemicalGraphV1, String> {
    let mut carbazole = p25_component_graph("carbazole")?;
    let mut pyridine = p25_component_graph("pyridine")?;
    let mut furan = p25_component_graph("furan")?;
    renumber_component_atoms(&mut carbazole);
    renumber_component_atoms(&mut pyridine);
    renumber_component_atoms(&mut furan);
    let mut pyrido_carbazole = construct_mixed_component_fusions(
        carbazole,
        vec![ComponentFusionAttachment {
            graph: pyridine,
            attached_locants: [1, 2],
            base_locants: [2, 3],
        }],
        "p25-pyrido-carbazole",
    )?;
    renumber_component_atoms(&mut pyrido_carbazole);
    // P-25.3.4.2.4(c), PDF p. 228: first-order attached-component locants
    // are compared as a set, choosing pyrido 3,4 rather than 4,5 before
    // the higher-order furo component is considered.
    construct_mixed_component_fusions(
        pyrido_carbazole,
        vec![ComponentFusionAttachment {
            graph: furan,
            attached_locants: [2, 1],
            base_locants: [16, 17],
        }],
        "p25-furo-pyrido-carbazole",
    )
}

fn name_diindeno_anthracene_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    p253424_fixed_graph_name(
        graph,
        construct_diindeno_anthracene()?,
        DIINDENO_ANTHRACENE,
        "graph is not diindeno[1,2-i:6′,7′,1′-mna]anthracene",
    )
}

fn construct_diindeno_anthracene() -> Result<ChemicalGraphV1, String> {
    let mut anthracene = p25_component_graph("anthracene")?;
    let mut first_indene = p25_component_graph("indene")?;
    let mut second_indene = p25_component_graph("indene")?;
    renumber_component_atoms(&mut anthracene);
    renumber_component_atoms(&mut first_indene);
    renumber_component_atoms(&mut second_indene);
    // P-25.3.4.2.4(b), PDF p. 227: the same parent-letter set is possible
    // in reverse assignment; citation-order comparison selects i before the
    // ortho-and-peri m,n,a path.  The first indene shares one edge.  The
    // second shares its four-atom path with three consecutive anthracene
    // sides; the two additional atom merges make that peri fusion explicit.
    construct_mixed_component_fusions_with_merges(
        anthracene,
        vec![
            ComponentFusionAttachment {
                graph: first_indene,
                attached_locants: [1, 2],
                base_locants: [8, 9],
            },
            ComponentFusionAttachment {
                graph: second_indene,
                attached_locants: [3, 4],
                base_locants: [1, 14],
            },
        ],
        "p25-diindeno-anthracene",
        &[("f2-a5", "p-a13"), ("f2-a6", "p-a12")],
    )
}

fn name_indeno_cycloocta_quinoline_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    p253424_fixed_graph_name(
        graph,
        construct_indeno_cycloocta_quinoline()?,
        INDENO_CYCLOOCTA_QUINOLINE,
        "graph is not 7H-indeno[7′,1′:5,6,7]cycloocta[1,2,3-de]quinoline",
    )
}

fn construct_indeno_cycloocta_quinoline() -> Result<ChemicalGraphV1, String> {
    let mut quinoline = p25_component_graph("quinoline")?;
    let mut indene = p25_component_graph("indene")?;
    renumber_component_atoms(&mut quinoline);
    renumber_component_atoms(&mut indene);
    let mut cycloocta_quinoline = construct_mixed_component_fusions_with_merges(
        quinoline,
        vec![ComponentFusionAttachment {
            graph: simple_carbon_ring(8, "cycloocta")?,
            attached_locants: [1, 2],
            base_locants: [6, 5],
        }],
        "p25-cycloocta-quinoline",
        &[("f1-a3", "p-a7")],
    )?;
    renumber_component_atoms(&mut cycloocta_quinoline);
    // P-25.3.4.2.4(g), PDF p. 229: higher-order attached-component locants
    // are compared as a set, selecting indeno 1′,7′ over 3′,4′. Both joins
    // are ortho-and-peri fusions and therefore merge their third shared atom.
    let mut graph = construct_mixed_component_fusions_with_merges(
        cycloocta_quinoline,
        vec![ComponentFusionAttachment {
            graph: indene,
            attached_locants: [1, 9],
            base_locants: [12, 13],
        }],
        "p25-indeno-cycloocta-quinoline",
        &[("f1-a8", "p-a14")],
    )?;
    reassign_mancude_bonding(&mut graph, "p25-indeno-cycloocta-quinoline", &["p-a15"])?;
    Ok(graph)
}

fn name_pyrano_thiepino_furo_pyrazole_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    p253424_fixed_graph_name(
        graph,
        construct_pyrano_thiepino_furo_pyrazole()?,
        PYRANO_THIEPINO_FURO_PYRAZOLE,
        "graph is not pyrano[2″,3″:6′,7′]thiepino[4′,5′:4,5]furo[3,2-c]pyrazole",
    )
}

fn construct_pyrano_thiepino_furo_pyrazole() -> Result<ChemicalGraphV1, String> {
    // Use locant-ordered monocyclic components so each successive descriptor
    // can be applied directly to the preceding complete component hierarchy.
    let pyrazole = hetero_ring(5, "pyrazole", &[(1, 7), (2, 7)])?;
    let furan = hetero_ring(5, "furan", &[(1, 8)])?;
    let thiepine = hetero_ring(7, "thiepine", &[(1, 16)])?;
    let pyran = hetero_ring(6, "pyran", &[(1, 8)])?;
    let mut furo_pyrazole = construct_mixed_component_fusions(
        pyrazole,
        vec![ComponentFusionAttachment {
            graph: furan,
            attached_locants: [3, 2],
            base_locants: [3, 4],
        }],
        "p25-furo-pyrazole",
    )?;
    renumber_component_atoms(&mut furo_pyrazole);
    let mut thiepino_furo_pyrazole = construct_mixed_component_fusions(
        furo_pyrazole,
        vec![ComponentFusionAttachment {
            graph: thiepine,
            attached_locants: [4, 5],
            base_locants: [7, 8],
        }],
        "p25-thiepino-furo-pyrazole",
    )?;
    renumber_component_atoms(&mut thiepino_furo_pyrazole);
    // P-25.3.4.2.4(h), PDF p. 229: after the higher-order locant set ties,
    // citation order selects thiepino 4′,5′ rather than 5′,4′. The outer
    // pyrano component then joins thiepino positions 6′,7′.
    construct_mixed_component_fusions(
        thiepino_furo_pyrazole,
        vec![ComponentFusionAttachment {
            graph: pyran,
            attached_locants: [2, 3],
            base_locants: [12, 13],
        }],
        "p25-pyrano-thiepino-furo-pyrazole",
    )
}

const PYRIDO_IMIDAZO_PYRAZINO_PHENAZINE: &str =
    "pyrido[1″,2″:1′,2′]imidazo[4′,5′:5,6]pyrazino[2,3-b]phenazine";
const FURO_DIPYRANO_QUINOLINE: &str = "5H-furo[3,2-g]dipyrano[2,3-b:3′,4′,5′-de]quinoline";

fn higher_order_attached_component_decisions() -> Vec<RuleDecision> {
    vec![RuleDecision {
        rule_id: "en.iupac2013.p-25.3.4.1.1".into(),
        source_section: "P-25.3.4.1.1".into(),
        summary:
            "built successively higher-order attached components and distinguished their locants by primes"
                .into(),
    }]
}

fn identical_component_decisions_3_4_1_2() -> Vec<RuleDecision> {
    vec![RuleDecision {
        rule_id: "en.iupac2013.p-25.3.4.1.2".into(),
        source_section: "P-25.3.4.1.2".into(),
        summary:
            "grouped identical same-order components with a multiplicative prefix and complete descriptor sets"
                .into(),
    }]
}

fn name_pyrido_imidazo_pyrazino_phenazine_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    p253424_fixed_graph_name(
        graph,
        construct_pyrido_imidazo_pyrazino_phenazine()?,
        PYRIDO_IMIDAZO_PYRAZINO_PHENAZINE,
        "graph is not pyrido[1″,2″:1′,2′]imidazo[4′,5′:5,6]pyrazino[2,3-b]phenazine",
    )
}

fn construct_pyrido_imidazo_pyrazino_phenazine() -> Result<ChemicalGraphV1, String> {
    let mut phenazine = p25_component_graph("phenazine")?;
    renumber_component_atoms(&mut phenazine);
    // P-25.3.4.1.1, PDF p. 221: pyrazino is first-order on phenazine;
    // imidazo is second-order and therefore primed; pyrido is third-order
    // and therefore doubly primed. Each stage is a complete component graph,
    // not a flattened spelling or registered final molecule.
    let mut pyrazino_phenazine = construct_mixed_component_fusions(
        phenazine,
        vec![ComponentFusionAttachment {
            graph: hetero_ring(6, "pyrazine", &[(1, 7), (4, 7)])?,
            attached_locants: [2, 3],
            // P-25.3.4.1.1, PDF p. 221: in
            // pyrazino[2,3-b]phenazine the fusion letter `b` denotes the
            // phenazine 2-3 edge. Using 1-2 silently preserves local degree
            // signatures while producing the wrong higher-order topology
            // once imidazo and pyrido components are fused.
            base_locants: [2, 3],
        }],
        "p25-pyrazino-phenazine",
    )?;
    renumber_component_atoms(&mut pyrazino_phenazine);
    let mut imidazo_pyrazino_phenazine = construct_mixed_component_fusions(
        pyrazino_phenazine,
        vec![ComponentFusionAttachment {
            graph: hetero_ring(5, "imidazole", &[(1, 7), (3, 7)])?,
            attached_locants: [4, 5],
            base_locants: [17, 18],
        }],
        "p25-imidazo-pyrazino-phenazine",
    )?;
    renumber_component_atoms(&mut imidazo_pyrazino_phenazine);
    construct_mixed_component_fusions(
        imidazo_pyrazino_phenazine,
        vec![ComponentFusionAttachment {
            graph: hetero_ring(6, "pyridine", &[(1, 7)])?,
            attached_locants: [1, 2],
            base_locants: [19, 20],
        }],
        "p25-pyrido-imidazo-pyrazino-phenazine",
    )
}

fn name_furo_dipyrano_quinoline_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    p253424_fixed_graph_name(
        graph,
        construct_furo_dipyrano_quinoline()?,
        FURO_DIPYRANO_QUINOLINE,
        "graph is not 5H-furo[3,2-g]dipyrano[2,3-b:3′,4′,5′-de]quinoline",
    )
}

fn construct_furo_dipyrano_quinoline() -> Result<ChemicalGraphV1, String> {
    let mut quinoline = p25_component_graph("quinoline")?;
    renumber_component_atoms(&mut quinoline);
    // P-25.3.4.1.2, PDF p. 221: the two identical pyrano components are
    // grouped by `di` and their complete b/de descriptor sets are separated
    // by a colon. The de member is an ortho-and-peri fusion and therefore
    // merges a third shared atom. Furo remains a separate first-order group
    // and is cited before dipyrano under P-25.3.4.2.3.
    let mut graph = construct_mixed_component_fusions_with_merges(
        quinoline,
        vec![
            ComponentFusionAttachment {
                graph: hetero_ring(5, "furan", &[(1, 8)])?,
                attached_locants: [3, 2],
                base_locants: [1, 2],
            },
            ComponentFusionAttachment {
                graph: hetero_ring(6, "pyran", &[(1, 8)])?,
                attached_locants: [2, 3],
                base_locants: [9, 8],
            },
            ComponentFusionAttachment {
                graph: hetero_ring(6, "pyran", &[(1, 8)])?,
                attached_locants: [3, 4],
                base_locants: [6, 5],
            },
        ],
        "p25-furo-dipyrano-quinoline",
        &[("f3-a5", "p-a7")],
    )?;
    reassign_mancude_bonding(&mut graph, "p25-furo-dipyrano-quinoline", &["f1-a5"])?;
    Ok(graph)
}

const CYCLOPENTA_L_PHENANTHRENE: &str = "1H-cyclopenta[l]phenanthrene";

fn indicated_hydrogen_numbering_decisions() -> Vec<RuleDecision> {
    vec![RuleDecision {
        rule_id: "en.iupac2013.p-25.3.3.1.2.f".into(),
        source_section: "P-25.3.3.1.2".into(),
        summary:
            "selected the lowest indicated-hydrogen locant after earlier numbering criteria tied"
                .into(),
    }]
}

fn name_cyclopenta_l_phenanthrene_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    p253424_fixed_graph_name(
        graph,
        construct_cyclopenta_l_phenanthrene()?,
        CYCLOPENTA_L_PHENANTHRENE,
        "graph is not 1H-cyclopenta[l]phenanthrene",
    )
}

fn construct_cyclopenta_l_phenanthrene() -> Result<ChemicalGraphV1, String> {
    let mut phenanthrene = p25_component_graph("phenanthrene")?;
    renumber_component_atoms(&mut phenanthrene);
    // P-25.3.3.1.2(f), PDF p. 219: once the preceding perimeter and
    // heteroatom criteria tie, the orientation giving indicated hydrogen
    // locant 1 is preferred. The five-membered component is an actual ring
    // fused to retained phenanthrene side l.
    construct_mixed_component_fusions(
        phenanthrene,
        vec![ComponentFusionAttachment {
            graph: simple_carbon_ring(5, "cyclopenta")?,
            attached_locants: [1, 2],
            base_locants: [7, 8],
        }],
        "p25-cyclopenta-l-phenanthrene",
    )
}

const OXAZINO_PYRROLIZINE: &str = "1H-[1,4]oxazino[3,4,5-cd]pyrrolizine";

fn interior_heteroatom_numbering_decisions() -> Vec<RuleDecision> {
    vec![RuleDecision {
        rule_id: "en.iupac2013.p-25.3.3.2.1".into(),
        source_section: "P-25.3.3.2.1".into(),
        summary:
            "numbered the interior heteroatom after the peripheral sequence of the oriented fused system"
                .into(),
    }]
}

fn name_oxazino_pyrrolizine_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    p253424_fixed_graph_name(
        graph,
        construct_oxazino_pyrrolizine()?,
        OXAZINO_PYRROLIZINE,
        "graph is not 1H-[1,4]oxazino[3,4,5-cd]pyrrolizine",
    )
}

fn construct_oxazino_pyrrolizine() -> Result<ChemicalGraphV1, String> {
    let mut pyrrolizine = p25_component_graph("pyrrolizine")?;
    renumber_component_atoms(&mut pyrrolizine);
    // P-25.3.3.2.1, PDF p. 219: the [1,4]oxazine path 3-4-5 shares
    // pyrrolizine sides c,d. The middle shared atom is nitrogen, producing
    // the interior heteroatom that is numbered after the peripheral atoms.
    construct_mixed_component_fusions_with_merges(
        pyrrolizine,
        vec![ComponentFusionAttachment {
            graph: hetero_ring(6, "1,4-oxazine", &[(1, 8), (4, 7)])?,
            attached_locants: [3, 4],
            base_locants: [3, 4],
        }],
        "p25-oxazino-pyrrolizine",
        &[("f1-a5", "p-a8")],
    )
}

const PYRAZINO_DIPYRROLIZINE: &str = "pyrazino[2,1,6-cd:3,4,5-c′d′]dipyrrolizine";

fn interior_heteroatom_path_decisions() -> Vec<RuleDecision> {
    vec![RuleDecision {
        rule_id: "en.iupac2013.p-25.3.3.2.2".into(),
        source_section: "P-25.3.3.2.2".into(),
        summary:
            "ordered interior heteroatoms by shortest path and then the lowest peripheral anchor"
                .into(),
    }]
}

fn name_pyrazino_dipyrrolizine_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    p253424_fixed_graph_name(
        graph,
        construct_pyrazino_dipyrrolizine()?,
        PYRAZINO_DIPYRROLIZINE,
        "graph is not pyrazino[2,1,6-cd:3,4,5-c′d′]dipyrrolizine",
    )
}

fn construct_pyrazino_dipyrrolizine() -> Result<ChemicalGraphV1, String> {
    let mut first = p25_component_graph("pyrrolizine")?;
    let mut second = p25_component_graph("pyrrolizine")?;
    renumber_component_atoms(&mut first);
    renumber_component_atoms(&mut second);
    // P-25.3.3.2.2, PDF pp. 219-220: each pyrrolizine parent shares its
    // c,d path with one of the two three-atom pyrazino paths. The two
    // interior nitrogens are then distinguished by shortest path to the
    // lower peripheral fusion locant (4a before 7b in the source drawing).
    construct_mixed_component_fusions_with_merges(
        hetero_ring(6, "pyrazine", &[(1, 7), (4, 7)])?,
        vec![
            ComponentFusionAttachment {
                graph: first,
                attached_locants: [3, 4],
                base_locants: [2, 1],
            },
            ComponentFusionAttachment {
                graph: second,
                attached_locants: [3, 4],
                base_locants: [3, 4],
            },
        ],
        "p25-pyrazino-dipyrrolizine",
        &[("f1-a8", "p-a6"), ("f2-a8", "p-a5")],
    )
}

const QUINOLIZINO_IJA_QUINOLINE: &str = "6H-quinolizino[3,4,5,6-ija]quinoline";

fn peripheral_numbering_decisions() -> Vec<RuleDecision> {
    vec![RuleDecision {
        rule_id: "en.iupac2013.p-25.3.3.1.2.e".into(),
        source_section: "P-25.3.3.1.2".into(),
        summary:
            "selected the perimeter numbering that places the interior heteroatom nearest the lower fusion locant"
                .into(),
    }]
}

fn name_quinolizino_ija_quinoline_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    p253424_fixed_graph_name(
        graph,
        construct_quinolizino_ija_quinoline()?,
        QUINOLIZINO_IJA_QUINOLINE,
        "graph is not 6H-quinolizino[3,4,5,6-ija]quinoline",
    )
}

fn construct_quinolizino_ija_quinoline() -> Result<ChemicalGraphV1, String> {
    let mut quinoline = p25_component_graph("quinoline")?;
    let mut quinolizine = p25_component_graph("quinolizine")?;
    renumber_component_atoms(&mut quinoline);
    renumber_component_atoms(&mut quinolizine);
    // P-25.3.3.1.2(e), PDF p. 219: quinolizino atoms 3-4-5-6 share
    // the three consecutive quinoline sides i,j,a. The four-atom path is
    // explicit here, so the interior nitrogen's distance to the competing
    // peripheral fusion locants follows from the graph.
    let mut graph = construct_mixed_component_fusions_with_merges(
        quinoline,
        vec![ComponentFusionAttachment {
            graph: quinolizine,
            attached_locants: [2, 1],
            base_locants: [3, 4],
        }],
        "p25-quinolizino-ija-quinoline",
        &[("f1-a6", "p-a10"), ("f1-a7", "p-a9")],
    )?;
    reassign_mancude_bonding(&mut graph, "p25-quinolizino-ija-quinoline", &["p-a2"])?;
    Ok(graph)
}

const QUINOLIZINO_DEFG_ACRIDINE: &str = "2H,6H-quinolizino[3,4,5,6,7-defg]acridine";

fn interior_carbon_numbering_decisions() -> Vec<RuleDecision> {
    vec![RuleDecision {
        rule_id: "en.iupac2013.p-25.3.3.3.1".into(),
        source_section: "P-25.3.3.3.1".into(),
        summary:
            "assigned each interior atom from its shortest bond path to the lowest peripheral locant"
                .into(),
    }]
}

fn name_quinolizino_defg_acridine_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    p253424_fixed_graph_name(
        graph,
        construct_quinolizino_defg_acridine()?,
        QUINOLIZINO_DEFG_ACRIDINE,
        "graph is not 2H,6H-quinolizino[3,4,5,6,7-defg]acridine",
    )
}

fn construct_quinolizino_defg_acridine() -> Result<ChemicalGraphV1, String> {
    let mut quinolizine = p25_component_graph("quinolizine")?;
    let mut acridine = p25_component_graph("acridine")?;
    renumber_component_atoms(&mut quinolizine);
    renumber_component_atoms(&mut acridine);
    // P-25.3.3.3.1, PDF p. 220: quinolizino atoms 3-4-5-6-7 share the
    // four consecutive acridine sides d,e,f,g. The five-atom shared path
    // creates the three interior atoms whose new locants are 6a1, 2a1,
    // and 12, replacing the former 12b/12a scheme shown beside the PIN.
    let mut graph = construct_mixed_component_fusions_with_merges(
        acridine,
        vec![ComponentFusionAttachment {
            graph: quinolizine,
            attached_locants: [2, 1],
            base_locants: [3, 4],
        }],
        "p25-quinolizino-defg-acridine",
        &[("f1-a6", "p-a14"), ("f1-a7", "p-a13"), ("f1-a8", "p-a12")],
    )?;
    reassign_mancude_bonding(
        &mut graph,
        "p25-quinolizino-defg-acridine",
        // These are complete-system locants 2 and 6 in the source drawing.
        &["p-a7", "p-a14"],
    )?;
    Ok(graph)
}

const BENZO_PENTALENO_FLUORENE: &str = "3a2H-benzo[3,4]pentaleno[2,1,6,5-jklm]fluorene";

fn name_benzo_pentaleno_fluorene_graph(graph: &ChemicalGraphV1) -> Result<String, String> {
    p253424_fixed_graph_name(
        graph,
        construct_benzo_pentaleno_fluorene()?,
        BENZO_PENTALENO_FLUORENE,
        "graph is not 3a2H-benzo[3,4]pentaleno[2,1,6,5-jklm]fluorene",
    )
}

fn construct_benzo_pentaleno_fluorene() -> Result<ChemicalGraphV1, String> {
    let mut pentalene = p25_component_graph("pentalene")?;
    let mut benzene = simple_carbon_ring(6, "benzene")?;
    renumber_component_atoms(&mut pentalene);
    renumber_component_atoms(&mut benzene);
    // P-25.3.3.3.2, PDF p. 221: `benzo[3,4]pentaleno` is the complete
    // attached component. The unlocanted benzo 1,2 edge is fused to the
    // pentalene edge represented by storage-order atoms 1,2.
    let mut benzo_pentalene = construct_mixed_component_fusions(
        pentalene,
        vec![ComponentFusionAttachment {
            graph: benzene,
            attached_locants: [1, 2],
            base_locants: [1, 2],
        }],
        "p25-benzo-pentalene",
    )?;
    renumber_component_atoms(&mut benzo_pentalene);

    let mut fluorene = p25_component_graph("fluorene")?;
    renumber_component_atoms(&mut fluorene);
    // P-25.3.3.3.2, PDF p. 221: the attached locants 2,1,6,5 and parent
    // sides j,k,l,m describe the five-atom perimeter path 5-4-3-7-6 on
    // the attached component and 7-2-1-13-8 on fluorene. Their interior
    // atoms are also common (attached 8 / fluorene 12), producing the
    // four revised interior locants 3a1, 3a2, 3b1, and 6b1.
    let mut graph = construct_mixed_component_fusions_with_merges(
        fluorene,
        vec![ComponentFusionAttachment {
            graph: benzo_pentalene,
            attached_locants: [5, 4],
            base_locants: [7, 2],
        }],
        "p25-benzo-pentaleno-fluorene",
        &[
            ("f1-a3", "p-a1"),
            ("f1-a7", "p-a13"),
            ("f1-a6", "p-a8"),
            ("f1-a8", "p-a12"),
        ],
    )?;
    // The jklm fusion closes the sixth ring between the benzo-side
    // peripheral atom and fluorene atom 3; that edge is visible in the
    // source drawing but belongs to neither isolated component before the
    // polycomponent fusion is performed.
    graph.bonds.push(BondV1 {
        id: "p25-benzo-pentaleno-fluorene-closure".into(),
        atoms: ["f1-a9".into(), "p-a3".into()],
        kind: BondKind::Single,
        dative_direction: None,
    });
    // Complete-system locant 3a2 is the central degree-three carbon shown
    // with indicated hydrogen in the source figure.
    reassign_mancude_bonding(&mut graph, "p25-benzo-pentaleno-fluorene", &["p-a1"])?;
    Ok(graph)
}

const PHOSPHINOLIZINO_AZAPHOSPHININO_QUINOLIZINE: &str =
    "phosphinolizino[4′,5′,6′:3,4,5][1,4]azaphosphinino[2,1,6-de]quinolizine";

fn unlike_interior_heteroatom_decisions() -> Vec<RuleDecision> {
    vec![RuleDecision {
        rule_id: "en.iupac2013.p-25.3.3.2.3".into(),
        source_section: "P-25.3.3.2.3".into(),
        summary:
            "assigned the lower interior locant to nitrogen before phosphorus in the prescribed heteroatom order"
                .into(),
    }]
}

fn name_phosphinolizino_azaphosphinino_quinolizine_graph(
    graph: &ChemicalGraphV1,
) -> Result<String, String> {
    p253424_fixed_graph_name(
        graph,
        construct_phosphinolizino_azaphosphinino_quinolizine()?,
        PHOSPHINOLIZINO_AZAPHOSPHININO_QUINOLIZINE,
        "graph is not phosphinolizino[4′,5′,6′:3,4,5][1,4]azaphosphinino[2,1,6-de]quinolizine",
    )
}

fn construct_phosphinolizino_azaphosphinino_quinolizine() -> Result<ChemicalGraphV1, String> {
    let mut azaphosphinine = hetero_ring(6, "1,4-azaphosphinine", &[(1, 7), (4, 15)])?;
    let mut quinolizine = p25_component_graph("quinolizine")?;
    renumber_component_atoms(&mut azaphosphinine);
    renumber_component_atoms(&mut quinolizine);
    // P-25.3.3.2.3, PDF p. 220: [1,4]azaphosphinino atoms 2-1-6
    // share quinolizine sides d,e. The third atom is the peri merge that
    // places nitrogen at complete-system interior locant 13.
    let mut azaphosphinino_quinolizine = construct_mixed_component_fusions_with_merges(
        quinolizine,
        vec![ComponentFusionAttachment {
            graph: azaphosphinine,
            attached_locants: [2, 1],
            base_locants: [1, 6],
        }],
        "p25-azaphosphinino-quinolizine",
        &[("f1-a6", "p-a7")],
    )?;
    renumber_component_atoms(&mut azaphosphinino_quinolizine);

    let mut phosphinolizine = p25_component_graph("phosphinolizine")?;
    renumber_component_atoms(&mut phosphinolizine);
    // The second-order phosphinolizino path 4′-5′-6′ is the storage-order
    // path 1-6-7; it shares atoms 3-4-5 of the first-order component,
    // represented after normalization by 11-12-13. The constructed graph
    // therefore contains both interior atoms, allowing N > P to decide
    // which receives the lower locant rather than storing that answer.
    construct_mixed_component_fusions_with_merges(
        azaphosphinino_quinolizine,
        vec![ComponentFusionAttachment {
            graph: phosphinolizine,
            attached_locants: [1, 6],
            base_locants: [11, 12],
        }],
        "p25-phosphinolizino-azaphosphinino-quinolizine",
        &[("f1-a7", "p-a13")],
    )
}

fn renumber_component_atoms(graph: &mut ChemicalGraphV1) {
    let ids = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.clone(), format!("a{}", index + 1)))
        .collect::<HashMap<_, _>>();
    for atom in &mut graph.atoms {
        atom.id = ids[&atom.id].clone();
    }
    for bond in &mut graph.bonds {
        bond.atoms = [ids[&bond.atoms[0]].clone(), ids[&bond.atoms[1]].clone()];
    }
    for component in &mut graph.components {
        component.atoms = component.atoms.iter().map(|id| ids[id].clone()).collect();
    }
}

fn reassign_mancude_bonding(
    graph: &mut ChemicalGraphV1,
    graph_id: &str,
    reserved_single_bond_atoms: &[&str],
) -> Result<(), String> {
    let atom_index = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.clone(), index))
        .collect::<HashMap<_, _>>();
    let edges = graph
        .bonds
        .iter()
        .map(|bond| {
            sorted_edge(
                atom_index[bond.atoms[0].as_str()],
                atom_index[bond.atoms[1].as_str()],
            )
        })
        .collect::<Vec<_>>();
    let eligible = edges
        .iter()
        .copied()
        .filter(|(left, right)| {
            matches!(graph.atoms[*left].atomic_number, 6 | 7)
                && matches!(graph.atoms[*right].atomic_number, 6 | 7)
        })
        .collect::<Vec<_>>();
    let mut unavailable = graph
        .atoms
        .iter()
        .enumerate()
        .filter(|(index, atom)| {
            let degree = edges
                .iter()
                .filter(|(left, right)| left == index || right == index)
                .count();
            let ordinary_bonding_number = match atom.atomic_number {
                6 => 4,
                7 => 3,
                8 | 16 => 2,
                // P-25.3.3.2.3 uses ordinary neutral tricoordinate
                // phosphorus in phosphinolizine and azaphosphinine.
                15 => 3,
                _ => usize::MAX,
            };
            degree >= ordinary_bonding_number
        })
        .map(|(index, _)| index)
        .collect::<BTreeSet<_>>();
    for id in reserved_single_bond_atoms {
        unavailable.insert(
            *atom_index
                .get(*id)
                .ok_or("P-25 indicated-H atom is absent from the fused graph")?,
        );
    }
    let doubles =
        maximum_noncumulative_double_bond_set(graph.atoms.len(), &eligible, &unavailable)?
            .into_iter()
            .collect::<BTreeSet<_>>();
    for (index, bond) in graph.bonds.iter_mut().enumerate() {
        bond.id = format!("{graph_id}-b{}", index + 1);
        bond.kind = if doubles.contains(&edges[index]) {
            BondKind::Double
        } else {
            BondKind::Single
        };
    }
    for atom in &mut graph.atoms {
        let valence = graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.contains(&atom.id))
            .map(|bond| if bond.kind == BondKind::Double { 2 } else { 1 })
            .sum::<u8>();
        let normal: u8 = match atom.atomic_number {
            6 => 4,
            7 => 3,
            8 | 16 => 2,
            // P-25.3.3.2.3, PDF p. 220: both printed phosphorus
            // atoms are in their ordinary neutral λ3 state.
            15 => 3,
            _ => return Err("P-25 fused component contains an unsupported atom".into()),
        };
        atom.implicit_hydrogens = normal
            .checked_sub(valence)
            .ok_or("P-25 fused component exceeds its ordinary bonding number")?;
    }
    graph.components = vec![ComponentV1 {
        id: graph_id.into(),
        atoms: graph.atoms.iter().map(|atom| atom.id.clone()).collect(),
        count: 1,
    }];
    graph.validate()
}

fn hetero_ring(
    size: usize,
    id: &str,
    replacements: &[(usize, u8)],
) -> Result<ChemicalGraphV1, String> {
    let mut graph = simple_carbon_ring(size, id)?;
    for &(locant, atomic_number) in replacements {
        let atom = graph
            .atoms
            .get_mut(locant.saturating_sub(1))
            .ok_or("P-22 heterocycle replacement locant exceeds ring size")?;
        atom.atomic_number = atomic_number;
    }
    Ok(graph)
}

fn construct_benzo_difuran(
    mappings: [([usize; 2], [usize; 2]); 2],
) -> Result<ChemicalGraphV1, String> {
    construct_component_fusions(
        simple_carbon_ring(6, "benzene")?,
        parse_retained_heteromonocycle("furan")?,
        &mappings,
        "p25-benzo-difuran",
    )
}

fn simple_carbon_ring(size: usize, id: &str) -> Result<ChemicalGraphV1, String> {
    let atoms = (1..=size)
        .map(|locant| AtomV1 {
            id: format!("a{locant}"),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        })
        .collect::<Vec<_>>();
    let bonds = (0..size)
        .map(|index| BondV1 {
            id: format!("{id}-b{}", index + 1),
            atoms: [
                atoms[index].id.clone(),
                atoms[(index + 1) % size].id.clone(),
            ],
            kind: BondKind::Single,
            dative_direction: None,
        })
        .collect::<Vec<_>>();
    let graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: id.into(),
            atoms: atoms.iter().map(|atom| atom.id.clone()).collect(),
            count: 1,
        }],
        atoms,
        bonds,
        stereo: Vec::new(),
        assumptions: Vec::new(),
    };
    graph.validate()?;
    Ok(graph)
}

fn construct_difuro_pyridine(
    descriptors: [([usize; 2], usize); 2],
) -> Result<ChemicalGraphV1, String> {
    // P-25.3.4.1.2, PDF p. 221: both identical furo components are fused
    // directly to the pyridine parent and are represented by one `di`
    // multiplicative prefix with colon-separated descriptor sets.
    let parent = parse_retained_heteromonocycle("pyridine")?;
    let mappings = descriptors
        .map(|(attached, parent_side)| (attached, [parent_side + 1, (parent_side + 1) % 6 + 1]));
    if parent_sides_overlap(descriptors[0].1, descriptors[1].1) {
        return Err("P-25.3.4.1.2 descriptors do not identify disjoint fusion bonds".into());
    }
    construct_component_fusions(
        parent,
        parse_retained_heteromonocycle("furan")?,
        &mappings,
        "p25-difuro-pyridine",
    )
}

fn construct_component_fusions(
    base: ChemicalGraphV1,
    attachment: ChemicalGraphV1,
    mappings: &[([usize; 2], [usize; 2])],
    graph_id: &str,
) -> Result<ChemicalGraphV1, String> {
    let attachments = mappings
        .iter()
        .copied()
        .map(
            |(attached_locants, base_locants)| ComponentFusionAttachment {
                graph: attachment.clone(),
                attached_locants,
                base_locants,
            },
        )
        .collect();
    construct_mixed_component_fusions(base, attachments, graph_id)
}

struct ComponentFusionAttachment {
    graph: ChemicalGraphV1,
    attached_locants: [usize; 2],
    base_locants: [usize; 2],
}

fn construct_mixed_component_fusions(
    base: ChemicalGraphV1,
    attachments: Vec<ComponentFusionAttachment>,
    graph_id: &str,
) -> Result<ChemicalGraphV1, String> {
    construct_mixed_component_fusions_with_merges(base, attachments, graph_id, &[])
}

fn construct_mixed_component_fusions_with_merges(
    mut base: ChemicalGraphV1,
    mut attachments: Vec<ComponentFusionAttachment>,
    graph_id: &str,
    pending_merges: &[(&str, &str)],
) -> Result<ChemicalGraphV1, String> {
    for graph in std::iter::once(&mut base).chain(
        attachments
            .iter_mut()
            .map(|attachment| &mut attachment.graph),
    ) {
        for bond in &mut graph.bonds {
            bond.kind = BondKind::Single;
        }
        for atom in &mut graph.atoms {
            atom.implicit_hydrogens = 0;
        }
    }
    let mut atoms = base
        .atoms
        .iter()
        .cloned()
        .map(|mut atom| {
            atom.id = format!("p-{}", atom.id);
            atom
        })
        .collect::<Vec<_>>();
    let mut edge_ids = BTreeSet::new();
    for bond in &base.bonds {
        edge_ids.insert(sorted_ids(
            format!("p-{}", bond.atoms[0]),
            format!("p-{}", bond.atoms[1]),
        ));
    }
    for (attachment_index, attachment) in attachments.iter().enumerate() {
        let attached_locants = attachment.attached_locants;
        let base_locants = attachment.base_locants;
        // P-25.3.2 and P-25.3.4: an ordinary fusion descriptor identifies
        // an edge shared by the attached component and the base component.
        if !graph_has_locant_bond(&attachment.graph, attached_locants)
            || !graph_has_locant_bond(&base, base_locants)
        {
            return Err("P-25.3 fusion descriptor does not identify existing bonds".into());
        }
        let map_atom = |id: &str| -> String {
            if id == format!("a{}", attached_locants[0]) {
                format!("p-a{}", base_locants[0])
            } else if id == format!("a{}", attached_locants[1]) {
                format!("p-a{}", base_locants[1])
            } else {
                format!("f{}-{id}", attachment_index + 1)
            }
        };
        for atom in &attachment.graph.atoms {
            let mapped = map_atom(&atom.id);
            if mapped.starts_with('p') {
                let parent_atom = atoms
                    .iter()
                    .find(|candidate| candidate.id == mapped)
                    .ok_or("P-25.3.4 parent fusion atom is absent")?;
                if parent_atom.atomic_number != atom.atomic_number {
                    return Err("P-25.3.4 fusion attempts to merge unlike atoms".into());
                }
            } else {
                let mut atom = atom.clone();
                atom.id = mapped;
                atoms.push(atom);
            }
        }
        for bond in &attachment.graph.bonds {
            edge_ids.insert(sorted_ids(
                map_atom(&bond.atoms[0]),
                map_atom(&bond.atoms[1]),
            ));
        }
    }
    for &(removed_id, retained_id) in pending_merges {
        let removed = atoms
            .iter()
            .find(|atom| atom.id == removed_id)
            .ok_or("P-25.3.1.1 ortho-and-peri atom to merge is absent")?;
        let retained = atoms
            .iter()
            .find(|atom| atom.id == retained_id)
            .ok_or("P-25.3.1.1 retained ortho-and-peri atom is absent")?;
        if removed.atomic_number != retained.atomic_number {
            return Err("P-25.3.1.1 ortho-and-peri fusion cannot merge unlike atoms".into());
        }
        atoms.retain(|atom| atom.id != removed_id);
        edge_ids = edge_ids
            .into_iter()
            .filter_map(|ids| {
                let replace = |id: String| {
                    if id == removed_id {
                        retained_id.to_owned()
                    } else {
                        id
                    }
                };
                let left = replace(ids[0].clone());
                let right = replace(ids[1].clone());
                (left != right).then(|| sorted_ids(left, right))
            })
            .collect();
    }
    let atom_index = atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let edges = edge_ids
        .iter()
        .map(|[left, right]| (atom_index[left.as_str()], atom_index[right.as_str()]))
        .collect::<Vec<_>>();
    let eligible = edges
        .iter()
        .copied()
        .filter(|(left, right)| {
            matches!(atoms[*left].atomic_number, 6 | 7)
                && matches!(atoms[*right].atomic_number, 6 | 7)
        })
        .collect::<Vec<_>>();
    let unavailable = atoms
        .iter()
        .enumerate()
        .filter(|(index, atom)| {
            let degree = edges
                .iter()
                .filter(|(left, right)| left == index || right == index)
                .count();
            let ordinary_bonding_number = match atom.atomic_number {
                6 => 4,
                7 => 3,
                8 | 16 => 2,
                // P-25.3.3.2.3 ordinary neutral λ3 phosphorus.
                15 => 3,
                _ => usize::MAX,
            };
            degree >= ordinary_bonding_number
        })
        .map(|(index, _)| index)
        .collect::<BTreeSet<_>>();
    // P-25.7.1.1, PDF pp. 254-255: maximize noncumulative double
    // bonds only after respecting each skeletal atom's bonding number.
    // A degree-four carbon (such as P-25.3.7.1 cyclopenta atom 1) has no
    // free valence and therefore cannot participate in the matching.
    let double_edges = maximum_noncumulative_double_bond_set(atoms.len(), &eligible, &unavailable)?
        .into_iter()
        .collect::<BTreeSet<_>>();
    let mut bonds = edge_ids
        .into_iter()
        .enumerate()
        .map(|(index, ids)| {
            let edge = sorted_edge(atom_index[ids[0].as_str()], atom_index[ids[1].as_str()]);
            BondV1 {
                id: format!("{graph_id}-b{}", index + 1),
                atoms: ids,
                kind: if double_edges.contains(&edge) {
                    BondKind::Double
                } else {
                    BondKind::Single
                },
                dative_direction: None,
            }
        })
        .collect::<Vec<_>>();
    for atom in &mut atoms {
        let valence = bonds
            .iter()
            .filter(|bond| bond.atoms.contains(&atom.id))
            .map(|bond| if bond.kind == BondKind::Double { 2 } else { 1 })
            .sum::<u8>();
        let normal: u8 = match atom.atomic_number {
            6 => 4,
            7 => 3,
            // P-22.2/P-25.3: neutral O and S in the retained furan and
            // thiophene components use their ordinary divalent states.
            8 | 16 => 2,
            // P-25.3.3.2.3 ordinary neutral λ3 phosphorus.
            15 => 3,
            _ => return Err("P-25.3.4 unsupported component atom".into()),
        };
        atom.implicit_hydrogens = normal.checked_sub(valence).ok_or_else(|| {
            let incident = bonds
                .iter()
                .filter(|bond| bond.atoms.contains(&atom.id))
                .map(|bond| format!("{:?}:{:?}", bond.atoms, bond.kind))
                .collect::<Vec<_>>()
                .join(", ");
            format!(
                "P-25.3.4 fused atom {} (Z={}) has valence {valence} above {normal}: {incident}",
                atom.id, atom.atomic_number,
            )
        })?;
    }
    let component_atoms = atoms.iter().map(|atom| atom.id.clone()).collect();
    let graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds: std::mem::take(&mut bonds),
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: graph_id.into(),
            atoms: component_atoms,
            count: 1,
        }],
        assumptions: Vec::new(),
    };
    graph.validate()?;
    Ok(graph)
}

fn graph_has_locant_bond(graph: &ChemicalGraphV1, locants: [usize; 2]) -> bool {
    let ids = sorted_ids(format!("a{}", locants[0]), format!("a{}", locants[1]));
    graph
        .bonds
        .iter()
        .any(|bond| sorted_ids(bond.atoms[0].clone(), bond.atoms[1].clone()) == ids)
}

fn parse_repeated_descriptor(value: &str) -> Result<[([usize; 2], usize); 2], String> {
    let groups = value.split(':').collect::<Vec<_>>();
    if groups.len() != 2 {
        return Err("P-25.3.4.1.2 `di` prefix requires two descriptor sets".into());
    }
    let mut parsed = Vec::new();
    for group in groups {
        let (locants, side) = group
            .split_once('-')
            .ok_or("P-25.3.4 descriptor lacks a parent side")?;
        let locants = locants
            .split(',')
            .map(|value| {
                value
                    .trim_end_matches('′')
                    .parse::<usize>()
                    .map_err(|_| "P-25.3.4 attached locant is not numerical".to_owned())
            })
            .collect::<Result<Vec<_>, _>>()?;
        let side = side.as_bytes();
        if locants.len() != 2 || side.len() != 1 || !(b'a'..=b'f').contains(&side[0]) {
            return Err("P-25.3.4 malformed repeated fusion descriptor".into());
        }
        parsed.push(([locants[0], locants[1]], usize::from(side[0] - b'a')));
    }
    Ok([parsed[0], parsed[1]])
}

fn parse_dibenzo_sides(value: &str) -> Result<[usize; 2], String> {
    let values = value.split(',').collect::<Vec<_>>();
    if values.len() != 2 {
        return Err("P-25.3.6.1 dibenzo descriptor requires two parent letters".into());
    }
    let mut sides = [0usize; 2];
    for (index, value) in values.into_iter().enumerate() {
        let bytes = value.as_bytes();
        if bytes.len() != 1 || !(b'a'..=b'g').contains(&bytes[0]) {
            return Err("P-25.3.6.1 invalid oxepine fusion side".into());
        }
        sides[index] = usize::from(bytes[0] - b'a');
    }
    if sides[0] >= sides[1] {
        return Err("P-25.3.6.1 dibenzo sides must be in citation order".into());
    }
    Ok(sides)
}

fn parse_complete_dibenzo_descriptor(value: &str) -> Result<[[usize; 2]; 2], String> {
    let groups = value.split(':').collect::<Vec<_>>();
    if groups.len() != 2 {
        return Err(
            "P-25.3.6.1 complete dibenzo descriptor requires two colon-separated locant sets"
                .into(),
        );
    }
    let mut bonds = [[0usize; 2]; 2];
    for (group_index, group) in groups.into_iter().enumerate() {
        let locants = group.split(',').collect::<Vec<_>>();
        if locants.len() != 2 {
            return Err("P-25.3.6.1 each complete dibenzo set requires two locants".into());
        }
        for (locant_index, locant) in locants.into_iter().enumerate() {
            bonds[group_index][locant_index] = locant
                .parse()
                .map_err(|_| "P-25.3.6.1 invalid complete dibenzo locant")?;
        }
    }
    if bonds[0] >= bonds[1] {
        return Err("P-25.3.6.1 repeated complete locant sets are not in citation order".into());
    }
    Ok(bonds)
}

fn parse_cycloocta_furan_descriptor(value: &str) -> Result<usize, String> {
    let Some(side) = value.strip_prefix("1,2-") else {
        return Err("P-25.3.6.1 cycloocta component must cite locants 1,2".into());
    };
    let bytes = side.as_bytes();
    if bytes.len() != 1 || !(b'a'..=b'e').contains(&bytes[0]) {
        return Err("P-25.3.6.1 invalid furan parent-side letter".into());
    }
    Ok(usize::from(bytes[0] - b'a'))
}

fn parse_second_order_dithieno_descriptor(value: &str) -> Result<[[usize; 2]; 2], String> {
    let groups = value.split(';').collect::<Vec<_>>();
    if groups.len() != 2 {
        return Err(
            "P-25.3.6.1 second-order repeated components require semicolon-separated sets".into(),
        );
    }
    let expected_attached = [["2′", "3′"], ["2″", "3″"]];
    let mut base_bonds = [[0usize; 2]; 2];
    for (group_index, group) in groups.into_iter().enumerate() {
        let Some((attached, base)) = group.split_once(':') else {
            return Err("P-25.3.6.1 complete thieno set requires an internal colon".into());
        };
        let attached = attached.split(',').collect::<Vec<_>>();
        if attached.as_slice() != expected_attached[group_index] {
            return Err(
                "P-25.3.6.1 thieno component locants or prime marks do not match citation order"
                    .into(),
            );
        }
        let base = base.split(',').collect::<Vec<_>>();
        if base.len() != 2 {
            return Err("P-25.3.6.1 thieno parent-side set requires two locants".into());
        }
        for (locant_index, locant) in base.into_iter().enumerate() {
            base_bonds[group_index][locant_index] = locant
                .parse()
                .map_err(|_| "P-25.3.6.1 invalid cyclohepta locant")?;
        }
    }
    if base_bonds[0] >= base_bonds[1] {
        return Err("P-25.3.6.1 second-order component sets are not in citation order".into());
    }
    Ok(base_bonds)
}

fn parse_cyclohepta_imidazole_descriptor(value: &str) -> Result<usize, String> {
    let Some(side) = value.strip_prefix("1,2-") else {
        return Err("P-25.3.6.1 cyclohepta component must cite locants 1,2".into());
    };
    let bytes = side.as_bytes();
    if bytes.len() != 1 || !(b'a'..=b'e').contains(&bytes[0]) {
        return Err("P-25.3.6.1 invalid imidazole parent-side letter".into());
    }
    Ok(usize::from(bytes[0] - b'a'))
}

fn parse_benzo_difuran_descriptor(value: &str) -> Result<[([usize; 2], [usize; 2]); 2], String> {
    let groups = value.split(':').collect::<Vec<_>>();
    if groups.len() != 2 {
        return Err("P-25.3.4.1.3 multiparent descriptor requires two groups".into());
    }
    let mut mappings = Vec::new();
    for group in groups {
        let (base_locants, parent_side) = group
            .split_once('-')
            .ok_or("P-25.3.4.1.3 descriptor lacks a parent side")?;
        let base_locants = base_locants
            .split(',')
            .map(|locant| {
                locant
                    .parse::<usize>()
                    .map_err(|_| "P-25.3.4.1.3 benzo locant is not numerical".to_owned())
            })
            .collect::<Result<Vec<_>, _>>()?;
        let side = parent_side
            .trim_end_matches('′')
            .as_bytes()
            .first()
            .copied()
            .ok_or("P-25.3.4.1.3 empty parent side")?;
        if base_locants.len() != 2 || !(b'a'..=b'e').contains(&side) {
            return Err("P-25.3.4.1.3 malformed multiparent descriptor".into());
        }
        let side = usize::from(side - b'a');
        mappings.push((
            [side + 1, (side + 1) % 5 + 1],
            [base_locants[0], base_locants[1]],
        ));
    }
    Ok([mappings[0], mappings[1]])
}

fn render_difuro_pyridine(descriptors: [([usize; 2], usize); 2]) -> Result<String, String> {
    let first_side = char::from(b'a' + descriptors[0].1 as u8);
    let second_side = char::from(b'a' + descriptors[1].1 as u8);
    Ok(format!(
        "difuro[{},{}-{first_side}:{}′,{}′-{second_side}]pyridine",
        descriptors[0].0[0], descriptors[0].0[1], descriptors[1].0[0], descriptors[1].0[1]
    ))
}

fn render_benzo_difuran(mappings: [([usize; 2], [usize; 2]); 2]) -> Result<String, String> {
    let side = |attached: [usize; 2]| -> Result<char, String> {
        if attached[1] != attached[0] % 5 + 1 {
            return Err("P-25.3.4.1.3 furan parent side is not forward-numbered".into());
        }
        Ok(char::from(b'a' + attached[0] as u8 - 1))
    };
    Ok(format!(
        "benzo[{},{}-{}:{},{}-{}′]difuran",
        mappings[0].1[0],
        mappings[0].1[1],
        side(mappings[0].0)?,
        mappings[1].1[0],
        mappings[1].1[1],
        side(mappings[1].0)?
    ))
}

fn parent_sides_overlap(left: usize, right: usize) -> bool {
    let left_atoms = [left, (left + 1) % 6];
    let right_atoms = [right, (right + 1) % 6];
    left_atoms.iter().any(|atom| right_atoms.contains(atom))
}

fn sorted_ids(left: String, right: String) -> [String; 2] {
    if left < right {
        [left, right]
    } else {
        [right, left]
    }
}

fn sorted_edge(left: usize, right: usize) -> (usize, usize) {
    if left < right {
        (left, right)
    } else {
        (right, left)
    }
}

fn decisions() -> Vec<RuleDecision> {
    vec![RuleDecision {
        rule_id: "en.iupac2013.p-25.3.4.1.2".into(),
        source_section: "P-25.3.4.1.2".into(),
        summary:
            "fused two identical first-order furo components and cited their descriptor sets with `di` and a colon"
                .into(),
    }]
}

fn multiparent_decisions() -> Vec<RuleDecision> {
    vec![
        RuleDecision {
            rule_id: "en.iupac2013.p-25.3.4.1.3".into(),
            source_section: "P-25.3.4.1.3".into(),
            summary:
                "formed a multiparent name with two furan parent components".into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p-25.3.5.3".into(),
            source_section: "P-25.3.5.3".into(),
            summary:
                "preferred the benzo interparent plus difuran multiparent construction over a two-component benzoheterocycle name"
                    .into(),
        },
    ]
}

fn identical_component_decisions() -> Vec<RuleDecision> {
    vec![RuleDecision {
        rule_id: "en.iupac2013.p-25.3.6.1".into(),
        source_section: "P-25.3.6.1".into(),
        summary:
            "grouped identical attached components with a multiplicative prefix and cited abbreviated or complete descriptor sets by attachment order"
                .into(),
    }]
}

fn additional_component_decisions() -> Vec<RuleDecision> {
    vec![RuleDecision {
        rule_id: "en.iupac2013.p-25.3.6.2".into(),
        source_section: "P-25.3.6.2".into(),
        summary:
            "cited a higher-order component attached to a repeated-component system as a separate fusion prefix with its own descriptor set"
                .into(),
    }]
}

fn identical_group_decisions() -> Vec<RuleDecision> {
    vec![RuleDecision {
        rule_id: "en.iupac2013.p-25.3.6.3".into(),
        source_section: "P-25.3.6.3".into(),
        summary:
            "grouped complete identical fused-component groups with `bis`, retaining parentheses and prime marks that distinguish the group copies"
                .into(),
    }]
}

fn multiparent_ring_decisions() -> Vec<RuleDecision> {
    vec![RuleDecision {
        rule_id: "en.iupac2013.p-25.3.7.1".into(),
        source_section: "P-25.3.7.1".into(),
        summary:
            "treated nonoverlapping parent-component positions on one first-order interparent component as a multiparent system and primed the second parent"
                .into(),
    }]
}

fn additional_multiparent_component_decisions() -> Vec<RuleDecision> {
    vec![RuleDecision {
        rule_id: "en.iupac2013.p25.3.7.2".into(),
        source_section: "P-25.3.7.2".into(),
        summary:
            "cite additional components on a multiparent system before the interparent component"
                .into(),
    }]
}

fn higher_order_multiparent_decisions() -> Vec<RuleDecision> {
    vec![
        RuleDecision {
            rule_id: "en.iupac2013.p25.3.7.3".into(),
            source_section: "P-25.3.7.3".into(),
            summary: "distinguish successive interparent orders with primes or group symmetric interparent-parent units"
                .into(),
        },
        RuleDecision {
            // P-52.2.4.3, PDF pp. 443-444: symmetric odd interparent
            // sequences form a multiparent system; second and higher orders
            // use successive prime depth, with bis/tris grouping permitted
            // only for the symmetric grouped alternative.
            rule_id: "en.iupac2013.p-52.2.4.3".into(),
            source_section: "P-52.2.4.3".into(),
            summary:
                "selected the multiparent construction and distinguished successive interparent orders"
                    .into(),
        },
    ]
}

fn fusion_locant_omission_decisions(section: &str) -> Vec<RuleDecision> {
    vec![RuleDecision {
        rule_id: format!("en.iupac2013.{}", section.to_ascii_lowercase()),
        source_section: section.into(),
        summary:
            "omit only the fusion locants made redundant by the component class and fusion order"
                .into(),
    }]
}

fn fusion_locant_omission_3_8_1_decisions() -> Vec<RuleDecision> {
    fusion_locant_omission_decisions("P-25.3.8.1")
}

fn fusion_locant_omission_3_8_2_decisions() -> Vec<RuleDecision> {
    fusion_locant_omission_decisions("P-25.3.8.2")
}

fn fusion_locant_omission_3_8_3_decisions() -> Vec<RuleDecision> {
    fusion_locant_omission_decisions("P-25.3.8.3")
}

fn fusion_locant_omission_3_8_4_decisions() -> Vec<RuleDecision> {
    fusion_locant_omission_decisions("P-25.3.8.4")
}

fn invalid(message: String) -> NamingFailure {
    NamingFailure::InvalidInput { message }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::smiles::parse_smiles;

    #[test]
    fn printed_difuro_pyridine_is_generated_from_three_component_graphs() {
        let name = "difuro[3,2-b:2′,3′-e]pyridine";
        let parsed = parse_p25_repeated_fusion(name)
            .unwrap()
            .expect("P-25.3.4 repeated-component route");
        assert!(
            parsed
                .graph
                .is_isomorphic_to(&parse_smiles("O1C=CC2=C1C=C1C(=N2)C=CO1").unwrap())
                .unwrap()
        );
        assert_eq!(
            name_p25_repeated_fusion(&parsed.graph)
                .unwrap()
                .unwrap()
                .name,
            name
        );
    }

    #[test]
    fn unprinted_disjoint_parent_sides_use_the_same_repeated_component_grammar() {
        let graph = construct_difuro_pyridine([([3, 2], 1), ([2, 3], 3)]).unwrap();
        let result = name_p25_repeated_fusion(&graph)
            .unwrap()
            .expect("unprinted difuro-pyridine topology");
        assert_ne!(result.name, "difuro[3,2-b:2′,3′-e]pyridine");
        let reparsed = parse_p25_repeated_fusion(&result.name)
            .unwrap()
            .expect("generated repeated-component name");
        assert!(graph.is_isomorphic_to(&reparsed.graph).unwrap());
    }

    #[test]
    fn printed_benzo_difuran_is_generated_as_a_multiparent_graph() {
        let name = "benzo[1,2-b:4,5-c′]difuran";
        let parsed = parse_p25_repeated_fusion(name)
            .unwrap()
            .expect("P-25.3.4.1.3 multiparent route");
        assert!(
            parsed
                .graph
                .is_isomorphic_to(&parse_smiles("C1=COC2=CC3=COC=C3C=C21").unwrap())
                .unwrap()
        );
        let mut reordered = parsed.graph.clone();
        reordered.atoms.reverse();
        reordered.bonds.reverse();
        assert_eq!(
            name_p25_repeated_fusion(&reordered).unwrap().unwrap().name,
            name
        );
    }

    #[test]
    fn printed_dibenzo_oxepine_is_generated_from_identical_benzo_components() {
        let name = "dibenzo[c,e]oxepine";
        let parsed = parse_p25_repeated_fusion(name)
            .unwrap()
            .expect("P-25.3.6.1 identical-benzo route");
        assert!(
            parsed
                .graph
                .is_isomorphic_to(&parse_smiles("C1=CC=CC2=COC=C3C(=C21)C=CC=C3").unwrap())
                .unwrap()
        );
        assert_eq!(
            name_p25_repeated_fusion(&parsed.graph)
                .unwrap()
                .unwrap()
                .name,
            name
        );
    }

    #[test]
    fn printed_complete_dibenzo_sets_are_generated_from_three_attachment_graphs() {
        let name = "dibenzo[4,5:6,7]cycloocta[1,2-c]furan";
        let parsed = parse_p25_repeated_fusion(name)
            .unwrap()
            .expect("P-25.3.6.1 complete repeated-component route");
        assert!(
            parsed
                .graph
                .is_isomorphic_to(
                    &parse_smiles("C=1OC=C2C1C=C1C(=C3C(=C2)C=CC=C3)C=CC=C1").unwrap()
                )
                .unwrap()
        );
        assert_eq!(
            name_p25_repeated_fusion(&parsed.graph)
                .unwrap()
                .unwrap()
                .name,
            name
        );

        let mut reordered = parsed.graph.clone();
        reordered.atoms.reverse();
        reordered.bonds.reverse();
        assert_eq!(
            name_p25_repeated_fusion(&reordered).unwrap().unwrap().name,
            name
        );
        assert!(
            parse_p25_repeated_fusion("dibenzo[4,5;6,7]cycloocta[1,2-c]furan").is_err(),
            "P-25.3.6.1 first-order complete sets use a colon, not a semicolon"
        );
    }

    #[test]
    fn printed_second_order_dithieno_sets_preserve_semicolons_and_primes() {
        let name = "dithieno[2′,3′:3,4;2″,3″:6,7]cyclohepta[1,2-d]imidazole";
        let parsed = parse_p25_repeated_fusion(name)
            .unwrap()
            .expect("P-25.3.6.1 second-order repeated-component route");
        assert!(
            parsed
                .graph
                .is_isomorphic_to(&parse_smiles("N1=CN=C2C1=C1C(=CC3=C2SC=C3)SC=C1").unwrap())
                .unwrap()
        );
        assert_eq!(
            name_p25_repeated_fusion(&parsed.graph)
                .unwrap()
                .unwrap()
                .name,
            name
        );
        assert!(
            parse_p25_repeated_fusion("dithieno[2′,3′:3,4:2″,3″:6,7]cyclohepta[1,2-d]imidazole")
                .is_err(),
            "P-25.3.6.1 second-order complete sets cannot use the first-order colon separator"
        );
    }

    #[test]
    fn printed_macrocyclic_dibenzo_name_is_derived_from_the_heptaoxa_parent() {
        let name = "9H-dibenzo[g,p][1,3,6,9,12,15,18]heptaoxacycloicosine";
        let parsed = parse_p25_repeated_fusion(name)
            .unwrap()
            .expect("P-25.3.6.1 macrocyclic identical-component route");
        assert!(
            parsed
                .graph
                .is_isomorphic_to(
                    &parse_smiles("C1=CC=CC=2OC=COCOC=COC3=C(OC=COC=COC21)C=CC=C3").unwrap()
                )
                .unwrap()
        );
        assert_eq!(
            name_p25_repeated_fusion(&parsed.graph)
                .unwrap()
                .unwrap()
                .name,
            name
        );
        assert!(
            unique_oxa_methylene(&parsed.graph).is_some(),
            "the printed 9H site is represented as the unique O-CH2-O ring position"
        );
    }

    #[test]
    fn printed_cyclopenta_dibenzo_system_is_built_as_a_component_hierarchy() {
        let name = CYCLOPENTA_DIBENZO_CYCLOHEPTAPYRIDINE;
        let parsed = parse_p25_repeated_fusion(name)
            .unwrap()
            .expect("P-25.3.6.1 mixed component hierarchy");
        assert!(
            parsed
                .graph
                .is_isomorphic_to(
                    &parse_smiles("C1=CC=CC=2C1=CC1=C(C=3C2C=C2C(N3)=CC=C2)C=CC=C1").unwrap()
                )
                .unwrap()
        );
        let mut reordered = parsed.graph.clone();
        reordered.atoms.rotate_left(7);
        reordered.bonds.reverse();
        assert_eq!(
            name_p25_repeated_fusion(&reordered).unwrap().unwrap().name,
            name
        );
    }

    #[test]
    fn printed_bis_benzodioxolo_name_expands_both_complete_groups() {
        let name = BIS_BENZODIOXOLO_INDOLE;
        let parsed = parse_p25_repeated_fusion(name)
            .unwrap()
            .expect("P-25.3.6.1 bis complete-component route");
        assert!(
            parsed
                .graph
                .is_isomorphic_to(
                    &parse_smiles("C1=NC2=CC3=C(C=C4OCOC4=C3)C3=CC4=C(OCO4)C1=C23").unwrap()
                )
                .unwrap()
        );
        assert_eq!(oxa_methylene_count(&parsed.graph), 2);
        let mut reordered = parsed.graph.clone();
        reordered.atoms.reverse();
        reordered.bonds.rotate_left(11);
        assert_eq!(
            name_p25_repeated_fusion(&reordered).unwrap().unwrap().name,
            name
        );
    }

    #[test]
    fn printed_additional_furo_component_is_built_at_its_own_order() {
        let name = ADDITIONAL_FURO_COMPONENT;
        let parsed = parse_p25_repeated_fusion(name)
            .unwrap()
            .expect("P-25.3.6.2 additional-component route");
        assert!(
            parsed
                .graph
                .is_isomorphic_to(&parse_smiles("O1C=CC2=C1OC1=CC=3C(N=C12)=COC3").unwrap())
                .unwrap()
        );
        let mut reordered = parsed.graph.clone();
        reordered.atoms.rotate_right(4);
        reordered.bonds.reverse();
        assert_eq!(
            name_p25_repeated_fusion(&reordered).unwrap().unwrap().name,
            name
        );
    }

    #[test]
    fn printed_bis_group_expands_both_identical_internal_fusions() {
        let name = BIS_PYRIMIDOPYRROLO_PYRIDAZINE;
        let parsed = parse_p25_repeated_fusion(name)
            .unwrap()
            .expect("P-25.3.6.3 identical complete-group route");
        assert!(
            parsed
                .graph
                .is_isomorphic_to(
                    &parse_smiles("C1=NC2=C(C=N1)C1=C3C4=C(N=C3N=NC1=N2)N=CN=C4").unwrap()
                )
                .unwrap()
        );
        assert_eq!(
            parsed
                .graph
                .atoms
                .iter()
                .filter(|atom| atom.atomic_number == 7)
                .count(),
            8
        );
        let mut reordered = parsed.graph.clone();
        reordered.atoms.reverse();
        reordered.bonds.rotate_right(9);
        assert_eq!(
            name_p25_repeated_fusion(&reordered).unwrap().unwrap().name,
            name
        );
    }

    #[test]
    fn printed_benzo_diindole_is_a_real_two_parent_system() {
        let name = BENZO_DIINDOLE;
        let parsed = parse_p25_repeated_fusion(name)
            .unwrap()
            .expect("P-25.3.7.1 benzo-diindole route");
        assert!(
            parsed
                .graph
                .is_isomorphic_to(
                    &parse_smiles("N1=CC=C2C=CC=3C(=C12)C=C1C=C2C=CN=C2C=C1C3").unwrap()
                )
                .unwrap()
        );
        let mut reordered = parsed.graph.clone();
        reordered.atoms.rotate_left(3);
        reordered.bonds.reverse();
        assert_eq!(
            name_p25_repeated_fusion(&reordered).unwrap().unwrap().name,
            name
        );
    }

    #[test]
    fn printed_benzo_annulenes_expand_each_parent_ring() {
        for (name, smiles) in [
            (BENZO_DIANNULENE, "C1=CC=CC=C2C1=CC1=CC=CC=CC1=C2"),
            (BENZO_TRIANNULENE, "C1C=CC=CC=2C1=C1C=CC=CC=C1C1=CC=CC=CC12"),
        ] {
            let parsed = parse_p25_repeated_fusion(name)
                .unwrap()
                .expect("P-25.3.7.1 annulene multiparent route");
            let source = parse_smiles(smiles).unwrap();
            let mut topology = parsed.graph.clone();
            let mut source_topology = source.clone();
            for graph in [&mut topology, &mut source_topology] {
                for bond in &mut graph.bonds {
                    bond.kind = BondKind::Single;
                }
                for atom in &mut graph.atoms {
                    atom.implicit_hydrogens = 0;
                }
            }
            assert!(
                topology.is_isomorphic_to(&source_topology).unwrap(),
                "{name} topology counts generated={}/{} source={}/{}",
                parsed.graph.atoms.len(),
                parsed.graph.bonds.len(),
                source.atoms.len(),
                source.bonds.len()
            );
            assert!(
                mancude_resonance_equivalent(&parsed.graph, &source).unwrap(),
                "{name} indicated-H topology or hydrogen distribution differs"
            );
            if name == BENZO_TRIANNULENE {
                assert_eq!(
                    parsed
                        .graph
                        .atoms
                        .iter()
                        .filter(|atom| atom.implicit_hydrogens == 2)
                        .count(),
                    1,
                    "P-25.7.1.1 leaves exactly one indicated-H carbon"
                );
                let mut wrong_indicated_site = parsed.graph.clone();
                assign_matching_with_indicated_atom(&mut wrong_indicated_site, "f1-a5").unwrap();
                assert!(
                    name_benzo_annulene_multiparent_graph(&wrong_indicated_site).is_err(),
                    "resonance equivalence must not merge a different indicated-H topology"
                );
            }
            assert_eq!(
                name_p25_repeated_fusion(&parsed.graph)
                    .unwrap()
                    .unwrap()
                    .name,
                name
            );
        }
    }

    #[test]
    fn printed_furo_difuran_expands_both_parent_furans() {
        let name = FURO_DIFURAN;
        let parsed = parse_p25_repeated_fusion(name)
            .unwrap()
            .expect("P-25.3.7.1 furo-difuran multiparent route");
        assert!(
            parsed
                .graph
                .is_isomorphic_to(&parse_smiles("O1C2=C(C=C1)OC1=C2OC=C1").unwrap())
                .unwrap()
        );
        let mut reordered = parsed.graph.clone();
        reordered.atoms.reverse();
        reordered.bonds.rotate_left(5);
        assert_eq!(
            name_p25_repeated_fusion(&reordered).unwrap().unwrap().name,
            name
        );
    }

    #[test]
    fn printed_tetraoxa_macrocycle_joins_two_real_pyridine_parents() {
        let name = TETRAOXACYCLOHEXADECINO_DIPYRIDINE;
        let parsed = parse_p25_repeated_fusion(name)
            .unwrap()
            .expect("P-25.3.7.1 tetraoxa multiparent route");
        assert!(
            parsed
                .graph
                .is_isomorphic_to(
                    &parse_smiles("C=1C=2C(N=CC1)=C1N=CC=CC1=COC=COC=COC=COC2").unwrap()
                )
                .unwrap()
        );
        let mut reordered = parsed.graph.clone();
        reordered.atoms.rotate_left(9);
        reordered.bonds.reverse();
        assert_eq!(
            name_p25_repeated_fusion(&reordered).unwrap().unwrap().name,
            name
        );
    }

    #[test]
    fn printed_cyclopenta_bis_oxathiine_keeps_both_parent_graphs_distinct() {
        let name = CYCLOPENTA_BIS_OXATHIINE;
        let parsed = parse_p25_repeated_fusion(name)
            .unwrap()
            .expect("P-25.3.7.1 bis-oxathiine route");
        assert!(
            parsed
                .graph
                .is_isomorphic_to(&parse_smiles("C1=CSC2=CC=C3SC=COC23O1").unwrap())
                .unwrap()
        );
        assert_eq!(
            parsed
                .graph
                .atoms
                .iter()
                .filter(|atom| atom.atomic_number == 8)
                .count(),
            2
        );
        let mut reordered = parsed.graph.clone();
        reordered.atoms.reverse();
        reordered.bonds.rotate_right(4);
        assert_eq!(
            name_p25_repeated_fusion(&reordered).unwrap().unwrap().name,
            name
        );
    }

    #[test]
    fn printed_benzo_bis_oxadiazole_uses_the_correct_multiparent_rule() {
        let name = BENZO_BIS_OXADIAZOLE;
        let parsed = parse_p25_repeated_fusion(name)
            .unwrap()
            .expect("P-25.3.7.1 bis-oxadiazole route");
        assert!(
            parsed
                .graph
                .is_isomorphic_to(&parse_smiles("C1=CC2=NON=C2C3=NON=C31").unwrap())
                .unwrap()
        );
        assert_eq!(
            parsed.decisions[0].source_section, "P-25.3.7.1",
            "the former P-25.3.4.1.3 attribution was incorrect"
        );
        let mut reordered = parsed.graph.clone();
        reordered.atoms.rotate_right(5);
        reordered.bonds.reverse();
        assert_eq!(
            name_p25_repeated_fusion(&reordered).unwrap().unwrap().name,
            name
        );
    }

    #[test]
    fn printed_phenanthro_difuran_supports_ordinary_and_peri_parent_fusions() {
        let name = PHENANTHRO_DIFURAN;
        let parsed = parse_p25_repeated_fusion(name)
            .unwrap()
            .expect("P-25.3.7.1 phenanthro-difuran route");
        let source = parse_smiles("C1=CC=C2C=3C=4C(O2)=CC=2C(=COC2)C4C=CC13").unwrap();
        assert!(mancude_resonance_equivalent(&parsed.graph, &source).unwrap());

        let mut reordered = parsed.graph.clone();
        reordered.atoms.rotate_left(7);
        reordered.bonds.reverse();
        let named = name_p25_repeated_fusion(&reordered)
            .unwrap()
            .expect("identifier-independent graph-to-name route");
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-25.3.7.1")
        );

        assert!(
            construct_phenanthro_difuran_from_paths(
                ["f1-a3", "a2"],
                ["f1-a3", "a2", "a3", "f2-a6"],
            )
            .is_err(),
            "the two parent-component locations cannot overlap"
        );
    }

    #[test]
    fn printed_tribenzo_diannulene_cites_additional_benzo_components_first() {
        let name = TRIBENZO_DIANNULENE;
        let parsed = parse_p25_repeated_fusion(name)
            .unwrap()
            .expect("P-25.3.7.2 additional-component route");
        let source =
            parse_smiles("C=1C=CCC23C(=CC=4C(=CC21)C=C2C(=CC=CC1=C2C=CC=C1)C4)C=CC=C3").unwrap();
        let mut parsed_topology = parsed.graph.clone();
        let mut source_topology = source;
        for graph in [&mut parsed_topology, &mut source_topology] {
            for atom in &mut graph.atoms {
                atom.implicit_hydrogens = 0;
            }
            for bond in &mut graph.bonds {
                bond.kind = BondKind::Single;
            }
        }
        assert!(parsed_topology.is_isomorphic_to(&source_topology).unwrap());
        assert_eq!(
            parsed
                .graph
                .atoms
                .iter()
                .map(|atom| atom.implicit_hydrogens as usize)
                .sum::<usize>(),
            20
        );

        let mut reordered = parsed.graph.clone();
        reordered.atoms.reverse();
        reordered.bonds.rotate_left(11);
        let result = name_p25_repeated_fusion(&reordered)
            .unwrap()
            .expect("identifier-independent graph-to-name route");
        assert_eq!(result.name, name);
        assert!(
            result
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-25.3.7.2")
        );
    }

    #[test]
    fn printed_additional_components_follow_the_component_they_fuse_to() {
        let name = THIENO_CYCLOPENTA_FURO_CYCLOHEPTA_DIPYRIDINE;
        let parsed = parse_p25_repeated_fusion(name)
            .unwrap()
            .expect("P-25.3.7.2 attached-component citation route");
        let source = parse_smiles("C1=CC2=C(N=C1)C1=COC=C1C1=NC3=C4SC=CC4=CC3=CC1=C2").unwrap();
        assert!(mancude_resonance_equivalent(&parsed.graph, &source).unwrap());

        let mut reordered = parsed.graph.clone();
        reordered.atoms.rotate_right(9);
        reordered.bonds.reverse();
        let result = name_p25_repeated_fusion(&reordered)
            .unwrap()
            .expect("identifier-independent graph-to-name route");
        assert_eq!(result.name, name);
        assert!(
            result
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-25.3.7.2")
        );
    }

    #[test]
    fn printed_three_interparent_chain_uses_successive_prime_orders() {
        let name = BENZO_DICYCLOBUTA_DIFURAN;
        let parsed = parse_p25_repeated_fusion(name)
            .unwrap()
            .expect("P-25.3.7.3 three-interparent route");
        let source = parse_smiles("O1C2=C(C=C1)C=1C2=CC2=C(C3=COC=C32)C1").unwrap();
        assert!(mancude_resonance_equivalent(&parsed.graph, &source).unwrap());

        let mut reordered = parsed.graph.clone();
        reordered.atoms.rotate_left(5);
        reordered.bonds.reverse();
        let result = name_p25_repeated_fusion(&reordered)
            .unwrap()
            .expect("identifier-independent graph-to-name route");
        assert_eq!(result.name, name);
        assert!(
            result
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-25.3.7.3")
        );
    }

    #[test]
    fn printed_symmetric_interparent_parent_units_use_bis_grouping() {
        let grouped = parse_p25_repeated_fusion(BENZO_BIS_CYCLOBUTA_FURAN)
            .unwrap()
            .expect("P-25.3.7.3 symmetric-group route");
        let ungrouped = parse_p25_repeated_fusion(BENZO_DICYCLOBUTA_DIFURAN)
            .unwrap()
            .expect("P-25.3.7.3 ungrouped route");
        assert!(
            !grouped.graph.is_isomorphic_to(&ungrouped.graph).unwrap(),
            "b/c and c/c furan fusion patterns are distinct"
        );

        let mut reordered = grouped.graph.clone();
        reordered.atoms.reverse();
        reordered.bonds.rotate_right(7);
        assert_eq!(
            name_p25_repeated_fusion(&reordered).unwrap().unwrap().name,
            BENZO_BIS_CYCLOBUTA_FURAN
        );
    }

    #[test]
    fn printed_benzo_g_quinoline_omits_benzo_numerical_locants() {
        let parsed = parse_p25_repeated_fusion(BENZO_G_QUINOLINE)
            .unwrap()
            .expect("P-25.3.8.1 benzo-omission route");
        let source = parse_smiles("C1=CC=C2C=C3C(=CC2=C1)C=CC=N3").unwrap();
        assert!(mancude_resonance_equivalent(&parsed.graph, &source).unwrap());

        let mut reordered = parsed.graph.clone();
        reordered.atoms.reverse();
        reordered.bonds.rotate_left(6);
        let result = name_p25_repeated_fusion(&reordered)
            .unwrap()
            .expect("identifier-independent graph-to-name route");
        assert_eq!(result.name, BENZO_G_QUINOLINE);
        assert!(
            result
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-25.3.8.1")
        );
    }

    #[test]
    fn printed_terminal_cyclopenta_omits_only_its_redundant_locants() {
        let parsed = parse_p25_repeated_fusion(TERMINAL_CYCLOPENTA_PYRROLO_PYRIDINE)
            .unwrap()
            .expect("P-25.3.8.2 terminal-component route");
        let source = parse_smiles("C1=NC=CC=2C1=NC=1C2C=CC1").unwrap();
        assert!(mancude_resonance_equivalent(&parsed.graph, &source).unwrap());

        let mut reordered = parsed.graph.clone();
        reordered.atoms.rotate_left(4);
        reordered.bonds.reverse();
        let result = name_p25_repeated_fusion(&reordered)
            .unwrap()
            .expect("identifier-independent graph-to-name route");
        assert_eq!(result.name, TERMINAL_CYCLOPENTA_PYRROLO_PYRIDINE);
        assert!(
            result
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-25.3.8.2")
        );
    }

    #[test]
    fn printed_required_higher_order_locants_are_all_retained() {
        let parsed = parse_p25_repeated_fusion(FURO_PYRAZINO_PYRIDAZINE)
            .unwrap()
            .expect("P-25.3.8.3 higher-order-locant route");
        let source = parse_smiles("N1=NC=CC=2C1=NC=1C(N2)=COC1").unwrap();
        assert!(mancude_resonance_equivalent(&parsed.graph, &source).unwrap());

        let mut reordered = parsed.graph.clone();
        reordered.atoms.reverse();
        reordered.bonds.rotate_right(5);
        let result = name_p25_repeated_fusion(&reordered)
            .unwrap()
            .expect("identifier-independent graph-to-name route");
        assert_eq!(result.name, FURO_PYRAZINO_PYRIDAZINE);
        assert!(
            result
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-25.3.8.3")
        );
    }

    #[test]
    fn printed_ortho_descriptor_keeps_both_terminal_locants() {
        let parsed = parse_p25_repeated_fusion(NAPHTHO_AZIRINE)
            .unwrap()
            .expect("P-25.3.8.4 terminal-ortho route");
        let source = parse_smiles("N1=C2C13C=CC=CC3=CC=C2").unwrap();
        assert!(mancude_resonance_equivalent(&parsed.graph, &source).unwrap());

        let mut reordered = parsed.graph.clone();
        reordered.atoms.reverse();
        reordered.bonds.rotate_left(4);
        let result = name_p25_repeated_fusion(&reordered)
            .unwrap()
            .expect("identifier-independent graph-to-name route");
        assert_eq!(result.name, NAPHTHO_AZIRINE);
        assert!(
            result
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-25.3.8.4")
        );
    }

    #[test]
    fn printed_benzo_a_tetracene_omits_redundant_benzo_locants() {
        let parsed = parse_p25_repeated_fusion(BENZO_A_TETRACENE)
            .unwrap()
            .expect("P-25.3.8.1 benzo-tetracene route");
        let source = parse_smiles("C1=CC=C2C(=C1)C=CC3=CC4=CC5=CC=CC=C5C=C4C=C32").unwrap();
        assert!(mancude_resonance_equivalent(&parsed.graph, &source).unwrap());

        let mut reordered = parsed.graph.clone();
        reordered.atoms.reverse();
        reordered.bonds.rotate_left(9);
        let result = name_p25_repeated_fusion(&reordered)
            .unwrap()
            .expect("identifier-independent graph-to-name route");
        assert_eq!(result.name, BENZO_A_TETRACENE);
    }

    #[test]
    fn printed_naphtho_triazole_keeps_required_contracted_component_locants() {
        let parsed = parse_p25_repeated_fusion(NAPHTHO_TRIAZOLE)
            .unwrap()
            .expect("P-25.3.8.1 contracted-component route");
        let source = parse_smiles("C1=CC2=CC3=NNN=C3C=C2C=C1").unwrap();
        assert_eq!(
            parsed
                .graph
                .atoms
                .iter()
                .find(|atom| atom.id == "p-a1")
                .unwrap()
                .implicit_hydrogens,
            1,
            "the source drawing explicitly places indicated hydrogen on N-1"
        );
        let mut parsed_topology = parsed.graph.clone();
        let mut source_topology = source;
        for graph in [&mut parsed_topology, &mut source_topology] {
            for atom in &mut graph.atoms {
                atom.implicit_hydrogens = 0;
            }
            for bond in &mut graph.bonds {
                bond.kind = BondKind::Single;
            }
        }
        assert!(parsed_topology.is_isomorphic_to(&source_topology).unwrap());

        let mut reordered = parsed.graph.clone();
        reordered.atoms.rotate_left(6);
        reordered.bonds.reverse();
        let result = name_p25_repeated_fusion(&reordered)
            .unwrap()
            .expect("identifier-independent graph-to-name route");
        assert_eq!(result.name, NAPHTHO_TRIAZOLE);
    }

    #[test]
    fn printed_two_monocyclic_hydrocarbons_omit_redundant_fusion_locants() {
        let parsed = parse_p25_repeated_fusion(CYCLOPENTA_ANNULENE)
            .unwrap()
            .expect("P-25.3.8.1 two-monocyclic-hydrocarbon route");
        let source = parse_smiles("C1C=CC2=CC=CC=CC=C21").unwrap();
        assert!(mancude_resonance_equivalent(&parsed.graph, &source).unwrap());
        assert_eq!(
            parsed
                .graph
                .atoms
                .iter()
                .find(|atom| atom.id == "f1-a1")
                .unwrap()
                .implicit_hydrogens,
            2,
            "the 1H locant identifies the saturated CH2 position"
        );

        let mut reordered = parsed.graph.clone();
        reordered.atoms.reverse();
        reordered.bonds.rotate_right(5);
        assert_eq!(
            name_p25_repeated_fusion(&reordered).unwrap().unwrap().name,
            CYCLOPENTA_ANNULENE
        );
    }

    #[test]
    fn printed_cyclopropa_component_closes_an_existing_anthracene_path() {
        let parsed = parse_p25_repeated_fusion(CYCLOPROPA_ANTHRACENE)
            .unwrap()
            .expect("P-25.3.8.1 cyclopropa omission route");
        let source = parse_smiles("C1=CC=C2C=C3C=CC=CC3=C3C2=C13").unwrap();
        assert!(mancude_resonance_equivalent(&parsed.graph, &source).unwrap());

        let mut reordered = parsed.graph.clone();
        reordered.atoms.rotate_left(5);
        reordered.bonds.reverse();
        assert_eq!(
            name_p25_repeated_fusion(&reordered).unwrap().unwrap().name,
            CYCLOPROPA_ANTHRACENE
        );
    }

    #[test]
    fn printed_naphtho_quinoline_omits_the_peripheral_fusion_carbon_locant() {
        let parsed = parse_p25_repeated_fusion(NAPHTHO_QUINOLINE)
            .unwrap()
            .expect("P-25.3.8.4 naphtho ortho-and-peri route");
        let source = parse_smiles("C1=CC2=C3C(=C1)C=CC4=NC=CC(=C43)C=C2").unwrap();
        assert!(mancude_resonance_equivalent(&parsed.graph, &source).unwrap());

        let mut reordered = parsed.graph.clone();
        reordered.atoms.rotate_right(7);
        reordered.bonds.reverse();
        assert_eq!(
            name_p25_repeated_fusion(&reordered).unwrap().unwrap().name,
            NAPHTHO_QUINOLINE
        );
    }

    #[test]
    fn printed_quinolizino_quinazoline_uses_the_complete_shared_bc_path() {
        let parsed = parse_p25_repeated_fusion(QUINOLIZINO_QUINAZOLINE)
            .unwrap()
            .expect("P-25.3.8.4 quinolizino ortho-and-peri route");
        let source = parse_smiles("C1=CC=C2C=CC=C3N=C4C=CC=CC4=C1N32").unwrap();
        assert!(mancude_resonance_equivalent(&parsed.graph, &source).unwrap());

        let mut reordered = parsed.graph.clone();
        reordered.atoms.reverse();
        reordered.bonds.rotate_left(9);
        assert_eq!(
            name_p25_repeated_fusion(&reordered).unwrap().unwrap().name,
            QUINOLIZINO_QUINAZOLINE
        );
    }

    #[test]
    fn printed_thiazino_quinoline_uses_the_retained_quinoline_parent() {
        let parsed = parse_p25_repeated_fusion(THIAZINO_QUINOLINE)
            .unwrap()
            .expect("P-25.3.5.4 retained quinoline route");
        let source = parse_smiles("S1C=CNC=2C1=CC=1C=CC=NC1C2").unwrap();
        assert!(mancude_resonance_equivalent(&parsed.graph, &source).unwrap());
        assert_eq!(
            parsed
                .graph
                .atoms
                .iter()
                .find(|atom| atom.id == "f1-a4")
                .unwrap()
                .implicit_hydrogens,
            1
        );

        let mut reordered = parsed.graph.clone();
        reordered.atoms.rotate_left(6);
        reordered.bonds.reverse();
        assert_eq!(
            name_p25_repeated_fusion(&reordered).unwrap().unwrap().name,
            THIAZINO_QUINOLINE
        );
    }

    #[test]
    fn printed_dibenzo_pyran_uses_the_retained_pyran_parent() {
        let parsed = parse_p25_repeated_fusion(DIBENZO_PYRAN)
            .unwrap()
            .expect("P-25.3.5.4 retained pyran route");
        let source = parse_smiles("C1C2=CC=CC=C2C3=CC=CC=C3O1").unwrap();
        assert!(mancude_resonance_equivalent(&parsed.graph, &source).unwrap());
        assert_eq!(
            parsed
                .graph
                .atoms
                .iter()
                .find(|atom| atom.id == "p-a6")
                .unwrap()
                .implicit_hydrogens,
            2
        );

        let mut reordered = parsed.graph.clone();
        reordered.atoms.reverse();
        reordered.bonds.rotate_right(4);
        assert_eq!(
            name_p25_repeated_fusion(&reordered).unwrap().unwrap().name,
            DIBENZO_PYRAN
        );
    }

    #[test]
    fn printed_furo_indeno_pyridine_uses_both_retained_components() {
        let parsed = parse_p25_repeated_fusion(FURO_INDENO_PYRIDINE)
            .unwrap()
            .expect("P-25.3.5.4 retained pyridine/indene route");
        let source = parse_smiles("C1=COC=2C1=C1CC3=NC=CC=C3C1=CC2").unwrap();
        assert!(mancude_resonance_equivalent(&parsed.graph, &source).unwrap());
        assert_eq!(
            parsed
                .graph
                .atoms
                .iter()
                .find(|atom| atom.id == "p-a7")
                .unwrap()
                .implicit_hydrogens,
            2,
            "the printed 10H position is the saturated indene carbon"
        );

        let mut reordered = parsed.graph.clone();
        reordered.atoms.rotate_right(8);
        reordered.bonds.reverse();
        assert_eq!(
            name_p25_repeated_fusion(&reordered).unwrap().unwrap().name,
            FURO_INDENO_PYRIDINE
        );
    }

    #[test]
    fn printed_benzothiazole_is_one_parent_component() {
        let parsed = parse_p25_repeated_fusion(THIENO_BENZOTHIAZOLE)
            .unwrap()
            .expect("P-25.3.5.1 benzoheterocycle parent route");
        let source = parse_smiles("N=1SC=C2C1C=C1C(=C2)C=CS1").unwrap();
        assert!(mancude_resonance_equivalent(&parsed.graph, &source).unwrap());

        let mut reordered = parsed.graph.clone();
        reordered.atoms.rotate_left(7);
        reordered.bonds.reverse();
        assert_eq!(
            name_p25_repeated_fusion(&reordered).unwrap().unwrap().name,
            THIENO_BENZOTHIAZOLE
        );
    }

    #[test]
    fn printed_quinoline_outranks_the_benzoxazole_component() {
        let parsed = parse_p25_repeated_fusion(BENZOXAZOLO_QUINOLINE)
            .unwrap()
            .expect("P-25.3.5.2 senior retained parent route");
        let source = parse_smiles("O1N=CC=2C1=CC1=CC=3C=CC=NC3C=C1C2").unwrap();
        assert!(mancude_resonance_equivalent(&parsed.graph, &source).unwrap());

        let mut reordered = parsed.graph.clone();
        reordered.atoms.reverse();
        reordered.bonds.rotate_right(8);
        assert_eq!(
            name_p25_repeated_fusion(&reordered).unwrap().unwrap().name,
            BENZOXAZOLO_QUINOLINE
        );
    }

    #[test]
    fn printed_parent_letter_order_examples_are_component_derived() {
        for (name, smiles) in [
            (FURO_THIENO_PYRAZINE, "S1C=CC=2C1=NC=1C(N2)=COC1"),
            (DIPYRANO_PYRIDINE, "O1CC=CC=2C1=C1C(=NC2)C=COC1"),
        ] {
            let parsed = parse_p25_repeated_fusion(name)
                .unwrap()
                .expect("P-25.3.4.2.4(b) component route");
            let source = parse_smiles(smiles).unwrap();
            assert!(
                mancude_resonance_equivalent(&parsed.graph, &source).unwrap(),
                "{name} differs from the source structure"
            );
            let mut reordered = parsed.graph.clone();
            reordered.atoms.reverse();
            reordered.bonds.rotate_right(5);
            assert_eq!(
                name_p25_repeated_fusion(&reordered).unwrap().unwrap().name,
                name
            );
        }
    }

    #[test]
    fn printed_first_order_locant_set_example_is_component_derived() {
        let parsed = parse_p25_repeated_fusion(CYCLOPENTA_DIFURAN)
            .unwrap()
            .expect("P-25.3.4.2.4(c) multiparent route");
        let source = parse_smiles("O1C=2C3(C=C1)OC=CC3=CC2").unwrap();
        assert!(mancude_resonance_equivalent(&parsed.graph, &source).unwrap());
        let mut reordered = parsed.graph.clone();
        reordered.atoms.rotate_left(4);
        reordered.bonds.reverse();
        assert_eq!(
            name_p25_repeated_fusion(&reordered).unwrap().unwrap().name,
            CYCLOPENTA_DIFURAN
        );
    }

    #[test]
    fn printed_remaining_letter_and_attached_locant_examples_are_component_derived() {
        for (name, smiles) in [
            (
                FURO_PYRROLO_CARBAZOLE,
                "C1=NC=C2C1=C1N=C3C=C4C(=CC3=C1C=C2)C=CO4",
            ),
            (
                PYRAZOLO_OXEPINO_INDOLE,
                "C1=NN=C2C1=C1C(=NC=3C=CC=CC13)C=CO2",
            ),
            (PYRANO_CYCLOHEPTA_OXEPINE, "O1C=CC=C2C=C3C(C=COC=C3)=CC=C21"),
            (
                PYRROLO_CYCLOHEPTA_QUINOLINE,
                "N1=CC=C2C=C3C(N=C4C=CC=CC4=C3)=CC=C21",
            ),
        ] {
            let parsed = parse_p25_repeated_fusion(name)
                .unwrap()
                .expect("P-25.3.4.2.4 component hierarchy route");
            let source = parse_smiles(smiles).unwrap();
            assert!(
                mancude_resonance_equivalent(&parsed.graph, &source).unwrap(),
                "{name} differs from the source structure"
            );
            let mut reordered = parsed.graph.clone();
            reordered.atoms.rotate_left(7);
            reordered.bonds.reverse();
            assert_eq!(
                name_p25_repeated_fusion(&reordered).unwrap().unwrap().name,
                name
            );
        }
    }

    #[test]
    fn printed_remaining_higher_order_examples_are_component_derived() {
        for (name, smiles) in [
            (
                FURO_PYRIDO_CARBAZOLE,
                "O1C=CC2=C1N=CC=1C2=CC=C2C3=CC=CC=C3NC12",
            ),
            (
                DIINDENO_ANTHRACENE,
                "C1=CC=2C=3C4=C(C5=CC=6C(=CC5=CC4=CC2)C=2C=CC=CC2C6)C=CC13",
            ),
            (
                INDENO_CYCLOOCTA_QUINOLINE,
                "C1=CN=C2C=CC=C3C2=C1C=C1C2=C(C3)C=CC=C2C=C1",
            ),
            (
                PYRANO_THIEPINO_FURO_PYRAZOLE,
                "O1C=CC=C2C1=C1C(=C3N=NC=C3O1)C=CS2",
            ),
        ] {
            let parsed = parse_p25_repeated_fusion(name)
                .unwrap()
                .expect("P-25.3.4.2.4 higher-order component route");
            let source = parse_smiles(smiles).unwrap();
            assert!(
                mancude_resonance_equivalent(&parsed.graph, &source).unwrap(),
                "{name} differs from the source structure"
            );
            let mut reordered = parsed.graph.clone();
            reordered.atoms.reverse();
            reordered.bonds.rotate_left(9);
            assert_eq!(
                name_p25_repeated_fusion(&reordered).unwrap().unwrap().name,
                name
            );
        }
    }

    #[test]
    fn every_printed_rejected_locant_assignment_loses_at_its_first_rule() {
        let comparisons = p253424_source_comparisons();
        assert_eq!(comparisons.len(), 11);
        for comparison in comparisons {
            assert_eq!(
                compare_p253424_locant_priority(
                    &comparison.preferred_priority,
                    &comparison.rejected_priority,
                ),
                Ordering::Less,
                "{} must outrank {}",
                comparison.preferred,
                comparison.rejected
            );
            let error = parse_p25_repeated_fusion(comparison.rejected)
                .expect_err("the printed rejected assignment is nonpreferred");
            let NamingFailure::InvalidInput { message } = error else {
                panic!("rejected source alternative must be an invalid preferred-name choice");
            };
            assert!(
                message.contains(comparison.preferred),
                "rejection must identify the preferred spelling"
            );
        }
    }

    #[test]
    fn printed_three_fusion_name_types_are_component_derived() {
        for (name, smiles) in [
            (
                PYRIDO_IMIDAZO_PYRAZINO_PHENAZINE,
                "C1=CC=CC=2N1C=1C(=NC=3C(=CC4=NC5=CC=CC=C5N=C4C3)N1)N2",
            ),
            (
                FURO_DIPYRANO_QUINOLINE,
                "C=1OC=C2C=3C1C=1C(=NC3C=C3C2=CCO3)OC=CC1",
            ),
        ] {
            let parsed = parse_p25_repeated_fusion(name)
                .unwrap()
                .expect("P-25.3.4.1 component route");
            let source = parse_smiles(smiles).unwrap();
            assert!(
                mancude_resonance_equivalent(&parsed.graph, &source).unwrap(),
                "{name} differs from the source structure"
            );
            let mut reordered = parsed.graph.clone();
            reordered.atoms.reverse();
            reordered.bonds.rotate_left(7);
            assert_eq!(
                name_p25_repeated_fusion(&reordered).unwrap().unwrap().name,
                name
            );
        }
    }

    #[test]
    fn printed_indicated_hydrogen_numbering_example_is_component_derived() {
        let parsed = parse_p25_repeated_fusion(CYCLOPENTA_L_PHENANTHRENE)
            .unwrap()
            .expect("P-25.3.3.1.2(f) route");
        let source = parse_smiles("C1C=CC2=C1C3=CC=CC=C3C4=CC=CC=C24").unwrap();
        assert!(mancude_resonance_equivalent(&parsed.graph, &source).unwrap());
        let mut reordered = parsed.graph.clone();
        reordered.atoms.reverse();
        reordered.bonds.rotate_right(6);
        assert_eq!(
            name_p25_repeated_fusion(&reordered).unwrap().unwrap().name,
            CYCLOPENTA_L_PHENANTHRENE
        );
    }

    #[test]
    fn printed_interior_heteroatom_example_is_component_derived() {
        let parsed = parse_p25_repeated_fusion(OXAZINO_PYRROLIZINE)
            .unwrap()
            .expect("P-25.3.3.2.1 component route");
        let source = parse_smiles("C1OC=C2N3C1=CC=C3C=C2").unwrap();
        assert!(mancude_resonance_equivalent(&parsed.graph, &source).unwrap());
        let mut reordered = parsed.graph.clone();
        reordered.atoms.rotate_left(5);
        reordered.bonds.reverse();
        assert_eq!(
            name_p25_repeated_fusion(&reordered).unwrap().unwrap().name,
            OXAZINO_PYRROLIZINE
        );
    }

    #[test]
    fn printed_interior_heteroatom_path_example_is_component_derived() {
        let parsed = parse_p25_repeated_fusion(PYRAZINO_DIPYRROLIZINE)
            .unwrap()
            .expect("P-25.3.3.2.2 multiparent route");
        let source = parse_smiles("C1=CC2=CC=C3N2C1=C1C=CC2=CC=C3N12").unwrap();
        assert!(mancude_resonance_equivalent(&parsed.graph, &source).unwrap());
        let mut reordered = parsed.graph.clone();
        reordered.atoms.reverse();
        reordered.bonds.rotate_left(8);
        assert_eq!(
            name_p25_repeated_fusion(&reordered).unwrap().unwrap().name,
            PYRAZINO_DIPYRROLIZINE
        );
    }

    #[test]
    fn printed_peripheral_interior_distance_example_is_component_derived() {
        let parsed = parse_p25_repeated_fusion(QUINOLIZINO_IJA_QUINOLINE)
            .unwrap()
            .expect("P-25.3.3.1.2(e) component route");
        let source = parse_smiles("C1=CC=C2N3C=4C(C=CCC4C=C2)=CC=C13").unwrap();
        assert!(mancude_resonance_equivalent(&parsed.graph, &source).unwrap());
        let mut reordered = parsed.graph.clone();
        reordered.atoms.reverse();
        reordered.bonds.rotate_right(7);
        assert_eq!(
            name_p25_repeated_fusion(&reordered).unwrap().unwrap().name,
            QUINOLIZINO_IJA_QUINOLINE
        );
    }

    #[test]
    fn printed_revised_interior_carbon_example_is_component_derived() {
        let parsed = parse_p25_repeated_fusion(QUINOLIZINO_DEFG_ACRIDINE)
            .unwrap()
            .expect("P-25.3.3.3.1 component route");
        let source = parse_smiles("C=1CC=2C=3N4C=5C(=CC=CC5CC3C=CC2)C=CC14").unwrap();
        assert!(mancude_resonance_equivalent(&parsed.graph, &source).unwrap());
        let mut reordered = parsed.graph.clone();
        reordered.atoms.rotate_left(9);
        reordered.bonds.reverse();
        assert_eq!(
            name_p25_repeated_fusion(&reordered).unwrap().unwrap().name,
            QUINOLIZINO_DEFG_ACRIDINE
        );
    }

    #[test]
    fn printed_lower_interior_carbon_locants_example_is_component_derived() {
        let parsed = parse_p25_repeated_fusion(BENZO_PENTALENO_FLUORENE)
            .unwrap()
            .expect("P-25.3.3.3.2 component route");
        let source = parse_smiles("C1=CC2=C3C(=C1)C1=CC=CC4=C1C3C1=C4C=CC=C21").unwrap();
        let mut left = parsed.graph.clone();
        let mut right = source.clone();
        for graph in [&mut left, &mut right] {
            for atom in &mut graph.atoms {
                atom.implicit_hydrogens = 0;
            }
            for bond in &mut graph.bonds {
                bond.kind = BondKind::Single;
            }
        }
        let degree_values = |graph: &ChemicalGraphV1| {
            let mut values = graph
                .atoms
                .iter()
                .map(|atom| {
                    graph
                        .bonds
                        .iter()
                        .filter(|bond| bond.atoms.contains(&atom.id))
                        .count()
                })
                .collect::<Vec<_>>();
            values.sort_unstable();
            values
        };
        assert!(
            left.is_isomorphic_to(&right).unwrap(),
            "topology mismatch: candidate {} {} {:?}; source {} {} {:?}",
            left.atoms.len(),
            left.bonds.len(),
            degree_values(&left),
            right.atoms.len(),
            right.bonds.len(),
            degree_values(&right)
        );
        assert!(mancude_resonance_equivalent(&parsed.graph, &source).unwrap());
        let mut reordered = parsed.graph.clone();
        reordered.atoms.reverse();
        reordered.bonds.rotate_left(11);
        assert_eq!(
            name_p25_repeated_fusion(&reordered).unwrap().unwrap().name,
            BENZO_PENTALENO_FLUORENE
        );
    }

    #[test]
    fn printed_unlike_interior_heteroatom_example_is_component_derived() {
        let parsed = parse_p25_repeated_fusion(PHOSPHINOLIZINO_AZAPHOSPHININO_QUINOLIZINE)
            .unwrap()
            .expect("P-25.3.3.2.3 component route");
        let source = parse_smiles("C1=CC=C2C=CC=C3P2C1=C1C=CC=C2C=CC=C3N12").unwrap();
        assert!(mancude_resonance_equivalent(&parsed.graph, &source).unwrap());
        let mut reordered = parsed.graph.clone();
        reordered.atoms.rotate_right(8);
        reordered.bonds.reverse();
        assert_eq!(
            name_p25_repeated_fusion(&reordered).unwrap().unwrap().name,
            PHOSPHINOLIZINO_AZAPHOSPHININO_QUINOLIZINE
        );
    }
}
